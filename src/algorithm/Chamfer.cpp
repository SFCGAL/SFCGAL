// Copyright (c) 2025-2026, SFCGAL Team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/algorithm/Chamfer.h"

#include <boost/format.hpp>

#include "SFCGAL/algorithm/Sweep.h"
#include "SFCGAL/algorithm/collectionHomogenize.h"
#include "SFCGAL/algorithm/difference.h"
#include "SFCGAL/algorithm/isClosed.h"
#include "SFCGAL/algorithm/union.h"

#include "SFCGAL/Geometry.h"
#include "SFCGAL/Kernel.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/MultiLineString.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/numeric.h"

#include <CGAL/Polygon_mesh_processing/compute_normal.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/squared_distance_3.h>

#include "SFCGAL/detail/tools/Log.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace SFCGAL::algorithm {

// ----------------------------------------------------------------------------------
// -- private interface
// ----------------------------------------------------------------------------------
/// @{
/// @privatesection

using Point_3        = Kernel::Point_3;
using Vector_3       = Kernel::Vector_3;
using Surface_mesh_3 = SFCGAL::Surface_mesh_3;

namespace PMP = CGAL::Polygon_mesh_processing;

namespace {

// Thresholds for numerical comparisons
constexpr double TOLERANCE_NEAR_ZERO_LENGTH =
    1e-12; // Length below which a projection is degenerate
// Cutter profile extension beyond the faces, relative to the radius (to each
// radius for an asymmetric chamfer). The part of the cutter outside the solid
// reaches PROFILE_ORIGIN_FACTOR * PROFILE_MARGIN_SCALE * radius /
// sin(opening / 2) from the edge, where it can cut a neighbouring wall. The
// extension also sets the length of the edges the cutter leaves where it
// crosses the end faces of the solid, which must stay far above the sliver
// bound of the boolean operations.
constexpr double PROFILE_MARGIN_SCALE = 0.01;
// Distance of the profile origin from each face, relative to the largest
// margin. Above 1, the origin lies farther from each face than the extended
// curve ends, so no closing side of the profile is parallel to a face: two
// cutters sharing a face would otherwise get coplanar outer faces, which breaks
// their union at corners.
constexpr double PROFILE_ORIGIN_FACTOR = 2.0;
constexpr double TOLERANCE_DEFAULT_EPSILON =
    EPSILON; // Default tolerance for halfedge matching
constexpr double TOLERANCE_PARALLEL_COS =
    1e-6; // Deviation from 1 below which two directions are parallel
constexpr double MIN_OPENING_DEG =
    5.0; // Minimum supported opening angle (degrees)
constexpr double MAX_OPENING_DEG =
    175.0; // Maximum supported opening angle (degrees)

// ============================================================================
// Algorithm overview:
// 1. Convert solid to CGAL Surface_mesh (once for all edges)
// 2. For each input LineString: find the halfedge matching its first segment,
//    check convexity, compute dihedral angle, and build a cutting profile.
// 3. Sweep the profile along the LineString path to create a cutter solid.
//    Multi-segment paths use miter joins at corners.
// 4. Union all cutters
// 5. Boolean difference: solid - combined_cutter
// Edges that fail validation (not found, concave, etc.) are skipped with a
// warning.
// ============================================================================

// Find the halfedge in mesh that contains the segment (start_pt -> end_pt)
auto
find_halfedge(const Surface_mesh_3 &mesh, const Point_3 &start_pt,
              const Point_3 &end_pt, double epsilon = TOLERANCE_DEFAULT_EPSILON)
    -> Surface_mesh_3::Halfedge_index
{
  const double eps_sq = epsilon * epsilon;

  for (auto halfedge : mesh.halfedges()) {
    const Point_3 &src = mesh.point(mesh.source(halfedge));
    const Point_3 &tgt = mesh.point(mesh.target(halfedge));

    // Check if both start_pt and end_pt lie on the segment [src, tgt]
    // 1. Collinearity check using squared distance to the line containing the
    // segment
    const Kernel::Line_3 mesh_line(src, tgt);
    double dis1 = CGAL::to_double(CGAL::squared_distance(mesh_line, start_pt));
    double dis2 = CGAL::to_double(CGAL::squared_distance(mesh_line, end_pt));
    if (dis1 > eps_sq || dis2 > eps_sq) {
      continue;
    }

    // 2. Bounded side check using dot products: point P is between A and B if
    //    (P-A).(B-A) >= 0 AND (P-B).(A-B) >= 0
    const Vector_3 edge_dir     = tgt - src;
    const Vector_3 edge_dir_rev = src - tgt;

    auto is_between = [&](const Point_3 &pt) -> bool {
      double dot1 = CGAL::to_double((pt - src) * edge_dir);
      double dot2 = CGAL::to_double((pt - tgt) * edge_dir_rev);
      return dot1 >= -epsilon && dot2 >= -epsilon;
    };

    if (!is_between(start_pt) || !is_between(end_pt)) {
      continue;
    }

    // 3. Direction check: (end - start) must point in same direction as (tgt -
    // src)
    const Vector_3 edge_vec = end_pt - start_pt;
    double         dot_dir  = CGAL::to_double(edge_dir * edge_vec);
    if (dot_dir <= 0.0) {
      continue;
    }

    return halfedge;
  }

  return Surface_mesh_3::null_halfedge();
}

// Compute face surface directions (tangent to face, pointing toward solid
// interior) in the local (N, B) frame.
//
// In this frame, n1_perp is at angle 0 and n2_perp at angle theta_2.
// The tangent to each face is perpendicular to its normal. The correct
// tangent (pointing inward) is chosen by comparing with the inward bisector.
//
// Returns {f1_angle, f2_angle} in radians.
auto
compute_face_surface_angles(double theta_2) -> std::pair<double, double>
{
  const double sign = (theta_2 > 0) ? 1.0 : -1.0;

  // Face 1 surface direction: ⊥ to n1_perp (angle 0), pointing inward
  const double f1_angle = -(sign * M_PI) / 2.0;

  // Face 2 surface direction: ⊥ to n2_perp (angle θ₂), pointing inward
  const double f2_angle = theta_2 + ((sign * M_PI) / 2.0);

  return {f1_angle, f2_angle};
}

using XY = std::pair<double, double>;

// Point beyond `end_pt` on the line (prev_pt, end_pt), at distance `margin`.
auto
extend_beyond(const XY &end_pt, const XY &prev_pt, double margin) -> XY
{
  const double dx    = end_pt.first - prev_pt.first;
  const double dy    = end_pt.second - prev_pt.second;
  const double len   = std::hypot(dx, dy);
  const double scale = std::max(std::hypot(end_pt.first, end_pt.second),
                                std::hypot(prev_pt.first, prev_pt.second));
  if (!(len > TOLERANCE_NEAR_ZERO_LENGTH * scale)) {
    throw std::invalid_argument("Degenerate chamfer profile segment");
  }
  return {end_pt.first + (margin * dx / len),
          end_pt.second + (margin * dy / len)};
}

// Build a closed cutter profile from a curve going from leg1 (on face 1) to
// leg2 (on face 2), both lying on the solid faces.
//
// The first and last curve segments are extended beyond the faces and the
// profile is closed through an origin placed outside the edge. The legs are
// not profile vertices: each solid face is crossed once, transversally, in the
// middle of a cutter face. Inside the solid the cut is unchanged.
auto
make_cutter_profile(const std::vector<XY>     &curve,
                    const std::vector<double> &margins, double theta_2)
    -> std::unique_ptr<Polygon>
{
  if (curve.size() < 2) {
    throw std::invalid_argument("Cutter profile needs at least 2 points");
  }
  if (margins.size() != 2) {
    throw std::invalid_argument("Cutter profile needs one margin per leg");
  }

  const XY start = extend_beyond(curve.front(), curve[1], margins[0]);
  const XY end =
      extend_beyond(curve.back(), curve[curve.size() - 2], margins[1]);

  // Origin at distance `offset` from each face, outside both. In the (N, B)
  // frame face 1 is x = 0 and face 2 has its outward normal at angle theta_2,
  // so the origin is the intersection of x = offset and
  // x*cos(theta_2) + y*sin(theta_2) = offset, at distance
  // offset/sin(opening/2) from the edge: create_cutter_for_edge rejects the
  // openings below MIN_OPENING_DEG, which bounds it.
  const double offset =
      PROFILE_ORIGIN_FACTOR * std::max(margins[0], margins[1]);
  const double denom = std::sin(theta_2);
  if (std::abs(denom) < TOLERANCE_NEAR_ZERO_LENGTH) {
    throw std::invalid_argument("Degenerate dihedral angle for cutter profile");
  }
  const Point origin(offset, offset * (1.0 - std::cos(theta_2)) / denom, 0);

  std::vector<Point> points;
  points.reserve(curve.size() + 2);
  points.push_back(origin);
  points.emplace_back(start.first, start.second, 0);
  for (size_t i = 1; i + 1 < curve.size(); ++i) {
    points.emplace_back(curve[i].first, curve[i].second, 0);
  }
  points.emplace_back(end.first, end.second, 0);
  points.push_back(origin);

  return std::make_unique<Polygon>(LineString(points));
}

// Create the chamfer cutter profile in the local frame (N, B), parameterized
// by the angle of n2.
//
// The chamfer cut goes from leg1 to leg2, at distance radius_x / radius_y from
// the edge, measured along each face surface (tangent to the faces, not along
// the normals). This is correct for any dihedral angle, not just 90°.
//
// The legs are NOT profile vertices: the chamfer line is extended beyond both
// faces and the profile is closed outside the solid (see make_cutter_profile).
// Each solid face is thus crossed once, transversally, which keeps the boolean
// difference robust to last-bit differences in the input.
auto
create_chamfer_profile_for_angle(double radius_x_val, double radius_y_val,
                                 double theta_2) -> std::unique_ptr<Polygon>
{
  if (!(radius_x_val > 0.0) || !(radius_y_val > 0.0)) {
    throw std::invalid_argument("Chamfer radii must be positive");
  }

  auto [f1_angle, f2_angle] = compute_face_surface_angles(theta_2);

  const std::vector<XY> curve{
      {radius_x_val * std::cos(f1_angle), radius_x_val * std::sin(f1_angle)},
      {radius_y_val * std::cos(f2_angle), radius_y_val * std::sin(f2_angle)}};

  // Each leg extends by a fraction of its own length, so the extension of
  // the longer leg stays proportional to it on an asymmetric chamfer.
  return make_cutter_profile(curve,
                             {PROFILE_MARGIN_SCALE * radius_x_val,
                              PROFILE_MARGIN_SCALE * radius_y_val},
                             theta_2);
}

// Create fillet arc profile parameterized by the angle of n2.
//
// The fillet arc of radius R is tangent to both face surfaces.
// The tangent points (legs) are at distance R/tan(γ/2) from the edge,
// where γ is the opening angle. The arc center lies at the intersection
// of lines parallel to each face, offset inward by R.
// The arc is closed through make_cutter_profile, which extends its first and
// last chords beyond the faces (the tangent points are not profile vertices).
auto
create_fillet_profile_for_angle(double radius, int segments, double theta_2)
    -> std::unique_ptr<Polygon>
{
  if (radius <= 0.0) {
    throw std::invalid_argument("Radius must be positive");
  }
  if (segments < 1) {
    throw std::invalid_argument("Segments must be at least 1");
  }

  auto [f1_angle, f2_angle] = compute_face_surface_angles(theta_2);

  // Opening angle γ = π - |θ₂|
  const double gamma       = M_PI - std::abs(theta_2);
  const double half_gamma  = gamma / 2.0;
  const double sin_theta_2 = std::sin(theta_2);
  const double tan_half    = std::tan(half_gamma);

  // Guard against degenerate angles (coplanar or knife-edge faces)
  if (std::abs(sin_theta_2) < TOLERANCE_NEAR_ZERO_LENGTH ||
      std::abs(tan_half) < TOLERANCE_NEAR_ZERO_LENGTH) {
    throw std::invalid_argument(
        "Degenerate dihedral angle for fillet: faces are nearly "
        "coplanar or form a knife-edge");
  }

  // Leg distance from edge = R / tan(γ/2)
  const double leg_dist = radius / tan_half;

  const double leg1_x = leg_dist * std::cos(f1_angle);
  const double leg1_y = leg_dist * std::sin(f1_angle);

  const double leg2_x = leg_dist * std::cos(f2_angle);
  const double leg2_y = leg_dist * std::sin(f2_angle);

  // Arc center: intersection of face lines offset inward by R.
  // In (N, B) frame:
  //   Face 1 equation: x = 0 → offset: x = -R
  //   Face 2 equation: x·cos(θ₂) + y·sin(θ₂) = 0 → offset: = -R
  // Solving: cx = -R, cy = R·(cos(θ₂) - 1) / sin(θ₂)
  const double center_x = -radius;
  const double center_y = radius * (std::cos(theta_2) - 1.0) / sin_theta_2;

  // Arc from leg1 to leg2 around center (center_x, center_y)
  double start_angle = std::atan2(leg1_y - center_y, leg1_x - center_x);
  double end_angle   = std::atan2(leg2_y - center_y, leg2_x - center_x);

  // Take the shorter arc through the exterior
  double delta = end_angle - start_angle;
  while (delta > M_PI) {
    delta -= 2.0 * M_PI;
  }
  while (delta < -M_PI) {
    delta += 2.0 * M_PI;
  }

  std::vector<XY> curve;
  curve.reserve(segments + 1);
  for (int i = 0; i <= segments; ++i) {
    const double param = double(i) / segments;
    const double angle = start_angle + (param * delta);
    curve.emplace_back(center_x + (radius * std::cos(angle)),
                       center_y + (radius * std::sin(angle)));
  }

  const double margin = PROFILE_MARGIN_SCALE * radius;
  return make_cutter_profile(curve, {margin, margin}, theta_2);
}

// Compute the signed angle of n2 relative to n1 in the plane perpendicular
// to the edge. Looking along the edge: n1's projection defines angle 0,
// and this returns the angle to n2's projection (counter-clockwise positive).
//   |theta_2| ≈ pi/2  → 90° corner (cube)
//   |theta_2| ≈ pi     → nearly flat (coplanar faces)
//   |theta_2| ≈ 0      → knife-edge
auto
compute_n2_angle(const Vector_3 &edge_dir, const Vector_3 &normal_1,
                 const Vector_3 &normal_2) -> double
{
  const Vector_3 tangent_dir = SFCGAL::normalizeVector(edge_dir);

  // N = projection of normal_1 perpendicular to edge
  Vector_3 normal_dir = normal_1 - (normal_1 * tangent_dir) * tangent_dir;
  double   normal_dir_len =
      std::sqrt(CGAL::to_double(normal_dir.squared_length()));

  if (normal_dir_len < TOLERANCE_NEAR_ZERO_LENGTH) {
    throw std::invalid_argument(
        "Face normal normal_1 is parallel to edge direction");
  }
  normal_dir = normal_dir / normal_dir_len;

  // B completes the right-handed frame
  const Vector_3 binormal_dir =
      SFCGAL::normalizeVector(CGAL::cross_product(tangent_dir, normal_dir));

  // Project normal_2 perpendicular to edge
  Vector_3 normal_2_perp = normal_2 - (normal_2 * tangent_dir) * tangent_dir;
  double   normal_2_perp_len =
      std::sqrt(CGAL::to_double(normal_2_perp.squared_length()));

  if (normal_2_perp_len < TOLERANCE_NEAR_ZERO_LENGTH) {
    throw std::invalid_argument(
        "Face normal normal_2 is parallel to edge direction");
  }
  normal_2_perp = normal_2_perp / normal_2_perp_len;

  // Angle of normal_2_perp in (normal_dir, binormal_dir) plane
  const double proj_N = CGAL::to_double(normal_2_perp * normal_dir);
  const double proj_B = CGAL::to_double(normal_2_perp * binormal_dir);

  return std::atan2(proj_B, proj_N);
}

// Create the cutter solid for a single LineString edge path.
// Validates every segment of the path against the triangulated mesh, builds
// the cutting profile from the dihedral angle of the first segment, and sweeps
// it along the path. Throws std::invalid_argument on validation failure.
// NOLINTBEGIN(readability-function-cognitive-complexity)
auto
create_cutter_for_edge(const Surface_mesh_3 &mesh, const LineString &edge,
                       const ChamferOptions &options)
    -> std::unique_ptr<Geometry>
{
  if (edge.numPoints() < 2) {
    throw std::invalid_argument("Edge must have at least 2 points");
  }

  // Every segment of the path must be a convex mesh edge whose opening angle
  // is in the supported range: the first segment alone fixes the profile
  // frame, and a later segment is swept with it.
  Surface_mesh_3::Halfedge_index first_halfedge =
      Surface_mesh_3::null_halfedge();
  for (std::size_t i = 0; i + 1 < edge.numPoints(); ++i) {
    const auto seg_halfedge =
        find_halfedge(mesh, edge.pointN(i).toPoint_3(),
                      edge.pointN(i + 1).toPoint_3(), options.epsilon);
    if (seg_halfedge == Surface_mesh_3::null_halfedge()) {
      throw std::invalid_argument(
          (boost::format("Edge segment %s not found in solid mesh. Ensure the "
                         "edge coincides with a mesh edge.") %
           i)
              .str());
    }

    const auto seg_opposite = mesh.opposite(seg_halfedge);
    const auto seg_face_1   = mesh.face(seg_halfedge);
    const auto seg_face_2   = mesh.face(seg_opposite);
    if (seg_face_1 == Surface_mesh_3::null_face() ||
        seg_face_2 == Surface_mesh_3::null_face()) {
      throw std::invalid_argument(
          (boost::format(
               "Edge segment %s is not shared by two faces (boundary edge?)") %
           i)
              .str());
    }
    const Vector_3 seg_normal_1 = PMP::compute_face_normal(seg_face_1, mesh);
    const Vector_3 seg_normal_2 = PMP::compute_face_normal(seg_face_2, mesh);

    // Convex when the third vertex of each incident triangle lies on the
    // inner side of the other triangle's plane.
    const Point_3 &seg_source = mesh.point(mesh.source(seg_halfedge));
    const Vector_3 to_third_1 =
        mesh.point(mesh.target(mesh.next(seg_halfedge))) - seg_source;
    const Vector_3 to_third_2 =
        mesh.point(mesh.target(mesh.next(seg_opposite))) - seg_source;
    if (CGAL::to_double(to_third_2 * seg_normal_1) > 0.0 ||
        CGAL::to_double(to_third_1 * seg_normal_2) > 0.0) {
      throw std::invalid_argument(
          (boost::format("Edge segment %s is concave (reflex). Chamfer is only "
                         "supported on "
                         "convex edges.") %
           i)
              .str());
    }

    // Opening angle = pi - angle between the outward normals
    const double opening =
        M_PI - std::acos(std::clamp(
                   CGAL::to_double(seg_normal_1 * seg_normal_2), -1.0, 1.0));
    const double opening_deg = opening * 180.0 / M_PI;
    if (opening_deg < MIN_OPENING_DEG || opening_deg > MAX_OPENING_DEG) {
      throw std::invalid_argument(
          (boost::format(
               "Edge segment %s opening angle %s° is outside the supported "
               "range [%s°, %s°].") %
           i % opening_deg % MIN_OPENING_DEG % MAX_OPENING_DEG)
              .str());
    }

    if (i == 0) {
      first_halfedge = seg_halfedge;
    }
  }

  const Point_3  start_pt = edge.pointN(0).toPoint_3();
  const Point_3  end_pt   = edge.pointN(1).toPoint_3();
  const Vector_3 normal_1 =
      PMP::compute_face_normal(mesh.face(first_halfedge), mesh);
  const Vector_3 normal_2 =
      PMP::compute_face_normal(mesh.face(mesh.opposite(first_halfedge)), mesh);

  // Compute continuous angle of normal_2 in the local frame
  const Vector_3 edge_dir = SFCGAL::normalizeVector(end_pt - start_pt);
  const double   theta_2  = compute_n2_angle(edge_dir, normal_1, normal_2);

  // Create profile based on actual dihedral angle
  std::unique_ptr<Polygon> profile;
  if (options.type == ChamferType::ROUND) {
    profile = create_fillet_profile_for_angle(options.radius, options.segments,
                                              theta_2);
  } else {
    const double radius_y_val =
        (options.radius_y < 0) ? options.radius : options.radius_y;
    profile =
        create_chamfer_profile_for_angle(options.radius, radius_y_val, theta_2);
  }

  // Sweep profile along edge to create cutter
  SweepOptions sweep_opts;
  sweep_opts.frame_method = SweepOptions::FrameMethod::SEGMENT_ALIGNED;
  sweep_opts.closed_path  = isClosed(edge);

  // // For single-segment edges, use normal_1 as the sweep frame reference so
  // the
  // // chamfer profile legs align with the solid's face surfaces.
  // // For multi-segment paths, skip: normal_1 may be parallel to some segment,
  // // causing a degenerate reference and frame flips at corners.
  // if (edge.numPoints() == 2) {
  //   sweep_opts.reference_normal = normal_1;
  // }

  // Check whether normal_1 is safe to use as reference for all segments
  bool can_use_reference_normal = true;
  for (size_t i = 0; i + 1 < edge.numPoints(); ++i) {
    const Vector_3 seg_dir = SFCGAL::normalizeVector(
        edge.pointN(i + 1).toPoint_3() - edge.pointN(i).toPoint_3());
    const double parallel = std::abs(CGAL::to_double(seg_dir * normal_1));
    if (parallel > 1.0 - TOLERANCE_PARALLEL_COS) {
      can_use_reference_normal = false;
      SFCGAL_WARNING("Chamfer: reference normal is parallel to segment " +
                     std::to_string(i) + ", disabling reference normal");
      break;
    }
  }

  if (can_use_reference_normal) {
    sweep_opts.reference_normal = normal_1;
  }

  // TODO: works on slanted geometry, but produce invalid geometry on straight
  // one, like L-shape
  // *******************************************************************************************
  // For open paths, extend the edge slightly at both ends to ensure the cutter
  // fully covers the edge even when slanted (due to perpendicular end caps).
  // if (!sweep_opts.closed_path) {
  //   const double radius_y_val =
  //       (options.radius_y < 0) ? options.radius : options.radius_y;
  //   const double extension_length =
  //       std::max(options.radius, radius_y_val) * 2.0;
  //
  //   LineString extended_edge;
  //   extended_edge.reserve(edge.numPoints() + 2);
  //
  //   // Extend start
  //   const Vector_3 v_start = SFCGAL::normalizeVector(
  //       edge.pointN(1).toPoint_3() - edge.pointN(0).toPoint_3());
  //   const Point_3 p_start =
  //       edge.pointN(0).toPoint_3() - v_start * extension_length;
  //   extended_edge.addPoint(Point(p_start));
  //
  //   // Original points
  //   for (size_t i = 0; i < edge.numPoints(); ++i) {
  //     extended_edge.addPoint(edge.pointN(i));
  //   }
  //
  //   // Extend end
  //   const Vector_3 v_end = SFCGAL::normalizeVector(
  //       edge.pointN(edge.numPoints() - 1).toPoint_3() -
  //       edge.pointN(edge.numPoints() - 2).toPoint_3());
  //   const Point_3 p_end = edge.pointN(edge.numPoints() - 1).toPoint_3() +
  //                         v_end * extension_length;
  //   extended_edge.addPoint(Point(p_end));
  //
  //   auto cutter_surf = sweep(extended_edge, *profile, sweep_opts);
  //   return std::make_unique<Solid>(std::move(cutter_surf));
  // }
  // *******************************************************************************************

  auto cutter_surf = sweep(edge, *profile, sweep_opts);

  return std::make_unique<Solid>(std::move(cutter_surf));
}
// NOLINTEND(readability-function-cognitive-complexity)

} // anonymous namespace

/// @} end of private section

// ----------------------------------------------------------------------------
// Public API Implementation
// ----------------------------------------------------------------------------

auto
chamfer(const Geometry &solid_geom, const Geometry &edge_geom,
        const ChamferOptions &options) -> std::unique_ptr<Geometry>
{
  // Validate inputs
  if (!std::isfinite(options.radius) || options.radius <= 0.0) {
    throw std::invalid_argument("Chamfer radius must be positive and finite");
  }
  if (options.type == ChamferType::FLAT && !(options.radius_y < 0.0) &&
      (!std::isfinite(options.radius_y) || options.radius_y == 0.0)) {
    throw std::invalid_argument("Chamfer radius_y must be positive and "
                                "finite, or negative to default to radius");
  }
  if (options.type == ChamferType::ROUND && options.segments < 1) {
    throw std::invalid_argument("Fillet segments must be at least 1");
  }

  // Convert solid to Surface_mesh_3 once for all edges
  Surface_mesh_3 mesh;
  if (solid_geom.geometryTypeId() == TYPE_SOLID) {
    mesh = solid_geom.as<Solid>().toSurfaceMesh();
  } else if (solid_geom.geometryTypeId() == TYPE_POLYHEDRALSURFACE) {
    mesh = solid_geom.as<PolyhedralSurface>().toSurfaceMesh();
  } else {
    throw std::invalid_argument(
        "Input geometry must be a Solid or PolyhedralSurface");
  }

  // Create all cutters first (before modifying the solid)
  std::vector<std::unique_ptr<Geometry>> cutters;

  if (edge_geom.geometryTypeId() == TYPE_LINESTRING) {
    try {
      auto cutter =
          create_cutter_for_edge(mesh, edge_geom.as<LineString>(), options);
      cutters.push_back(std::move(cutter));
    } catch (const std::invalid_argument &e) {
      // Expected: edge not found, concave, angle out of range
      SFCGAL_WARNING(std::string("Chamfer: skipping edge - ") + e.what());
    }
  } else if (edge_geom.geometryTypeId() == TYPE_MULTILINESTRING) {
    const auto &multi = edge_geom.as<MultiLineString>();
    cutters.reserve(multi.numGeometries());
    for (size_t i = 0; i < multi.numGeometries(); ++i) {
      try {
        auto cutter = create_cutter_for_edge(
            mesh, multi.geometryN(i).as<LineString>(), options);
        cutters.push_back(std::move(cutter));
      } catch (const std::invalid_argument &e) {
        // Expected: edge not found, concave, angle out of range
        SFCGAL_WARNING(std::string("Chamfer: skipping edge - ") + e.what());
      }
    }
  } else {
    throw std::invalid_argument(
        "Edge geometry must be LineString or MultiLineString");
  }

  if (cutters.empty()) {
    return solid_geom.clone();
  }

  // Combine all cutters using a sequential union
  auto combined_cutter = std::move(cutters[0]);
  for (size_t i = 1; i < cutters.size(); ++i) {
    combined_cutter = union3D(*combined_cutter, *cutters[i]);
  }

  // Apply single difference at the end
  auto result = difference3D(solid_geom, *combined_cutter);
  return collectionHomogenize(std::move(result));
}

} // namespace SFCGAL::algorithm
