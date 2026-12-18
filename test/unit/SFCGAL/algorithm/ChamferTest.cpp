// Copyright (c) 2025-2026, SFCGAL Team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/algorithm/Chamfer.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/MultiLineString.h"
#include "SFCGAL/Point.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/volume.h"
#include "SFCGAL/io/wkt.h"

#include <CGAL/number_utils.h>

#include <boost/test/unit_test.hpp>

#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using namespace SFCGAL;

#include "../../../test_config.h"
// always after CGAL
using namespace boost::unit_test;

namespace {

// ─────────────────────────────────────────────────────────────────────────────
// Reference solids
// ─────────────────────────────────────────────────────────────────────────────

// Unit cube: vertices (0,0,0) to (1,1,1). Volume = 1.0.
// All edges are axis-aligned with 90° dihedral angle.
auto
cubeWkt() -> const std::string &
{
  static const std::string CUBE_WKT =
      "SOLID ((("
      "(0 0 0, 0 1 0, 1 1 0, 1 0 0, 0 0 0)),"  // bottom  (z=0, normal -Z)
      "((0 0 0, 0 0 1, 0 1 1, 0 1 0, 0 0 0))," // left    (x=0, normal -X)
      "((0 0 0, 1 0 0, 1 0 1, 0 0 1, 0 0 0))," // front   (y=0, normal -Y)
      "((1 1 1, 0 1 1, 0 0 1, 1 0 1, 1 1 1))," // top     (z=1, normal +Z)
      "((1 1 1, 1 0 1, 1 0 0, 1 1 0, 1 1 1))," // right   (x=1, normal +X)
      "((1 1 1, 1 1 0, 0 1 0, 0 1 1, 1 1 1))"  // back    (y=1, normal +Y)
      "))";

  return CUBE_WKT;
}

// 2×2×1 L-shape with concave inner corner at (1,1).
// Polygon cross-section: (0,0)→(2,0)→(2,1)→(1,1)→(1,2)→(0,2).
// Convex edges: (2,0,z), (0,0,z), (0,2,z), (1,2,z) (vertical);
//               bottom/top edges along convex outline.
// Concave edge: (1,1,z) (reflex corner → chamfer skipped automatically).
auto
lShapeWkt() -> const std::string &
{
  static const std::string L_SHAPE_WKT =
      "SOLID ((("
      "(0 0 0, 0 2 0, 1 2 0, 1 1 0, 2 1 0, 2 0 0, 0 0 0)),"  // bottom
      "((0 0 1, 2 0 1, 2 1 1, 1 1 1, 1 2 1, 0 2 1, 0 0 1))," // top
      "((0 0 0, 2 0 0, 2 0 1, 0 0 1, 0 0 0)),"               // front (y=0)
      "((2 0 0, 2 1 0, 2 1 1, 2 0 1, 2 0 0)),"               // right (x=2)
      "((2 1 0, 1 1 0, 1 1 1, 2 1 1, 2 1 0))," // inner right (y=1)
      "((1 1 0, 1 2 0, 1 2 1, 1 1 1, 1 1 0))," // inner top (x=1)
      "((1 2 0, 0 2 0, 0 2 1, 1 2 1, 1 2 0))," // back (y=2)
      "((0 2 0, 0 0 0, 0 0 1, 0 2 1, 0 2 0))"  // left (x=0)
      "))";
  return L_SHAPE_WKT;
}

// Chevron prism: polygon (0,0)→(2,0)→(2,2)→(1,1.5)→(0,2), height=1.
// Convex vertical edges: (0,0,z), (2,0,z), (2,2,z), (0,2,z).
// Concave vertical edge: (1,1.5,z) — chamfer skipped automatically.
auto
chevronWkt() -> const std::string &
{
  static const std::string CHEVRON_WKT =
      "SOLID ((("
      "(0 0 0, 0 2 0, 1 1.5 0, 2 2 0, 2 0 0, 0 0 0)),"  // bottom
      "((0 0 1, 2 0 1, 2 2 1, 1 1.5 1, 0 2 1, 0 0 1))," // top
      "((0 0 0, 2 0 0, 2 0 1, 0 0 1, 0 0 0)),"          // front (y=0)
      "((2 0 0, 2 2 0, 2 2 1, 2 0 1, 2 0 0)),"          // right (x=2)
      "((2 2 0, 1 1.5 0, 1 1.5 1, 2 2 1, 2 2 0)),"      // notch right face
      "((1 1.5 0, 0 2 0, 0 2 1, 1 1.5 1, 1 1.5 0)),"    // notch left face
      "((0 2 0, 0 0 0, 0 0 1, 0 2 1, 0 2 0))"           // left (x=0)
      "))";

  return CHEVRON_WKT;
}

// ─────────────────────────────────────────────────────────────────────────────
// Helper: build a closed prism by extruding a 2D polygon to height h.
//
// @p pts  Polygon vertices in CCW order when viewed from above (+Z).
// @p h    Extrusion height.
//
// Face winding follows the SFCGAL convention: outward normals.
//   - Bottom (z=0): reversed order → normal pointing −Z.
//   - Top    (z=h): direct order  → normal pointing +Z.
//   - Sides       : (v_i, v_{i+1}, v_{i+1}+h, v_i+h) → outward normal.
// ─────────────────────────────────────────────────────────────────────────────
auto
make_prism(const std::vector<std::pair<double, double>> &pts, double height)
    -> std::unique_ptr<Solid>
{
  const int nrPts = static_cast<int>(pts.size());

  std::vector<Polygon> faces;
  faces.reserve(nrPts + 2);

  // Bottom face: reversed winding (normal pointing −Z)
  {
    LineString ring;
    for (int i = nrPts - 1; i >= 0; --i) {
      ring.addPoint(Point(pts[i].first, pts[i].second, 0));
    }
    ring.addPoint(Point(pts[nrPts - 1].first, pts[nrPts - 1].second, 0));
    faces.emplace_back(ring);
  }

  // Top face: direct winding (normal pointing +Z)
  {
    LineString ring;
    for (int i = 0; i < nrPts; ++i) {
      ring.addPoint(Point(pts[i].first, pts[i].second, height));
    }
    ring.addPoint(Point(pts[0].first, pts[0].second, height));
    faces.emplace_back(ring);
  }

  // Side faces: (v_i, v_{i+1}) bottom to top
  for (int i = 0; i < nrPts; ++i) {
    const int  j = (i + 1) % nrPts; // NOLINT(readability-identifier-length)
    LineString ring;
    ring.addPoint(Point(pts[i].first, pts[i].second, 0));
    ring.addPoint(Point(pts[j].first, pts[j].second, 0));
    ring.addPoint(Point(pts[j].first, pts[j].second, height));
    ring.addPoint(Point(pts[i].first, pts[i].second, height));
    ring.addPoint(Point(pts[i].first, pts[i].second, 0));
    faces.emplace_back(ring);
  }

  return std::make_unique<Solid>(faces);
}

// Convenience: volume as double (avoids Kernel::FT in comparisons)
auto
vol(const Geometry &g) -> double
{
  return CGAL::to_double(algorithm::volume(g));
}

} // anonymous namespace

BOOST_AUTO_TEST_SUITE(SFCGAL_algorithm_ChamferTest)

// ═══════════════════════════════════════════════════════════════════════════
// SECTION A: Unit cube — 90° reference case
//
// All edges are axis-aligned with 90° dihedral angles. These tests establish
// the baseline behaviour of the chamfer algorithm.
// ═══════════════════════════════════════════════════════════════════════════

/**
 * Flat chamfer on one bottom edge of the unit cube.
 * Mirrors script example A01 (cube, radius=0.1).
 *
 * For a 90° corner with r=0.1 the removed volume is ≈ 0.5×0.1×0.1×1 = 0.005,
 * so the result volume should be just below 1.0 and above 0.98.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_Flat_BottomEdge)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*cube, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));

  const double result_vol = vol(*result);
  BOOST_CHECK_LT(result_vol, vol(*cube)); // chamfer removed material
  BOOST_CHECK_GT(result_vol, 0.98);       // but not much (r=0.1 on unit cube)
}

/**
 * Round fillet on the same bottom edge.
 * Mirrors script example A02 (cube, type=1, radius=0.1, segments=8).
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_Round_BottomEdge)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  opts.type     = algorithm::ChamferType::ROUND;
  opts.radius   = 0.1;
  opts.segments = 8;

  auto result = algorithm::chamfer(*cube, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*cube));
}

/**
 * Flat chamfer on a vertical edge (Z-axis direction).
 * Mirrors script example A04 (cube, vertical edge at (1,0,0)→(1,0,1)).
 *
 * The sweep frame for a vertical axis requires the reference_normal = n1 fix:
 * T × Z_up is degenerate, the fallback T × Y_up gives the wrong frame
 * orientation for non-axis-aligned face normals.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_VerticalEdge)
{
  auto cube = io::readWkt(cubeWkt());

  // Vertical edge at x=1, y=0 (shared by front and right faces)
  LineString edge;
  edge.addPoint(Point(1, 0, 0));
  edge.addPoint(Point(1, 0, 1));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*cube, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*cube));
}

/**
 * Flat chamfer on all 4 bottom edges simultaneously (MultiLineString).
 * Mirrors script example A03 (cube, 4 bottom edges, radius=0.1).
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_FourBottomEdges)
{
  auto cube = io::readWkt(cubeWkt());

  auto edges =
      io::readWkt("MULTILINESTRING Z("
                  "(0 0 0,1 0 0),(1 0 0,1 1 0),(1 1 0,0 1 0),(0 1 0,0 0 0))");

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*cube, *edges, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*cube));
}

/**
 * Three edges meeting at corner (0,0,0): flat and round chamfer.
 * Mirrors script examples in section F (3-edge corner chamfer on cube).
 *
 * All three adjacent cutters are unioned then subtracted from the cube,
 * testing the multi-cutter combination logic.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_ThreeEdgesAtCorner)
{
  auto edges = io::readWkt("MULTILINESTRING Z("
                           "(0 0 0,1 0 0),(0 0 0,0 1 0),(0 0 0,0 0 1))");

  // Flat
  {
    auto                      cube = io::readWkt(cubeWkt());
    algorithm::ChamferOptions opts;
    opts.type   = algorithm::ChamferType::FLAT;
    opts.radius = 0.1;

    auto result = algorithm::chamfer(*cube, *edges, opts);
    BOOST_REQUIRE(result != nullptr);
    BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
    BOOST_CHECK(algorithm::isValid(*result));
    BOOST_CHECK_LT(vol(*result), vol(*cube));
  }

  // Round
  {
    auto                      cube = io::readWkt(cubeWkt());
    algorithm::ChamferOptions opts;
    opts.type     = algorithm::ChamferType::ROUND;
    opts.radius   = 0.1;
    opts.segments = 6;

    auto result = algorithm::chamfer(*cube, *edges, opts);
    BOOST_REQUIRE(result != nullptr);
    BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
    BOOST_CHECK(algorithm::isValid(*result));
    BOOST_CHECK_LT(vol(*result), vol(*cube));
  }
}

// ═══════════════════════════════════════════════════════════════════════════
// SECTION B: Non-axis-aligned geometry
//
// The chamfer sweep frame is computed as T × Z_up. When solid faces are
// rotated relative to the coordinate axes the resulting frame normal can be
// anti-parallel to n1, placing the profile outside the solid. The fix
// reference_normal = n1 corrects the frame orientation for single-segment
// edges.
// ═══════════════════════════════════════════════════════════════════════════

/**
 * Flat chamfer on a vertical edge of a diamond prism (45°-rotated square).
 * Polygon cross-section: (2,0)→(0,2)→(−2,0)→(0,−2), height=3.
 * Mirrors script example D section (diamond_flat).
 *
 * The dihedral angle is 90° (same as the cube) but the two adjacent faces are
 * rotated 45° relative to XY. Without reference_normal = n1, the chamfer
 * profile is placed on the wrong side and the boolean difference is near-zero.
 */
BOOST_AUTO_TEST_CASE(testChamfer_DiamondPrism_Flat)
{
  auto prism = make_prism({{2, 0}, {0, 2}, {-2, 0}, {0, -2}}, 3.0);

  const double vol_original = vol(*prism);

  // Vertical edge at the rightmost vertex (2,0)
  LineString edge;
  edge.addPoint(Point(2, 0, 0));
  edge.addPoint(Point(2, 0, 3));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.2;

  auto result = algorithm::chamfer(*prism, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol_original);
}

BOOST_AUTO_TEST_CASE(testChamfer_DiamondPrism_Flat_Top)
{
  auto prism = make_prism({{2, 0}, {0, 2}, {-2, 0}, {0, -2}}, 3.0);

  const double vol_original = vol(*prism);

  MultiLineString edges;
  LineString      edge1;
  edge1.addPoint(Point(-2, 0, 3));
  edge1.addPoint(Point(0, 2, 3));

  LineString edge2;
  edge2.addPoint(Point(0, 2, 3));
  edge2.addPoint(Point(2, 0, 3));

  LineString edge3;
  edge3.addPoint(Point(2, 0, 3));
  edge3.addPoint(Point(0, -2, 3));

  edges.addGeometry(edge1);
  edges.addGeometry(edge2);
  edges.addGeometry(edge3);

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.15;

  auto result = algorithm::chamfer(*prism, edges, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol_original);
}

// ═══════════════════════════════════════════════════════════════════════════
// SECTION C: Non-90° dihedral angles
// ═══════════════════════════════════════════════════════════════════════════

/**
 * Flat chamfer on a vertical edge of an equilateral triangular prism.
 * 3-sided polygon, circumradius=2, height=3.
 * Interior angle 60° → dihedral opening angle ≈ 120°.
 * Mirrors script example B section (3-gon flat chamfer).
 */
BOOST_AUTO_TEST_CASE(testChamfer_TriangularPrism_Flat)
{
  const double radius = 2.0;
  auto         prism  = make_prism(
      {{radius, 0},
                {radius * std::cos(2 * M_PI / 3), radius * std::sin(2 * M_PI / 3)},
                {radius * std::cos(4 * M_PI / 3), radius * std::sin(4 * M_PI / 3)}},
      3.0);

  const double vol_original = vol(*prism);

  LineString edge;
  edge.addPoint(Point(radius, 0, 0));
  edge.addPoint(Point(radius, 0, 3));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.2;

  auto result = algorithm::chamfer(*prism, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol_original);
}

/**
 * Flat chamfer on a vertical edge of a regular hexagonal prism.
 * 6 sides, circumradius=2, height=3.
 * Interior angle 120° → dihedral opening angle ≈ 60°.
 * Mirrors script example B section (6-gon flat chamfer).
 */
BOOST_AUTO_TEST_CASE(testChamfer_HexagonalPrism_Flat)
{
  const double radius = 2.0;
  const int    nrPts  = 6;

  std::vector<std::pair<double, double>> pts(nrPts);
  for (int i = 0; i < nrPts; ++i) {
    pts[i] = {radius * std::cos(2 * M_PI * i / nrPts),
              radius * std::sin(2 * M_PI * i / nrPts)};
  }
  auto prism = make_prism(pts, 3.0);

  const double vol_original = vol(*prism);

  LineString edge;
  edge.addPoint(Point(radius, 0, 0));
  edge.addPoint(Point(radius, 0, 3));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.15;

  auto result = algorithm::chamfer(*prism, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol_original);
}

// ═══════════════════════════════════════════════════════════════════════════
// SECTION D: L-shape — concave auto-skip and multi-edge scenarios
//
// The L-shape has a reflex (concave) corner at (1,1). The chamfer algorithm
// detects and skips concave edges automatically, always returning a valid
// solid.
// ═══════════════════════════════════════════════════════════════════════════

/**
 * Chamfer on the concave (reflex) edge at (1,1) of the L-shape.
 * The edge is detected as concave and skipped → result is identical to input.
 */
BOOST_AUTO_TEST_CASE(testChamfer_LShape_ConcaveEdge_Skipped)
{
  auto l_shape = io::readWkt(lShapeWkt());

  LineString edge; // concave vertical edge at the inner corner
  edge.addPoint(Point(1, 1, 0));
  edge.addPoint(Point(1, 1, 1));

  algorithm::ChamferOptions opts;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*l_shape, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  // Skipped edge → volume unchanged (clone returned)
  BOOST_CHECK_CLOSE(vol(*result), vol(*l_shape), 1e-10);
}

/**
 * Chamfer all 18 edges of the L-shape (6 vertical + 6 bottom + 6 top).
 * The concave edges at (1,1) are auto-skipped; the remaining 14 are chamfered.
 * Mirrors script examples G section (L-shape all edges).
 */
BOOST_AUTO_TEST_CASE(testChamfer_LShape_AllEdges)
{
  auto l_shape = io::readWkt(lShapeWkt());

  // All 18 edges — the 4 at (1,1) will be silently skipped as concave
  auto edges = io::readWkt("MULTILINESTRING Z("
                           "(0 0 0,0 0 1),(2 0 0,2 0 1),(2 1 0,2 1 1),"
                           "(1 1 0,1 1 1)," // concave — skipped
                           "(1 2 0,1 2 1),(0 2 0,0 2 1),"
                           "(0 0 0,2 0 0),(2 0 0,2 1 0),(2 1 0,1 1 0),"
                           "(1 1 0,1 2 0)," // concave — skipped
                           "(1 2 0,0 2 0),(0 2 0,0 0 0),"
                           "(0 0 1,2 0 1),(2 0 1,2 1 1),(2 1 1,1 1 1),"
                           "(1 1 1,1 2 1)," // concave — skipped
                           "(1 2 1,0 2 1),(0 2 1,0 0 1))");

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.08;

  auto result = algorithm::chamfer(*l_shape, *edges, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*l_shape));
}

/**
 * Chamfer via a multi-segment LineString (convex sub-contour with miter join).
 * The LineString Z(0 0 0, 2 0 0, 2 1 0) covers two bottom edges of the L-shape,
 * joined at the convex corner (2,0,0) with a bisector-plane miter join.
 * Mirrors script example G section (L-shape contour convex, miter join).
 */
BOOST_AUTO_TEST_CASE(testChamfer_LShape_ContourMiterJoin)
{
  auto l_shape = io::readWkt(lShapeWkt());

  // 2-segment bottom sub-contour with miter join at corner (2,0,0)
  LineString contour;
  contour.addPoint(Point(0, 0, 0));
  contour.addPoint(Point(2, 0, 0));
  contour.addPoint(Point(2, 1, 0));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*l_shape, contour, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*l_shape));
}

/**
 * A multi-segment path is validated segment by segment: the bottom edge
 * (2,1,0)->(1,1,0) is convex and chamfered alone, but followed by the reflex
 * vertical edge (1,1,0)->(1,1,1) the whole path is skipped.
 */
BOOST_AUTO_TEST_CASE(testChamfer_LShape_MixedConvexConcavePath)
{
  auto l_shape = io::readWkt(lShapeWkt());

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;

  auto convexOnly   = io::readWkt("LINESTRING Z (2 1 0,1 1 0)");
  auto prefixResult = algorithm::chamfer(*l_shape, *convexOnly, opts);
  BOOST_REQUIRE(prefixResult != nullptr);
  BOOST_CHECK_LT(vol(*prefixResult), vol(*l_shape));

  auto reflexSecond = io::readWkt("LINESTRING Z (2 1 0,1 1 0,1 1 1)");
  auto result       = algorithm::chamfer(*l_shape, *reflexSecond, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_CLOSE(vol(*result), vol(*l_shape), 1e-10);
}

/**
 * The opening angle is validated for every segment: the top edge
 * (4,0,1)->(2,0.05,1) is at 90 degrees and chamfered alone, but followed by
 * the apex edge, at about 177 degrees (above the 175 degree maximum), the
 * whole path is skipped.
 */
BOOST_AUTO_TEST_CASE(testChamfer_OpeningAngleCheckedPerSegment)
{
  // Cross-section (0,0)->(4,0)->(2,0.05): apex opening about 177 degrees,
  // top and bottom edges at 90 degrees.
  auto flat = make_prism({{0, 0}, {4, 0}, {2, 0.05}}, 1.0);
  BOOST_REQUIRE(algorithm::isValid(*flat));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.01;

  LineString topEdge;
  topEdge.addPoint(Point(4, 0, 1));
  topEdge.addPoint(Point(2, 0.05, 1));
  auto topResult = algorithm::chamfer(*flat, topEdge, opts);
  BOOST_REQUIRE(topResult != nullptr);
  BOOST_CHECK_LT(vol(*topResult), vol(*flat));

  LineString topThenApex(topEdge);
  topThenApex.addPoint(Point(2, 0.05, 0));
  auto mixedResult = algorithm::chamfer(*flat, topThenApex, opts);
  BOOST_REQUIRE(mixedResult != nullptr);
  BOOST_CHECK(algorithm::isValid(*mixedResult));
  BOOST_CHECK_CLOSE(vol(*mixedResult), vol(*flat), 1e-10);
}

/**
 * The part of the cutter outside the solid must not reach a neighbouring
 * wall. The U-shaped prism has a left wall whose convex edge (1,2) is
 * chamfered or filleted with r = 0.5, and a right wall 0.05 away
 * (x = 1.05). Only the corner is removed: a triangle of legs r for FLAT, the
 * square of side r minus the polygonal quarter disc of the fillet for ROUND.
 */
BOOST_AUTO_TEST_CASE(testChamfer_UShape_NeighbouringWallUntouched)
{
  auto u_shape = make_prism(
      {{0, 0}, {3, 0}, {3, 3}, {1.05, 3}, {1.05, 1}, {1, 1}, {1, 2}, {0, 2}},
      1.0);
  BOOST_REQUIRE(algorithm::isValid(*u_shape));

  LineString edge;
  edge.addPoint(Point(1, 2, 0));
  edge.addPoint(Point(1, 2, 1));

  const double radius   = 0.5;
  const int    segments = 8;
  const double flatCut  = 0.5 * radius * radius;
  const double roundCut =
      (radius * radius) -
      (0.5 * segments * radius * radius * std::sin(M_PI / (2.0 * segments)));

  for (const auto type :
       {algorithm::ChamferType::FLAT, algorithm::ChamferType::ROUND}) {
    BOOST_TEST_CONTEXT("type=" << static_cast<int>(type))
    {
      algorithm::ChamferOptions opts;
      opts.type     = type;
      opts.radius   = radius;
      opts.segments = segments;

      auto result = algorithm::chamfer(*u_shape, edge, opts);
      BOOST_REQUIRE(result != nullptr);
      BOOST_CHECK(algorithm::isValid(*result));
      const double cut =
          type == algorithm::ChamferType::FLAT ? flatCut : roundCut;
      BOOST_CHECK_CLOSE(vol(*result), vol(*u_shape) - cut, 1e-6);
    }
  }
}

// ═══════════════════════════════════════════════════════════════════════════
// SECTION E: Non-rectangular polygon (chevron)
// ═══════════════════════════════════════════════════════════════════════════

/**
 * Flat chamfer on a convex edge of the chevron prism.
 * The faces adjacent to vertex (2,2,z) form a non-90° dihedral angle.
 * Mirrors script example H section (chevron convex corner).
 */
BOOST_AUTO_TEST_CASE(testChamfer_Chevron_ConvexEdge)
{
  auto chevron = io::readWkt(chevronWkt());

  // Convex corner (2,2,z)
  LineString edge;
  edge.addPoint(Point(2, 2, 0));
  edge.addPoint(Point(2, 2, 1));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.15;

  auto result = algorithm::chamfer(*chevron, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_LT(vol(*result), vol(*chevron));
}

// ═══════════════════════════════════════════════════════════════════════════
// SECTION F: Error cases
// ═══════════════════════════════════════════════════════════════════════════

/**
 * chamfer() requires a Solid or PolyhedralSurface. Passing a Polygon throws.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Error_NotSolid)
{
  Polygon    poly;
  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  BOOST_CHECK_THROW(algorithm::chamfer(poly, edge, opts),
                    std::invalid_argument);
}

/**
 * A radius that is not positive and finite must throw std::invalid_argument.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Error_InvalidRadius)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  for (const double radius :
       {0.0, -0.1, std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::infinity()}) {
    opts.radius = radius;
    BOOST_CHECK_THROW(algorithm::chamfer(*cube, edge, opts),
                      std::invalid_argument);
  }
}

/**
 * A FLAT radius_y that is zero, NaN or infinite must throw
 * std::invalid_argument.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Error_InvalidRadiusY)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.1;
  for (const double radius_y : {0.0, std::numeric_limits<double>::quiet_NaN(),
                                std::numeric_limits<double>::infinity()}) {
    opts.radius_y = radius_y;
    BOOST_CHECK_THROW(algorithm::chamfer(*cube, edge, opts),
                      std::invalid_argument);
  }
}

/**
 * An asymmetric chamfer on a 90° edge removes a right triangle of legs
 * radius and radius_y: 0.5 * 0.2 * 0.05 * 1 = 0.005 from the unit cube.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Cube_Flat_Asymmetric)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(0, 0, 0));
  edge.addPoint(Point(1, 0, 0));

  algorithm::ChamferOptions opts;
  opts.type     = algorithm::ChamferType::FLAT;
  opts.radius   = 0.2;
  opts.radius_y = 0.05;

  auto result = algorithm::chamfer(*cube, edge, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_CLOSE(vol(*result), 1.0 - 0.005, 1e-6);
}

/**
 * Edge not found in the solid mesh → silently skipped, original returned.
 * Must not throw.
 */
BOOST_AUTO_TEST_CASE(testChamfer_Error_EdgeNotFound)
{
  auto cube = io::readWkt(cubeWkt());

  LineString edge;
  edge.addPoint(Point(5, 5, 5)); // far outside the unit cube
  edge.addPoint(Point(6, 6, 6));

  algorithm::ChamferOptions opts;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*cube, edge, opts);
  BOOST_CHECK(result != nullptr);
}

/**
 * An edge on the rim of an open surface has a single incident face, hence no
 * dihedral angle: it is skipped, and the surface comes back as it was.
 */
BOOST_AUTO_TEST_CASE(testChamfer_OpenSurface_BoundaryEdge_Skipped)
{
  // Unit cube without its top
  auto open_box =
      io::readWkt("POLYHEDRALSURFACE Z (((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
                  "((1 0 0,1 1 0,1 1 1,1 0 1,1 0 0)),"
                  "((1 1 0,0 1 0,0 1 1,1 1 1,1 1 0)),"
                  "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0)))");

  LineString rim;
  rim.addPoint(Point(0, 0, 1));
  rim.addPoint(Point(1, 0, 1));

  algorithm::ChamferOptions opts;
  opts.radius = 0.1;

  auto result = algorithm::chamfer(*open_box, rim, opts);

  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK_EQUAL(result->asText(), open_box->asText());
}

BOOST_AUTO_TEST_CASE(testChamferRealCoordinates)
{
  std::string inputData(SFCGAL_TEST_DIRECTORY);
  inputData += "/data/house_cap_antibes.wkt";
  std::ifstream ifs(inputData.c_str());
  BOOST_REQUIRE(ifs.good());

  std::string inputWkt;
  std::getline(ifs, inputWkt);
  const std::unique_ptr<Geometry> building = io::readWkt(inputWkt);
  BOOST_CHECK(!building->isEmpty());

  algorithm::ChamferOptions opts;
  opts.type   = algorithm::ChamferType::FLAT;
  opts.radius = 0.15;

  LineString edge;
  edge.addPoint(Point(1033182.54744700, 6281330.59181600, 6.00000000));
  edge.addPoint(Point(1033184.60016900, 6281329.93019200, 6.00000000));
  edge.addPoint(Point(1033185.12244900, 6281327.88732300, 6.00000000));
  edge.addPoint(Point(1033190.94578700, 6281328.90148500, 6.00000000));

  std::unique_ptr<Geometry> result = algorithm::chamfer(*building, edge, opts);
  BOOST_CHECK(result != nullptr);
  BOOST_CHECK(algorithm::isValid(*result));
}

namespace {

/// Circumradius of the prisms of testChamfer_Prism_UlpPerturbation.
constexpr double ULP_PRISM_RADIUS = 2.0;

/// Direction in which the vertices of a prism are shifted by one ulp.
enum class UlpShift : std::uint8_t { DOWN, UP };

/// Regular prism of height 3 and circumradius ULP_PRISM_RADIUS whose
/// vertices, except the first, are shifted by one ulp in direction @p shift.
auto
ulpPerturbedPrism(int nrPts, UlpShift shift) -> std::unique_ptr<Solid>
{
  const double direction = shift == UlpShift::UP ? HUGE_VAL : -HUGE_VAL;
  std::vector<std::pair<double, double>> pts(nrPts);
  for (int i = 0; i < nrPts; ++i) {
    pts[i] = {ULP_PRISM_RADIUS * std::cos(2 * M_PI * i / nrPts),
              ULP_PRISM_RADIUS * std::sin(2 * M_PI * i / nrPts)};
  }
  pts[0] = {ULP_PRISM_RADIUS, 0.0}; // keep the chamfered edge exact
  for (size_t i = 1; i < pts.size(); ++i) {
    pts[i].first  = std::nextafter(pts[i].first, direction);
    pts[i].second = std::nextafter(pts[i].second, direction);
  }
  return make_prism(pts, 3.0);
}

/// Chamfers @p edge of @p prism and checks that a small part was removed
/// from a valid solid.
void
checkSmallValidCut(const Solid &prism, const LineString &edge,
                   algorithm::ChamferType type)
{
  algorithm::ChamferOptions opts;
  opts.type     = type;
  opts.radius   = 0.2;
  opts.segments = 8;

  const double vol_original = vol(prism);
  auto         result       = algorithm::chamfer(prism, edge, opts);
  BOOST_REQUIRE(result != nullptr);
  BOOST_CHECK(result->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(!result->isEmpty());
  BOOST_CHECK(algorithm::isValid(*result));
  const double result_vol = vol(*result);
  BOOST_CHECK_GT(result_vol, 0.95 * vol_original);
  BOOST_CHECK_LT(result_vol, vol_original);
}

} // namespace

BOOST_AUTO_TEST_CASE(testChamfer_Prism_UlpPerturbation)
{
  LineString edge;
  edge.addPoint(Point(ULP_PRISM_RADIUS, 0, 0));
  edge.addPoint(Point(ULP_PRISM_RADIUS, 0, 3));

  for (const int nrPts : {3, 4, 6}) {
    for (const UlpShift shift : {UlpShift::DOWN, UlpShift::UP}) {
      const auto prism = ulpPerturbedPrism(nrPts, shift);
      for (const auto type :
           {algorithm::ChamferType::FLAT, algorithm::ChamferType::ROUND}) {
        BOOST_TEST_CONTEXT("nrPts=" << nrPts
                                    << " shift=" << static_cast<int>(shift)
                                    << " type=" << static_cast<int>(type))
        {
          checkSmallValidCut(*prism, edge, type);
        }
      }
    }
  }
}

BOOST_AUTO_TEST_SUITE_END()
