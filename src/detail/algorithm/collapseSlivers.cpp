// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/detail/algorithm/collapseSlivers.h"

#include "SFCGAL/detail/tools/Log.h"

#include <CGAL/Polygon_mesh_processing/bbox.h>
#include <CGAL/Polygon_mesh_processing/repair_degeneracies.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/shape_predicates.h>
#include <CGAL/boost/graph/helpers.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <utility>
#include <vector>

namespace PMP = CGAL::Polygon_mesh_processing;

namespace SFCGAL::detail::algorithm {

namespace {

/// Ratio of longest to shortest edge above which CGAL treats a face as a
/// needle (`PMP::remove_almost_degenerate_faces`), passed explicitly so the
/// pre-test and the repair agree on the same predicate.
constexpr double NEEDLE_RATIO = 4.0;

auto
boundingBoxDiagonal(const MarkedPolyhedron &mesh) -> double
{
  const CGAL::Bbox_3 box = PMP::bbox(mesh);
  return std::sqrt(CGAL::square(box.xmax() - box.xmin()) +
                   CGAL::square(box.ymax() - box.ymin()) +
                   CGAL::square(box.zmax() - box.zmin()));
}

/**
 * Reports whether the mesh holds a needle face whose shortest edge the
 * repair below would collapse: a needle by CGAL's predicate whose shortest
 * edge is below maxCollapsedLength.
 */
auto
hasSliver(const MarkedPolyhedron &mesh, double maxCollapsedLength) -> bool
{
  const auto nullHalfedge =
      boost::graph_traits<MarkedPolyhedron>::null_halfedge();
  const auto vpm = get(CGAL::vertex_point, mesh);

  return std::ranges::any_of(faces(mesh), [&](const auto &face) -> bool {
    const auto needle = PMP::is_needle_triangle_face(face, mesh, NEEDLE_RATIO);
    if (needle == nullHalfedge) {
      return false;
    }
    const double length = std::sqrt(CGAL::to_double(CGAL::squared_distance(
        get(vpm, source(needle, mesh)), get(vpm, target(needle, mesh)))));
    return length < maxCollapsedLength;
  });
}

/**
 * Number of pairs of distinct faces that intersect. self_intersections also
 * reports each degenerate face as a pair (f, f): those are not counted, a
 * repair that removes them is not penalised for it.
 */
auto
intersectingPairCount(const MarkedPolyhedron &mesh) -> std::size_t
{
  using FaceIndex = boost::graph_traits<MarkedPolyhedron>::face_descriptor;
  std::vector<std::pair<FaceIndex, FaceIndex>> pairs;
  PMP::self_intersections(faces(mesh), mesh, std::back_inserter(pairs));
  return static_cast<std::size_t>(
      std::count_if(pairs.begin(), pairs.end(), [](const auto &pair) {
        return pair.first != pair.second;
      }));
}

} // namespace

auto
collapseSlivers(MarkedPolyhedron &mesh, double maxEdgeLength) -> bool
{
  // The boolean call sites discard their whole result on a CGAL failure: a
  // failure of this cleanup must not reach them.
  try {
    if (mesh.empty() || !CGAL::is_triangle_mesh(mesh)) {
      return false;
    }

    const double maxCollapsedLength =
        maxEdgeLength > 0.0 ? maxEdgeLength
                            : EPSILON_RELATIVE * boundingBoxDiagonal(mesh);

    if (!hasSliver(mesh, maxCollapsedLength)) {
      return false;
    }

    MarkedPolyhedron repaired = mesh;

    // The same bound caps the flips: a face is only flattened when the
    // triangle it would replace is itself negligible.
    PMP::remove_almost_degenerate_faces(
        repaired, CGAL::parameters::needle_threshold(NEEDLE_RATIO)
                      .collapse_length_threshold(maxCollapsedLength)
                      .flip_triangle_height_threshold(maxCollapsedLength));

    // Collapsing an edge moves a vertex, which can push it through a
    // neighbouring face. An intersecting shell is invalid at once, while the
    // slivers only fail downstream: the repair is dropped when it adds
    // intersecting pairs.
    const std::size_t repairedCount = intersectingPairCount(repaired);
    if (repairedCount > 0) {
      const std::size_t inputCount = intersectingPairCount(mesh);
      if (repairedCount > inputCount) {
        SFCGAL_WARNING(
            "collapseSlivers: collapsing the sliver faces would increase "
            "self-intersections (" +
            std::to_string(inputCount) + " -> " +
            std::to_string(repairedCount) + "), they are left in place");
        return false;
      }
      SFCGAL_WARNING("collapseSlivers: mesh already self-intersects (" +
                     std::to_string(inputCount) +
                     " intersecting pairs), repair kept with " +
                     std::to_string(repairedCount) + " remaining");
    }

    if (hasSliver(repaired, maxCollapsedLength)) {
      std::ostringstream message;
      message
          << "collapseSlivers: some sliver faces resisted the collapse, the "
             "mesh keeps a needle edge below "
          << maxCollapsedLength
          << ". Writing it with a coarser precision will degenerate them.";
      SFCGAL_WARNING(message.str());
    }

    mesh = std::move(repaired);
    return true;
  } catch (const CGAL::Failure_exception &e) {
    SFCGAL_WARNING(std::string("collapseSlivers: repair failed (") + e.what() +
                   "), sliver faces are left in place");
    return false;
  }
}

} // namespace SFCGAL::detail::algorithm
