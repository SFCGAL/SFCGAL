// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/algorithm/eliminateSlivers.h"

#include "SFCGAL/Exception.h"
#include "SFCGAL/GeometryCollection.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/MultiSolid.h"
#include "SFCGAL/Point.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/TriangulatedSurface.h"
#include "SFCGAL/algorithm/isClosed.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/plane.h"
#include "SFCGAL/detail/algorithm/collapseSlivers.h"
#include "SFCGAL/triangulate/triangulatePolygon.h"

#include <algorithm>
#include <cmath>
#include <format>
#include <optional>
#include <stdexcept>
#include <vector>

namespace SFCGAL::algorithm {

namespace {

/// Drops the points a ring repeats in a row.
auto
withoutRepeatedPoints(const LineString &ring) -> LineString
{
  LineString result;
  for (std::size_t i = 0; i < ring.numPoints(); ++i) {
    if (result.isEmpty() || result.endPoint() != ring.pointN(i)) {
      result.addPoint(ring.pointN(i));
    }
  }
  return result;
}

/// Reports whether all the points of a ring lie on one line. The ring must
/// hold no point repeated in a row (withoutRepeatedPoints): its first two
/// points are then distinct and define the line.
auto
isCollinear(const LineString &ring) -> bool
{
  const Kernel::Point_3 first  = ring.pointN(0).toPoint_3();
  const Kernel::Point_3 second = ring.pointN(1).toPoint_3();
  for (std::size_t j = 2; j < ring.numPoints(); ++j) {
    if (!CGAL::collinear(first, second, ring.pointN(j).toPoint_3())) {
      return false;
    }
  }
  return true;
}

/// Inserts into each edge of the ring the points that lie strictly inside it,
/// ordered from the start of the edge.
auto
withPointsOnEdges(const LineString &ring, const std::vector<Point> &points,
                  bool &changed) -> LineString
{
  LineString result;
  for (std::size_t i = 0; i + 1 < ring.numPoints(); ++i) {
    const Kernel::Point_3 start = ring.pointN(i).toPoint_3();
    const Kernel::Point_3 end   = ring.pointN(i + 1).toPoint_3();
    result.addPoint(ring.pointN(i));

    std::vector<const Point *> inside;
    for (const Point &point : points) {
      const Kernel::Point_3 candidate = point.toPoint_3();
      if (CGAL::collinear(start, candidate, end) &&
          CGAL::collinear_are_strictly_ordered_along_line(start, candidate,
                                                          end)) {
        inside.push_back(&point);
      }
    }
    std::ranges::sort(inside, [&start](const Point *lhs, const Point *rhs) {
      return CGAL::has_smaller_distance_to_point(start, lhs->toPoint_3(),
                                                 rhs->toPoint_3());
    });
    for (const Point *point : inside) {
      if (result.endPoint().toPoint_3() != point->toPoint_3()) {
        result.addPoint(*point);
        changed = true;
      }
    }
  }
  result.addPoint(ring.endPoint());
  return result;
}

/**
 * Drops the patches a sliver already collapsed into, which a coarse write
 * leaves behind. Such a patch has no plane, so it has to go before the shell
 * can be triangulated at all, and it carried no area.
 *
 * - Writing both ends of a needle to the same coordinates folds its ring onto
 *   itself: the two halves of the edge it keeps cancel each other, and the
 *   shell stays closed.
 * - Writing its apex onto the opposite edge, without merging it with a vertex,
 *   leaves three distinct collinear points. The neighbour across that edge
 *   does not carry the apex: it is inserted there, which closes the shell.
 *
 * @param changed Set to true when a point, a ring or a patch was dropped, or
 * a point inserted.
 */
auto
withoutFoldedPatches(const PolyhedralSurface &shell, bool &changed)
    -> PolyhedralSurface
{
  std::vector<Polygon> kept;
  std::vector<Point>   foldPoints;

  for (std::size_t patchIndex = 0; patchIndex < shell.numPatches();
       ++patchIndex) {
    const Polygon &patch = shell.patchN(patchIndex);

    // A ring needs three distinct points plus the one closing it
    const LineString exteriorRing = withoutRepeatedPoints(patch.exteriorRing());
    if (exteriorRing.numPoints() < 4) {
      changed = true;
      continue;
    }
    if (isCollinear(exteriorRing)) {
      changed = true;
      for (std::size_t i = 0; i + 1 < exteriorRing.numPoints(); ++i) {
        foldPoints.push_back(exteriorRing.pointN(i));
      }
      continue;
    }
    changed =
        changed || exteriorRing.numPoints() != patch.exteriorRing().numPoints();

    Polygon repaired(exteriorRing);
    for (std::size_t ringIndex = 0; ringIndex < patch.numInteriorRings();
         ++ringIndex) {
      const LineString &original     = patch.interiorRingN(ringIndex);
      const LineString  interiorRing = withoutRepeatedPoints(original);
      changed = changed || interiorRing.numPoints() != original.numPoints();
      if (interiorRing.numPoints() >= 4) {
        repaired.addInteriorRing(interiorRing);
      }
    }
    kept.push_back(repaired);
  }

  PolyhedralSurface result;
  for (const Polygon &patch : kept) {
    if (foldPoints.empty()) {
      result.addPatch(patch);
      continue;
    }
    Polygon withFoldPoints(
        withPointsOnEdges(patch.exteriorRing(), foldPoints, changed));
    for (std::size_t ringIndex = 0; ringIndex < patch.numInteriorRings();
         ++ringIndex) {
      withFoldPoints.addInteriorRing(withPointsOnEdges(
          patch.interiorRingN(ringIndex), foldPoints, changed));
    }
    result.addPatch(withFoldPoints);
  }
  return result;
}

/**
 * Splits into triangles the patches that are not planar enough for isValid().
 * Rounding the coordinates moves the vertices of a patch out of its plane; a
 * triangle always has one.
 *
 * @param changed Set to true when a patch was split.
 */
auto
withPlanarPatches(const PolyhedralSurface &shell, bool &changed)
    -> PolyhedralSurface
{
  PolyhedralSurface result;
  for (std::size_t i = 0; i < shell.numPatches(); ++i) {
    const Polygon &patch = shell.patchN(i);
    if (!patch.is3D() || isPlane3D<Kernel>(patch, EPSILON_VALIDITY)) {
      result.addPatch(patch);
      continue;
    }
    changed = true;
    TriangulatedSurface triangles;
    triangulate::triangulatePolygon3D(patch, triangles);
    for (std::size_t j = 0; j < triangles.numPatches(); ++j) {
      result.addPatch(triangles.patchN(j).toPolygon());
    }
  }
  return result;
}

/// Repairs every member, keeping the collection type of the input.
template <typename Collection>
auto
repairCollection(const GeometryCollection &collection, double maxEdgeLength)
    -> std::unique_ptr<Geometry>
{
  auto result = std::make_unique<Collection>();
  for (std::size_t i = 0; i < collection.numGeometries(); ++i) {
    result->addGeometry(
        eliminateSlivers(collection.geometryN(i), maxEdgeLength));
  }
  return result;
}

/**
 * Rebuilds a shell through a MarkedPolyhedron, which is what the collapse
 * works on. The round trip merges the coplanar faces when it can, sets Z and
 * drops M.
 *
 * @return The repaired shell, or std::nullopt when the shell needs no repair.
 */
auto
repairShell(const PolyhedralSurface &shell, double maxEdgeLength)
    -> std::optional<PolyhedralSurface>
{
  bool                    changed = false;
  const PolyhedralSurface unfolded =
      withPlanarPatches(withoutFoldedPatches(shell, changed), changed);

  // An open or otherwise invalid shell triangulates without complaint and
  // would come back silently truncated. Refuse it instead.
  const Validity validity = isValid(unfolded);
  if (!validity) {
    throw GeometryInvalidityException(std::format(
        "eliminateSlivers: shell is invalid: {}", validity.reason()));
  }

  std::unique_ptr<detail::MarkedPolyhedron> mesh =
      unfolded.toPolyhedron_3<detail::MarkedPolyhedron>();
  const bool collapsed =
      detail::algorithm::collapseSlivers(*mesh, maxEdgeLength);
  if (!changed && !collapsed) {
    return std::nullopt;
  }

  PolyhedralSurface repaired(*mesh, false);
  if (!shell.isEmpty() && repaired.isEmpty()) {
    throw GeometryInvalidityException(
        "eliminateSlivers: a non-empty shell repaired to empty");
  }
  return repaired;
}

/// The repaired shell, or a copy of @p shell when it needs no repair.
auto
repairedOrSame(const PolyhedralSurface &shell, double maxEdgeLength)
    -> PolyhedralSurface
{
  std::optional<PolyhedralSurface> repaired = repairShell(shell, maxEdgeLength);
  return repaired.value_or(shell);
}

} // namespace

auto
eliminateSlivers(const Geometry &geometry, double maxEdgeLength)
    -> std::unique_ptr<Geometry>
{
  if (!std::isfinite(maxEdgeLength)) {
    throw std::invalid_argument(
        "eliminateSlivers: maxEdgeLength must be finite");
  }

  switch (geometry.geometryTypeId()) {
  case TYPE_POLYHEDRALSURFACE:
  case TYPE_TRIANGULATEDSURFACE: {
    const PolyhedralSurface shell =
        geometry.geometryTypeId() == TYPE_POLYHEDRALSURFACE
            ? geometry.as<PolyhedralSurface>()
            : PolyhedralSurface(geometry.clone());
    std::optional<PolyhedralSurface> repaired =
        repairShell(shell, maxEdgeLength);
    if (!repaired) {
      return std::unique_ptr<Geometry>(geometry.clone());
    }
    return std::make_unique<PolyhedralSurface>(*repaired);
  }

  case TYPE_SOLID: {
    const auto &solid  = geometry.as<Solid>();
    auto        result = std::make_unique<Solid>(
        repairedOrSame(solid.exteriorShell(), maxEdgeLength));
    for (std::size_t i = 0; i < solid.numInteriorShells(); ++i) {
      result->addInteriorShell(
          repairedOrSame(solid.interiorShellN(i), maxEdgeLength));
    }
    // A lone open PolyhedralSurface is valid, a Solid built on one is not.
    // isValid(Solid) throws on interior shells, so the closure is checked on
    // its own.
    const Closure closure = isClosed(*result);
    if (!closure) {
      throw GeometryInvalidityException(
          std::format("eliminateSlivers: resulting Solid is invalid: {}",
                      closure.reason()));
    }
    return result;
  }

  case TYPE_MULTISOLID:
    return repairCollection<MultiSolid>(geometry.as<GeometryCollection>(),
                                        maxEdgeLength);

  case TYPE_GEOMETRYCOLLECTION:
    return repairCollection<GeometryCollection>(
        geometry.as<GeometryCollection>(), maxEdgeLength);

  default:
    return std::unique_ptr<Geometry>(geometry.clone());
  }
}

} // namespace SFCGAL::algorithm
