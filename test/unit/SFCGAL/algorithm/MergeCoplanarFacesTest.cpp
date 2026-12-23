// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include <boost/test/unit_test.hpp>

#include "SFCGAL/Exception.h"
#include "SFCGAL/GeometryCollection.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/MultiSolid.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/TriangulatedSurface.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/mergeCoplanarFaces.h"
#include "SFCGAL/algorithm/rotate.h"
#include "SFCGAL/algorithm/volume.h"
#include "SFCGAL/io/wkt.h"
#include "SFCGAL/primitive3d/Cylinder.h"
#include "SFCGAL/triangulate/triangulatePolygon.h"

using namespace SFCGAL;
using namespace boost::unit_test;

namespace {

/// The triangles of a surface, as a TriangulatedSurface.
auto
triangulated(const Geometry &surface) -> TriangulatedSurface
{
  TriangulatedSurface result;
  triangulate::triangulatePolygon3D(surface, result);
  return result;
}

/// A solid whose shell is made of the triangles of @p surface.
auto
triangulatedSolid(const PolyhedralSurface &surface) -> Solid
{
  return {PolyhedralSurface(triangulated(surface).clone())};
}

// NOLINTBEGIN(bugprone-easily-swappable-parameters)
/// An axis-aligned cube, counterclockwise from the outside.
auto
cubeShell(double origin, double size) -> PolyhedralSurface
{
  const Point_3 corner(origin, origin, origin);
  const auto    point = [&](int x, int y, int z) -> Point {
    return {corner.x() + x * size, corner.y() + y * size,
            corner.z() + z * size};
  };
  PolyhedralSurface shell;
  const auto addFace = [&](const Point &pt1, const Point &pt2, const Point &pt3,
                           const Point &pt4) -> void {
    shell.addPatch(
        Polygon(LineString(std::vector<Point>{pt1, pt2, pt3, pt4, pt1})));
  };
  addFace(point(0, 0, 0), point(0, 1, 0), point(1, 1, 0), point(1, 0, 0));
  addFace(point(0, 0, 1), point(1, 0, 1), point(1, 1, 1), point(0, 1, 1));
  addFace(point(0, 0, 0), point(1, 0, 0), point(1, 0, 1), point(0, 0, 1));
  addFace(point(1, 0, 0), point(1, 1, 0), point(1, 1, 1), point(1, 0, 1));
  addFace(point(1, 1, 0), point(0, 1, 0), point(0, 1, 1), point(1, 1, 1));
  addFace(point(0, 1, 0), point(0, 0, 0), point(0, 0, 1), point(0, 1, 1));
  return shell;
}
// NOLINTEND(bugprone-easily-swappable-parameters)

} // namespace

BOOST_AUTO_TEST_SUITE(SFCGAL_algorithm_MergeCoplanarFacesTest)

BOOST_AUTO_TEST_CASE(testSolid)
{
  const Solid solid = triangulatedSolid(cubeShell(0, 2));
  BOOST_REQUIRE_EQUAL(solid.exteriorShell().numPatches(), 12U);

  const auto merged = algorithm::mergeCoplanarFaces(solid);
  BOOST_REQUIRE(merged->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK_EQUAL(merged->as<Solid>().exteriorShell().numPatches(), 6U);
  BOOST_CHECK(algorithm::isValid(*merged));
  BOOST_CHECK_EQUAL(algorithm::volume(*merged), 8);
}

/// The faces may no longer be triangles, so the type changes.
BOOST_AUTO_TEST_CASE(testTriangulatedSurface)
{
  const auto merged =
      algorithm::mergeCoplanarFaces(triangulated(cubeShell(0, 1)));
  BOOST_REQUIRE(merged->geometryTypeId() == TYPE_POLYHEDRALSURFACE);
  BOOST_CHECK_EQUAL(merged->as<PolyhedralSurface>().numPatches(), 6U);
}

/// An open surface with a hole: one face, with an interior ring.
BOOST_AUTO_TEST_CASE(testOpenSurfaceWithAHole)
{
  const auto polygon = io::readWkt("POLYGON Z ((0 0 0,4 0 0,4 4 0,0 4 0,0 0 0),"
                                   "(1 1 0,1 3 0,3 3 0,3 1 0,1 1 0))");
  const auto merged  = algorithm::mergeCoplanarFaces(triangulated(*polygon));
  const auto &surface = merged->as<PolyhedralSurface>();
  BOOST_REQUIRE_EQUAL(surface.numPatches(), 1U);
  BOOST_CHECK_EQUAL(surface.patchN(0).numInteriorRings(), 1U);
  BOOST_CHECK(algorithm::isValid(*merged));
}

/// The interior shells are merged too, and stay interior.
BOOST_AUTO_TEST_CASE(testInteriorShell)
{
  Solid             solid = triangulatedSolid(cubeShell(0, 10));
  PolyhedralSurface cavity(triangulated(cubeShell(4, 2)).clone());
  for (std::size_t i = 0; i < cavity.numPatches(); ++i) {
    cavity.patchN(i).reverse();
  }
  solid.addInteriorShell(cavity);

  const auto  merged = algorithm::mergeCoplanarFaces(solid);
  const auto &result = merged->as<Solid>();
  BOOST_CHECK_EQUAL(result.exteriorShell().numPatches(), 6U);
  BOOST_REQUIRE_EQUAL(result.numInteriorShells(), 1U);
  BOOST_CHECK_EQUAL(result.interiorShellN(0).numPatches(), 6U);
}

/// The members of a collection are merged, and its type is kept.
BOOST_AUTO_TEST_CASE(testCollections)
{
  MultiSolid multiSolid;
  multiSolid.addGeometry(triangulatedSolid(cubeShell(0, 1)));
  multiSolid.addGeometry(triangulatedSolid(cubeShell(5, 1)));
  const auto mergedSolids = algorithm::mergeCoplanarFaces(multiSolid);
  BOOST_REQUIRE(mergedSolids->geometryTypeId() == TYPE_MULTISOLID);
  BOOST_REQUIRE_EQUAL(mergedSolids->numGeometries(), 2U);
  for (std::size_t i = 0; i < 2; ++i) {
    BOOST_CHECK_EQUAL(
        mergedSolids->geometryN(i).as<Solid>().exteriorShell().numPatches(),
        6U);
  }

  GeometryCollection collection;
  collection.addGeometry(Point(1, 2, 3));
  collection.addGeometry(triangulatedSolid(cubeShell(0, 1)));
  const auto merged = algorithm::mergeCoplanarFaces(collection);
  BOOST_REQUIRE(merged->geometryTypeId() == TYPE_GEOMETRYCOLLECTION);
  BOOST_CHECK(merged->geometryN(0) == Point(1, 2, 3));
  BOOST_CHECK_EQUAL(
      merged->geometryN(1).as<Solid>().exteriorShell().numPatches(), 6U);
}

/// Merging never gives more faces, even when the coordinates of a tilted solid
/// make its faces nearly coplanar only, and keeps the volume.
BOOST_AUTO_TEST_CASE(testTiltedSolid)
{
  Solid tilted(Cylinder(10.0, 6.0, 8).generatePolyhedralSurface());
  algorithm::rotateX(tilted, 0.3);
  tilted.round(1000000000000L);
  const Solid solid = triangulatedSolid(tilted.exteriorShell());

  const auto merged = algorithm::mergeCoplanarFaces(solid);
  BOOST_CHECK(algorithm::isValid(*merged));
  BOOST_CHECK_LT(merged->as<Solid>().exteriorShell().numPatches(),
                 solid.exteriorShell().numPatches());
  BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(*merged)),
                    CGAL::to_double(algorithm::volume(solid)), 1e-8);
}

BOOST_AUTO_TEST_CASE(testUnchanged)
{
  const Solid cube(cubeShell(0, 1));
  const auto  merged = algorithm::mergeCoplanarFaces(cube);
  BOOST_CHECK_EQUAL(merged->as<Solid>().exteriorShell().numPatches(), 6U);
  BOOST_CHECK_EQUAL(algorithm::volume(*merged), 1);

  const auto polygon = io::readWkt("POLYGON ((0 0,1 0,1 1,0 0))");
  BOOST_CHECK(*algorithm::mergeCoplanarFaces(*polygon) == *polygon);

  BOOST_CHECK(algorithm::mergeCoplanarFaces(Solid())->isEmpty());
  BOOST_CHECK(algorithm::mergeCoplanarFaces(PolyhedralSurface())->isEmpty());
  BOOST_CHECK(algorithm::mergeCoplanarFaces(TriangulatedSurface())->isEmpty());
}

// NOLINTBEGIN(readability-function-cognitive-complexity)
BOOST_AUTO_TEST_CASE(testInvalid)
{
  // An open Solid
  PolyhedralSurface       open;
  const PolyhedralSurface cube = cubeShell(0, 1);
  for (std::size_t i = 0; i < 5; ++i) {
    open.addPatch(cube.patchN(i));
  }
  BOOST_CHECK_THROW(algorithm::mergeCoplanarFaces(Solid(open)),
                    GeometryInvalidityException);
  BOOST_CHECK_NO_THROW(algorithm::mergeCoplanarFaces(open));

  // Two disconnected cubes in one surface
  PolyhedralSurface       disconnected = cube;
  const PolyhedralSurface other        = cubeShell(5, 1);
  for (std::size_t i = 0; i < other.numPatches(); ++i) {
    disconnected.addPatch(other.patchN(i));
  }
  BOOST_CHECK_THROW(algorithm::mergeCoplanarFaces(disconnected),
                    GeometryInvalidityException);
}
// NOLINTEND(readability-function-cognitive-complexity)

BOOST_AUTO_TEST_SUITE_END()
