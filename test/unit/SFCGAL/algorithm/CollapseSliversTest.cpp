// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include <boost/test/unit_test.hpp>

#include "SFCGAL/LineString.h"
#include "SFCGAL/Point.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/algorithm/Chamfer.h"
#include "SFCGAL/algorithm/difference.h"
#include "SFCGAL/algorithm/intersection.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/rotate.h"
#include "SFCGAL/algorithm/union.h"
#include "SFCGAL/algorithm/volume.h"
#include "SFCGAL/detail/algorithm/collapseSlivers.h"
#include "SFCGAL/io/wkt.h"
#include "SFCGAL/primitive3d/Cylinder.h"

#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/number_utils.h>

#include <cmath>
#include <limits>
#include <vector>

using namespace SFCGAL;
using namespace boost::unit_test;

namespace {

/// Shortest edge of every ring of every patch of every shell.
auto
shortestEdge(const Solid &solid) -> double
{
  double shortest = std::numeric_limits<double>::max();

  for (std::size_t shellIndex = 0; shellIndex < solid.numShells();
       ++shellIndex) {
    const PolyhedralSurface &shell = solid.shellN(shellIndex);
    for (std::size_t patchIndex = 0; patchIndex < shell.numPatches();
         ++patchIndex) {
      const Polygon &patch = shell.patchN(patchIndex);
      for (std::size_t ringIndex = 0; ringIndex < patch.numRings();
           ++ringIndex) {
        const LineString &ring = patch.ringN(ringIndex);
        for (std::size_t i = 0; i + 1 < ring.numPoints(); ++i) {
          const Kernel::Vector_3 edge =
              ring.pointN(i + 1).toVector_3() - ring.pointN(i).toVector_3();
          shortest = std::min(
              shortest, std::sqrt(CGAL::to_double(edge.squared_length())));
        }
      }
    }
  }
  return shortest;
}

/// A box chamfered along one vertical edge, by a cutter built from floating
/// point trigonometry.
auto
chamferedBox() -> std::unique_ptr<Geometry>
{
  std::unique_ptr<Geometry> const box(
      io::readWkt("SOLID Z ((((0 0 0,0 4 0,4 4 0,4 0 0,0 0 0)),"
                  "((0 0 3,4 0 3,4 4 3,0 4 3,0 0 3)),"
                  "((0 0 0,4 0 0,4 0 3,0 0 3,0 0 0)),"
                  "((4 0 0,4 4 0,4 4 3,4 0 3,4 0 0)),"
                  "((4 4 0,0 4 0,0 4 3,4 4 3,4 4 0)),"
                  "((0 4 0,0 0 0,0 0 3,0 4 3,0 4 0))))"));
  std::unique_ptr<Geometry> const edge(
      io::readWkt("LINESTRING Z (4 0 0,4 0 3)"));

  algorithm::ChamferOptions options;
  options.type   = algorithm::ChamferType::FLAT;
  options.radius = 0.5;
  return algorithm::chamfer(*box, *edge, options);
}

/// Two rounded cylinders and the three boolean results they produce.
/// Rounding breaks the exact incidences the cylinders had, so each operation
/// lands intersection points a rounding away from the vertices they should
/// meet. The explicit tolerance below targets that rounding.
struct RoundedCylinders {
  Solid outer;
  Solid inner;
};

auto
roundedCylinders() -> RoundedCylinders
{
  const long                scale = 1000000000L; // nine decimals
  std::unique_ptr<Geometry> outer(
      Cylinder(100.0, 30.0).generatePolyhedralSurface().clone());
  std::unique_ptr<Geometry> inner(
      Cylinder(70.0, 30.0).generatePolyhedralSurface().clone());
  outer->round(scale);
  inner->round(scale);
  return {.outer = Solid(outer->as<PolyhedralSurface>()),
          .inner = Solid(inner->as<PolyhedralSurface>())};
}

} // namespace

BOOST_AUTO_TEST_SUITE(SFCGAL_algorithm_CollapseSliversTest)

/**
 * The chamfer cutter is built from floating point trigonometry and the box
 * has integer coordinates: any edge shorter than the chamfer comes from that
 * construction. The result must hold none.
 */
BOOST_AUTO_TEST_CASE(testBooleanLeavesNoSliverEdge)
{
  std::unique_ptr<Geometry> const result = chamferedBox();
  BOOST_REQUIRE(result != nullptr);
  BOOST_REQUIRE(result->geometryTypeId() == TYPE_SOLID);
  BOOST_REQUIRE(!result->isEmpty());

  // The chamfer face is 0.35 wide, everything else is of the order of the box
  BOOST_CHECK_GT(shortestEdge(result->as<Solid>()), 1e-6);

  BOOST_CHECK(algorithm::isValid(*result));
  BOOST_CHECK_GT(algorithm::volume(result->as<Solid>()), Kernel::FT(47));
  BOOST_CHECK_LT(algorithm::volume(result->as<Solid>()), Kernel::FT(48));
}

/**
 * Each boolean operation cleans up after its own corefinement, at the
 * default bound: the cylinders are rounded to nine decimals, near the
 * default relative bound, so an operation that skips its cleanup leaves
 * needle edges below 1e-9. One case per operation, checked on its own.
 */
BOOST_AUTO_TEST_CASE(testUnionCleansItsOwnSlivers)
{
  const RoundedCylinders cylinders = roundedCylinders();
  const double outerVol = CGAL::to_double(algorithm::volume(cylinders.outer));
  auto         result   = algorithm::union3D(cylinders.outer, cylinders.inner);
  BOOST_REQUIRE(result != nullptr);
  BOOST_REQUIRE(result->geometryTypeId() == TYPE_SOLID);
  BOOST_REQUIRE(!result->isEmpty());
  BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(result->as<Solid>())),
                    outerVol, 1e-6);
  BOOST_CHECK_GT(shortestEdge(result->as<Solid>()), 1e-9);
  BOOST_CHECK(algorithm::isValid(*result));
}

BOOST_AUTO_TEST_CASE(testIntersectionCleansItsOwnSlivers)
{
  const RoundedCylinders cylinders = roundedCylinders();
  const double innerVol = CGAL::to_double(algorithm::volume(cylinders.inner));
  auto result = algorithm::intersection3D(cylinders.outer, cylinders.inner);
  BOOST_REQUIRE(result != nullptr);
  BOOST_REQUIRE(result->geometryTypeId() == TYPE_SOLID);
  BOOST_REQUIRE(!result->isEmpty());
  BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(result->as<Solid>())),
                    innerVol, 1e-6);
  BOOST_CHECK_GT(shortestEdge(result->as<Solid>()), 1e-9);
  BOOST_CHECK(algorithm::isValid(*result));
}

BOOST_AUTO_TEST_CASE(testDifferenceCleansItsOwnSlivers)
{
  const RoundedCylinders cylinders = roundedCylinders();
  const double expected = CGAL::to_double(algorithm::volume(cylinders.outer)) -
                          CGAL::to_double(algorithm::volume(cylinders.inner));
  auto result = algorithm::difference3D(cylinders.outer, cylinders.inner);
  BOOST_REQUIRE(result != nullptr);
  BOOST_REQUIRE(result->geometryTypeId() == TYPE_SOLID);
  BOOST_REQUIRE(!result->isEmpty());
  BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(result->as<Solid>())),
                    expected, 1e-6);
  BOOST_CHECK_GT(shortestEdge(result->as<Solid>()), 1e-9);
  BOOST_CHECK(algorithm::isValid(*result));
}

/**
 * A boolean result is not triangulated: the difference of two coaxial
 * cylinders of 32 segments has 32 outer faces, 32 inner faces and two rings.
 * It can be meshed again, and rounding it keeps it valid.
 */
BOOST_AUTO_TEST_CASE(testDifferenceIsNotTriangulated)
{
  std::unique_ptr<Geometry> outer(
      Cylinder(100.0, 30.0).generatePolyhedralSurface().clone());
  std::unique_ptr<Geometry> inner(
      Cylinder(70.0, 30.0).generatePolyhedralSurface().clone());
  outer->round(1000000);
  inner->round(1000000);

  std::unique_ptr<Geometry> ring =
      algorithm::difference3D(Solid(outer->as<PolyhedralSurface>()),
                              Solid(inner->as<PolyhedralSurface>()));
  BOOST_REQUIRE(ring->geometryTypeId() == TYPE_SOLID);
  const PolyhedralSurface &shell = ring->as<Solid>().exteriorShell();
  BOOST_CHECK_EQUAL(shell.numPatches(), 66U);
  BOOST_CHECK(algorithm::isValid(*ring));
  BOOST_CHECK(shell.toPolyhedron_3<detail::MarkedPolyhedron>()->is_closed());

  ring->round(1000000);
  BOOST_CHECK(algorithm::isValid(*ring));
}

/**
 * The faces of tilted cylinders rounded to nine decimals are only nearly
 * coplanar. Merging them all gives patches that cannot be triangulated back
 * into the shell: the boolean falls back on the faces that are exactly
 * coplanar, and its result can still be used.
 */
BOOST_AUTO_TEST_CASE(testDifferenceOfTiltedSolidsCanBeReused)
{
  const auto tiltedCylinder = [](double radius) -> Solid {
    Solid solid(Cylinder(radius, 6.0, 8).generatePolyhedralSurface());
    algorithm::rotateX(solid, 0.3);
    solid.round(1000000000L);
    return solid;
  };

  std::unique_ptr<Geometry> const ring =
      algorithm::difference3D(tiltedCylinder(10.0), tiltedCylinder(4.0));
  BOOST_REQUIRE(ring->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*ring));

  const PolyhedralSurface &shell = ring->as<Solid>().exteriorShell();
  std::unique_ptr<detail::MarkedPolyhedron> mesh;
  BOOST_REQUIRE_NO_THROW(mesh =
                             shell.toPolyhedron_3<detail::MarkedPolyhedron>());
  BOOST_CHECK(mesh->is_closed());
  BOOST_CHECK_LT(shell.numPatches(), mesh->size_of_facets());
}

/// A mesh free of slivers is left alone: same faces, same vertex positions.
BOOST_AUTO_TEST_CASE(testCollapseSliversLeavesACleanMeshAlone)
{
  std::unique_ptr<Geometry> const box(
      io::readWkt("SOLID Z ((((0 0 0,0 4 0,4 4 0,4 0 0,0 0 0)),"
                  "((0 0 3,4 0 3,4 4 3,0 4 3,0 0 3)),"
                  "((0 0 0,4 0 0,4 0 3,0 0 3,0 0 0)),"
                  "((4 0 0,4 4 0,4 4 3,4 0 3,4 0 0)),"
                  "((4 4 0,0 4 0,0 4 3,4 4 3,4 4 0)),"
                  "((0 4 0,0 0 0,0 0 3,0 4 3,0 4 0))))"));
  BOOST_REQUIRE(box->geometryTypeId() == TYPE_SOLID);

  auto mesh = box->as<Solid>()
                  .exteriorShell()
                  .toPolyhedron_3<detail::MarkedPolyhedron>();
  BOOST_REQUIRE(mesh != nullptr);

  std::size_t const            facesBefore = mesh->size_of_facets();
  std::vector<Kernel::Point_3> pointsBefore;
  for (const auto &vertex : vertices(*mesh)) {
    pointsBefore.push_back(vertex->point());
  }

  BOOST_CHECK(!detail::algorithm::collapseSlivers(*mesh));

  BOOST_CHECK_EQUAL(mesh->size_of_facets(), facesBefore);
  std::vector<Kernel::Point_3> pointsAfter;
  for (const auto &vertex : vertices(*mesh)) {
    pointsAfter.push_back(vertex->point());
  }
  BOOST_CHECK(pointsAfter == pointsBefore);
}

/**
 * A collapse that pushes a face through another part of the mesh is dropped.
 * The tetrahedron (u, w1, w2, w3) has its face (u, w1, w2) replaced by a thin
 * tent through v, 0.0017 away from u: the faces (u, w1, v) and (u, v, w2) are
 * needles on the edge u-v. A small closed tetrahedron sits inside the tent
 * and crosses the plane (u, w1, w2). CGAL collapses an edge in the
 * direction that changes the volume least: v onto u, which sweeps only the
 * tent and brings its face down through the small tetrahedron.
 */
BOOST_AUTO_TEST_CASE(testCollapseSliversKeepsTheMeshWhenTheRepairIntersects)
{
  std::unique_ptr<Geometry> const surface(io::readWkt(
      "POLYHEDRALSURFACE Z ("
      "((0.001 0.001 0.001,10 0 0,0 10 0,0.001 0.001 0.001)),"
      "((0 0 0,10 0 0,0.001 0.001 0.001,0 0 0)),"
      "((0 0 0,0.001 0.001 0.001,0 10 0,0 0 0)),"
      "((0 0 0,0 10 0,0 0 -10,0 0 0)),"
      "((0 0 0,0 0 -10,10 0 0,0 0 0)),"
      "((10 0 0,0 0 -10,0 10 0,10 0 0)),"
      "((3 3 -0.0001,3 3.1 -0.0001,3.1 3 -0.0001,3 3 -0.0001)),"
      "((3 3 -0.0001,3.1 3 -0.0001,3.03 3.03 0.00025,3 3 -0.0001)),"
      "((3.1 3 -0.0001,3 3.1 -0.0001,3.03 3.03 0.00025,3.1 3 -0.0001)),"
      "((3 3.1 -0.0001,3 3 -0.0001,3.03 3.03 0.00025,3 3.1 -0.0001)))"));

  auto mesh = surface->as<PolyhedralSurface>()
                  .toPolyhedron_3<detail::MarkedPolyhedron>();
  BOOST_REQUIRE(mesh != nullptr);
  BOOST_REQUIRE_EQUAL(mesh->size_of_facets(), 10U);
  BOOST_REQUIRE(!CGAL::Polygon_mesh_processing::does_self_intersect(*mesh));

  std::vector<Kernel::Point_3> pointsBefore;
  for (const auto &vertex : vertices(*mesh)) {
    pointsBefore.push_back(vertex->point());
  }

  BOOST_CHECK(!detail::algorithm::collapseSlivers(*mesh, 0.01));

  BOOST_CHECK_EQUAL(mesh->size_of_facets(), 10U);
  std::vector<Kernel::Point_3> pointsAfter;
  for (const auto &vertex : vertices(*mesh)) {
    pointsAfter.push_back(vertex->point());
  }
  BOOST_CHECK(pointsAfter == pointsBefore);
}

BOOST_AUTO_TEST_SUITE_END()
