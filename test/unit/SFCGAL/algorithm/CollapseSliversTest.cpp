// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include <boost/test/unit_test.hpp>

#include "SFCGAL/Exception.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/MultiSolid.h"
#include "SFCGAL/Point.h"
#include "SFCGAL/Polygon.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/TriangulatedSurface.h"
#include "SFCGAL/algorithm/Chamfer.h"
#include "SFCGAL/algorithm/difference.h"
#include "SFCGAL/algorithm/eliminateSlivers.h"
#include "SFCGAL/algorithm/intersection.h"
#include "SFCGAL/algorithm/isClosed.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/rotate.h"
#include "SFCGAL/algorithm/union.h"
#include "SFCGAL/algorithm/volume.h"
#include "SFCGAL/detail/algorithm/collapseSlivers.h"
#include "SFCGAL/io/wkt.h"
#include "SFCGAL/primitive3d/Cylinder.h"

#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/boost/graph/generators.h>
#include <CGAL/number_utils.h>

#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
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

/// Positions of the vertices of a mesh, in the order the mesh stores them.
auto
vertexPoints(const detail::MarkedPolyhedron &mesh)
    -> std::vector<Kernel::Point_3>
{
  std::vector<Kernel::Point_3> points;
  for (const auto &vertex : vertices(mesh)) {
    points.push_back(vertex->point());
  }
  return points;
}

/// A tetrahedron whose corner (0 0 0) is doubled by a vertex 1.7e-6 away: the
/// two faces on that short edge are needles. The coordinates are written by
/// hand, a boolean operation does not leave such an edge.
auto
tetrahedronWithNeedles() -> std::unique_ptr<Geometry>
{
  return io::readWkt("SOLID Z ((((0.000001 0.000001 0.000001,10 0 0,0 10 0,"
                     "0.000001 0.000001 0.000001)),"
                     "((0 0 0,10 0 0,0.000001 0.000001 0.000001,0 0 0)),"
                     "((0 0 0,0.000001 0.000001 0.000001,0 10 0,0 0 0)),"
                     "((0 0 0,0 10 0,0 0 -10,0 0 0)),"
                     "((0 0 0,0 0 -10,10 0 0,0 0 0)),"
                     "((10 0 0,0 0 -10,0 10 0,10 0 0))))");
}

/// The eight walls of a 4 x 4 x 1 box pierced by a vertical 2 x 2 hole, as
/// WKT patches: the four outer sides and the four sides of the hole. The
/// bottom (z = 0) and top (z = 1) patches, which carry the hole as an
/// interior ring, are left to the caller.
auto
piercedBoxWalls() -> std::string
{
  return "((0 0 0,4 0 0,4 0 1,0 0 1,0 0 0)),((4 0 0,4 4 0,4 4 1,4 0 1,4 0 0)),"
         "((4 4 0,0 4 0,0 4 1,4 4 1,4 4 0)),((0 4 0,0 0 0,0 0 1,0 4 1,0 4 0)),"
         "((1 1 0,1 1 1,3 1 1,3 1 0,1 1 0)),((3 1 0,3 1 1,3 3 1,3 3 0,3 1 0)),"
         "((3 3 0,3 3 1,1 3 1,1 3 0,3 3 0)),((1 3 0,1 3 1,1 1 1,1 1 0,1 3 0))";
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

/**
 * The repair works on triangle meshes only. This cube has one edge split
 * 0.01 from a corner, and the corner cut off each of the two faces around
 * that edge: two needle triangles among six quads. In a triangle mesh the
 * needles would be collapsed; here the mesh is left alone.
 */
BOOST_AUTO_TEST_CASE(testCollapseSliversLeavesANonTriangleMeshAlone)
{
  using Point_3 = Kernel::Point_3;
  detail::MarkedPolyhedron mesh;
  CGAL::make_hexahedron(Point_3(0, 0, 0), Point_3(10, 0, 0), Point_3(10, 10, 0),
                        Point_3(0, 10, 0), Point_3(0, 10, 10),
                        Point_3(0, 0, 10), Point_3(10, 0, 10),
                        Point_3(10, 10, 10), mesh);

  const auto    edge      = *halfedges(mesh).begin();
  const Point_3 edgeStart = source(edge, mesh)->point();
  const Point_3 edgeEnd   = target(edge, mesh)->point();
  const auto    toNew     = CGAL::Euler::split_edge(edge, mesh);

  // toNew ends at the new vertex. Each split_face cuts the triangle that
  // holds the short edge off one of the two faces around it.
  target(toNew, mesh)->point() = edgeStart + (edgeEnd - edgeStart) / 1000;
  CGAL::Euler::split_face(toNew, prev(prev(toNew, mesh), mesh), mesh);
  CGAL::Euler::split_face(next(opposite(toNew, mesh), mesh),
                          opposite(edge, mesh), mesh);
  BOOST_REQUIRE(mesh.is_valid());
  BOOST_REQUIRE_EQUAL(mesh.size_of_facets(), 8U);
  BOOST_REQUIRE_EQUAL(mesh.size_of_vertices(), 9U);
  const std::vector<Kernel::Point_3> pointsBefore = vertexPoints(mesh);

  BOOST_CHECK(!detail::algorithm::collapseSlivers(mesh, 0.1));

  BOOST_CHECK_EQUAL(mesh.size_of_facets(), 8U);
  BOOST_CHECK(vertexPoints(mesh) == pointsBefore);
}

/**
 * A needle that CGAL does not collapse stays in place. Two faces of this
 * tetrahedron are needles on its edge of 0.01. Collapsing an edge of a
 * tetrahedron would leave two faces on the same three vertices: CGAL keeps
 * the edge, and the mesh keeps its four faces and its vertices.
 */
BOOST_AUTO_TEST_CASE(testCollapseSliversKeepsANeedleThatResists)
{
  using Point_3 = Kernel::Point_3;
  detail::MarkedPolyhedron mesh;
  CGAL::make_tetrahedron(Point_3(0, 0, 0), Point_3(0.01, 0, 0),
                         Point_3(5, 10, 0), Point_3(5, 5, 10), mesh);
  const std::vector<Kernel::Point_3> pointsBefore = vertexPoints(mesh);

  detail::algorithm::collapseSlivers(mesh, 0.1);

  BOOST_CHECK_EQUAL(mesh.size_of_facets(), 4U);
  BOOST_CHECK(vertexPoints(mesh) == pointsBefore);
}

/**
 * A mesh that already intersects itself keeps a repair that adds no
 * intersecting pair. The tented tetrahedron of
 * testCollapseSliversKeepsTheMeshWhenTheRepairIntersects, without the
 * obstacle under its tent, collapses cleanly: v onto u. A second closed
 * tetrahedron crosses its slanted face, far from the tent: three of its
 * faces cut that face before the repair, and the same three after it.
 */
BOOST_AUTO_TEST_CASE(testCollapseSliversKeepsTheRepairOfAMeshThatIntersects)
{
  std::unique_ptr<Geometry> const surface(
      io::readWkt("POLYHEDRALSURFACE Z ("
                  "((0.001 0.001 0.001,10 0 0,0 10 0,0.001 0.001 0.001)),"
                  "((0 0 0,10 0 0,0.001 0.001 0.001,0 0 0)),"
                  "((0 0 0,0.001 0.001 0.001,0 10 0,0 0 0)),"
                  "((0 0 0,0 10 0,0 0 -10,0 0 0)),"
                  "((0 0 0,0 0 -10,10 0 0,0 0 0)),"
                  "((10 0 0,0 0 -10,0 10 0,10 0 0)),"
                  "((2.9 2.9 -4.1,3.3 2.9 -4.1,2.9 3.3 -4.1,2.9 2.9 -4.1)),"
                  "((2.9 2.9 -4.1,2.9 3.3 -4.1,2.9 2.9 -4.5,2.9 2.9 -4.1)),"
                  "((2.9 3.3 -4.1,3.3 2.9 -4.1,2.9 2.9 -4.5,2.9 3.3 -4.1)),"
                  "((3.3 2.9 -4.1,2.9 2.9 -4.1,2.9 2.9 -4.5,3.3 2.9 -4.1)))"));

  auto mesh = surface->as<PolyhedralSurface>()
                  .toPolyhedron_3<detail::MarkedPolyhedron>();
  BOOST_REQUIRE(mesh != nullptr);
  BOOST_REQUIRE_EQUAL(mesh->size_of_facets(), 10U);
  BOOST_REQUIRE_EQUAL(mesh->size_of_vertices(), 9U);
  BOOST_REQUIRE(CGAL::Polygon_mesh_processing::does_self_intersect(*mesh));

  BOOST_CHECK(detail::algorithm::collapseSlivers(*mesh, 0.01));

  // The edge u-v is gone, with the two needles that shared it
  BOOST_CHECK_EQUAL(mesh->size_of_facets(), 8U);
  BOOST_CHECK_EQUAL(mesh->size_of_vertices(), 8U);
  BOOST_CHECK(CGAL::Polygon_mesh_processing::does_self_intersect(*mesh));
}

/**
 * Slivers left by a coarse rounding are far above the default bound, and only
 * the caller knows how coarse the rounding was.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversTakesAnExplicitTolerance)
{
  std::unique_ptr<Geometry> const solid = tetrahedronWithNeedles();
  BOOST_REQUIRE(algorithm::isValid(*solid));

  // The default bound is about 2e-9 here: the short edge stays
  std::unique_ptr<Geometry> const untouched =
      algorithm::eliminateSlivers(*solid);
  BOOST_CHECK_LT(shortestEdge(untouched->as<Solid>()), 5e-6);

  std::unique_ptr<Geometry> const repaired =
      algorithm::eliminateSlivers(*solid, 5e-6);
  BOOST_CHECK_GT(shortestEdge(repaired->as<Solid>()), 5e-6);
  BOOST_CHECK_EQUAL(repaired->as<Solid>().exteriorShell().numPatches(), 4U);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(repaired->as<Solid>())),
                    CGAL::to_double(algorithm::volume(solid->as<Solid>())),
                    1e-4);
}

/**
 * Writing a geometry with a precision coarser than its own slivers folds their
 * rings onto themselves: both ends of the needle land on the same coordinates.
 * Such a patch has no plane left, so it cannot even be triangulated, and
 * eliminateSlivers() has to drop it before anything else.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversUnfoldsARoundedResult)
{
  std::unique_ptr<Geometry> const solid = tetrahedronWithNeedles();
  solid->round(100000); // five decimals
  BOOST_CHECK(!algorithm::isValid(*solid));

  std::unique_ptr<Geometry> const repaired =
      algorithm::eliminateSlivers(*solid);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(repaired->as<Solid>().exteriorShell().numPatches(), 4U);
}

/**
 * A coarse write can also land the apex of a needle on its opposite edge
 * without merging it with a vertex: the triangle (A, B, C) then has three
 * distinct collinear points. Here C = (0.5 0 1) lies on the edge A-B shared
 * with the front face, which does not carry C. The flat triangle is dropped
 * and C inserted into that edge, which closes the shell again.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversUnfoldsACollinearFold)
{
  std::unique_ptr<Geometry> const cube(
      io::readWkt("SOLID Z ((((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 1,0.5 0 1,1 0 1,1 1 1,0 1 1,0 0 1)),"
                  "((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
                  "((0 0 1,1 0 1,0.5 0 1,0 0 1)),"
                  "((1 0 0,1 1 0,1 1 1,1 0 1,1 0 0)),"
                  "((1 1 0,0 1 0,0 1 1,1 1 1,1 1 0)),"
                  "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0))))"));
  BOOST_REQUIRE(!algorithm::isValid(*cube));

  std::unique_ptr<Geometry> const repaired = algorithm::eliminateSlivers(*cube);
  BOOST_REQUIRE(repaired->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(algorithm::volume(repaired->as<Solid>()), Kernel::FT(1));
}

/**
 * The rings of a hole are cleaned like the exterior ring. The bottom of this
 * pierced box carries the hole with one of its corners written twice, and a
 * second interior ring folded onto itself, which is dropped.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversCleansTheRingsOfAHole)
{
  std::unique_ptr<Geometry> const box(io::readWkt(
      "SOLID Z ((((0 0 0,0 4 0,4 4 0,4 0 0,0 0 0),"
      "(1 1 0,3 1 0,3 1 0,3 3 0,1 3 0,1 1 0),"
      "(0.5 0.5 0,0.6 0.6 0,0.6 0.6 0,0.5 0.5 0)),"
      "((0 0 1,4 0 1,4 4 1,0 4 1,0 0 1),(1 1 1,1 3 1,3 3 1,3 1 1,1 1 1))," +
      piercedBoxWalls() + "))"));
  BOOST_REQUIRE(!algorithm::isValid(*box));

  std::unique_ptr<Geometry> const repaired = algorithm::eliminateSlivers(*box);
  BOOST_REQUIRE(repaired->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(algorithm::volume(repaired->as<Solid>()), Kernel::FT(12));
}

/**
 * Two needles folded onto the same edge leave two apexes on it, (1 0 1) and
 * (3 0 1), which the front face does not carry. Both are inserted into its
 * edge (4 0 1)-(0 0 1), in the order of that edge, and the rings of the hole
 * go through the same insertion untouched.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversUnfoldsTwoFoldsOnOneEdge)
{
  std::unique_ptr<Geometry> const box(
      io::readWkt("SOLID Z ((((0 0 0,0 4 0,4 4 0,4 0 0,0 0 0),(1 1 0,3 1 0,3 3 "
                  "0,1 3 0,1 1 0)),"
                  "((0 0 1,1 0 1,3 0 1,4 0 1,4 4 1,0 4 1,0 0 1),"
                  "(1 1 1,1 3 1,3 3 1,3 1 1,1 1 1)),"
                  "((0 0 1,4 0 1,1 0 1,0 0 1)),((1 0 1,4 0 1,3 0 1,1 0 1))," +
                  piercedBoxWalls() + "))"));
  BOOST_REQUIRE(!algorithm::isValid(*box));

  std::unique_ptr<Geometry> const repaired = algorithm::eliminateSlivers(*box);
  BOOST_REQUIRE(repaired->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(algorithm::volume(repaired->as<Solid>()), Kernel::FT(12));
}

/**
 * A surface that is not the shell of a Solid is repaired as well, and comes
 * back as a PolyhedralSurface: the cube of
 * testEliminateSliversUnfoldsACollinearFold, and a triangulated tetrahedron
 * carrying a triangle folded onto one of its edges.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversRepairsABareSurface)
{
  std::unique_ptr<Geometry> const cube(
      io::readWkt("POLYHEDRALSURFACE Z (((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 1,0.5 0 1,1 0 1,1 1 1,0 1 1,0 0 1)),"
                  "((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
                  "((0 0 1,1 0 1,0.5 0 1,0 0 1)),"
                  "((1 0 0,1 1 0,1 1 1,1 0 1,1 0 0)),"
                  "((1 1 0,0 1 0,0 1 1,1 1 1,1 1 0)),"
                  "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0)))"));
  BOOST_REQUIRE(!algorithm::isClosed(*cube));

  std::unique_ptr<Geometry> const repairedCube =
      algorithm::eliminateSlivers(*cube);
  BOOST_REQUIRE(repairedCube->geometryTypeId() == TYPE_POLYHEDRALSURFACE);
  BOOST_CHECK(algorithm::isValid(*repairedCube));
  BOOST_CHECK(algorithm::isClosed(*repairedCube));
  BOOST_CHECK_EQUAL(
      algorithm::volume(Solid(repairedCube->as<PolyhedralSurface>())),
      Kernel::FT(1));

  std::unique_ptr<Geometry> const tin(
      io::readWkt("TIN Z (((0 0 0,0 1 0,1 0 0,0 0 0)),"
                  "((0 0 0,1 0 0,0 0 1,0 0 0)),"
                  "((0 0 0,0 0 1,0 1 0,0 0 0)),"
                  "((1 0 0,0 1 0,0 0 1,1 0 0)),"
                  "((0 0 0,1 0 0,1 0 0,0 0 0)))"));
  BOOST_REQUIRE(tin->geometryTypeId() == TYPE_TRIANGULATEDSURFACE);

  std::unique_ptr<Geometry> const repairedTin =
      algorithm::eliminateSlivers(*tin);
  BOOST_REQUIRE(repairedTin->geometryTypeId() == TYPE_POLYHEDRALSURFACE);
  BOOST_CHECK(algorithm::isValid(*repairedTin));
  BOOST_CHECK(algorithm::isClosed(*repairedTin));
  BOOST_CHECK_EQUAL(repairedTin->as<PolyhedralSurface>().numPatches(), 4U);
}

/// A shell made of folded patches only has nothing left to rebuild: the
/// repair raises instead of returning an empty geometry.
BOOST_AUTO_TEST_CASE(testEliminateSliversThrowsWhenAShellRepairsToEmpty)
{
  std::unique_ptr<Geometry> const surface(
      io::readWkt("POLYHEDRALSURFACE Z (((0 0 0,1 0 0,1 0 0,0 0 0)))"));
  BOOST_REQUIRE(!surface->isEmpty());
  BOOST_CHECK_THROW(algorithm::eliminateSlivers(*surface),
                    GeometryInvalidityException);

  std::unique_ptr<Geometry> const solid(
      io::readWkt("SOLID Z ((((0 0 0,1 0 0,1 0 0,0 0 0))))"));
  BOOST_REQUIRE(!solid->isEmpty());
  BOOST_CHECK_THROW(algorithm::eliminateSlivers(*solid),
                    GeometryInvalidityException);
}

/**
 * Rounding moves the vertices of an oblique patch out of its plane: the patch
 * is split into triangles, the planar ones are left whole. Here the corner
 * (1 1 1) of a unit cube is off by 1e-6.
 */
BOOST_AUTO_TEST_CASE(testEliminateSliversSplitsANonPlanarPatch)
{
  std::unique_ptr<Geometry> const cube(
      io::readWkt("SOLID Z ((((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 1,1 0 1,1 1 1.000001,0 1 1,0 0 1)),"
                  "((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
                  "((1 0 0,1 1 0,1 1 1.000001,1 0 1,1 0 0)),"
                  "((1 1 0,0 1 0,0 1 1,1 1 1.000001,1 1 0)),"
                  "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0))))"));
  BOOST_REQUIRE(!algorithm::isValid(*cube));

  std::unique_ptr<Geometry> const repaired = algorithm::eliminateSlivers(*cube);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(repaired->as<Solid>().exteriorShell().numPatches(), 12U);
}

/// A cap is a flat triangle, not a needle: only the negligible ones may be
/// flipped, so a wide one has to survive untouched.
BOOST_AUTO_TEST_CASE(testEliminateSliversKeepsAWideCap)
{
  // Tetrahedron whose base is a cap: the middle vertex sits 1 mm off the line
  // joining the two others, an angle of almost 180 degrees
  std::unique_ptr<Geometry> const tetrahedron(
      io::readWkt("SOLID Z ((((0 0 0,5 0.001 0,10 0 0,0 0 0)),"
                  "((0 0 0,10 0 0,5 0.0005 1,0 0 0)),"
                  "((10 0 0,5 0.001 0,5 0.0005 1,10 0 0)),"
                  "((5 0.001 0,0 0 0,5 0.0005 1,5 0.001 0))))"));
  BOOST_REQUIRE(algorithm::isValid(*tetrahedron));

  std::unique_ptr<Geometry> const repaired =
      algorithm::eliminateSlivers(*tetrahedron);

  BOOST_CHECK_EQUAL(repaired->as<Solid>().exteriorShell().numPatches(),
                    tetrahedron->as<Solid>().exteriorShell().numPatches());
  BOOST_CHECK_EQUAL(algorithm::volume(repaired->as<Solid>()),
                    algorithm::volume(tetrahedron->as<Solid>()));
  BOOST_CHECK(algorithm::isValid(*repaired));
}

/// A collection keeps its type, a MultiSolid does not become a plain one.
BOOST_AUTO_TEST_CASE(testEliminateSliversKeepsTheCollectionType)
{
  std::unique_ptr<Geometry> const multiSolid(io::readWkt(
      "MULTISOLID Z (((((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
      "((0 0 1,1 0 1,1 1 1,0 1 1,0 0 1)),((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
      "((1 0 0,1 1 0,1 1 1,1 0 1,1 0 0)),((1 1 0,0 1 0,0 1 1,1 1 1,1 1 0)),"
      "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0)))))"));
  BOOST_REQUIRE(multiSolid->geometryTypeId() == TYPE_MULTISOLID);

  std::unique_ptr<Geometry> const repaired =
      algorithm::eliminateSlivers(*multiSolid);

  BOOST_CHECK(repaired->geometryTypeId() == TYPE_MULTISOLID);
  BOOST_CHECK_EQUAL(repaired->numGeometries(), 1U);
  BOOST_CHECK(repaired->geometryN(0).geometryTypeId() == TYPE_SOLID);
}

/// A disconnected surface is invalid: the repair raises instead of returning
/// a copy rebuilt from part of it.
BOOST_AUTO_TEST_CASE(testEliminateSliversThrowsOnADisconnectedSurface)
{
  std::unique_ptr<Geometry> const open(
      io::readWkt("POLYHEDRALSURFACE Z (((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 1,1 0 1,1 1 1,0 1 1,0 0 1)))"));
  BOOST_REQUIRE(open->geometryTypeId() == TYPE_POLYHEDRALSURFACE);

  BOOST_CHECK_THROW(algorithm::eliminateSlivers(*open),
                    GeometryInvalidityException);
}

/// A Solid built on an open shell must not come back as a silently invalid
/// Solid. The same connected open surface alone is a valid
/// PolyhedralSurface and is repaired without throwing.
BOOST_AUTO_TEST_CASE(testEliminateSliversThrowsOnOpenSolidShell)
{
  // Tetrahedron missing its slanted face: connected, but not closed.
  auto openShell =
      io::readWkt("POLYHEDRALSURFACE Z (((0 0 0,0 1 0,1 0 0,0 0 0)),"
                  "((0 0 0,1 0 0,0 0 1,0 0 0)),"
                  "((0 0 0,0 0 1,0 1 0,0 0 0)))");
  BOOST_REQUIRE(openShell != nullptr);
  const Solid openSolid(openShell->as<PolyhedralSurface>());
  BOOST_CHECK(!algorithm::isValid(openSolid));

  BOOST_CHECK_THROW(algorithm::eliminateSlivers(openSolid),
                    GeometryInvalidityException);

  // The same open surface alone: no throw, patches preserved.
  auto repaired = algorithm::eliminateSlivers(*openShell);
  BOOST_REQUIRE(repaired != nullptr);
  BOOST_CHECK(algorithm::isValid(*repaired));
  BOOST_CHECK_EQUAL(repaired->as<PolyhedralSurface>().numPatches(), 3U);
}

/// A closed Solid with an interior shell goes through the Solid branch
/// without being rejected by the closure check.
BOOST_AUTO_TEST_CASE(testEliminateSliversKeepsHollowSolid)
{
  auto hollow = io::readWkt("SOLID Z ((((0 0 0,0 4 0,4 4 0,4 0 0,0 0 0)),"
                            "((0 0 4,4 0 4,4 4 4,0 4 4,0 0 4)),"
                            "((0 0 0,4 0 0,4 0 4,0 0 4,0 0 0)),"
                            "((4 0 0,4 4 0,4 4 4,4 0 4,4 0 0)),"
                            "((4 4 0,0 4 0,0 4 4,4 4 4,4 4 0)),"
                            "((0 4 0,0 0 0,0 0 4,0 4 4,0 4 0))),"
                            "(((1 1 1,1 3 1,3 3 1,3 1 1,1 1 1)),"
                            "((1 1 3,3 1 3,3 3 3,1 3 3,1 1 3)),"
                            "((1 1 1,3 1 1,3 1 3,1 1 3,1 1 1)),"
                            "((3 1 1,3 3 1,3 3 3,3 1 3,3 1 1)),"
                            "((3 3 1,1 3 1,1 3 3,3 3 3,3 3 1)),"
                            "((1 3 1,1 1 1,1 1 3,1 3 3,1 3 1))))");
  BOOST_REQUIRE(hollow != nullptr);
  BOOST_REQUIRE(hollow->geometryTypeId() == TYPE_SOLID);

  auto repaired = algorithm::eliminateSlivers(*hollow);
  BOOST_REQUIRE(repaired != nullptr);
  BOOST_CHECK(repaired->geometryTypeId() == TYPE_SOLID);
  BOOST_CHECK_EQUAL(repaired->as<Solid>().numInteriorShells(), 1U);
}

/// A NaN or infinite bound is refused.
BOOST_AUTO_TEST_CASE(testEliminateSliversRejectsANonFiniteBound)
{
  std::unique_ptr<Geometry> const cube(
      io::readWkt("SOLID Z ((((0 0 0,0 1 0,1 1 0,1 0 0,0 0 0)),"
                  "((0 0 1,1 0 1,1 1 1,0 1 1,0 0 1)),"
                  "((0 0 0,1 0 0,1 0 1,0 0 1,0 0 0)),"
                  "((1 0 0,1 1 0,1 1 1,1 0 1,1 0 0)),"
                  "((1 1 0,0 1 0,0 1 1,1 1 1,1 1 0)),"
                  "((0 1 0,0 0 0,0 0 1,0 1 1,0 1 0))))"));

  BOOST_CHECK_THROW(algorithm::eliminateSlivers(
                        *cube, std::numeric_limits<double>::infinity()),
                    std::invalid_argument);
  BOOST_CHECK_THROW(algorithm::eliminateSlivers(
                        *cube, std::numeric_limits<double>::quiet_NaN()),
                    std::invalid_argument);
}

/// A surface without slivers comes back as it was: not triangulated, with
/// its coordinate dimension and its M values.
BOOST_AUTO_TEST_CASE(testEliminateSliversKeepsACleanSurfaceAsItIs)
{
  const std::array<std::string, 3> wkts = {
      "POLYHEDRALSURFACE (((0 0,1 0,1 1,0 1,0 0)))",
      "POLYHEDRALSURFACE ZM (((0 0 0 4,1 0 0 5,1 1 0 6,0 1 0 7,0 0 0 4)))",
      "TIN Z (((0 0 0,1 0 0,0 1 0,0 0 0)))"};

  for (const std::string &wkt : wkts) {
    std::unique_ptr<Geometry> const geometry(io::readWkt(wkt));
    std::unique_ptr<Geometry> const repaired =
        algorithm::eliminateSlivers(*geometry);
    BOOST_CHECK_EQUAL(repaired->asText(), geometry->asText());
  }
}

/// Nothing to repair on a geometry that holds no face at all.
BOOST_AUTO_TEST_CASE(testEliminateSliversLeavesOtherTypesAlone)
{
  const std::array<std::string, 4> wkts = {
      "POINT (1 2 3)", "LINESTRING (0 0,1 1)",
      "POLYGON ((0 0,1 0,1 1,0 1,0 0))", "GEOMETRYCOLLECTION EMPTY"};

  for (const std::string &wkt : wkts) {
    std::unique_ptr<Geometry> const geometry(io::readWkt(wkt));
    std::unique_ptr<Geometry> const repaired =
        algorithm::eliminateSlivers(*geometry);
    BOOST_CHECK_MESSAGE(repaired->almostEqual(*geometry, -1),
                        wkt << " came back as " << repaired->asText(1));
  }
}

BOOST_AUTO_TEST_SUITE_END()
