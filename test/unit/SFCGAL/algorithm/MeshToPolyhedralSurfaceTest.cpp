// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include <boost/test/unit_test.hpp>

#include "SFCGAL/Kernel.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/meshToPolyhedralSurface.h"
#include "SFCGAL/numeric.h"

#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/boost/graph/generators.h>

using namespace SFCGAL;
using namespace boost::unit_test;

namespace {

using Point_3     = Kernel::Point_3;
using VertexIndex = Surface_mesh_3::Vertex_index;

/// Out of plane offset large enough for the default criterion to refuse the
/// merge, expressed from EPSILON_COPLANARITY so that it follows it.
constexpr double OUT_OF_PLANE_OFFSET = 10 * EPSILON_COPLANARITY;

/**
 * The unit square in the tilted plane z = x / 2, split in two triangles along
 * the diagonal (0 0) - (1 1). The corner (1 0) belongs to one triangle only:
 * pushing it @p deltaZ out of the plane makes the two triangles non coplanar
 * by roughly 0.9 * deltaZ.
 */
auto
tiltedSquare(double deltaZ) -> Surface_mesh_3
{
  Surface_mesh_3 mesh;
  VertexIndex    v00 = mesh.add_vertex(Point_3(0, 0, 0));
  VertexIndex    v10 = mesh.add_vertex(Point_3(1, 0, 0.5 + deltaZ));
  VertexIndex    v11 = mesh.add_vertex(Point_3(1, 1, 0.5));
  VertexIndex    v01 = mesh.add_vertex(Point_3(0, 1, 0));

  mesh.add_face(v00, v10, v11);
  mesh.add_face(v00, v11, v01);
  return mesh;
}

/// A unit cube without one of its sides, triangulated: ten triangles around
/// a border of four edges.
template <typename Polyhedron>
auto
openBox() -> Polyhedron
{
  Polyhedron mesh;
  CGAL::make_hexahedron(Point_3(0, 0, 0), Point_3(1, 0, 0), Point_3(1, 1, 0),
                        Point_3(0, 1, 0), Point_3(0, 1, 1), Point_3(0, 0, 1),
                        Point_3(1, 0, 1), Point_3(1, 1, 1), mesh);
  CGAL::Euler::remove_face(halfedge(*faces(mesh).begin(), mesh), mesh);
  CGAL::Polygon_mesh_processing::triangulate_faces(mesh);
  return mesh;
}

} // namespace

BOOST_AUTO_TEST_SUITE(SFCGAL_algorithm_MeshToPolyhedralSurfaceTest)

/// Two exactly coplanar triangles become a single valid patch.
BOOST_AUTO_TEST_CASE(testCoplanarTrianglesAreMerged)
{
  const Surface_mesh_3 mesh = tiltedSquare(0.0);

  std::unique_ptr<PolyhedralSurface> const surface =
      algorithm::meshToPolyhedralSurface(mesh);

  BOOST_CHECK_EQUAL(surface->numPatches(), 1U);
  BOOST_CHECK(algorithm::isValid(*surface));
}

/// Triangles that miss coplanarity by more than EPSILON_COPLANARITY must stay
/// apart, otherwise the merged patch is not planar enough for isValid().
BOOST_AUTO_TEST_CASE(testNearlyCoplanarTrianglesAreNotMerged)
{
  const Surface_mesh_3 mesh = tiltedSquare(OUT_OF_PLANE_OFFSET);

  std::unique_ptr<PolyhedralSurface> const surface =
      algorithm::meshToPolyhedralSurface(mesh);

  BOOST_CHECK_EQUAL(surface->numPatches(), 2U);
  BOOST_CHECK(algorithm::isValid(*surface));
}

/// epsDist must remain able to loosen the criterion, not only to tighten it.
BOOST_AUTO_TEST_CASE(testEpsDistIsHonoured)
{
  const Surface_mesh_3 mesh = tiltedSquare(OUT_OF_PLANE_OFFSET);

  std::unique_ptr<PolyhedralSurface> const strict =
      algorithm::meshToPolyhedralSurface(mesh, Kernel::FT(0.5),
                                         Kernel::FT(EPSILON_COPLANARITY));
  BOOST_CHECK_EQUAL(strict->numPatches(), 2U);

  std::unique_ptr<PolyhedralSurface> const loose =
      algorithm::meshToPolyhedralSurface(mesh, Kernel::FT(0.5),
                                         Kernel::FT(100 * OUT_OF_PLANE_OFFSET));
  BOOST_CHECK_EQUAL(loose->numPatches(), 1U);
}

/// The polyhedron types are grouped like a Surface_mesh_3, up to a border:
/// the five sides of an open box come back as five patches.
BOOST_AUTO_TEST_CASE(testPolyhedronsAreGroupedUpToTheirBorder)
{
  std::unique_ptr<PolyhedralSurface> const plain =
      algorithm::meshToPolyhedralSurface(openBox<Polyhedron_3>());
  BOOST_CHECK_EQUAL(plain->numPatches(), 5U);
  BOOST_CHECK(algorithm::isValid(*plain));

  std::unique_ptr<PolyhedralSurface> const marked =
      algorithm::meshToPolyhedralSurface(openBox<detail::MarkedPolyhedron>());
  BOOST_CHECK_EQUAL(marked->numPatches(), 5U);
  BOOST_CHECK(algorithm::isValid(*marked));
}

/**
 * The union of two cubes side by side is a box: the four vertices left in the
 * middle of its long edges are redundant, each patch comes back with four
 * points.
 */
BOOST_AUTO_TEST_CASE(testVerticesInsideAStraightBorderAreDropped)
{
  const auto cube = [](int x) -> Surface_mesh_3 {
    Surface_mesh_3 mesh;
    CGAL::make_hexahedron(Point_3(x, 0, 0), Point_3(x + 1, 0, 0),
                          Point_3(x + 1, 1, 0), Point_3(x, 1, 0),
                          Point_3(x, 1, 1), Point_3(x, 0, 1),
                          Point_3(x + 1, 0, 1), Point_3(x + 1, 1, 1), mesh);
    CGAL::Polygon_mesh_processing::triangulate_faces(mesh);
    return mesh;
  };
  Surface_mesh_3 left  = cube(0);
  Surface_mesh_3 right = cube(1);
  Surface_mesh_3 box;
  BOOST_REQUIRE(CGAL::Polygon_mesh_processing::corefine_and_compute_union(
      left, right, box));

  std::unique_ptr<PolyhedralSurface> const surface =
      algorithm::meshToPolyhedralSurface(box);
  BOOST_REQUIRE_EQUAL(surface->numPatches(), 6U);
  for (std::size_t i = 0; i < surface->numPatches(); ++i) {
    // the first point is repeated at the end
    BOOST_CHECK_EQUAL(surface->patchN(i).exteriorRing().numPoints(), 5U);
  }
  BOOST_CHECK(algorithm::isValid(*surface));
}

BOOST_AUTO_TEST_SUITE_END()
