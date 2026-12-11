// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/primitive3d/Pyramid.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/algorithm/area.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/volume.h"
#include <boost/test/unit_test.hpp>
#include <cmath>
#include <numbers>

using namespace SFCGAL;

BOOST_AUTO_TEST_SUITE(PyramidTests)

BOOST_AUTO_TEST_CASE(testDefaultsAndParameters)
{
  Pyramid pyramid;
  BOOST_CHECK_EQUAL(pyramid.baseSideLength(), 1.0);
  BOOST_CHECK_EQUAL(pyramid.height(), 1.0);
  BOOST_CHECK_EQUAL(pyramid.primitiveType(), "Pyramid");
  BOOST_CHECK(pyramid.primitiveTypeId() == PrimitiveType::TYPE_PYRAMID);
  BOOST_CHECK_EQUAL(pyramid.baseNumSides(), 4U);
  BOOST_CHECK_THROW(pyramid.setBaseNumSides(2), Exception);

  pyramid.setBaseNumSides(6);
  BOOST_CHECK_EQUAL(pyramid.baseNumSides(), 6U);

  pyramid.setBaseSideLength(1.0 / std::numbers::sqrt2);
  pyramid.setHeight(6.0);
  BOOST_CHECK_CLOSE(CGAL::to_double(pyramid.baseSideLength()),
                    1.0 / std::numbers::sqrt2, 1e-6);
  BOOST_CHECK_EQUAL(pyramid.height(), 6.0);
  BOOST_CHECK_THROW(pyramid.setBaseSideLength(0.0), Exception);
  BOOST_CHECK_THROW(pyramid.setHeight(-1.0), Exception);
  BOOST_CHECK_THROW(pyramid.setParameter("missing", 1.0), Exception);
}

BOOST_AUTO_TEST_CASE(testConstructor)
{
  const Pyramid square(4.0, 6.0);
  BOOST_CHECK_EQUAL(square.baseNumSides(), 4U);
  BOOST_CHECK_EQUAL(square.baseSideLength(), 4.0);
  BOOST_CHECK_CLOSE(square.volume(), 32.0, 1e-6);

  const Pyramid hexagon(2.0, 6.0, 6);
  BOOST_CHECK_EQUAL(hexagon.baseNumSides(), 6U);
  BOOST_CHECK_EQUAL(hexagon.baseSideLength(), 2.0);
  BOOST_CHECK_CLOSE(hexagon.volume(), 12.0 * std::sqrt(3.0), 1e-6);

  BOOST_CHECK_THROW(Pyramid(0.0, 1.0), Exception);
  BOOST_CHECK_THROW(Pyramid(1.0, 1.0, 2), Exception);
}

BOOST_AUTO_TEST_CASE(testMeasures)
{
  Pyramid pyramid(4.0, 6.0);
  BOOST_CHECK_CLOSE(pyramid.volume(), 32.0, 1e-6);
  BOOST_CHECK_CLOSE(pyramid.area3D(), 16.0 + (16.0 * std::sqrt(10.0)), 1e-6);
}

BOOST_AUTO_TEST_CASE(testHexagonalMeasures)
{
  Pyramid pyramid(2.0, 6.0, 6);
  BOOST_CHECK_CLOSE(pyramid.volume(), 12.0 * std::sqrt(3.0), 1e-6);
  BOOST_CHECK_CLOSE(pyramid.area3D(),
                    (6.0 * std::sqrt(3.0)) + (6.0 * std::sqrt(39.0)), 1e-6);
}

BOOST_AUTO_TEST_CASE(testPolyhedralSurface)
{
  for (unsigned int sides = 3; sides <= 8; ++sides) {
    Pyramid    pyramid(2.0, 6.0, sides);
    const auto surface = pyramid.generatePolyhedralSurface();
    BOOST_CHECK(algorithm::isValid(surface));
    BOOST_CHECK_EQUAL(surface.numPatches(), sides + 1);
    BOOST_CHECK_CLOSE(CGAL::to_double(algorithm::volume(Solid(surface))),
                      pyramid.volume(), 1e-6);
    BOOST_CHECK_CLOSE(algorithm::area3D(surface), pyramid.area3D(), 1e-6);
  }
}

BOOST_AUTO_TEST_CASE(testParameterChangeUpdatesSurface)
{
  Pyramid pyramid;
  BOOST_CHECK_EQUAL(pyramid.generatePolyhedralSurface().numPatches(), 5U);
  pyramid.setBaseNumSides(6);
  BOOST_CHECK_EQUAL(pyramid.generatePolyhedralSurface().numPatches(), 7U);
}

BOOST_AUTO_TEST_CASE(testTransformAndClone)
{
  Pyramid pyramid(4.0, 6.0);
  pyramid.translate(Kernel::Vector_3(2, 3, 4));
  BOOST_CHECK_CLOSE(pyramid.volume(), 32.0, 1e-6);
  BOOST_CHECK_CLOSE(algorithm::area3D(pyramid.generatePolyhedralSurface()),
                    pyramid.area3D(), 1e-6);
  const auto clone = pyramid.clone();
  BOOST_CHECK_EQUAL(pyramid, *clone);
}

BOOST_AUTO_TEST_SUITE_END()
