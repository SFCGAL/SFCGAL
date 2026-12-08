// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later
#include "SFCGAL/primitive3d/Pyramid.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/algorithm/area.h"
#include "SFCGAL/detail/transform/AffineTransform3.h"
#include <cmath>

namespace SFCGAL {
Pyramid::Pyramid(const Kernel::FT &base_side_length, const Kernel::FT &height,
                 unsigned int base_num_sides)
{
  if (base_num_sides < 3) {
    throw Exception("Pyramid base requires at least 3 sides.");
  }
  m_parameters["base_side_length"] = base_side_length;
  m_parameters["height"]           = height;
  m_parameters["base_num_sides"]   = base_num_sides;
  Pyramid::validateParameters(m_parameters);
}

auto
Pyramid::primitiveType() const -> std::string
{
  return "Pyramid";
}

auto
Pyramid::primitiveTypeId() const -> PrimitiveType
{
  return PrimitiveType::TYPE_PYRAMID;
}

void
Pyramid::setBaseSideLength(const Kernel::FT &base_side_length)
{
  validateAndSetParameter("base_side_length", base_side_length);
}

void
Pyramid::setHeight(const Kernel::FT &height)
{
  validateAndSetParameter("height", height);
}

void
Pyramid::setBaseNumSides(unsigned int base_num_sides)
{
  validateAndSetParameter("base_num_sides", base_num_sides);
}

void
Pyramid::validateParameters(
    std::unordered_map<std::string, PrimitiveParameter> const &tempParameters)
    const
{
  const double baseSideLength = CGAL::to_double(
      std::get<Kernel::FT>(tempParameters.at("base_side_length")));
  const double height =
      CGAL::to_double(std::get<Kernel::FT>(tempParameters.at("height")));
  const unsigned int baseNumSides =
      std::get<unsigned int>(tempParameters.at("base_num_sides"));

  if (baseSideLength <= 0. || height <= 0.) {
    throw Exception("Pyramid base side length and height must be positive.");
  }

  if (baseNumSides < 3) {
    throw Exception("Pyramid base requires at least 3 sides.");
  }
}

auto
Pyramid::baseSideLength() const -> const Kernel::FT &
{
  return std::get<Kernel::FT>(m_parameters.at("base_side_length"));
}

auto
Pyramid::height() const -> const Kernel::FT &
{
  return std::get<Kernel::FT>(m_parameters.at("height"));
}

auto
Pyramid::baseNumSides() const -> unsigned int
{
  return std::get<unsigned int>(m_parameters.at("base_num_sides"));
}

auto
Pyramid::generatePolyhedralSurface() const -> PolyhedralSurface
{
  if (m_polyhedral_surface) {
    return *m_polyhedral_surface;
  }

  m_polyhedral_surface = PolyhedralSurface();

  // base ring
  const double       side       = CGAL::to_double(baseSideLength());
  const unsigned int sides      = baseNumSides();
  const double       radius     = side / (2.0 * std::sin(CGAL_PI / sides));
  const Kernel::FT   halfHeight = height() / 2.0;
  const unsigned int sideCount  = sides;

  std::vector<Point> ring;
  ring.reserve(sideCount + 1);
  for (unsigned int i = 0; i < sideCount; ++i) {
    const double angle = -2.0 * CGAL_PI * i / sideCount;
    ring.emplace_back(radius * std::cos(angle), radius * std::sin(angle),
                      -halfHeight);
  }
  ring.push_back(ring.front());

  // apex
  const Point apex(0, 0, halfHeight);

  // base face
  m_polyhedral_surface->addPatch(LineString(ring));

  // side faces
  for (unsigned int i = 0; i < sideCount; ++i) {
    m_polyhedral_surface->addPatch(
        LineString({ring[i + 1], ring[i], apex, ring[i + 1]}));
  }

  // handle affine transformation
  if (m_polyhedral_surface &&
      m_transform != Kernel::Aff_transformation_3(CGAL::IDENTITY)) {
    SFCGAL::transform::AffineTransform3 visitor(m_transform);
    m_polyhedral_surface->accept(visitor);
  }

  return *m_polyhedral_surface;
}

auto
Pyramid::baseVolume(bool /*withDiscretization*/) const -> double
{
  const double halfAngle = CGAL_PI / baseNumSides();
  const double side      = CGAL::to_double(baseSideLength());
  const double baseArea  = static_cast<double>(baseNumSides()) * side * side /
                          (4.0 * std::tan(halfAngle));
  return baseArea * CGAL::to_double(height()) / 3.0;
}

auto
Pyramid::area3D(bool /*withDiscretization*/) const -> double
{
  if (m_transform != Kernel::Aff_transformation_3(CGAL::IDENTITY)) {
    return SFCGAL::algorithm::area3D(generatePolyhedralSurface());
  }

  const double halfAngle = CGAL_PI / baseNumSides();
  const double side      = CGAL::to_double(baseSideLength());
  const double apothem   = side / (2.0 * std::tan(halfAngle));

  // base area
  const double baseArea = baseNumSides() * side * apothem / 2.0;

  // side area
  const double heightValue = CGAL::to_double(height());
  const double sideArea =
      baseNumSides() * side *
      std::sqrt((heightValue * heightValue) + (apothem * apothem)) / 2.0;

  return baseArea + sideArea;
}
} // namespace SFCGAL
