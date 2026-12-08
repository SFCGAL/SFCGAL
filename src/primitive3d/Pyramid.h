// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later
#ifndef SFCGAL_PYRAMID_H_
#define SFCGAL_PYRAMID_H_
#include "SFCGAL/Kernel.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/export.h"
#include "SFCGAL/primitive3d/Primitive.h"

namespace SFCGAL {

/**
 * @class Pyramid
 * @brief Represents a regular pyramid centered at the origin
 *
 * The regular polygon base lies in the XY plane at z = -height / 2, and the
 * apex is at (0, 0, height / 2). The base ring is clockwise seen from +Z, so
 * the surface is oriented outward.
 */
class SFCGAL_API Pyramid : public PrimitiveImpl<Pyramid, Primitive> {
public:
  /**
   * @brief Constructs a pyramid with a regular polygon base and centered at the
   * origin.
   * @param base_side_length The length of one side of the regular polygon base
   * @param height The height of the pyramid
   * @param base_num_sides The number of sides in the regular polygon base
   * @throws SFCGAL::Exception if base_side_length or height is not positive,
   * or if base_num_sides is less than 3
   */
  Pyramid(const Kernel::FT &base_side_length = 1.0,
          const Kernel::FT &height = 1.0, unsigned int base_num_sides = 4);

  /**
   * @brief Copy constructor
   * @param other copy from
   */
  Pyramid(const Pyramid &other) = default;

  /// @copydoc SFCGAL::Primitive::primitiveType
  [[nodiscard]] auto
  primitiveType() const -> std::string override;

  /// @copydoc SFCGAL::Primitive::primitiveTypeId
  [[nodiscard]] auto
  primitiveTypeId() const -> PrimitiveType override;

  /**
   * @brief Sets the side length of the regular polygon base
   * @param base_side_length The new side length of the base
   */
  void
  setBaseSideLength(const Kernel::FT &base_side_length);

  /**
   * @brief Sets the pyramid height
   * @param height The new height
   */
  void
  setHeight(const Kernel::FT &height);

  /**
   * @brief Sets the number of sides in the regular polygon base
   * @param base_num_sides The new side count
   */
  void
  setBaseNumSides(unsigned int base_num_sides);

  /**
   * @brief Gets the side length of the regular polygon base
   * @return The side length of the base
   */
  [[nodiscard]] auto
  baseSideLength() const -> const Kernel::FT &;

  /**
   * @brief Gets the height of the pyramid
   * @return The pyramid height
   */
  [[nodiscard]] auto
  height() const -> const Kernel::FT &;

  /**
   * @brief Gets the number of sides in the regular polygon base
   * @return The number of sides
   */
  [[nodiscard]] auto
  baseNumSides() const -> unsigned int;

  /// @copydoc SFCGAL::Primitive::generatePolyhedralSurface
  auto
  generatePolyhedralSurface() const -> PolyhedralSurface override;

  /// @copydoc SFCGAL::Primitive::baseVolume
  /// The pyramid is a polyhedron, so \a withDiscretization is ignored.
  [[nodiscard]] auto
  baseVolume(bool withDiscretization = false) const -> double override;

  /// @copydoc SFCGAL::Primitive::area3D
  /// The pyramid is a polyhedron, so \a withDiscretization is ignored.
  [[nodiscard]] auto
  area3D(bool withDiscretization = false) const -> double override;

protected:
  /**
   * @brief Checks that the base side length and height are positive and that
   * the base has at least 3 sides
   * @param tempParameters a temp map of parameters with new values
   * @throws SFCGAL::Exception if one of the parameters is not valid
   */
  void
  validateParameters(std::unordered_map<std::string, PrimitiveParameter> const
                         &tempParameters) const override;
};
} // namespace SFCGAL
#endif // SFCGAL_PYRAMID_H_
