// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/algorithm/mergeCoplanarFaces.h"

#include "SFCGAL/Exception.h"
#include "SFCGAL/GeometryCollection.h"
#include "SFCGAL/MultiSolid.h"
#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/Solid.h"
#include "SFCGAL/TriangulatedSurface.h"
#include "SFCGAL/algorithm/isClosed.h"
#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/detail/TypeForDimension.h"
#include "SFCGAL/detail/algorithm/mergeCoplanarFaces.h"

#include <format>

namespace SFCGAL::algorithm {

namespace {

auto
mergeShell(const PolyhedralSurface &shell) -> PolyhedralSurface
{
  if (shell.isEmpty()) {
    return shell;
  }

  // An invalid shell can be triangulated without complaint and come back
  // truncated. Refuse it instead.
  const Validity validity = isValid(shell);
  if (!validity) {
    throw GeometryInvalidityException(std::format(
        "mergeCoplanarFaces: shell is invalid: {}", validity.reason()));
  }

  const auto mesh   = shell.toPolyhedron_3<detail::MarkedPolyhedron>();
  const auto merged = detail::algorithm::mergeCoplanarFaces(*mesh);

  // mergeCoplanarFaces falls back on the triangles of the mesh, which may be
  // more numerous than the faces of the input
  if (merged->isEmpty() || merged->numPatches() > shell.numPatches()) {
    return shell;
  }
  return *merged;
}

/// Merges every member, keeping the collection type of the input.
template <typename Collection>
auto
mergeCollection(const Geometry &collection) -> std::unique_ptr<Geometry>
{
  auto result = std::make_unique<Collection>();
  for (std::size_t i = 0; i < collection.numGeometries(); ++i) {
    result->addGeometry(mergeCoplanarFaces(collection.geometryN(i)));
  }
  return result;
}

} // namespace

auto
mergeCoplanarFaces(const Geometry &geometry) -> std::unique_ptr<Geometry>
{
  switch (geometry.geometryTypeId()) {
  case TYPE_POLYHEDRALSURFACE:
    return std::make_unique<PolyhedralSurface>(
        mergeShell(geometry.as<PolyhedralSurface>()));

  case TYPE_TRIANGULATEDSURFACE:
    return std::make_unique<PolyhedralSurface>(
        mergeShell(PolyhedralSurface(geometry.clone())));

  case TYPE_SOLID: {
    if (geometry.isEmpty()) {
      return std::unique_ptr<Geometry>(geometry.clone());
    }
    // A lone open PolyhedralSurface is valid, a Solid built on one is not
    const auto   &solid   = geometry.as<Solid>();
    const Closure closure = isClosed(solid);
    if (!closure) {
      throw GeometryInvalidityException(std::format(
          "mergeCoplanarFaces: Solid is invalid: {}", closure.reason()));
    }
    auto result = std::make_unique<Solid>(mergeShell(solid.exteriorShell()));
    for (std::size_t i = 0; i < solid.numInteriorShells(); ++i) {
      result->addInteriorShell(mergeShell(solid.interiorShellN(i)));
    }
    return result;
  }

  case TYPE_MULTISOLID:
    return mergeCollection<MultiSolid>(geometry);

  case TYPE_GEOMETRYCOLLECTION:
    return mergeCollection<GeometryCollection>(geometry);

  default:
    return std::unique_ptr<Geometry>(geometry.clone());
  }
}

} // namespace SFCGAL::algorithm
