// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "SFCGAL/detail/algorithm/mergeCoplanarFaces.h"

#include "SFCGAL/algorithm/isValid.h"
#include "SFCGAL/algorithm/meshToPolyhedralSurface.h"
#include "SFCGAL/detail/tools/Log.h"
#include "SFCGAL/numeric.h"

#include <exception>
#include <format>

namespace SFCGAL::detail::algorithm {

namespace {

/// Reports whether every patch of a merged surface is valid, and the surface
/// can be triangulated back into a shell of the same kind as @p mesh. The
/// surface as a whole is not validated: a difference may cut a solid into
/// several parts, which isValid() rejects as not connected.
auto
isUsable(const PolyhedralSurface &surface, const MarkedPolyhedron &mesh) -> bool
{
  for (std::size_t i = 0; i < surface.numPatches(); ++i) {
    if (!SFCGAL::algorithm::isValid(surface.patchN(i))) {
      return false;
    }
  }
  const auto back = surface.toPolyhedron_3<MarkedPolyhedron>();
  return !back->empty() && back->is_valid() &&
         back->is_closed() == mesh.is_closed();
}

} // namespace

auto
mergeCoplanarFaces(const MarkedPolyhedron &mesh)
    -> std::unique_ptr<PolyhedralSurface>
{
  // The default tolerance first, then only the faces that are exactly coplanar
  for (const double epsDist : {EPSILON_COPLANARITY, 0.0}) {
    try {
      auto surface = SFCGAL::algorithm::meshToPolyhedralSurface(
          mesh, Kernel::FT(0.5), Kernel::FT(epsDist));
      if (isUsable(*surface, mesh)) {
        return surface;
      }
    } catch (const std::exception &e) {
      // The merged patches cannot be meshed again
      SFCGAL_DEBUG(std::format("mergeCoplanarFaces failed: {}", e.what()));
    }
  }
  return std::make_unique<PolyhedralSurface>(mesh, false);
}

} // namespace SFCGAL::detail::algorithm
