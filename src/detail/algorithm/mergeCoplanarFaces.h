// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#ifndef SFCGAL_DETAIL_ALGORITHM_MERGE_COPLANAR_FACES_H_
#define SFCGAL_DETAIL_ALGORITHM_MERGE_COPLANAR_FACES_H_

#include "SFCGAL/PolyhedralSurface.h"
#include "SFCGAL/config.h"
#include "SFCGAL/detail/TypeForDimension.h"

#include <memory>

namespace SFCGAL::detail::algorithm {

/**
 * Converts the mesh of a shell to a PolyhedralSurface, merging its coplanar
 * faces when the result can be meshed again.
 *
 * A boolean operation emits vertices that are only nearly distinct. The patches
 * merged around them cannot always be triangulated back into the same shell,
 * which the next operation needs. In that case only the faces that are exactly
 * coplanar are merged and, failing that, the triangles are kept.
 *
 * @param mesh The mesh of the shell.
 * @return The merged surface, or the triangles of @p mesh.
 */
SFCGAL_API auto
mergeCoplanarFaces(const MarkedPolyhedron &mesh)
    -> std::unique_ptr<PolyhedralSurface>;

} // namespace SFCGAL::detail::algorithm

#endif // SFCGAL_DETAIL_ALGORITHM_MERGE_COPLANAR_FACES_H_
