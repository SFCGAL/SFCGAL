// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#ifndef SFCGAL_ALGORITHM_MERGE_COPLANAR_FACES_H_
#define SFCGAL_ALGORITHM_MERGE_COPLANAR_FACES_H_

#include "SFCGAL/Geometry.h"
#include "SFCGAL/config.h"

#include <memory>

namespace SFCGAL::algorithm {

/**
 * @brief Merges the adjacent coplanar faces of a volumic geometry.
 *
 * The shape is unchanged: only the way it is cut into faces is. This is what
 * the boolean operations between volumes do to their own result. It serves
 * geometries that are triangulated for another reason, such as an OBJ file or
 * the output of tessellate().
 *
 * Solids, polyhedral surfaces and triangulated surfaces are merged, per shell,
 * on a copy; MultiSolid and GeometryCollection members are walked through
 * recursively. Any other geometry is returned unchanged. The vertices left
 * inside a straight border are dropped.
 *
 * The merge is checked: when the merged faces are not valid, or cannot be
 * triangulated back into the same kind of shell, only the faces that are
 * exactly coplanar are merged. A shell for which this fails too, or that would
 * get more faces than it had, is returned as it was.
 *
 * A merged shell gets Z coordinates and loses M. A TriangulatedSurface comes
 * back as a PolyhedralSurface, since its faces may no longer be triangles.
 *
 * @param geometry The geometry whose faces are merged.
 *
 * @return A copy of @p geometry with its coplanar faces merged.
 *
 * @throws GeometryInvalidityException when a shell is invalid (which includes
 * a shell made of several disconnected parts), or when a Solid is not closed.
 *
 * @since 3.0
 */
SFCGAL_API auto
mergeCoplanarFaces(const Geometry &geometry) -> std::unique_ptr<Geometry>;

} // namespace SFCGAL::algorithm

#endif // SFCGAL_ALGORITHM_MERGE_COPLANAR_FACES_H_
