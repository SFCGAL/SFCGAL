// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#ifndef SFCGAL_ALGORITHM_ELIMINATE_SLIVERS_H_
#define SFCGAL_ALGORITHM_ELIMINATE_SLIVERS_H_

#include "SFCGAL/Geometry.h"
#include "SFCGAL/config.h"

#include <memory>

namespace SFCGAL::algorithm {

/**
 * @brief Collapses the sliver faces of a volumic geometry.
 *
 * A boolean operation is computed exactly, but on meshes that are not: a
 * geometry built in floating point only touches its neighbour approximately,
 * so the intersection points land a rounding error away from the vertices they
 * should coincide with. The needle faces between them are valid on their own,
 * and fail later, when the shell is triangulated again or written with a
 * precision coarser than their own size.
 *
 * The three corefinement-based volume booleans (union, difference,
 * intersection) run the same cleanup at the default bound; a failed or refused
 * repair leaves the slivers in place with a warning. This function serves
 * geometries whose coordinates were rounded before the operation: their
 * slivers are as large as that rounding, which only the caller knows.
 *
 * Patches that a write with a coarse precision folded onto themselves have
 * no plane; they are dropped first. They carried no area. When both ends of
 * a needle landed on the same coordinates, the shell stays closed; when its
 * apex landed on the opposite edge, the apex is inserted into the patch
 * across that edge.
 *
 * Solids, polyhedral surfaces and triangulated surfaces are repaired, per
 * shell, on a copy; MultiSolid and GeometryCollection members are walked
 * through recursively. Any other geometry is returned unchanged. A shell that
 * needs no repair is returned as it was. A repaired shell gets Z coordinates
 * and loses M; a repaired TriangulatedSurface comes back as a
 * PolyhedralSurface.
 *
 * Rounding also moves the vertices of an oblique patch out of its plane. Such
 * a patch is split into triangles, whatever its distance to a plane. The
 * coplanar faces of a repaired shell are merged, unless the merged patches
 * cannot be triangulated back into the same shell.
 *
 * The collapse only applies to needles (faces whose longest to shortest edge
 * ratio exceeds the threshold of collapseSlivers): a tiny but well-shaped
 * face is left alone. Flat caps can be flipped by the same repair when their
 * height is below the bound, but a cap alone does not trigger the repair.
 *
 * @param geometry      The geometry to repair.
 * @param maxEdgeLength Longest edge a collapse may consume, in the unit of the
 * coordinates. Zero or less asks for the default used by the boolean
 * operations, EPSILON_RELATIVE times the diagonal of the bounding box.
 *
 * @return A repaired copy of @p geometry.
 *
 * @throws std::invalid_argument when @p maxEdgeLength is NaN or infinite.
 * @throws GeometryInvalidityException when a shell cannot be rebuilt from
 * the input (disconnected or otherwise invalid shell), when a resulting
 * Solid is not closed, or when a non-empty shell repairs to empty. An open
 * but connected PolyhedralSurface alone does not throw.
 *
 * @warning A collapse moves a vertex, which can push it through a neighbouring
 * face. When the repaired shell has more self-intersecting face pairs than the
 * input, the shell is left as it was and a warning is emitted. A failed repair
 * likewise warns and keeps the slivers.
 *
 * @since 3.0
 */
SFCGAL_API auto
eliminateSlivers(const Geometry &geometry, double maxEdgeLength = 0.0)
    -> std::unique_ptr<Geometry>;

} // namespace SFCGAL::algorithm

#endif // SFCGAL_ALGORITHM_ELIMINATE_SLIVERS_H_
