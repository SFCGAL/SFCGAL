// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#ifndef SFCGAL_DETAIL_ALGORITHM_COLLAPSE_SLIVERS_H_
#define SFCGAL_DETAIL_ALGORITHM_COLLAPSE_SLIVERS_H_

#include "SFCGAL/config.h"
#include "SFCGAL/detail/TypeForDimension.h"
#include "SFCGAL/numeric.h"

namespace SFCGAL::detail::algorithm {

// ----------------------------------------------------------------------------------
// -- private interface
// ----------------------------------------------------------------------------------
/// @{
/// @privatesection

/**
 * Collapses the sliver faces a boolean operation leaves behind.
 *
 * The corefinement is exact, but the meshes it is given rarely are: a cutter
 * built from floating point trigonometry only touches its target
 * approximately, so the intersection points land a rounding error away from
 * the vertices they should coincide with. The result carries needle faces
 * whose shortest edge is of the order of that rounding error. They fail
 * later, when something triangulates the shell again or writes the geometry
 * with a coarser precision than their own size.
 *
 * Only needle faces whose shortest edge is below the bound are collapsed. A
 * mesh free of such faces, or one that is not a triangle mesh, is left
 * untouched. The repair works on a copy, which is dropped when it has more
 * self-intersecting face pairs than the input or when CGAL fails: a warning
 * is logged, the mesh is unchanged, and no CGAL::Failure_exception escapes.
 *
 * @param mesh The triangulated mesh to clean up, modified in place.
 * @param maxEdgeLength Longest edge a collapse may consume. A value below or
 * equal to zero asks for the default, EPSILON_RELATIVE times the diagonal of
 * the bounding box.
 * @return true when the mesh was replaced by its repaired copy.
 */
SFCGAL_API auto
collapseSlivers(MarkedPolyhedron &mesh, double maxEdgeLength = 0.0) -> bool;

/// @} end of private section

} // namespace SFCGAL::detail::algorithm

#endif // SFCGAL_DETAIL_ALGORITHM_COLLAPSE_SLIVERS_H_
