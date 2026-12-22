// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#ifndef SFCGAL_DETAIL_ALGORITHM_MESH_TO_POLYHEDRAL_SURFACE_H_
#define SFCGAL_DETAIL_ALGORITHM_MESH_TO_POLYHEDRAL_SURFACE_H_

#include "SFCGAL/Kernel.h"
#include "SFCGAL/LineString.h"
#include "SFCGAL/numeric.h"

#include <CGAL/boost/graph/Face_filtered_graph.h>

#include <unordered_set>
#include <vector>

namespace SFCGAL::detail::algorithm {

// ----------------------------------------------------------------------------------
// -- private interface
// ----------------------------------------------------------------------------------
/// @{
/// @privatesection

template <typename MeshType>
using FaceIndex = typename boost::graph_traits<MeshType>::face_descriptor;

template <typename MeshType>
using HalfedgeIndex =
    typename boost::graph_traits<MeshType>::halfedge_descriptor;

template <typename MeshType>
using VertexSet = std::unordered_set<
    typename boost::graph_traits<MeshType>::vertex_descriptor>;

/// @} end of private section

/**
 * Groups mesh faces into connected coplanar components.
 *
 * This function partitions the faces of a surface mesh into groups of connected
 * faces that are coplanar within specified angular and distance tolerances.
 * Connectivity is defined via shared edges (adjacent faces).
 *
 * @param mesh       The input surface mesh.
 * @param epsAngle   Maximum allowed angle (in degrees) between the two normals.
 * @param epsDist    Maximum allowed distance between vertices of a face and the
 * plane of another face to consider them coplanar. Keep it below
 * EPSILON_VALIDITY: a looser value groups faces that isValid() then rejects.
 *
 * @return A vector of face groups, where each group is a vector of face indices
 *         representing a connected coplanar component.
 */
template <typename MeshType>
auto
groupCoplanarFaces(const MeshType   &mesh,
                   const Kernel::FT &epsAngle = Kernel::FT(0.5),
                   const Kernel::FT &epsDist  = Kernel::FT(EPSILON_COPLANARITY))
    -> std::vector<std::vector<FaceIndex<MeshType>>>;

/**
 * Finds the vertices that merging the face groups makes redundant.
 *
 * Such a vertex lies strictly inside a straight border between two groups and
 * touches no other group. Both groups drop it together, so the merged surface
 * stays closed. Keeping it is harmful: rounding the coordinates moves it off
 * the border, and the merged patches are then no longer planar.
 *
 * @param mesh    The input surface mesh.
 * @param groups  The face groups returned by groupCoplanarFaces.
 *
 * @return The redundant vertices. Vertices on an open border are never part of
 * it.
 */
template <typename MeshType>
auto
findRedundantVertices(
    const MeshType                                      &mesh,
    const std::vector<std::vector<FaceIndex<MeshType>>> &groups)
    -> VertexSet<MeshType>;

/**
 * Builds a polygonal ring from a face and computes its oriented area.
 *
 * This function extracts the vertices of a face from a filtered mesh and
 * constructs a corresponding ring (closed polyline). It then its signed area.
 *
 * @param mesh          The original surface mesh containing vertex geometry.
 * @param filteredMesh  A face-filtered graph providing access to the target
 * face.
 * @param ringIdx       The halfedge index identifying the face to process.
 * @param faceNormal    The normal vector of the face, used for orientation.
 * @param skipped       Vertices left out of the ring.
 * @param ring          Output LineString that will be filled with the face
 * vertices in order and closed at the end.
 *
 * @return Kernel::FT   the signed area of the ring projected onto the normal
 * direction.
 */
template <typename MeshType>
auto
createRing(const MeshType                            &mesh,
           const CGAL::Face_filtered_graph<MeshType> &filteredMesh,
           const HalfedgeIndex<MeshType>             &ringIdx,
           const Kernel::Vector_3                    &faceNormal,
           const VertexSet<MeshType> &skipped, LineString &ring) -> Kernel::FT;

} // namespace SFCGAL::detail::algorithm

#endif // SFCGAL_DETAIL_ALGORITHM_MESH_TO_POLYHEDRAL_SURFACE_H_
