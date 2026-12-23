// Copyright (c) 2026-2026, SFCGAL team.
// SPDX-License-Identifier: LGPL-2.0-or-later

#include "operations_processing.hpp"
#include "SFCGAL/algorithm/Chamfer.h"
#include "SFCGAL/algorithm/eliminateSlivers.h"
#include "SFCGAL/algorithm/mergeCoplanarFaces.h"

#include "SFCGAL/Geometry.h"

namespace Operations {

// NOLINTBEGIN(readability-function-cognitive-complexity)
auto
get_operations_processing() -> const std::vector<Operation> &
{
  static const std::vector<Operation> operations_processing = {
      {"chamfer", "Processing",
       "Apply a chamfer or fillet operation to a solid along an edge", true,
       "Parameters:\n"
       "  radius=VALUE: Primary radius/width (default: 0.1)\n"
       "  radius_y=VALUE: Secondary radius for asymmetric chamfer (default: "
       "-1, "
       "symmetric)\n"
       "  type=0|1: Operation type (0=flat, 1=round) (default: 0)\n"
       "  segments=INT: Number of segments for round fillet (default: 8)\n"
       "  epsilon=VALUE: Tolerance for edge matching (default: 1e-6)\n\n"
       "Examples:\n"
       "  sfcgalop -a \"SOLID((...))\" -b \"LINESTRING(...)\" chamfer "
       "\"radius=0.5\"\n"
       "  echo \"SOLID(...)\" | sfcgalop -b \"LINESTRING(...)\" chamfer "
       "\"type=1,radius=0.2,segments=16\"",
       "B", "",
       [](const std::string &args, const SFCGAL::Geometry *geom_a,
          const SFCGAL::Geometry *geom_b) -> std::optional<OperationResult> {
         if (!geom_a || !geom_b) {
           std::cerr
               << "chamfer error: requires two geometries (solid and edge)\n";
           return std::nullopt;
         }

         if (geom_b->geometryTypeId() != SFCGAL::TYPE_LINESTRING &&
             geom_b->geometryTypeId() != SFCGAL::TYPE_MULTILINESTRING) {
           std::cerr
               << "chamfer error: second geometry must be a LineString or "
                  "MultiLineString (edge)\n";
           return std::nullopt;
         }

         auto                              params = parse_params(args);
         SFCGAL::algorithm::ChamferOptions options;

         if (params.count("radius")) {
           options.radius = params["radius"];
         }
         if (params.count("radius_y")) {
           options.radius_y = params["radius_y"];
         }
         if (params.count("segments")) {
           options.segments = static_cast<int>(params["segments"]);
         }
         if (params.count("epsilon")) {
           options.epsilon = params["epsilon"];
         }
         if (params.count("type")) {
           int type_int = static_cast<int>(params["type"]);
           options.type = (type_int == 1)
                              ? SFCGAL::algorithm::ChamferType::ROUND
                              : SFCGAL::algorithm::ChamferType::FLAT;
         }

         try {
           return SFCGAL::algorithm::chamfer(*geom_a, *geom_b, options);
         } catch (const std::exception &e) {
           std::cerr << "chamfer error: " << e.what() << "\n";
           return std::nullopt;
         }
       }},

      {.name        = "eliminate_slivers",
       .category    = "Processing",
       .description = "Collapse the sliver faces of a volumic geometry",
       .requires_b  = false,
       .param_help =
           "A boolean operation on coordinates that were rounded beforehand "
           "leaves needle faces as large as that rounding. This operation "
           "collapses them, and drops the patches that a write with a coarser "
           "precision already folded onto themselves. Patches that the "
           "rounding left non planar are split into triangles.\n\n"
           "Parameters:\n"
           "  tolerance=VALUE: Longest edge a collapse may consume, in the "
           "unit "
           "of the coordinates\n"
           "                   (default: 1e-10 times the diagonal of the "
           "bounding box of each shell)\n\n"
           "Examples:\n"
           "  sfcgalop -a \"SOLID Z (...)\" eliminate_slivers\n"
           "  # a difference of geometries written with 6 decimals\n"
           "  sfcgalop -a \"SOLID Z (...)\" eliminate_slivers "
           "\"tolerance=1e-6\"",
       .input  = "A, params",
       .output = "G",
       .func   = [](const std::string &args, const SFCGAL::Geometry *geom_a,
                  const SFCGAL::Geometry *) -> std::optional<OperationResult> {
         auto         params = parse_params(args);
         const double tolerance =
             params.contains("tolerance") ? params["tolerance"] : 0.0;
         try {
           return SFCGAL::algorithm::eliminateSlivers(*geom_a, tolerance);
         } catch (const std::exception &e) {
           std::cerr << "eliminate_slivers error: " << e.what() << "\n";
           return std::nullopt;
         }
       }},

      {.name        = "merge_coplanar_faces",
       .category    = "Processing",
       .description = "Merge the adjacent coplanar faces of a volumic geometry",
       .requires_b  = false,
       .param_help =
           "The shape is unchanged. This undoes the triangulation of a solid "
           "or of a surface, for instance one read from an OBJ file. A TIN "
           "comes back as a POLYHEDRALSURFACE.\n\n"
           "Examples:\n"
           "  sfcgalop -a \"SOLID Z (...)\" merge_coplanar_faces\n"
           "  sfcgalop -a mesh.obj merge_coplanar_faces",
       .input  = "A",
       .output = "G",
       .func   = [](const std::string &, const SFCGAL::Geometry *geom_a,
                  const SFCGAL::Geometry *) -> std::optional<OperationResult> {
         try {
           return SFCGAL::algorithm::mergeCoplanarFaces(*geom_a);
         } catch (const std::exception &e) {
           std::cerr << "merge_coplanar_faces error: " << e.what() << "\n";
           return std::nullopt;
         }
       }}};

  return operations_processing;
}
// NOLINTEND(readability-function-cognitive-complexity)

} // namespace Operations
