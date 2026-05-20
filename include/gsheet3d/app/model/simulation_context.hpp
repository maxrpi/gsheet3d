#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/problems/steady_linear_scalar_problem.hpp"
#include "gsheet3d/app/config/problem_config.hpp"
#include "gsheet3d/app/model/field_registry.hpp"
#include "gsheet3d/app/model/material_library.hpp"
#include "gsheet3d/app/model/term_registry.hpp"

#include "gsheet3d/mesh/boundary_sheet.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/mesh_face_attributes.hpp"
#include "gsheet3d/mesh/tagged_mesh.hpp"

namespace gsheet3d::app
{

struct BoundaryPlaneAttrs
{
  mfem::Array<int> xmin;
  mfem::Array<int> xmax;
  mfem::Array<int> ymin;
  mfem::Array<int> ymax;
  mfem::Array<int> zmin;
  mfem::Array<int> zmax;
};

class SimulationContext
{
public:
  explicit SimulationContext(ProblemConfig cfg);

  ProblemConfig config;
  MaterialLibrary materials;
  FieldRegistry fields;
  TermRegistry terms;

  // preferred mesh owner for app-built meshes.
  std::unique_ptr<TaggedMesh> tagged_bulk_mesh;

  // Fallback. Needed for generated cartesian mesh functionality still
  // ToDo, update everything to TaggedMesh
  std::unique_ptr<mfem::Mesh> bulk_mesh;
  std::unique_ptr<MeshFaceAttributes> bulk_face_attributes;

  BoundaryPlaneAttrs bulk_boundary_attrs;

  std::vector<std::unique_ptr<BoundarySheet>> owned_boundary_sheets;
  std::unordered_map<std::string, BoundarySheet*> boundary_sheets_by_id;

  std::vector<std::unique_ptr<EmbeddedSheet>> owned_embedded_sheets;
  std::unordered_map<std::string, EmbeddedSheet*> embedded_sheets_by_id;

  mfem::Mesh& RequireBulkMesh();
  const mfem::Mesh& RequireBulkMesh() const;

  MeshFaceAttributes& RequireBulkFaceAttributes();
  const MeshFaceAttributes& RequireBulkFaceAttributes() const;

  BoundarySheet& RequireBoundarySheet(const std::string& id);
  const BoundarySheet& RequireBoundarySheet(const std::string& id) const;

  EmbeddedSheet& RequireEmbeddedSheet(const std::string& id);
  const EmbeddedSheet& RequireEmbeddedSheet(const std::string& id) const;

  // Backward-compatible alias for older boundary-sheet-only code.
  BoundarySheet& RequireSheet(const std::string& id);
  const BoundarySheet& RequireSheet(const std::string& id) const;
  std::vector<std::unique_ptr<mfem::VectorCoefficient>> owned_vector_coefficients;
  std::vector<std::unique_ptr<VectorEssentialBC>> owned_vector_essential_bcs;
  std::vector<std::unique_ptr<gsheet3d::ScalarLinearTerm>> owned_scalar_terms;
  std::vector<std::unique_ptr<mfem::Coefficient>> owned_scalar_coefficients;
  std::vector<std::unique_ptr<gsheet3d::ScalarEssentialBC>> owned_scalar_essential_bcs;
  std::vector<std::unique_ptr<gsheet3d::ScalarNaturalBC>> owned_scalar_natural_bcs;

  std::unique_ptr<SteadyBlockVectorProblem> steady_block_vector_problem;
  std::unique_ptr<gsheet3d::SteadyLinearScalarProblem> steady_thermal_problem;
};

} // namespace gsheet3d::app