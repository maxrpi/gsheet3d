#pragma once

#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include "mfem.hpp"

#include "gsheet3d/app/config/problem_config.hpp"
#include "gsheet3d/app/model/field_registry.hpp"
#include "gsheet3d/app/model/material_library.hpp"
#include "gsheet3d/app/model/term_registry.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"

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

  std::unique_ptr<mfem::Mesh> bulk_mesh;
  BoundaryPlaneAttrs bulk_boundary_attrs;

  std::vector<std::unique_ptr<EmbeddedSheet>> owned_sheets;
  std::unordered_map<std::string, EmbeddedSheet*> sheets_by_id;

  mfem::Mesh& RequireBulkMesh();
  const mfem::Mesh& RequireBulkMesh() const;

  EmbeddedSheet& RequireSheet(const std::string& id);
  const EmbeddedSheet& RequireSheet(const std::string& id) const;
};

} // namespace gsheet3d::app