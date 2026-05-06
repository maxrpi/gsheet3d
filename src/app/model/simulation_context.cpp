#include "gsheet3d/app/model/simulation_context.hpp"

#include <stdexcept>
#include <utility>

namespace gsheet3d::app
{

SimulationContext::SimulationContext(ProblemConfig cfg_in)
  : config(std::move(cfg_in))
{
}

mfem::Mesh& SimulationContext::RequireBulkMesh()
{
  if (tagged_bulk_mesh)
  {
    return tagged_bulk_mesh->Mesh();
  }

  if (bulk_mesh)
  {
    return *bulk_mesh;
  }

  throw std::runtime_error("SimulationContext bulk mesh has not been built.");
}

const mfem::Mesh& SimulationContext::RequireBulkMesh() const
{
  if (tagged_bulk_mesh)
  {
    return tagged_bulk_mesh->Mesh();
  }

  if (bulk_mesh)
  {
    return *bulk_mesh;
  }

  throw std::runtime_error("SimulationContext bulk mesh has not been built.");
}

MeshFaceAttributes& SimulationContext::RequireBulkFaceAttributes()
{
  if (tagged_bulk_mesh)
  {
    return tagged_bulk_mesh->FaceAttributes();
  }

  if (bulk_face_attributes)
  {
    return *bulk_face_attributes;
  }

  throw std::runtime_error("SimulationContext bulk face attributes have not been built.");
}

const MeshFaceAttributes& SimulationContext::RequireBulkFaceAttributes() const
{
  if (tagged_bulk_mesh)
  {
    return tagged_bulk_mesh->FaceAttributes();
  }

  if (bulk_face_attributes)
  {
    return *bulk_face_attributes;
  }

  throw std::runtime_error("SimulationContext bulk face attributes have not been built.");
}

BoundarySheet& SimulationContext::RequireBoundarySheet(const std::string& id)
{
  auto it = boundary_sheets_by_id.find(id);
  if (it == boundary_sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Boundary sheet '" + id + "' not found.");
  }

  return *(it->second);
}

const BoundarySheet& SimulationContext::RequireBoundarySheet(const std::string& id) const
{
  auto it = boundary_sheets_by_id.find(id);
  if (it == boundary_sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Boundary sheet '" + id + "' not found.");
  }

  return *(it->second);
}

EmbeddedSheet& SimulationContext::RequireEmbeddedSheet(const std::string& id)
{
  auto it = embedded_sheets_by_id.find(id);
  if (it == embedded_sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Embedded sheet '" + id + "' not found.");
  }

  return *(it->second);
}

const EmbeddedSheet& SimulationContext::RequireEmbeddedSheet(const std::string& id) const
{
  auto it = embedded_sheets_by_id.find(id);
  if (it == embedded_sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Embedded sheet '" + id + "' not found.");
  }

  return *(it->second);
}

BoundarySheet& SimulationContext::RequireSheet(const std::string& id)
{
  return RequireBoundarySheet(id);
}

const BoundarySheet& SimulationContext::RequireSheet(const std::string& id) const
{
  return RequireBoundarySheet(id);
}

} // namespace gsheet3d::app