#include "gsheet3d/app/model/simulation_context.hpp"

#include <stdexcept>

namespace gsheet3d::app
{

SimulationContext::SimulationContext(ProblemConfig cfg_in)
    : config(std::move(cfg_in))
{
}

mfem::Mesh& SimulationContext::RequireBulkMesh()
{
  if (!bulk_mesh)
  {
    throw std::runtime_error("SimulationContext bulk mesh has not been built.");
  }
  return *bulk_mesh;
}

const mfem::Mesh& SimulationContext::RequireBulkMesh() const
{
  if (!bulk_mesh)
  {
    throw std::runtime_error("SimulationContext bulk mesh has not been built.");
  }
  return *bulk_mesh;
}

BoundarySheet& SimulationContext::RequireSheet(const std::string& id)
{
  auto it = sheets_by_id.find(id);
  if (it == sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Sheet '" + id + "' not found.");
  }
  return *(it->second);
}

const BoundarySheet& SimulationContext::RequireSheet(const std::string& id) const
{
  auto it = sheets_by_id.find(id);
  if (it == sheets_by_id.end() || it->second == nullptr)
  {
    throw std::runtime_error("Sheet '" + id + "' not found.");
  }
  return *(it->second);
}

} // namespace gsheet3d::app