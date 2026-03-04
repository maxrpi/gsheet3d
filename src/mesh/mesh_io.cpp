#include "gsheet3d/mesh/mesh_io.hpp"
#include <stdexcept>

namespace gsheet3d {

MeshInfo load_mesh_info(const std::string& mesh_path)
{
  // Placeholder: just sanity-check that a path was provided.
  // Later: actually load mfem::Mesh and return real stats.
  if (mesh_path.empty())
    throw std::runtime_error("load_mesh_info: mesh_path is empty");
  return MeshInfo{};
}

} // namespace gsheet3d
