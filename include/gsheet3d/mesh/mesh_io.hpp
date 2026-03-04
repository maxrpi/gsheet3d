#pragma once
#include <string>

namespace gsheet3d {

// Placeholder for mesh I/O utilities.
// In reality this will wrap mfem::Mesh I/O + tagging validation.
struct MeshInfo
{
  int dim = 0;
  int elements = 0;
};

MeshInfo load_mesh_info(const std::string& mesh_path);

} // namespace gsheet3d
