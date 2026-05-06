#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/tagged_mesh.hpp"

#include <memory>
#include <string>
#include <vector>

namespace gsheet3d
{

bool file_is_readable(const std::string& filename);
bool mpi_is_initialized();

mfem::Mesh* from_pumi_files(std::string model_filename,
                            std::string mesh_filename,
                            std::vector<int>* face_attributes = nullptr);

std::unique_ptr<TaggedMesh>
tagged_mesh_from_pumi_files(std::string model_filename,
                            std::string mesh_filename);

} // namespace gsheet3d