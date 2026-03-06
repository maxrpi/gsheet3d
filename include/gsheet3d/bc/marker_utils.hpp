#pragma once

#include "mfem.hpp"

namespace gsheet3d {

mfem::Array<int> bdr_attr_marker(const mfem::Mesh& mesh, const mfem::Array<int>& attrs);

} // namespace gsheet3d
