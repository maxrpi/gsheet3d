#pragma once

#include <mfem.hpp>

namespace gsheet3d{

mfem::Array<int> UnionArrays(
    std::initializer_list<std::reference_wrapper<const mfem::Array<int>>> arrays);

} // end namespace gsheet3d