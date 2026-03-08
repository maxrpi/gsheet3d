#pragma once

#include <initializer_list>
#include <vector>

#include "mfem.hpp"

namespace gsheet3d
{

inline mfem::Array<int> make_mfem_array(const mfem::Array<int>& attrs)
{
  return attrs;
}

inline mfem::Array<int> make_mfem_array(std::initializer_list<int> attrs)
{
  mfem::Array<int> out(static_cast<int>(attrs.size()));
  int i = 0;
  for (int a : attrs)
  {
    out[i++] = a;
  }
  return out;
}

inline mfem::Array<int> make_mfem_array(const std::vector<int>& attrs)
{
  mfem::Array<int> out;
  out.Assign(attrs.data(), static_cast<int>(attrs.size()));
  return out;
}

} // namespace gsheet3d