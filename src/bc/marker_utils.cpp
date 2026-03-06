#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d {

mfem::Array<int> bdr_attr_marker(const mfem::Mesh& mesh, const mfem::Array<int>& attrs)
{
  const int max_attr = mesh.bdr_attributes.Size() ? mesh.bdr_attributes.Max() : 0;
  mfem::Array<int> marker(max_attr);
  marker = 0;
  for (int i = 0; i < attrs.Size(); ++i)
  {
    const int a = attrs[i];
    if (a >= 1 && a <= max_attr) marker[a - 1] = 1;
  }
  return marker;
}

} // namespace gsheet3d
