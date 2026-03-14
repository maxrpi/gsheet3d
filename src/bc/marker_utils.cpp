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

mfem::Array<int> UnionAttrs(std::initializer_list<const mfem::Array<int>*> arrays)
{
    std::set<int> uniq;

    for (auto a : arrays)
        for (int i = 0; i < a->Size(); ++i)
            uniq.insert((*a)[i]);

    mfem::Array<int> out;
    out.SetSize(uniq.size());

    int k = 0;
    for (int v : uniq)
        out[k++] = v;

    return out;
}

} // namespace gsheet3d
