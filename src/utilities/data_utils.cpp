#include "gsheet3d/utilities/data_utils.hpp"

mfem::Array<int> gsheet3d::UnionArrays(
    std::initializer_list<std::reference_wrapper<const mfem::Array<int>>> arrays)
{
    std::set<int> uniq;

    for (const auto& a_ref : arrays)
    {
        const auto& a = a_ref.get();
        for (int i = 0; i < a.Size(); ++i)
            uniq.insert(a[i]);
    }

    mfem::Array<int> out;
    out.SetSize(static_cast<int>(uniq.size()));

    int k = 0;
    for (int v : uniq)
        out[k++] = v;

    return out;
}