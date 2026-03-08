#pragma once

#include "mfem.hpp"

namespace gsheet3d
{

struct ScalarEssentialBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* value = nullptr;

  ScalarEssentialBC() = default;

  ScalarEssentialBC(const mfem::Array<int>& attrs,
                    mfem::Coefficient* val)
    : attributes(attrs), value(val)
  {}
};

struct ScalarNaturalBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* value = nullptr;

  ScalarNaturalBC() = default;

  ScalarNaturalBC(const mfem::Array<int>& attrs,
                  mfem::Coefficient* val)
    : attributes(attrs), value(val)
  {}
};

struct VectorEssentialBC
{
  mfem::Array<int> attributes;
  mfem::VectorCoefficient* value = nullptr;

  VectorEssentialBC() = default;

  VectorEssentialBC(const mfem::Array<int>& attrs,
                    mfem::VectorCoefficient* val)
    : attributes(attrs), value(val)
  {}
};

struct VectorNaturalBC
{
  mfem::Array<int> attributes;
  mfem::VectorCoefficient* value = nullptr;

  VectorNaturalBC() = default;

  VectorNaturalBC(const mfem::Array<int>& attrs,
                  mfem::VectorCoefficient* val)
    : attributes(attrs), value(val)
  {}
};

// Convective thermal BC:
//   -n · (k grad T) = h (T - T_inf)
struct ScalarConvectiveBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* h = nullptr;
  mfem::Coefficient* T_inf = nullptr;

  ScalarConvectiveBC() = default;

  ScalarConvectiveBC(const mfem::Array<int>& attrs,
                     mfem::Coefficient* h_,
                     mfem::Coefficient* T_inf_)
    : attributes(attrs), h(h_), T_inf(T_inf_)
  {}
};

} // namespace gsheet3d