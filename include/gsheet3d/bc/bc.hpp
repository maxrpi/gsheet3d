#pragma once

#include "mfem.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

struct ScalarEssentialBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* value = nullptr;
  mfem::Array<int> marker;

  ScalarEssentialBC(const mfem::Mesh& mesh, const mfem::Array<int>& attrs,
                    mfem::Coefficient* val)
    : attributes(attrs), value(val), marker(MakeBoundaryMarker(mesh, attributes))
  { }
};

struct ScalarNaturalBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* value = nullptr;
  mfem::Array<int> marker;

  ScalarNaturalBC(const mfem::Mesh& mesh, const mfem::Array<int>& attrs,
                  mfem::Coefficient* val)
    : attributes(attrs), value(val), marker(MakeBoundaryMarker(mesh, attributes))
  { }
};

struct VectorEssentialBC
{
  mfem::Array<int> attributes;
  mfem::VectorCoefficient* value = nullptr;
  mfem::Array<int> marker;

  VectorEssentialBC(const mfem::Mesh& mesh, const mfem::Array<int>& attrs,
                    mfem::VectorCoefficient* val)
    : attributes(attrs), value(val), marker(MakeBoundaryMarker(mesh, attributes))
  { }
};

struct VectorNaturalBC
{
  mfem::Array<int> attributes;
  mfem::VectorCoefficient* value = nullptr;
  mfem::Array<int> marker;

  VectorNaturalBC(const mfem::Mesh& mesh, const mfem::Array<int>& attrs,
                  mfem::VectorCoefficient* val)
    : attributes(attrs), value(val), marker(MakeBoundaryMarker(mesh, attributes))
  { }
};

// Convective thermal BC:
//   -n · (k grad T) = h (T - T_inf)
struct ScalarConvectiveBC
{
  mfem::Array<int> attributes;
  mfem::Coefficient* h = nullptr;
  mfem::Coefficient* T_inf = nullptr;
  std::unique_ptr<mfem::ProductCoefficient> h_Tinf;
  mfem::Array<int> marker;

  ScalarConvectiveBC(const mfem::Mesh& mesh,
                    const mfem::Array<int>& attrs,
                    mfem::Coefficient* h_,
                    mfem::Coefficient* T_inf_)
    : attributes(attrs),
      h(h_),
      T_inf(T_inf_),
      h_Tinf(std::make_unique<mfem::ProductCoefficient>(*h_, *T_inf_)),
      marker(MakeBoundaryMarker(mesh, attributes))
  {
  }

  ScalarConvectiveBC(const ScalarConvectiveBC&) = delete;
  ScalarConvectiveBC& operator=(const ScalarConvectiveBC&) = delete;
  ScalarConvectiveBC(ScalarConvectiveBC&&) = default;
  ScalarConvectiveBC& operator=(ScalarConvectiveBC&&) = default;
};
} // namespace gsheet3d