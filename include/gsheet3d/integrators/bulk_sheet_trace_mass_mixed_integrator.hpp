#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{
class BulkSheetTraceMassMixedIntegrator : public mfem::BilinearFormIntegrator
{
public:
  BulkSheetTraceMassMixedIntegrator(mfem::Coefficient& coeff,
                                    const SubMeshTraceMap& trace_map);

  void AssembleElementMatrix2(const mfem::FiniteElement& trial_fe,
                              const mfem::FiniteElement& test_fe,
                              mfem::ElementTransformation& Ttrial,
                              mfem::DenseMatrix& elmat) override;

private:
  mfem::Coefficient& coeff_;
  const SubMeshTraceMap& trace_map_;
};


} // namespace gsheet3d