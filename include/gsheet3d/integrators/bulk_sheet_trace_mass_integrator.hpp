#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{

enum class TraceCouplingDirection
{
  BulkTrial_SheetTest, // rows = sheet test, cols = bulk trial
  SheetTrial_BulkTest  // rows = bulk test,  cols = sheet trial
};

class BulkSheetTraceMassMixedIntegrator : public mfem::BilinearFormIntegrator
{
public:
  BulkSheetTraceMassMixedIntegrator(const mfem::Coefficient& coeff,
                                    const SubMeshTraceMap& trace_map,
                                    TraceCouplingDirection direction);

  void AssembleElementMatrix2(const mfem::FiniteElement& trial_fe,
                              const mfem::FiniteElement& test_fe,
                              mfem::ElementTransformation& Ttrial,
                              mfem::DenseMatrix& elmat) override;

private:
  const mfem::Coefficient& coeff_;
  const SubMeshTraceMap& trace_map_;
  TraceCouplingDirection direction_;
};

} // namespace gsheet3d