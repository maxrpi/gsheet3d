#pragma once

#include "mfem.hpp"

#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{

class BulkTraceMassIntegrator : public mfem::BilinearFormIntegrator
{
public:
  BulkTraceMassIntegrator(mfem::Coefficient& coeff,
                          const SubMeshTraceMap& trace_map);

  void AssembleElementMatrix(const mfem::FiniteElement& fe,
                             mfem::ElementTransformation& trans,
                             mfem::DenseMatrix& elmat) override;

private:
  mfem::Coefficient& coeff_;
  const SubMeshTraceMap& trace_map_;
};

} // namespace gsheet3d