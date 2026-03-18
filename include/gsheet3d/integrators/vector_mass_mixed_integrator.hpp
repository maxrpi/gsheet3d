#pragma once

#include "mfem.hpp"

namespace gsheet3d
{

class VectorMassMixedIntegrator : public mfem::BilinearFormIntegrator
{
public:
  explicit VectorMassMixedIntegrator(mfem::Coefficient& coeff)
    : coeff_(coeff) {}

  void AssembleElementMatrix2(const mfem::FiniteElement &trial_fe,
                              const mfem::FiniteElement &test_fe,
                              mfem::ElementTransformation &T,
                              mfem::DenseMatrix &elmat) override;

private:
  mfem::Coefficient& coeff_;
};

} // namespace gsheet3d