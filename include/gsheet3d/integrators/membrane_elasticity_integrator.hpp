#pragma once

#include "mfem.hpp"

namespace gsheet3d
{

class MembraneElasticityIntegrator : public mfem::BilinearFormIntegrator
{
public:
  MembraneElasticityIntegrator(mfem::Coefficient& lambda,
                     mfem::Coefficient& mu)
    : lambda_(lambda),
      mu_(mu)
  {}

  void AssembleElementMatrix(const mfem::FiniteElement& el,
                             mfem::ElementTransformation& trans,
                             mfem::DenseMatrix& elmat) override;

private:
  mfem::Coefficient& lambda_;
  mfem::Coefficient& mu_;
};

} // namespace gsheet3d