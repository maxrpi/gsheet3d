#pragma once

#include "mfem.hpp"

namespace gsheet3d
{

class MembraneThermalStrainIntegrator : public mfem::LinearFormIntegrator
{
public:
  MembraneThermalStrainIntegrator(mfem::Coefficient& lambda,
                                  mfem::Coefficient& mu,
                                  mfem::Coefficient& alpha,
                                  const mfem::GridFunction& temperature,
                                  double T_ref = 0.0)
    : lambda_(lambda),
      mu_(mu),
      alpha_(alpha),
      temperature_(temperature),
      T_ref_(T_ref)
  {}

  void AssembleRHSElementVect(const mfem::FiniteElement& el,
                              mfem::ElementTransformation& trans,
                              mfem::Vector& elvect) override;

private:
  mfem::Coefficient& lambda_;
  mfem::Coefficient& mu_;
  mfem::Coefficient& alpha_;
  const mfem::GridFunction& temperature_;
  double T_ref_;
};

} // namespace gsheet3d