#pragma once

#include "mfem.hpp"
#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

class ThermalStrainLFIntegrator : public mfem::LinearFormIntegrator
{
public:
  ThermalStrainLFIntegrator(mfem::Coefficient& lambda,
                            mfem::Coefficient& mu,
                            mfem::Coefficient& alpha,
                            const mfem::GridFunction& temperature,
                            double T_ref);

  void AssembleRHSElementVect(const mfem::FiniteElement& el,
                              mfem::ElementTransformation& Tr,
                              mfem::Vector& elvect) override;

private:
  mfem::Coefficient& lambda_;
  mfem::Coefficient& mu_;
  mfem::Coefficient& alpha_;
  const mfem::GridFunction& T_;
  double T_ref_;
};

struct BulkThermalStrainTerm : public VectorLinearTerm
{
  BulkThermalStrainTerm(mfem::Coefficient& lambda_,
                        mfem::Coefficient& mu_,
                        mfem::Coefficient& alpha_,
                        const ScalarField& temperature_,
                        double T_ref_)
    : lambda(lambda_),
      mu(mu_),
      alpha(alpha_),
      temperature(temperature_),
      T_ref(T_ref_)
  {}

  BulkThermalStrainTerm(mfem::Coefficient& lambda_,
                        mfem::Coefficient& mu_,
                        mfem::Coefficient& alpha_,
                        const ScalarField& temperature_,
                        double T_ref_,
                        const mfem::Array<int>& domain_attributes_)
    : lambda(lambda_),
      mu(mu_),
      alpha(alpha_),
      temperature(temperature_),
      T_ref(T_ref_),
      domain_attributes(domain_attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    (void)a;
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    if (domain_attributes.IsEmpty())
    {
      b.AddDomainIntegrator(
          new ThermalStrainLFIntegrator(lambda, mu, alpha, temperature.X(), T_ref));
    }
    else
    {
      b.AddDomainIntegrator(
          new ThermalStrainLFIntegrator(lambda, mu, alpha, temperature.X(), T_ref),
          DomainMarker(*b.FESpace()->GetMesh(), domain_attributes));
    }
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Coefficient& alpha;
  const ScalarField& temperature;
  double T_ref;
  mfem::Array<int> domain_attributes;
};

} // namespace gsheet3d