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
                        const mfem::Array<int>& attributes_)
    : lambda(lambda_),
      mu(mu_),
      alpha(alpha_),
      temperature(temperature_),
      T_ref(T_ref_),
      attributes(attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    (void)a;
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    if (attributes.IsEmpty())
    {
      b.AddDomainIntegrator(
          new ThermalStrainLFIntegrator(lambda, mu, alpha, temperature.X(), T_ref));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*b.FESpace()->GetMesh(), attributes);
      b.AddDomainIntegrator(
          new ThermalStrainLFIntegrator(lambda, mu, alpha, temperature.X(), T_ref),
          marker);
    }
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Coefficient& alpha;
  const ScalarField& temperature;
  double T_ref;
  mfem::Array<int> attributes;
};

} // namespace gsheet3d