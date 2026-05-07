#pragma once

#include "mfem.hpp"

#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"
#include "gsheet3d/integrators/membrane_thermal_strain_integrator.hpp"

namespace gsheet3d
{

struct MembraneThermalStrainTerm : public VectorLinearTerm
{
  MembraneThermalStrainTerm(mfem::Coefficient& lambda_,
                            mfem::Coefficient& mu_,
                            mfem::Coefficient& alpha_,
                            const mfem::GridFunction& temperature_,
                            double T_ref_ = 0.0)
    : lambda(lambda_),
      mu(mu_),
      alpha(alpha_),
      temperature(temperature_),
      T_ref(T_ref_)
  {}

  MembraneThermalStrainTerm(mfem::Coefficient& lambda_,
                            mfem::Coefficient& mu_,
                            mfem::Coefficient& alpha_,
                            const mfem::GridFunction& temperature_,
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
    MFEM_VERIFY(b.FESpace() != nullptr,
                "MembraneThermalStrainTerm requires a valid FESpace.");
    MFEM_VERIFY(b.FESpace()->GetMesh() != nullptr,
                "MembraneThermalStrainTerm requires a valid mesh.");
    MFEM_VERIFY(b.FESpace()->GetMesh()->Dimension() == 2,
                "MembraneThermalStrainTerm requires a 2D sheet mesh.");
    MFEM_VERIFY(b.FESpace()->GetVDim() == 3,
                "MembraneThermalStrainTerm currently requires a 3-component displacement field.");

    if (domain_attributes.IsEmpty())
    {
      b.AddDomainIntegrator(
          new MembraneThermalStrainIntegrator(lambda, mu, alpha, temperature, T_ref));
    }
    else
    {
      b.AddDomainIntegrator(
          new MembraneThermalStrainIntegrator(lambda, mu, alpha, temperature, T_ref),
          DomainMarker(*b.FESpace()->GetMesh(), domain_attributes));
    }
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Coefficient& alpha;
  const mfem::GridFunction& temperature;
  double T_ref;
  mfem::Array<int> domain_attributes;
};
} // namespace gsheet3d