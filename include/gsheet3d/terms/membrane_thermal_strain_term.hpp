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
    MFEM_VERIFY(b.FESpace() != nullptr,
                "MembraneThermalStrainTerm requires a valid FESpace.");
    MFEM_VERIFY(b.FESpace()->GetMesh() != nullptr,
                "MembraneThermalStrainTerm requires a valid mesh.");
    MFEM_VERIFY(b.FESpace()->GetMesh()->Dimension() == 2,
                "MembraneThermalStrainTerm requires a 2D sheet mesh.");
    MFEM_VERIFY(b.FESpace()->GetVDim() == 3,
                "MembraneThermalStrainTerm currently requires a 3-component displacement field.");

    if (attributes.IsEmpty())
    {
      b.AddDomainIntegrator(
          new MembraneThermalStrainIntegrator(lambda, mu, alpha, temperature, T_ref));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*b.FESpace()->GetMesh(), attributes);
      b.AddDomainIntegrator(
          new MembraneThermalStrainIntegrator(lambda, mu, alpha, temperature, T_ref),
          marker);
    }
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Coefficient& alpha;
  const mfem::GridFunction& temperature;
  double T_ref;
  mfem::Array<int> attributes;
};
} // namespace gsheet3d