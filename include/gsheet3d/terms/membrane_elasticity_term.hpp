#pragma once

#include "mfem.hpp"

#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"
#include "gsheet3d/integrators/membrane_elasticity_integrator.hpp"

namespace gsheet3d
{

struct MembraneElasticityTerm : public VectorLinearTerm
{
  MembraneElasticityTerm(mfem::Coefficient& lambda_,
                         mfem::Coefficient& mu_)
    : lambda(lambda_),
      mu(mu_)
  {}

  MembraneElasticityTerm(mfem::Coefficient& lambda_,
                         mfem::Coefficient& mu_,
                         const mfem::Array<int>& domain_attributes_)
    : lambda(lambda_),
      mu(mu_),
      domain_attributes(domain_attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    MFEM_VERIFY(a.FESpace() != nullptr, "MembraneElasticityTerm requires a valid FEspace.");
    MFEM_VERIFY(a.FESpace()->GetMesh() != nullptr, "MembraneElasticityTerm requires a valid mesh.");
    MFEM_VERIFY(a.FESpace()->GetMesh()->Dimension() == 2,
                "MembraneElasticityTerm requires a 2D sheet mesh.");
    MFEM_VERIFY(a.FESpace()->GetVDim() == 2 || a.FESpace()->GetVDim() == 3 ,
                "MembraneElasticityTerm currently requires a two or three component displacement field.");

    if (domain_attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new MembraneElasticityIntegrator(lambda, mu));
    }
    else
    {
      a.AddDomainIntegrator(new MembraneElasticityIntegrator(lambda, mu),DomainMarker(*a.FESpace()->GetMesh(), domain_attributes));
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    (void) b; // shutup
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Array<int> domain_attributes;
};

} // namespace gsheet3d