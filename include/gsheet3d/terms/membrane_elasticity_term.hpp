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
                         const mfem::Array<int>& attributes_)
    : lambda(lambda_),
      mu(mu_),
      attributes(attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    MFEM_VERIFY(a.FESpace() != nullptr, "MembraneElasticityTerm requires a valid FEspace.");
    MFEM_VERIFY(a.FESpace()->GetMesh() != nullptr, "MembraneElasticityTerm requires a valid mesh.");
    MFEM_VERIFY(a.FESpace()->GetMesh()->Dimension() == 2,
                "MembraneElasticityTerm requires a 2D sheet mesh.");
    MFEM_VERIFY(a.FESpace()->GetVDim() == 2 || a.FESpace()->GetVDim() == 3 ,
                "MembraneElasticityTerm currently requires a two or three component displacement field.");

    if (attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new MembraneElasticityIntegrator(lambda, mu));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*a.FESpace()->GetMesh(), attributes);
      a.AddDomainIntegrator(new MembraneElasticityIntegrator(lambda, mu), marker);
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    (void) b; // shutup
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Array<int> attributes;
};

} // namespace gsheet3d