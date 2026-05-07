#pragma once

#include "mfem.hpp"
#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

struct SurfaceDiffusionTerm : public ScalarLinearTerm
{
  SurfaceDiffusionTerm(mfem::Coefficient& kappa_)
    : kappa(kappa_)
  {}

  SurfaceDiffusionTerm(mfem::Coefficient& kappa_,
                       const mfem::Array<int>& domain_attributes_)
    : kappa(kappa_),
      domain_attributes(domain_attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const
  {
    if (domain_attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(kappa));
    }
    else
    {
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(kappa),DomainMarker(*a.FESpace()->GetMesh(), domain_attributes));
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const
  {
    (void)b;
  }

  mfem::Coefficient& kappa;
  mfem::Array<int> domain_attributes;
};

} // namespace gsheet3d