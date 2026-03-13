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
                       const mfem::Array<int>& attributes_)
    : kappa(kappa_),
      attributes(attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const
  {
    if (attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(kappa));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*a.FESpace()->GetMesh(), attributes);
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(kappa), marker);
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const
  {
    (void)b;
  }

  mfem::Coefficient& kappa;
  mfem::Array<int> attributes;
};

} // namespace gsheet3d