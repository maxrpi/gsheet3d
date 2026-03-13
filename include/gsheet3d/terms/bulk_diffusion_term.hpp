#pragma once

#include <vector>

#include "mfem.hpp"
#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

namespace gsheet3d
{

struct BulkDiffusionTerm : public ScalarLinearTerm
{
  explicit BulkDiffusionTerm(mfem::Coefficient& conductivity_)
    : conductivity(conductivity_)
  {}

  BulkDiffusionTerm(mfem::Coefficient& conductivity_,
                    const mfem::Array<int>& attributes_)
    : conductivity(conductivity_),
      attributes(attributes_)
  {}

  BulkDiffusionTerm(mfem::Coefficient& conductivity_,
                    mfem::Coefficient& source_,
                    const mfem::Array<int>& attributes_ = {})
    : conductivity(conductivity_),
      source(&source_),
      attributes(attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const
  {
    if (attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(conductivity));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*a.FESpace()->GetMesh(), attributes);
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(conductivity), marker);
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const
  {
    if (source == nullptr)
    {
      return;
    }

    if (attributes.IsEmpty())
    {
      b.AddDomainIntegrator(new mfem::DomainLFIntegrator(*source));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*b.FESpace()->GetMesh(), attributes);
      b.AddDomainIntegrator(new mfem::DomainLFIntegrator(*source), marker);
    }
  }

  mfem::Coefficient& conductivity;
  mfem::Coefficient* source = nullptr;
  mfem::Array<int> attributes;
};

} // namespace gsheet3d