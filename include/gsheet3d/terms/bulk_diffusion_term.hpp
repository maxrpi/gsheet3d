#pragma once

#include "mfem.hpp"

#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d
{

struct BulkDiffusionTerm : public ScalarLinearTerm
{
  explicit BulkDiffusionTerm(mfem::Coefficient& conductivity_)
    : conductivity(conductivity_)
  {}

  BulkDiffusionTerm(mfem::Coefficient& conductivity_,
                    const mfem::Array<int>& domain_attributes_)
    : conductivity(conductivity_),
      domain_attributes(domain_attributes_)
  {}

  BulkDiffusionTerm(mfem::Coefficient& conductivity_,
                    mfem::Coefficient& source_,
                    const mfem::Array<int>& domain_attributes_ = {})
    : conductivity(conductivity_),
      source(&source_),
      domain_attributes(domain_attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    if (domain_attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::DiffusionIntegrator(conductivity));
    }
    else
    {
      a.AddDomainIntegrator(
          new mfem::DiffusionIntegrator(conductivity),
          DomainMarker(*a.FESpace()->GetMesh(), domain_attributes));
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    if (source == nullptr)
    {
      return;
    }

    if (domain_attributes.IsEmpty())
    {
      b.AddDomainIntegrator(new mfem::DomainLFIntegrator(*source));
    }
    else
    {
      b.AddDomainIntegrator(
          new mfem::DomainLFIntegrator(*source),
          DomainMarker(*b.FESpace()->GetMesh(), domain_attributes));
    }
  }

  mfem::Coefficient& conductivity;
  mfem::Coefficient* source = nullptr;

  // Domain attribute subset where this term applies
  mfem::Array<int> domain_attributes;
};

} // namespace gsheet3d