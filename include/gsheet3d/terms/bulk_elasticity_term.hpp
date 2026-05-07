#pragma once

#include "mfem.hpp"

#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d
{

struct BulkElasticityTerm : public VectorLinearTerm
{
  BulkElasticityTerm(mfem::Coefficient& lambda_,
                     mfem::Coefficient& mu_)
    : lambda(lambda_),
      mu(mu_)
  {}

  BulkElasticityTerm(mfem::Coefficient& lambda_,
                     mfem::Coefficient& mu_,
                     const mfem::Array<int>& domain_attributes_)
    : lambda(lambda_),
      mu(mu_),
      domain_attributes(domain_attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    if (domain_attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
    }
    else
    {
      a.AddDomainIntegrator(
          new mfem::ElasticityIntegrator(lambda, mu),
          DomainMarker(*a.FESpace()->GetMesh(), domain_attributes));
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    (void)b;
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;

  // Attribute subset where this term applies, e.g. [1] for SiO2.
  mfem::Array<int> domain_attributes;
};

} // namespace gsheet3d