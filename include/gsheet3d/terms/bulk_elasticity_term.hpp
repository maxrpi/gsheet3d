#pragma once

#include "mfem.hpp"
#include "gsheet3d/terms/linear_term.hpp"
#include "gsheet3d/bc/marker_utils.hpp"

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
                     const mfem::Array<int>& attributes_)
    : lambda(lambda_),
      mu(mu_),
      attributes(attributes_)
  {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const
  {
    if (attributes.IsEmpty())
    {
      a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
    }
    else
    {
      mfem::Array<int> marker =
          MakeDomainMarker(*a.FESpace()->GetMesh(), attributes);
      a.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu), marker);
    }
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const
  {
    (void)b;
  }

  mfem::Coefficient& lambda;
  mfem::Coefficient& mu;
  mfem::Array<int> attributes;
};

} // namespace gsheet3d