#pragma once

#include "mfem.hpp"
#include "gsheet3d/terms/vector_mixed_linear_term.hpp"
#include "gsheet3d/integrators/vector_mass_mixed_integrator.hpp"

namespace gsheet3d
{

struct BulkVectorMassMixedTerm : public VectorMixedLinearTerm
{
  explicit BulkVectorMassMixedTerm(mfem::Coefficient& coeff_) : coeff(coeff_) {}

  void AddMixedBilinearFormIntegrators(mfem::MixedBilinearForm& a) const override
  {
    a.AddDomainIntegrator(new VectorMassMixedIntegrator(coeff));
  }

  mfem::Coefficient& coeff;
};

} // namespace gsheet3d