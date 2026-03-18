#pragma once

#include "mfem.hpp"
#include "gsheet3d/terms/linear_term.hpp"

namespace gsheet3d
{

struct BulkVectorMassTerm : public VectorLinearTerm
{
  explicit BulkVectorMassTerm(mfem::Coefficient& coeff_) : coeff(coeff_) {}

  void AddBilinearFormIntegrators(mfem::BilinearForm& a) const override
  {
    a.AddDomainIntegrator(new mfem::VectorMassIntegrator(coeff));
  }

  void AddLinearFormIntegrators(mfem::LinearForm& b) const override
  {
    (void)b;
  }

  mfem::Coefficient& coeff;
};

} // namespace gsheet3d