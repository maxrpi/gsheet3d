#pragma once

#include "mfem.hpp"

namespace gsheet3d
{

struct VectorMixedLinearTerm
{
  virtual ~VectorMixedLinearTerm() = default;

  // Contributes to a mixed bilinear form with:
  //   trial space = source field
  //   test  space = destination field
  virtual void AddMixedBilinearFormIntegrators(mfem::MixedBilinearForm& a) const = 0;
};

} // namespace gsheet3d