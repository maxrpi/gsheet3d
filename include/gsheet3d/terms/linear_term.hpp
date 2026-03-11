#pragma once

#include "mfem.hpp"

namespace gsheet3d
{
struct LinearTerm
{
  virtual ~LinearTerm() = default;
  virtual void AddBilinearFormIntegrators(mfem::BilinearForm& a) const = 0;
  virtual void AddLinearFormIntegrators(mfem::LinearForm& b) const = 0;
};
} // namespace gsheet3d