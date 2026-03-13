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

struct ScalarLinearTerm : public LinearTerm
{
  virtual ~ScalarLinearTerm() = default;
};

struct VectorLinearTerm : public LinearTerm
{
  virtual ~VectorLinearTerm() = default;
};


} // namespace gsheet3d