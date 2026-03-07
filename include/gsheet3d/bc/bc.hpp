#pragma once

#include <vector>

#include "mfem.hpp"

namespace gsheet3d
{

struct ScalarEssentialBC
{
  std::vector<int> attributes;
  mfem::Coefficient* value = nullptr;
};

struct VectorEssentialBC
{
  std::vector<int> attributes;
  mfem::VectorCoefficient* value = nullptr;
};

struct ScalarNaturalBC
{
  std::vector<int> attributes;
  mfem::Coefficient* value = nullptr;
};

struct VectorNaturalBC
{
  std::vector<int> attributes;
  mfem::VectorCoefficient* value = nullptr;
};

//   n · (k grad u) + alpha u = g
// alpha multiplies the unknown on the boundary
// value is the prescribed boundary-side source term
struct ScalarRobinBC
{
  std::vector<int> attributes;
  mfem::Coefficient* alpha = nullptr;
  mfem::Coefficient* value = nullptr;
};

// Robin for vector problems, written componentwise in the simplest form
//   (flux-like term) + alpha u = g
//
// This assumes a scalar alpha applied identically to each component.
struct VectorRobinBC
{
  std::vector<int> attributes;
  mfem::Coefficient* alpha = nullptr;
  mfem::VectorCoefficient* value = nullptr;
};

} // namespace gsheet3d