#pragma once

#include <vector>

namespace mfem
{
class SparseMatrix;
}

namespace gsheet3d
{

struct VectorField;

/**
 * @brief Base class for terms that assemble into one or more global block matrices.
 *
 * This is for couplings that do not fit the simple diagonal VectorLinearTerm
 * or off-diagonal VectorMixedLinearTerm split.
 */
class BlockCouplingTerm
{
public:
  virtual ~BlockCouplingTerm() = default;

  /**
   * @brief Assemble contributions directly into the reduced block matrices.
   *
   * The matrices are the reduced true-DOF block matrices already produced by
   * FormLinearSystem / FormRectangularLinearSystem.
   */
  virtual void AssembleBlockSystem(
      const std::vector<VectorField*>& fields,
      std::vector<std::vector<mfem::SparseMatrix*>>& blocks) const = 0;
};

} // namespace gsheet3d