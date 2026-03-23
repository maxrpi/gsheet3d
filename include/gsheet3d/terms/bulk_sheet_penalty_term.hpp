#pragma once

#include <memory>

#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/submesh_trace_map.hpp"
#include "gsheet3d/terms/block_coupling_term.hpp"

namespace mfem
{
class Coefficient;
class ConstantCoefficient;
class FiniteElement;
class ElementTransformation;
class FiniteElementSpace;
class DenseMatrix;
class SparseMatrix;
}

namespace gsheet3d
{

class BulkSheetPenaltyTerm : public BlockCouplingTerm
{
public:
  // Standalone constructors for direct assembly / tests
  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       mfem::Coefficient& penalty);

  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       double penalty);

  // Indexed constructors for SteadyBlockVectorProblem use
  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       int bulk_field_idx,
                       int sheet_field_idx,
                       mfem::Coefficient& penalty);

  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       int bulk_field_idx,
                       int sheet_field_idx,
                       double penalty);

  // Low-level assembly (standalone / test use)
  void Assemble(const mfem::FiniteElementSpace& parent_fes,
                const mfem::FiniteElementSpace& sheet_fes,
                mfem::SparseMatrix& A_bb,
                mfem::SparseMatrix& A_bs,
                mfem::SparseMatrix& A_sb,
                mfem::SparseMatrix& A_ss) const;

  // Block-problem assembly (SteadyBlockVectorProblem)
  void AssembleBlockSystem(
      const std::vector<VectorField*>& fields,
      std::vector<std::vector<mfem::SparseMatrix*>>& blocks) const override;

private:
  void AssembleLocalVectorMass(const mfem::FiniteElement& fe,
                               mfem::ElementTransformation& Tr,
                               int vdim,
                               mfem::Ordering::Type ordering,
                               mfem::DenseMatrix& elmat) const;

  const EmbeddedSheet& sheet_;
  SubMeshTraceMap trace_map_;

  int bulk_field_idx_  = -1;
  int sheet_field_idx_ = -1;

  std::unique_ptr<mfem::ConstantCoefficient> owned_penalty_;
  mfem::Coefficient* penalty_ = nullptr;
};

} // namespace gsheet3d