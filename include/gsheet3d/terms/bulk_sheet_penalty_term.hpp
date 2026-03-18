#pragma once

#include <memory>

#include "mfem.hpp"

#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/submesh_trace_map.hpp"

namespace gsheet3d
{

class BulkSheetPenaltyTerm
{
public:
  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       mfem::Coefficient& penalty);

  BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                       double penalty);

  // Assemble the penalty coupling contribution
  //
  //   ∫_Γ penalty * (u_b^Γ - u_s) · (v_b^Γ - v_s)
  //
  // into the four monolithic blocks:
  //
  //   [ A_bb  A_bs ]
  //   [ A_sb  A_ss ]
  //
  // where:
  //   - A_bb acts on parent/bulk vdofs
  //   - A_ss acts on sheet vdofs
  //   - A_bs couples bulk rows to sheet cols
  //   - A_sb couples sheet rows to bulk cols
  //
  void Assemble(const mfem::FiniteElementSpace& parent_fes,
                const mfem::FiniteElementSpace& sheet_fes,
                mfem::SparseMatrix& A_bb,
                mfem::SparseMatrix& A_bs,
                mfem::SparseMatrix& A_sb,
                mfem::SparseMatrix& A_ss) const;

private:
  void AssembleLocalVectorMass(const mfem::FiniteElement& fe,
                               mfem::ElementTransformation& Tr,
                               int vdim,
                               mfem::Ordering::Type ordering,
                               mfem::DenseMatrix& elmat) const;

private:
  const EmbeddedSheet& sheet_;
  SubMeshTraceMap trace_map_;

  std::unique_ptr<mfem::ConstantCoefficient> owned_penalty_;
  mfem::Coefficient* penalty_ = nullptr;
};

} // namespace gsheet3d