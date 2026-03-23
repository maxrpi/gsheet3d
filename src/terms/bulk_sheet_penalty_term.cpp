#include "gsheet3d/fields/fields.hpp" 
#include "gsheet3d/terms/bulk_sheet_penalty_term.hpp"

namespace gsheet3d
{

BulkSheetPenaltyTerm::BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                                           mfem::Coefficient& penalty)
  : sheet_(sheet)
  , trace_map_(sheet)
  , penalty_(&penalty)
{
  MFEM_VERIFY(penalty_ != nullptr, "Penalty coefficient pointer is null.");
}

BulkSheetPenaltyTerm::BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                                           double penalty)
  : sheet_(sheet)
  , trace_map_(sheet)
  , owned_penalty_(std::make_unique<mfem::ConstantCoefficient>(penalty))
  , penalty_(owned_penalty_.get())
{
  MFEM_VERIFY(penalty_ != nullptr, "Owned penalty coefficient pointer is null.");
}


BulkSheetPenaltyTerm::BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                                           int bulk_field_idx,
                                           int sheet_field_idx,
                                           mfem::Coefficient& penalty)
  : sheet_(sheet)
  , trace_map_(sheet)
  , bulk_field_idx_(bulk_field_idx)
  , sheet_field_idx_(sheet_field_idx)
  , penalty_(&penalty)
{
  MFEM_VERIFY(penalty_ != nullptr, "Penalty coefficient pointer is null.");
}

BulkSheetPenaltyTerm::BulkSheetPenaltyTerm(const EmbeddedSheet& sheet,
                                           int bulk_field_idx,
                                           int sheet_field_idx,
                                           double penalty)
  : sheet_(sheet)
  , trace_map_(sheet)
  , bulk_field_idx_(bulk_field_idx)
  , sheet_field_idx_(sheet_field_idx)
  , owned_penalty_(std::make_unique<mfem::ConstantCoefficient>(penalty))
  , penalty_(owned_penalty_.get())
{
  MFEM_VERIFY(penalty_ != nullptr, "Owned penalty coefficient pointer is null.");
}


void BulkSheetPenaltyTerm::AssembleLocalVectorMass(const mfem::FiniteElement& fe,
                                                   mfem::ElementTransformation& Tr,
                                                   int vdim,
                                                   mfem::Ordering::Type ordering,
                                                   mfem::DenseMatrix& elmat) const
{
  MFEM_VERIFY(penalty_ != nullptr, "Penalty coefficient is null.");

  const int ndof  = fe.GetDof();
  const int nvdof = ndof * vdim;

  elmat.SetSize(nvdof, nvdof);
  elmat = 0.0;

  mfem::Vector shape(ndof);

  const int int_order = 2 * fe.GetOrder();
  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(fe.GetGeomType(), int_order);

  auto local_index = [ndof, vdim, ordering](int dof, int comp) -> int
  {
    if (ordering == mfem::Ordering::byNODES)
    {
      return dof * vdim + comp;
    }
    else
    {
      return comp * ndof + dof;
    }
  };

  for (int q = 0; q < ir.GetNPoints(); ++q)
  {
    const mfem::IntegrationPoint& ip = ir.IntPoint(q);
    Tr.SetIntPoint(&ip);

    fe.CalcShape(ip, shape);

    const double w = ip.weight * Tr.Weight() * penalty_->Eval(Tr, ip);

    for (int a = 0; a < ndof; ++a)
    {
      for (int b = 0; b < ndof; ++b)
      {
        const double mab = w * shape(a) * shape(b);

        for (int c = 0; c < vdim; ++c)
        {
          const int ia = local_index(a, c);
          const int ib = local_index(b, c);
          elmat(ia, ib) += mab;
        }
      }
    }
  }
}

void BulkSheetPenaltyTerm::Assemble(const mfem::FiniteElementSpace& parent_fes,
                                    const mfem::FiniteElementSpace& sheet_fes,
                                    mfem::SparseMatrix& A_bb,
                                    mfem::SparseMatrix& A_bs,
                                    mfem::SparseMatrix& A_sb,
                                    mfem::SparseMatrix& A_ss) const
{
  MFEM_VERIFY(sheet_.Mesh().GetFrom() == mfem::SubMesh::From::Boundary,
              "BulkSheetPenaltyTerm requires a boundary-created SubMesh.");

  MFEM_VERIFY(parent_fes.GetMesh() == &sheet_.ParentMesh(),
              "parent_fes must live on the EmbeddedSheet parent mesh.");
  MFEM_VERIFY(sheet_fes.GetMesh() == &sheet_.Mesh(),
              "sheet_fes must live on the EmbeddedSheet mesh.");

  MFEM_VERIFY(parent_fes.GetVDim() == sheet_fes.GetVDim(),
              "parent_fes and sheet_fes must have matching vector dimension.");
  MFEM_VERIFY(parent_fes.GetOrdering() == sheet_fes.GetOrdering(),
              "parent_fes and sheet_fes must have matching ordering.");
  MFEM_VERIFY(!parent_fes.IsDGSpace(),
              "BulkSheetPenaltyTerm currently assumes a continuous parent FE space.");

  const int vdim = sheet_fes.GetVDim();
  const mfem::Ordering::Type ordering = sheet_fes.GetOrdering();

  mfem::Array<int> sheet_vdofs;
  mfem::Array<int> parent_vdofs;

  mfem::DenseMatrix elmat;
  mfem::DenseMatrix neg_elmat;

  for (int se = 0; se < sheet_.Mesh().GetNE(); ++se)
  {
    const mfem::FiniteElement& fe = *sheet_fes.GetFE(se);
    auto& sheet_mesh = const_cast<mfem::SubMesh&>(sheet_.Mesh()); // Sorry
    mfem::ElementTransformation& Tr = *sheet_mesh.GetElementTransformation(se);

    sheet_fes.GetElementVDofs(se, sheet_vdofs);
    trace_map_.GetParentVDofsForSheetElement(sheet_fes, parent_fes, se, parent_vdofs);

    MFEM_VERIFY(sheet_vdofs.Size() == parent_vdofs.Size(),
                "Sheet and parent local vdof counts differ.");
    MFEM_VERIFY(sheet_vdofs.Size() == fe.GetDof() * vdim,
                "Unexpected local vector vdof count for sheet element.");

    AssembleLocalVectorMass(fe, Tr, vdim, ordering, elmat);

    neg_elmat = elmat;
    neg_elmat *= -1.0;

    // bulk-bulk:   +M
    A_bb.AddSubMatrix(parent_vdofs, parent_vdofs, elmat);

    // bulk-sheet:  -M
    A_bs.AddSubMatrix(parent_vdofs, sheet_vdofs, neg_elmat);

    // sheet-bulk:  -M
    A_sb.AddSubMatrix(sheet_vdofs, parent_vdofs, neg_elmat);

    // sheet-sheet: +M
    A_ss.AddSubMatrix(sheet_vdofs, sheet_vdofs, elmat);
  }
}


void BulkSheetPenaltyTerm::AssembleBlockSystem(
    const std::vector<VectorField*>& fields,
    std::vector<std::vector<mfem::SparseMatrix*>>& blocks) const
{
  MFEM_VERIFY(bulk_field_idx_ >= 0 &&
              bulk_field_idx_ < static_cast<int>(fields.size()),
              "bulk_field_idx out of range.");

  MFEM_VERIFY(sheet_field_idx_ >= 0 &&
              sheet_field_idx_ < static_cast<int>(fields.size()),
              "sheet_field_idx out of range.");

  MFEM_VERIFY(fields[bulk_field_idx_] != nullptr, "Bulk field pointer is null.");
  MFEM_VERIFY(fields[sheet_field_idx_] != nullptr, "Sheet field pointer is null.");

  MFEM_VERIFY(static_cast<int>(blocks.size()) == static_cast<int>(fields.size()),
              "Block row count does not match field count.");
  MFEM_VERIFY(static_cast<int>(blocks[bulk_field_idx_].size()) == static_cast<int>(fields.size()),
              "Block column count does not match field count.");

  mfem::SparseMatrix* A_bb = blocks[bulk_field_idx_][bulk_field_idx_];
  mfem::SparseMatrix* A_bs = blocks[bulk_field_idx_][sheet_field_idx_];
  mfem::SparseMatrix* A_sb = blocks[sheet_field_idx_][bulk_field_idx_];
  mfem::SparseMatrix* A_ss = blocks[sheet_field_idx_][sheet_field_idx_];

  MFEM_VERIFY(A_bb != nullptr, "Bulk-bulk block is null.");
  MFEM_VERIFY(A_bs != nullptr, "Bulk-sheet block is null.");
  MFEM_VERIFY(A_sb != nullptr, "Sheet-bulk block is null.");
  MFEM_VERIFY(A_ss != nullptr, "Sheet-sheet block is null.");

  const auto& bulk_fes  = fields[bulk_field_idx_]->FESpace();
  const auto& sheet_fes = fields[sheet_field_idx_]->FESpace();

  Assemble(bulk_fes, sheet_fes, *A_bb, *A_bs, *A_sb, *A_ss);
}


} // namespace gsheet3d