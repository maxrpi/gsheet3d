#include "gsheet3d/integrators/bulk_trace_mass_integrator.hpp"

namespace gsheet3d
{

BulkTraceMassIntegrator::BulkTraceMassIntegrator(
    mfem::Coefficient& coeff,
    const SubMeshTraceMap& trace_map)
  : coeff_(coeff)
  , trace_map_(trace_map)
{
}

void BulkTraceMassIntegrator::AssembleElementMatrix(
    const mfem::FiniteElement& fe,
    mfem::ElementTransformation& trans,
    mfem::DenseMatrix& elmat)
{
  const int sheet_elem_id = trans.ElementNo;
  MFEM_VERIFY(sheet_elem_id >= 0 && sheet_elem_id < trace_map_.NumSheetElements(),
              "Invalid sheet element id.");

  const int parent_bdr_elem_id =
      trace_map_.SheetElementToParentBoundaryElement(sheet_elem_id);

  mfem::ElementTransformation* parent_trans =
      trace_map_.GetParentBdrElementTransformation(parent_bdr_elem_id);

  MFEM_VERIFY(parent_trans != nullptr, "Parent boundary transformation is null.");

  const int dim = trace_map_.ParentMesh().SpaceDimension();
  const int dof = fe.GetDof();

  elmat.SetSize(dim * dof, dim * dof);
  elmat = 0.0;

  const mfem::IntegrationRule& ir =
      mfem::IntRules.Get(fe.GetGeomType(),
                         2 * fe.GetOrder() + parent_trans->OrderW());

  mfem::Vector shape(dof);

  for (int p = 0; p < ir.GetNPoints(); ++p)
  {
    const mfem::IntegrationPoint& ip = ir.IntPoint(p);

    trans.SetIntPoint(&ip);
    parent_trans->SetIntPoint(&ip);

    fe.CalcShape(ip, shape);

    const double w = ip.weight * parent_trans->Weight() * coeff_.Eval(*parent_trans, ip);

    for (int i = 0; i < dof; ++i)
    {
      for (int j = 0; j < dof; ++j)
      {
        const double s = w * shape(i) * shape(j);
        for (int d = 0; d < dim; ++d)
        {
          elmat(i + d * dof, j + d * dof) += s;
        }
      }
    }
  }
}

} // namespace gsheet3d