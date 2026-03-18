#include "gsheet3d/integrators/bulk_sheet_trace_mass_mixed_integrator.hpp"

namespace gsheet3d
{

BulkSheetTraceMassMixedIntegrator::BulkSheetTraceMassMixedIntegrator(
    const mfem::Coefficient& coeff,
    const SubMeshTraceMap& trace_map)
  : coeff_(coeff), trace_map_(trace_map)
{
}

void BulkSheetTraceMassMixedIntegrator::AssembleElementMatrix2(
    const mfem::FiniteElement& trial_fe,
    const mfem::FiniteElement& test_fe,
    mfem::ElementTransformation& test_trans,
    mfem::DenseMatrix& elmat)
{
  const int sheet_elem_id = test_trans.ElementNo;
  MFEM_VERIFY(sheet_elem_id >= 0 && sheet_elem_id < trace_map_.NumSheetElements(),
              "Invalid sheet element id.");

  const int parent_bdr_elem_id =
      trace_map_.SheetElementToParentBoundaryElement(sheet_elem_id);

  mfem::ElementTransformation* parent_trans =
      trace_map_.ParentMesh().GetBdrElementTransformation(parent_bdr_elem_id);

  MFEM_VERIFY(parent_trans != nullptr, "Parent boundary transformation is null.");

  const int dim = trace_map_.ParentMesh().SpaceDimension();
  const int trial_dof = trial_fe.GetDof();
  const int test_dof  = test_fe.GetDof();

  elmat.SetSize(test_dof * dim, trial_dof * dim);
  elmat = 0.0;

  const mfem::IntegrationRule* ir =
      &mfem::IntRules.Get(test_fe.GetGeomType(),
                          trial_fe.GetOrder() + test_fe.GetOrder() + parent_trans->OrderW());

  mfem::Vector trial_shape(trial_dof);
  mfem::Vector test_shape(test_dof);

  for (int p = 0; p < ir->GetNPoints(); ++p)
  {
    const mfem::IntegrationPoint& ip = ir->IntPoint(p);

    test_trans.SetIntPoint(&ip);
    parent_trans->SetIntPoint(&ip);

    test_fe.CalcShape(ip, test_shape);
    trial_fe.CalcShape(ip, trial_shape);

    const double w = ip.weight * parent_trans->Weight() * coeff_.Eval(*parent_trans, ip);

    for (int i = 0; i < test_dof; ++i)
    {
      for (int j = 0; j < trial_dof; ++j)
      {
        const double s = w * test_shape(i) * trial_shape(j);
        for (int d = 0; d < dim; ++d)
        {
          elmat(i + d * test_dof, j + d * trial_dof) += s;
        }
      }
    }
  }
}

} // namespace gsheet3d