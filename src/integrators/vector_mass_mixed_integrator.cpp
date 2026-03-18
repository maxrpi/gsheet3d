#include "gsheet3d/integrators/vector_mass_mixed_integrator.hpp"

namespace gsheet3d
{

void VectorMassMixedIntegrator::AssembleElementMatrix2(
    const mfem::FiniteElement &trial_fe,
    const mfem::FiniteElement &test_fe,
    mfem::ElementTransformation &T,
    mfem::DenseMatrix &elmat)
{
  const int dim = T.GetSpaceDim();
  const int trial_dof = trial_fe.GetDof();
  const int test_dof  = test_fe.GetDof();

  elmat.SetSize(test_dof * dim, trial_dof * dim);
  elmat = 0.0;

  const mfem::IntegrationRule *ir =
      &mfem::IntRules.Get(trial_fe.GetGeomType(),
                          trial_fe.GetOrder() + test_fe.GetOrder() + T.OrderW());

  mfem::Vector trial_shape(trial_dof);
  mfem::Vector test_shape(test_dof);

  for (int p = 0; p < ir->GetNPoints(); ++p)
  {
    const mfem::IntegrationPoint &ip = ir->IntPoint(p);
    T.SetIntPoint(&ip);

    trial_fe.CalcShape(ip, trial_shape);
    test_fe.CalcShape(ip, test_shape);

    const double w = ip.weight * T.Weight() * coeff_.Eval(T, ip);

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