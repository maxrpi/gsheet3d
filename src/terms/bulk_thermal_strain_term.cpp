#include "gsheet3d/terms/bulk_thermal_strain_term.hpp"

namespace gsheet3d
{

ThermalStrainLFIntegrator::ThermalStrainLFIntegrator(
    mfem::Coefficient& lambda,
    mfem::Coefficient& mu,
    mfem::Coefficient& alpha,
    const mfem::GridFunction& temperature,
    double T_ref)
  : lambda_(lambda),
    mu_(mu),
    alpha_(alpha),
    T_(temperature),
    T_ref_(T_ref)
{
}

void ThermalStrainLFIntegrator::AssembleRHSElementVect(
    const mfem::FiniteElement& el,
    mfem::ElementTransformation& Tr,
    mfem::Vector& elvect)
{
  const int dof = el.GetDof();
  const int dim = el.GetDim();

  elvect.SetSize(dof * dim);
  elvect = 0.0;

  const mfem::IntegrationRule* ir =
      IntRule ? IntRule : &mfem::IntRules.Get(el.GetGeomType(), 2 * el.GetOrder());

  mfem::Vector shape(dof);
  mfem::DenseMatrix dshape(dof, dim);

  for (int q = 0; q < ir->GetNPoints(); ++q)
  {
    const mfem::IntegrationPoint& ip = ir->IntPoint(q);
    Tr.SetIntPoint(&ip);

    el.CalcPhysDShape(Tr, dshape);

    const double lam   = lambda_.Eval(Tr, ip);
    const double mu    = mu_.Eval(Tr, ip);
    const double a     = alpha_.Eval(Tr, ip);
    const double Tval  = T_.GetValue(Tr, ip);
    const double theta = Tval - T_ref_;

    const double beta = (3.0 * lam + 2.0 * mu) * a * theta;
    const double w = ip.weight * Tr.Weight();

    for (int i = 0; i < dof; ++i)
    {
      for (int d = 0; d < dim; ++d)
      {
        elvect(i + d * dof) += w * beta * dshape(i, d);
      }
    }
  }
}

} // namespace gsheet3d