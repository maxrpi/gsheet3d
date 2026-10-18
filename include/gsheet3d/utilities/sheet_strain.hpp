#pragma once

#include <array>
#include <stdexcept>
#include "mfem.hpp"

namespace gsheet3d
{

// Ambient Cartesian components of the tangential small-strain tensor.
inline std::array<double, 6> EvaluateSheetStrain(
    const mfem::GridFunction& u, int e, mfem::ElementTransformation& trans,
    const mfem::IntegrationPoint& ip)
{
  const auto* fes = u.FESpace();
  if (fes->GetVDim() != 3 || trans.GetSpaceDim() != 3 ||
      fes->GetMesh()->Dimension() != 2)
  {
    throw std::runtime_error("Sheet strain requires a 2D surface in 3D.");
  }

  trans.SetIntPoint(&ip);
  const auto* fe = fes->GetFE(e);
  const int ndof = fe->GetDof();
  mfem::Array<int> vdofs;
  fes->GetElementVDofs(e, vdofs);
  mfem::Vector local;
  u.GetSubVector(vdofs, local);
  mfem::DenseMatrix dshape(ndof, 2);
  fe->CalcDShape(ip, dshape);

  const auto& J = trans.Jacobian();
  mfem::DenseMatrix metric(2);
  metric = 0.0;
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int i = 0; i < 3; ++i)
        metric(a,b) += J(i,a) * J(i,b);
  if (!(metric.Det() > 0.0))
    throw std::runtime_error("Degenerate sheet element.");
  metric.Invert();

  mfem::DenseMatrix tangent(3,2), projection(3), grad(3);
  tangent = 0.0;
  projection = 0.0;
  grad = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b)
        tangent(i,a) += J(i,b) * metric(b,a);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int a = 0; a < 2; ++a)
        projection(i,j) += tangent(i,a) * J(j,a);
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int a = 0; a < 2; ++a)
        for (int k = 0; k < ndof; ++k)
          grad(i,j) += local(i*ndof+k) * dshape(k,a) * tangent(j,a);

  mfem::DenseMatrix strain(3);
  strain = 0.0;
  for (int i = 0; i < 3; ++i)
    for (int j = 0; j < 3; ++j)
      for (int k = 0; k < 3; ++k)
        strain(i,j) += 0.5 * (projection(i,k)*grad(k,j) +
                             projection(j,k)*grad(k,i));
  return {strain(0,0), strain(1,1), strain(2,2),
          strain(0,1), strain(1,2), strain(2,0)};
}

} // namespace gsheet3d
