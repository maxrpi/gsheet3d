#include "gsheet3d/integrators/membrane_elasticity_integrator.hpp"

namespace gsheet3d
{

namespace
{

double Dot3(const mfem::Vector& a, const mfem::Vector& b)
{
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

void Cross3(const mfem::Vector& a, const mfem::Vector& b, mfem::Vector& c)
{
  c.SetSize(3);
  c[0] = a[1] * b[2] - a[2] * b[1];
  c[1] = a[2] * b[0] - a[0] * b[2];
  c[2] = a[0] * b[1] - a[1] * b[0];
}

double Norm3(const mfem::Vector& a)
{
  return std::sqrt(Dot3(a, a));
}

void Normalize3(mfem::Vector& a)
{
  const double n = Norm3(a);
  MFEM_VERIFY(n > 0.0, "Attempted to normalize a zero vector.");
  a /= n;
}

} // namespace

void MembraneElasticityIntegrator::AssembleElementMatrix(const mfem::FiniteElement& el,
                                               mfem::ElementTransformation& trans,
                                               mfem::DenseMatrix& elmat)
{
  const int dim  = el.GetDim();
  const int sdim = trans.GetSpaceDim();
  const int dof  = el.GetDof();

  MFEM_VERIFY(dim == 2, "MembraneElasticityIntegrator requires a 2D element.");
  MFEM_VERIFY(sdim == 3, "MembraneElasticityIntegrator currently requires a 2D surface mesh embedded in 3D space.");

  elmat.SetSize(dof * sdim, dof*sdim);
  elmat = 0.0;

  const mfem::IntegrationRule* ir = IntRule;
  if (!ir)
  {
    const int order = 2 * el.GetOrder() + trans.OrderW();
    ir = &mfem::IntRules.Get(el.GetGeomType(), order);
  }

  mfem::DenseMatrix dshape(dof, dim);

  mfem::Vector a1(3), a2(3);
  mfem::Vector e1(3), e2(3), e3(3); // e1 and e2 are tangent vectors and e3 is the normal vector
  mfem::DenseMatrix G(2), Ginv(2); //metric tensor
  mfem::Vector grad_ref(2), tmp2(2), grad_phys(3);
  mfem::Vector d1(dof), d2(dof);

  for (int q = 0; q < ir->GetNPoints(); ++q)
  {
    const mfem::IntegrationPoint& ip = ir->IntPoint(q);
    trans.SetIntPoint(&ip);

    el.CalcDShape(ip, dshape);

    const mfem::DenseMatrix& J = trans.Jacobian();

    a1[0] = J(0,0); a1[1] = J(1,0); a1[2] = J(2,0);
    a2[0] = J(0,1); a2[1] = J(1,1); a2[2] = J(2,1);

    e1 = a1;
    Normalize3(e1);

    Cross3(a1, a2, e3);
    const double area_scale = Norm3(e3);
    MFEM_VERIFY(area_scale > 0.0,
                "Degenerate surface element encountered in MembraneElasticityIntegrator.");
    e3 /= area_scale;

    Cross3(e3, e1, e2);

    G(0,0) = Dot3(a1, a1);
    G(0,1) = Dot3(a1, a2);
    G(1,0) = G(0,1);
    G(1,1) = Dot3(a2, a2);

    Ginv = G;
    Ginv.Invert();

    for (int i = 0; i < dof; ++i)
    {
      grad_ref[0] = dshape(i,0);
      grad_ref[1] = dshape(i,1);

      Ginv.Mult(grad_ref, tmp2);

      grad_phys[0] = J(0,0) * tmp2[0] + J(0,1) * tmp2[1];
      grad_phys[1] = J(1,0) * tmp2[0] + J(1,1) * tmp2[1];
      grad_phys[2] = J(2,0) * tmp2[0] + J(2,1) * tmp2[1];

      // directional derivatives of the shape function
      d1[i] = Dot3(e1, grad_phys);
      d2[i] = Dot3(e2, grad_phys);
    }

    const double lambda = lambda_.Eval(trans, ip);
    const double mu     = mu_.Eval(trans, ip);
    const double l2m    = lambda + 2.0 * mu;
    const double w      = ip.weight * trans.Weight();

    for (int i = 0; i < dof; ++i)
    {
      mfem::Vector r0i(3), r1i(3), r2i(3);
      for (int a = 0; a < 3; ++a)
      {
        r0i[a] = d1[i] * e1[a];
        r1i[a] = d2[i] * e2[a];
        r2i[a] = d1[i] * e2[a] + d2[i] * e1[a];
      }

      for (int j = 0; j < dof; ++j)
      {
        mfem::Vector r0j(3), r1j(3), r2j(3);
        for (int a = 0; a < 3; ++a)
        {
          r0j[a] = d1[j] * e1[a];
          r1j[a] = d2[j] * e2[a];
          r2j[a] = d1[j] * e2[a] + d2[j] * e1[a];
        }

        for (int a = 0; a < 3; ++a)
        {
          const int ia = i + a * dof;

          for (int b = 0; b < 3; ++b)
          {
            const int jb = j + b * dof;

            const double kij =
                w * ( l2m * r0i[a] * r0j[b]
                    + lambda * r0i[a] * r1j[b]
                    + lambda * r1i[a] * r0j[b]
                    + l2m * r1i[a] * r1j[b]
                    + mu  * r2i[a] * r2j[b] );

            elmat(ia, jb) += kij;
          }
        }
      }
    }
  }
}

} // namespace gsheet3d