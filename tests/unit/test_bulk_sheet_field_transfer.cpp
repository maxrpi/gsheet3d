#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_linear_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/mesh/embedded_sheet.hpp"
#include "gsheet3d/mesh/trace_transfer.hpp"
#include "gsheet3d/utilities/data_utils.hpp"

using namespace gsheet3d;

TEST_CASE("Explicit sheet-vdof map reproduces MFEM parent-to-submesh transfer",
          "[mesh][trace][transfer][vdof][vector]")
{
  const int nx = 4;
  const int ny = 5;
  const int nz = 3;
  const int order = 2;

  mfem::Mesh bulk_mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  VectorField u_bulk("u_bulk", bulk_mesh, order);

  const double E  = 1000.0;
  const double nu = 0.25;

  mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
  mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));

  BulkElasticityTerm elasticity(lambda, mu);

  auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
  {
    u.SetSize(3);
    u(0) = 1.0 + 2.0 * x(0);
    u(1) = -3.0 + 1.0 * x(1);
    u(2) = 4.0 - 1.0 * x(2);
  };

  mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

  auto planes = gsheet3d::find_cartesian_boundary_planes(bulk_mesh, 1.0e-10);
  mfem::Array<int> all_boundaries = gsheet3d::UnionArrays({
      planes.xmin.attrs, planes.xmax.attrs,
      planes.ymin.attrs, planes.ymax.attrs,
      planes.zmin.attrs, planes.zmax.attrs
  });

  VectorEssentialBC dbc_bulk(bulk_mesh, all_boundaries, &u_exact_coeff);

  SteadyLinearVectorProblem bulk_problem(u_bulk);
  bulk_problem.AddTerm(elasticity);
  bulk_problem.AddEssentialBC(dbc_bulk);
  bulk_problem.Assemble();
  bulk_problem.SetRelTol(1e-20);
  bulk_problem.SetMaxIter(2000);
  bulk_problem.Solve();

  const double bulk_err = u_bulk.X().ComputeL2Error(u_exact_coeff);
  INFO("bulk_err = " << bulk_err);
  REQUIRE(bulk_err < 1e-8);

  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, planes.zmax.attrs);
  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  VectorField u_sheet_transfer("u_sheet_transfer", sheet->Mesh(), order);
  VectorField u_sheet_manual("u_sheet_manual", sheet->Mesh(), order);

  TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet_transfer.X());
  UpdateBoundarySubMeshFieldFromParentDofs(*sheet, u_bulk.X(), u_sheet_manual.X());

  mfem::Vector diff(u_sheet_manual.X().Size());
  diff = u_sheet_manual.X();
  diff -= u_sheet_transfer.X();

  const double diff_norm = diff.Norml2();
  INFO("||u_sheet_manual - u_sheet_transfer||_2 = " << diff_norm);

  REQUIRE(diff_norm < 1e-12);

  mfem::VectorFunctionCoefficient u_exact_sheet(3, u_exact);

  const double transfer_err = u_sheet_transfer.X().ComputeL2Error(u_exact_sheet);
  const double manual_err   = u_sheet_manual.X().ComputeL2Error(u_exact_sheet);

  INFO("transfer_err = " << transfer_err);
  INFO("manual_err   = " << manual_err);

  REQUIRE(transfer_err < 1e-8);
  REQUIRE(manual_err   < 1e-8);
}