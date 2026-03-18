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

TEST_CASE("Bulk affine displacement transfers exactly to boundary sheet",
          "[mesh][trace][transfer][vector]")
{
  const int nx = 4;
  const int ny = 5;
  const int nz = 3;

  mfem::Mesh bulk_mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  const int order = 2;

  // --------------------------------------------------
  // bulk field + solve
  // --------------------------------------------------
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

  // --------------------------------------------------
  // sheet extraction
  // --------------------------------------------------
  auto sheet = gsheet3d::MakeBoundaryEmbeddedSheet(bulk_mesh, planes.zmax.attrs);
  REQUIRE(sheet);
  REQUIRE(sheet->Mesh().Dimension() == 2);

  VectorField u_sheet("u_sheet", sheet->Mesh(), order);

  // --------------------------------------------------
  // transfer bulk -> sheet
  // --------------------------------------------------
  gsheet3d::TransferParentToBoundarySubMesh(*sheet, u_bulk.X(), u_sheet.X());

  // --------------------------------------------------
  // exact restriction check on the sheet
  // --------------------------------------------------
  mfem::VectorFunctionCoefficient u_exact_sheet(3, u_exact);

  const double sheet_err = u_sheet.X().ComputeL2Error(u_exact_sheet);
  INFO("sheet_err = " << sheet_err);

  REQUIRE(sheet_err < 1e-8);
}


TEST_CASE("Bulk affine displacement updates exactly to boundary sheet by mapped DOF copy",
          "[mesh][trace][transfer][vector][mapped_dofs]")
{
  const int nx = 4;
  const int ny = 5;
  const int nz = 3;

  mfem::Mesh bulk_mesh = mfem::Mesh::MakeCartesian3D(
      nx, ny, nz,
      mfem::Element::HEXAHEDRON,
      1.0, 1.0, 1.0);

  const int order = 2;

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

  VectorField u_trace("u_trace", sheet->Mesh(), order);

  UpdateBoundarySubMeshFieldFromParentDofs(*sheet, u_bulk.X(), u_trace.X());

  mfem::VectorFunctionCoefficient u_exact_sheet(3, u_exact);

  const double trace_err = u_trace.X().ComputeL2Error(u_exact_sheet);
  INFO("trace_err = " << trace_err);

  REQUIRE(trace_err < 1e-8);
}