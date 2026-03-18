#include <catch2/catch_test_macros.hpp>

#include "mfem.hpp"

#include "gsheet3d/fields/fields.hpp"
#include "gsheet3d/problems/steady_block_vector_problem.hpp"
#include "gsheet3d/terms/bulk_elasticity_term.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"
#include "gsheet3d/bc/bc.hpp"
#include "gsheet3d/utilities/data_utils.hpp"

using namespace gsheet3d;

TEST_CASE("SteadyBlockVectorProblem solves two independent vector fields", "[block][vector]")
{
    // -----------------------------
    // mesh
    // -----------------------------

    const int nx = 4;
    const int ny = 3;
    const int nz = 3;

    mfem::Mesh mesh = mfem::Mesh::MakeCartesian3D(
        nx, ny, nz,
        mfem::Element::HEXAHEDRON,
        1.0, 1.0, 1.0);

    const int order = 2;

    mfem::H1_FECollection fec(order, mesh.Dimension());
    mfem::FiniteElementSpace fes(&mesh, &fec, 3);

    // -----------------------------
    // fields
    // -----------------------------

    VectorField u1("u1", mesh, order);
    VectorField u2("u2", mesh, order);

    // -----------------------------
    // material
    // -----------------------------

    const double E = 1000.0;
    const double nu = 0.25;

    mfem::ConstantCoefficient lambda(E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)));
    mfem::ConstantCoefficient mu(E / (2.0 * (1.0 + nu)));

    BulkElasticityTerm elasticity(lambda, mu);

    // -----------------------------
    // problem
    // -----------------------------

    SteadyBlockVectorProblem problem({&u1, &u2});

    problem.AddTerm(0, elasticity);
    problem.AddTerm(1, elasticity);

    // -----------------------------
    // affine manufactured solution
    // -----------------------------

    auto u_exact = [](const mfem::Vector& x, mfem::Vector& u)
    {
        u.SetSize(3);

        u(0) = 1.0 + 2.0 * x(0);
        u(1) = -3.0 + 1.0 * x(1);
        u(2) = 4.0 - 1.0 * x(2);
    };

    mfem::VectorFunctionCoefficient u_exact_coeff(3, u_exact);

    // Dirichlet on all boundaries
    auto planes = gsheet3d::find_cartesian_boundary_planes(mesh, 1.0e-10);
    mfem::Array<int> all_boundaries = gsheet3d::UnionArrays(
      {
        planes.xmin.attrs, planes.xmax.attrs,
        planes.ymin.attrs, planes.ymax.attrs,
        planes.zmin.attrs, planes.zmax.attrs
      }
    );

    gsheet3d::VectorEssentialBC dbc(mesh, all_boundaries, &u_exact_coeff);
    problem.AddEssentialBC(0, dbc);
    problem.AddEssentialBC(1, dbc);

    // -----------------------------
    // solve
    // -----------------------------

    gsheet3d::SteadyBlockVectorProblem::SolverOptions opts({1000, 1.0e-20, 1.0e-20});
    problem.SetSolverOptions(opts);
    problem.Assemble();
    problem.Solve();

    // -----------------------------
    // error check
    // -----------------------------

    mfem::VectorFunctionCoefficient exact(3, u_exact);

    double err1 = u1.X().ComputeL2Error(exact);
    double err2 = u2.X().ComputeL2Error(exact);

    REQUIRE(err1 < 1e-8);
    REQUIRE(err2 < 1e-8);
}