#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/run/runtime_build.hpp"
#include "gsheet3d/utilities/sheet_strain.hpp"
#include "gsheet3d/mesh/boundary_discovery.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>

namespace
{

bool VectorIsFinite(const mfem::Vector& x)
{
  for (int i = 0; i < x.Size(); ++i)
  {
    if (!std::isfinite(x(i)))
    {
      return false;
    }
  }

  return true;
}

} // namespace

TEST_CASE("App solves PUMI sandwich thermoelastic smoke problem",
          "[app][solve][pumi][sandwich]")
{
  auto cfg = gsheet3d::app::YAMLReader::ReadFile("data/sandwich.yaml");

  // Keep the smoke test quiet.
  cfg.solver.linear.print_level = 0;
  cfg.solver.linear.max_iterations = 2000;

  auto ctx =
      gsheet3d::app::RuntimeBuild::BuildSteadyThermoelasticProblemContext(cfg);

  REQUIRE(ctx.steady_block_vector_problem != nullptr);

  REQUIRE_NOTHROW(ctx.steady_block_vector_problem->Solve());

  const auto& bulk_u =
      ctx.fields.GetVector("bulk_displacement").X();
  const auto& sheet_u =
      ctx.fields.GetVector("graphene_sheet_displacement").X();

  CHECK(VectorIsFinite(bulk_u));
  CHECK(VectorIsFinite(sheet_u));

  CHECK(bulk_u.Norml2() > 0.0);
  CHECK(sheet_u.Norml2() > 0.0);
}
TEST_CASE("Sheet strain recovers affine in-plane displacement",
          "[app][sheet][strain]")
{
  auto mesh = mfem::Mesh::MakeCartesian3D(2, 2, 1,
      mfem::Element::HEXAHEDRON, 2.0, 3.0, 1.0);
  auto planes = gsheet3d::find_cartesian_boundary_planes(mesh);
  auto sheet = gsheet3d::MakeBoundarySheet(mesh, planes.zmax.attrs);
  REQUIRE(sheet);
  gsheet3d::VectorField u("sheet", sheet->Mesh(), 1);
  mfem::VectorFunctionCoefficient exact(3,
      [](const mfem::Vector& x, mfem::Vector& v)
      {
        v.SetSize(3);
        v(0) = 0.02*x(0) + 0.04*x(1);
        v(1) = -0.01*x(1);
        v(2) = 0.3*x(0);
      });
  u.X().ProjectCoefficient(exact);
  for (int e = 0; e < sheet->Mesh().GetNE(); ++e)
  {
    auto* trans = sheet->Mesh().GetElementTransformation(e);
    const auto& ip = mfem::IntRules.Get(u.FESpace().GetFE(e)->GetGeomType(), 0).IntPoint(0);
    const auto eps = gsheet3d::EvaluateSheetStrain(u.X(), e, *trans, ip);
    const std::array<double,6> expected = {0.02,-0.01,0.0,0.02,0.0,0.0};
    for (int i = 0; i < 6; ++i)
      CHECK(std::abs(eps[i]-expected[i]) < 1.0e-12);
  }
}