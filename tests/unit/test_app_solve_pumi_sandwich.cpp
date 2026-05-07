#include "gsheet3d/app/io/yaml_reader.hpp"
#include "gsheet3d/app/run/runtime_build.hpp"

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