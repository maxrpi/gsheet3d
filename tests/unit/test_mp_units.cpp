#include <catch2/catch_test_macros.hpp>
#include "gsheet3d/materials/units.hpp"

// ensure mp-units headers/types work and basic arithmetic is sane.
TEST_CASE("mp-units wiring smoke test")
{
  namespace si = gsheet3d::units::si;

  const gsheet3d::units::thermal_conductivity k =
      1.0 * si::watt / (si::metre * si::kelvin);

  const auto k_expected = 1.0 * si::watt / (si::metre * si::kelvin);

  // Cast to bool so Catch2 doesn't try to stringify mp-units quantities.
  REQUIRE(static_cast<bool>(k == k_expected));

  const gsheet3d::units::surface_conductivity ks =
      2.5 * si::watt / si::kelvin;

  const auto ks_expected = 2.5 * si::watt / si::kelvin;
  REQUIRE(static_cast<bool>(ks == ks_expected));
}