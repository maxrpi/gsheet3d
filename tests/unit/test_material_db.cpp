#include <catch2/catch_test_macros.hpp>
#include "gsheet3d/materials/material_db.hpp"

TEST_CASE("MaterialDB stores and retrieves a bulk material by attribute")
{
  gsheet3d::MaterialDB db;

  gsheet3d::BulkMaterial m;
  m.k = 10.0 * gsheet3d::units::si::watt / (gsheet3d::units::si::metre * gsheet3d::units::si::kelvin);

  db.set_bulk(7, m);

  REQUIRE(db.has_bulk(7));
  REQUIRE_FALSE(db.has_bulk(8));

  const auto& got = db.bulk(7);
  // mp-units quantities compare fine here.
  REQUIRE(got.k == m.k);
}

TEST_CASE("MaterialDB throws on missing attribute")
{
  gsheet3d::MaterialDB db;
  REQUIRE_THROWS(db.bulk(123));
}
