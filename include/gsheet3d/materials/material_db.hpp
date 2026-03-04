#pragma once
#include <unordered_map>
#include <stdexcept>

#include "gsheet3d/materials/units.hpp"

namespace gsheet3d {

// Minimal material DB keyed by integer attribute ID.
// Later this will carry elasticity tensors, CTE, rhoCp, anisotropy, etc.

struct BulkMaterial
{
  units::thermal_conductivity k = 1.0 * units::si::watt / (units::si::metre * units::si::kelvin);
};

class MaterialDB
{
public:
  void set_bulk(int attr, const BulkMaterial& m) { bulk_[attr] = m; }

  const BulkMaterial& bulk(int attr) const
  {
    auto it = bulk_.find(attr);
    if (it == bulk_.end())
      throw std::runtime_error("MaterialDB: missing bulk material for attr " + std::to_string(attr));
    return it->second;
  }

  bool has_bulk(int attr) const { return bulk_.find(attr) != bulk_.end(); }

private:
  std::unordered_map<int, BulkMaterial> bulk_;
};

} // namespace gsheet3d
