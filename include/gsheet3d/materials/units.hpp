#pragma once

// Minimal mp-units wiring point.
// Keep mp-units usage localized here to avoid contaminating everything early.

#include <mp-units/framework.h>
#include <mp-units/systems/si.h>

namespace gsheet3d::units {

namespace si = mp_units::si;

// A couple canonical quantity aliases you will likely use.
using temperature = mp_units::quantity<si::kelvin, double>;

// thermal conductivity: W/(m*K)
using thermal_conductivity = mp_units::quantity<si::watt / (si::metre * si::kelvin), double>;

// surface thermal conductivity (2D): W/K  (common effective form for sheets)
using surface_conductivity = mp_units::quantity<si::watt / si::kelvin, double>;

} // namespace gsheet3d::units
