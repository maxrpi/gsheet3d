#pragma once

namespace gsheet3d {

enum class Axis : int { X = 0, Y = 1, Z = 2 };
enum class Side : int { Min = -1, Max = +1 };
enum class BoundaryPlane
{
  XMin, XMax,
  YMin, YMax,
  ZMin, ZMax
};

} // namespace gsheet3d