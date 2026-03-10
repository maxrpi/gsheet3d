#pragma once

namespace gsheet3d
{

class Problem
{
public:
  virtual ~Problem() = default;

  virtual void Assemble() = 0;
  virtual void Solve() = 0;

};

} // namespace gsheet3d