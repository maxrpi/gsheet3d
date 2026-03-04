#include "gsheet3d/app/driver.hpp"

namespace gsheet3d {

// Later this will: load mesh/tags -> build models -> solve -> post.
struct DriverConfig
{
  int order = 1;
};

int run(const DriverConfig& /*cfg*/)
{
  // Placeholder: return success.
  // Later: instantiate MFEM meshes/spaces, assemble, solve, post-process.
  return 0;
}

} // namespace gsheet3d
