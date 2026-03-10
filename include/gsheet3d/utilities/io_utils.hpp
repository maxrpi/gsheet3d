#include <fstream>
#include <mfem.hpp>

namespace gsheet3d{

void dump_slice_csv(const mfem::Mesh &mesh,
                    const mfem::GridFunction &gf,
                    double zslice,
                    int nx,
                    int ny,
                    const std::string &filename
);

}