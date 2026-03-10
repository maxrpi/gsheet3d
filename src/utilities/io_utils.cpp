#include <fstream>
#include <mfem.hpp>

namespace gsheet3d{

void dump_slice_csv(const mfem::Mesh &mesh,
                    const mfem::GridFunction &gf,
                    double zslice,
                    int nx,
                    int ny,
                    const std::string &filename)
{ };


void dump_cartesian_nodal_xline_csv(const mfem::GridFunction& gf,
                                    int nx_elem,
                                    int ny_elem,
                                    int nz_elem,
                                    int jy,
                                    int kz,
                                    const std::string& filename)
{
  const int nx = nx_elem + 1;
  const int ny = ny_elem + 1;
  const int nz = nz_elem + 1;

  if (jy < 0 || jy >= ny || kz < 0 || kz >= nz)
  {
    throw std::runtime_error("index out of range in dump_cartesian_nodal_xline_csv");
  }

  mfem::Vector nodal_vals;
  gf.GetNodalValues(nodal_vals);

  if (nodal_vals.Size() != nx * ny * nz)
  {
    throw std::runtime_error(
        "Unexpected nodal value count. This helper assumes a structured H1 nodal layout.");
  }

  std::ofstream out(filename);
  if (!out)
  {
    throw std::runtime_error("Could not open output file: " + filename);
  }

  out << "x,T\n";
  for (int i = 0; i < nx; ++i)
  {
    const int idx = i + nx * (jy + ny * kz);
    const double x = static_cast<double>(i) / nx_elem;
    out << x << "," << nodal_vals(idx) << "\n";
  }
}

} //namespace gsheet3d