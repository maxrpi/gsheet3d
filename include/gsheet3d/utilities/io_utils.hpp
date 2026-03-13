#include <fstream>
#include <mfem.hpp>

namespace gsheet3d{

void dump_cartesian_nodal_xline_csv(const mfem::GridFunction& gf,
                                    int nx_elem,
                                    int ny_elem,
                                    int nz_elem,
                                    int jy,
                                    int kz,
                                    const std::string& filename
                                  );

void dump_paraview_fields(const std::string& collection_name,
                                 mfem::Mesh& mesh,
                                 mfem::GridFunction& T,
                                 mfem::GridFunction& u,
                                 const std::string& prefix_path = "paraview");


}