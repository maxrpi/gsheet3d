#include <fstream>
#include <mfem.hpp>

namespace gsheet3d{

void dump_slice_csv(const mfem::Mesh &mesh,
                    const mfem::GridFunction &gf,
                    double zslice,
                    int nx,
                    int ny,
                    const std::string &filename)
{
    std::ofstream out(filename);

    mfem::Vector x(3);

    for (int j = 0; j < ny; j++)
    {
        double y = (double)j / (ny - 1);

        for (int i = 0; i < nx; i++)
        {
            double xcoord = (double)i / (nx - 1);

            x[0] = xcoord;
            x[1] = y;
            x[2] = zslice;

            int el = mesh.FindElement(x);

            double val = 0.0;
            if (el >= 0)
            {
                mfem::ElementTransformation *T = mesh.GetElementTransformation(el);

                mfem::IntegrationPoint ip;
                T->TransformBack(x, ip);

                val = gf.GetValue(el, ip);
            }

            out << val;
            if (i < nx - 1) out << ",";
        }
        out << "\n";
    }
}

} //namespace gsheet3d