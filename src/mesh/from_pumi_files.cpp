#include <string>
#include <apf.h>
#include <apfMesh2.h>
#include <apfMDS.h>
#include <gmi_mesh.h>
#include "gsheet3d/mesh/from_pumi_files.hpp"
#include <mfem.hpp>
//#include <mfem/mesh/pumi.hpp>
//#include <mpi.h>
#include <PCU.h>

#include <filesystem>
#include <fstream>
#include <iostream>

namespace gsheet3d{

bool file_is_readable(const std::string &filename) {
    std::ifstream f(filename);
    return f.is_open();
}
bool mpi_is_initialized() {
    int flag = 0;
    MPI_Initialized(&flag);
    return flag != 0;
}

mfem::Mesh* from_pumi_files(std::string model_filename, std::string mesh_filename)
{

  // This sacrifices sanity, stability, and predictability for the illusion of control. Oh well.
  if(!mpi_is_initialized()){
    printf("INITIALIZING MPI AND PCU NAIVELY IN from_pumi_files!\n");
    int zero = 0;
    MPI_Init(&zero, nullptr);
    PCU_Comm_Init();
  }

  gmi_register_mesh();
  apf::Mesh2 * apf_mesh = apf::loadMdsMesh(model_filename.c_str(), mesh_filename.c_str());
  
  // class PumiMesh is actually an MFEM Mesh subclass!
  mfem::Mesh * mf_mesh = new mfem::PumiMesh(apf_mesh);
  
  //Add attributes based on reverse classification
  //Boundary faces
  int dim = mf_mesh->Dimension();
  apf::MeshIterator* itr = apf_mesh->begin(dim-1);
  apf::MeshEntity* ent;
  int ent_cnt = 0;
  while ((ent = apf_mesh->iterate(itr)))
  {   
    apf::Downward boundaryVerts;
    bool onBoundary = apf_mesh->countUpward(ent) == 1;
    if(!onBoundary) continue;
    apf::ModelEntity *me = apf_mesh->toModel(ent);
    if (apf_mesh->getModelType(me) == (dim-1))
    {   
      //Get tag from model by  reverse classification
      int tag = apf_mesh->getModelTag(me);
      (mf_mesh->GetBdrElement(ent_cnt))->SetAttribute(tag);
      ent_cnt++;
    }   
  }   
  apf_mesh->end(itr);  
  
  //Volume Regions
  itr = apf_mesh->begin(dim);
  ent_cnt = 0;
  while ((ent = apf_mesh->iterate(itr)))
  {   
    apf::ModelEntity *me = apf_mesh->toModel(ent);
    int tag = apf_mesh->getModelTag(me);
    mf_mesh->SetAttribute(ent_cnt, tag);
    ent_cnt++;
  }   
  apf_mesh->end(itr);
  
  //Apply the attributes
  mf_mesh->SetAttributes();
  return mf_mesh;
  
}

} // namespace gsheet3d