#include <string>

#include <apf.h>
#include <apfMesh2.h>
#include <apfMDS.h>
#include <gmi_mesh.h>
#include <PCU.h>

#include "gsheet3d/mesh/from_pumi_files.hpp"

#include <mfem.hpp>

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>

namespace gsheet3d
{

namespace
{

std::vector<int> SortedMfemFaceVertexKey(const mfem::Mesh& mesh, int face_id)
{
  mfem::Array<int> verts;
  mesh.GetFaceVertices(face_id, verts);

  std::vector<int> key;
  key.reserve(static_cast<std::size_t>(verts.Size()));

  for (int i = 0; i < verts.Size(); ++i)
  {
    key.push_back(verts[i]);
  }

  std::sort(key.begin(), key.end());
  return key;
}

std::vector<int> SortedPumiFaceVertexKey(apf::Mesh2* apf_mesh,
                                         apf::MeshEntity* face,
                                         apf::Numbering* vertex_numbering)
{
  apf::Downward verts;
  const int nv = apf_mesh->getDownward(face, 0, verts);

  std::vector<int> key;
  key.reserve(static_cast<std::size_t>(nv));

  for (int i = 0; i < nv; ++i)
  {
    key.push_back(apf::getNumber(vertex_numbering, verts[i], 0, 0));
  }

  std::sort(key.begin(), key.end());
  return key;
}

apf::Numbering* CreateGSheetVertexNumbering(apf::Mesh2* apf_mesh)
{
  apf::Field* crd_field = apf_mesh->getCoordinateField();
  apf::FieldShape* crd_shape = apf::getShape(crd_field);

  apf::Numbering* numbering =
      apf::createNumbering(apf_mesh,
                           "GSheet3DVertexNumbering",
                           crd_shape,
                           1);

  int vertex_id = 0;

  apf::MeshIterator* itr = apf_mesh->begin(0);
  apf::MeshEntity* ent = nullptr;

  while ((ent = apf_mesh->iterate(itr)))
  {
    apf::number(numbering, ent, 0, 0, vertex_id);
    ++vertex_id;
  }

  apf_mesh->end(itr);

  return numbering;
}

} // namespace

bool file_is_readable(const std::string& filename)
{
  std::ifstream f(filename);
  return f.is_open();
}

bool mpi_is_initialized()
{
  int flag = 0;
  MPI_Initialized(&flag);
  return flag != 0;
}

mfem::Mesh* from_pumi_files(std::string model_filename,
                            std::string mesh_filename,
                            std::vector<int>* face_attributes)
{
  // This sacrifices sanity, stability, and predictability for the illusion of control. Oh well.
  if (!mpi_is_initialized())
  {
    printf("INITIALIZING MPI AND PCU NAIVELY IN from_pumi_files!\n");
    int zero = 0;
    MPI_Init(&zero, nullptr);
    PCU_Comm_Init();
  }

  gmi_register_mesh();

  apf::Mesh2* apf_mesh =
      apf::loadMdsMesh(model_filename.c_str(), mesh_filename.c_str());

  apf::Numbering* gsheet_vertex_numbering = nullptr;

  if (face_attributes)
  {
    // Mirror the vertex numbering strategy used by MFEM's PumiMesh reader.
    // We use this only to map PUMI codim-1 entities onto MFEM face ids by
    // sorted vertex connectivity, not by fragile face iteration order.
    gsheet_vertex_numbering = CreateGSheetVertexNumbering(apf_mesh);
  }

  // class PumiMesh is actually an MFEM Mesh subclass!
  mfem::Mesh* mf_mesh = new mfem::PumiMesh(apf_mesh);

  if (face_attributes)
  {
    face_attributes->assign(static_cast<std::size_t>(mf_mesh->GetNumFaces()), 0);
  }

  // Add attributes based on reverse classification.
  // Boundary faces.
  const int dim = mf_mesh->Dimension();

  apf::MeshIterator* itr = apf_mesh->begin(dim - 1);
  apf::MeshEntity* ent = nullptr;
  int ent_cnt = 0;

  while ((ent = apf_mesh->iterate(itr)))
  {
    const bool onBoundary = apf_mesh->countUpward(ent) == 1;
    if (!onBoundary)
    {
      continue;
    }

    apf::ModelEntity* me = apf_mesh->toModel(ent);

    if (apf_mesh->getModelType(me) == dim - 1)
    {
      // Get tag from model by reverse classification.
      const int tag = apf_mesh->getModelTag(me);
      mf_mesh->GetBdrElement(ent_cnt)->SetAttribute(tag);
      ++ent_cnt;
    }
  }

  apf_mesh->end(itr);

  // All codimension-1 faces: populate optional MFEM-face attribute metadata.
  //
  // Important: MFEM PumiMesh does not read interior faces as boundary elements.
  // Interior faces are generated later from volume connectivity. Therefore APF
  // face iteration order is not MFEM face id order. We map APF faces to MFEM
  // faces by sorted MFEM vertex ids.
  if (face_attributes)
  {
    std::map<std::vector<int>, int> mfem_face_by_vertices;

    for (int f = 0; f < mf_mesh->GetNumFaces(); ++f)
    {
      const auto key = SortedMfemFaceVertexKey(*mf_mesh, f);

      const auto inserted = mfem_face_by_vertices.emplace(key, f);
      MFEM_VERIFY(inserted.second,
                  "Duplicate MFEM face vertex key while building PUMI face attribute map.");
    }

    int matched_faces = 0;

    itr = apf_mesh->begin(dim - 1);

    while ((ent = apf_mesh->iterate(itr)))
    {
      apf::ModelEntity* me = apf_mesh->toModel(ent);

      int tag = 0;
      if (me && apf_mesh->getModelType(me) == dim - 1)
      {
        tag = apf_mesh->getModelTag(me);
      }

      const auto key =
          SortedPumiFaceVertexKey(apf_mesh, ent, gsheet_vertex_numbering);

      const auto it = mfem_face_by_vertices.find(key);

      MFEM_VERIFY(it != mfem_face_by_vertices.end(),
                  "Could not match PUMI face to MFEM face while assigning face attributes.");

      (*face_attributes)[static_cast<std::size_t>(it->second)] = tag;
      ++matched_faces;
    }

    apf_mesh->end(itr);

    MFEM_VERIFY(matched_faces == mf_mesh->GetNumFaces(),
                "PUMI codimension-1 entity count did not match MFEM face count while assigning face attributes.");
  }

  // Volume regions.
  itr = apf_mesh->begin(dim);
  ent_cnt = 0;

  while ((ent = apf_mesh->iterate(itr)))
  {
    apf::ModelEntity* me = apf_mesh->toModel(ent);
    const int tag = apf_mesh->getModelTag(me);

    mf_mesh->SetAttribute(ent_cnt, tag);
    ++ent_cnt;
  }

  apf_mesh->end(itr);

  if (gsheet_vertex_numbering)
  {
    apf::destroyNumbering(gsheet_vertex_numbering);
  }

  // Apply the attributes.
  mf_mesh->SetAttributes();

  return mf_mesh;
}


std::unique_ptr<TaggedMesh>
tagged_mesh_from_pumi_files(std::string model_filename,
                            std::string mesh_filename)
{
  std::vector<int> raw_face_attributes;

  std::unique_ptr<mfem::Mesh> mesh(
      from_pumi_files(std::move(model_filename),
                      std::move(mesh_filename),
                      &raw_face_attributes));

  return std::make_unique<TaggedMesh>(std::move(mesh), raw_face_attributes);
}

} // namespace gsheet3d