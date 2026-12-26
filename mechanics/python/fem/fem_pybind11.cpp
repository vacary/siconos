// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0
//
// Siconos is a program dedicated to modeling, simulation and control
// of non smooth dynamical systems.

#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>

#include "FEContactDetection3D.hpp"
#include "FENode.hpp"
#include "FemTools.hpp"
#include "FiniteElementLinearTIDS.hpp"
#include "FiniteElementModel.hpp"
#include "LagrangianSparseDS.hpp"
#include "LagrangianSparseLinearTIDS.hpp"
#include "Material.hpp"
#include "Mesh.hpp"
#include "MeshUtils.hpp"
#include "NodeFace3DR.hpp"
#include "NonSmoothLaw.hpp"

namespace py = pybind11;

PYBIND11_MODULE(_fem, m) {
  py::module_ modeling_module = py::module_::import("siconos.modeling");
  // base class of FEContactDetection3D
  py::module_ simulation_module = py::module_::import("siconos.simulation");

  m.doc() = "Siconos mechanics.fem module";

  m.def("createMeshFromGMSH2", &siconos::mechanics::fem::createMeshFromGMSH2, py::arg("input"),
        py::arg("is_filename") = true);

  py::class_<siconos::mechanics::fem::Material, py::smart_holder> material(m, "Material");
  material
      .def(py::init<double, double, double, double>(),  // parameterized constructor
           py::arg("massDensity"), py::arg("E"), py::arg("nu"), py::arg("radius") = 1.0)
      .def("massDensity", &siconos::mechanics::fem::Material::massDensity)
      .def("elasticYoungModulus", &siconos::mechanics::fem::Material::elasticYoungModulus)
      .def("Poisson_s_ratio", &siconos::mechanics::fem::Material::Poisson_s_ratio)
      .def("analysisType2D", &siconos::mechanics::fem::Material::analysisType2D)
      .def("thickness", &siconos::mechanics::fem::Material::thickness)
      .def("shearModulus", &siconos::mechanics::fem::Material::shearModulus)
      .def("momentOfInertia", &siconos::mechanics::fem::Material::momentOfInertia)
      .def("crossSectionArea", &siconos::mechanics::fem::Material::crossSectionArea)
      .def("secondMomentOfArea", &siconos::mechanics::fem::Material::secondMomentOfArea);

  material.attr("Steel") = siconos::mechanics::fem::Steel

      ;

  py::native_enum<siconos::mechanics::fem::AnalysisType2D>(material, "AnalysisType2D",
                                                           "enum.Enum")
      // should be upper case, not PEP 8 compliant
      .value("plane_strain", siconos::mechanics::fem::AnalysisType2D::plane_strain)
      .value("plane_stress", siconos::mechanics::fem::AnalysisType2D::plane_stress)
      .value("axisymmetric", siconos::mechanics::fem::AnalysisType2D::axysymmetric)
      .export_values()
      .finalize();

  py::class_<siconos::mechanics::fem::FiniteElementLinearTIDS,
             siconos::modeling::LagrangianSparseLinearTIDS, py::smart_holder>(
      m, "FiniteElementLinearTIDS")
      .def(py::init<std::shared_ptr<siconos::mechanics::fem::Mesh>,
                    const std::map<int, const siconos::mechanics::fem::Material>&>(),
           py::arg("mesh"), py::arg("materials"))
      .def("FEModel", &siconos::mechanics::fem::FiniteElementLinearTIDS::FEModel)
      .def("bodyForce", &siconos::mechanics::fem::FiniteElementLinearTIDS::bodyForce,
           py::arg("g"),
           "nodal forces of a uniform body force field g per unit mass (consistent with the "
           "mass matrix): M times the nodal vector of g")
      .def("applyDirichletBoundaryConditions",
           &siconos::mechanics::fem::FiniteElementLinearTIDS::applyDirichletBoundaryConditions,
           py::arg("physical_entity_tag"), py::arg("node_dof_index"),
           py::arg("imposedVelocity") = 0.0)
      .def("applyNodalForces",
           &siconos::mechanics::fem::FiniteElementLinearTIDS::applyNodalForces,
           py::arg("physical_entity_tag"), py::arg("nodal_forces"))
      .def("elasticPotentialEnergy",
           &siconos::mechanics::fem::FiniteElementLinearTIDS::elasticPotentialEnergy)
      .def("mass", &siconos::modeling::LagrangianSparseDS::mass_py)
      .def("stiffnessMatrix",
           &siconos::modeling::LagrangianSparseLinearTIDS::stiffnessMatrix_py)
      .def("fext_vector",
           [](siconos::mechanics::fem::FiniteElementLinearTIDS& self) {
             // Return a copy of the vector
             return siconos::algebra::SiconosVector(self.fext());
           })
      .def("q",
           [](siconos::mechanics::fem::FiniteElementLinearTIDS& self) { return *(self.q()); })
      .def("velocity",
           [](siconos::mechanics::fem::FiniteElementLinearTIDS& self) {
             return *(self.velocity());
           })
      .def("display", &siconos::mechanics::fem::FiniteElementLinearTIDS::display,
           py::arg("brief") = true)
      .def("computeStrainTensor",
           static_cast<std::vector<double> (
               siconos::mechanics::fem::FiniteElementLinearTIDS::*)() const>(
               &siconos::mechanics::fem::FiniteElementLinearTIDS::computeStrainTensor))
      .def("computeStressTensor",
           static_cast<std::vector<double> (
               siconos::mechanics::fem::FiniteElementLinearTIDS::*)() const>(
               &siconos::mechanics::fem::FiniteElementLinearTIDS::computeStressTensor))
      .def("computeStrainTensorWithDisplacement",
           [](const siconos::mechanics::fem::FiniteElementLinearTIDS& self,
              py::array_t<double> displacement) {
             auto buf = displacement.request();
             if (buf.ndim != 1) {
               throw std::runtime_error("Displacement must be a 1D array");
             }
             siconos::algebra::SiconosVector disp(buf.shape[0]);
             std::copy(static_cast<double*>(buf.ptr),
                       static_cast<double*>(buf.ptr) + buf.shape[0], disp.data());
             return self.computeStrainTensor(disp);
           })
      .def("computeStressTensorWithDisplacement",
           [](const siconos::mechanics::fem::FiniteElementLinearTIDS& self,
              py::array_t<double> displacement) {
             auto buf = displacement.request();
             if (buf.ndim != 1) {
               throw std::runtime_error("Displacement must be a 1D array");
             }
             siconos::algebra::SiconosVector disp(buf.shape[0]);
             std::copy(static_cast<double*>(buf.ptr),
                       static_cast<double*>(buf.ptr) + buf.shape[0], disp.data());
             return self.computeStressTensor(disp);
           });

  py::enum_<siconos::mechanics::fem::MeshTags>(m, "MeshTags")
      .value("bulk_material", siconos::mechanics::fem::MeshTags::bulk_material)
      .value("boundary_conditions", siconos::mechanics::fem::MeshTags::boundary_conditions)
      .value("applied_forces", siconos::mechanics::fem::MeshTags::applied_forces)
      .export_values();

  m.attr("default_tags") = siconos::mechanics::fem::default_tags;

  py::class_<siconos::mechanics::fem::FiniteElementModel, py::smart_holder>(
      m, "FiniteElementModel")
      .def("mesh", &siconos::mechanics::fem::FiniteElementModel::mesh)  // method
      .def("vertices",
           [](const siconos::mechanics::fem::FiniteElementModel& self) {
             // Convert span to vector for pybind11
             auto span = self.mesh()->vertices();
             return std::vector<std::shared_ptr<siconos::mechanics::fem::MeshVertex>>(
                 span.begin(), span.end());
           })
      .def("elements",
           [](const siconos::mechanics::fem::FiniteElementModel& self) {
             auto span = self.mesh()->elements();
             return std::vector<std::shared_ptr<siconos::mechanics::fem::MeshElement>>(
                 span.begin(), span.end());
           })
      // Number of T3 (3-node triangle) finite elements, i.e. the number of
      // per-element entries produced by
      // FiniteElementLinearTIDS::computeStrainTensor/computeStressTensor.
      // NOT the same as len(elements()) above, which counts every raw mesh
      // entity (points, lines, triangles).
      .def("numT3Elements",
           [](const siconos::mechanics::fem::FiniteElementModel& self) {
             size_t count = 0;
             for (const auto& elem : self.elements()) {
               if (elem->nodes().size() == 3) count++;
             }
             return count;
           })
      .def("vertexToNode", &siconos::mechanics::fem::FiniteElementModel::vertexToNode)
      .def("nodes",
           [](const siconos::mechanics::fem::FiniteElementModel& self) {
             auto span = self.nodes();
             return std::vector<std::shared_ptr<siconos::mechanics::fem::FENode>>(span.begin(),
                                                                                  span.end());
           })
      .def("display", &siconos::mechanics::fem::FiniteElementModel::display,
           py::arg("brief") = true)
      .def("getContactSegments",
           &siconos::mechanics::fem::FiniteElementModel::getContactSegments,
           py::arg("contact_tag"))
      .def("getContactGlobalIndices",
           [](const siconos::mechanics::fem::FiniteElementModel& self,
              py::array_t<double> coords) {
             auto buf = coords.request();
             if (buf.ndim != 2 || buf.shape[1] != 2)
               throw std::runtime_error("contact_coords must be (N,2)");
             Eigen::Map<const Eigen::MatrixXd> mat(static_cast<double*>(buf.ptr), buf.shape[0],
                                                   2);
             return self.getContactGlobalIndices(mat);
           });

  py::class_<siconos::mechanics::fem::Mesh, py::smart_holder>(m, "Mesh")
      .def("dim", &siconos::mechanics::fem::Mesh::dim)
      .def("vertices",
           [](const siconos::mechanics::fem::Mesh& self) {
             auto span = self.vertices();
             return std::vector<std::shared_ptr<siconos::mechanics::fem::MeshVertex>>(
                 span.begin(), span.end());
           })
      .def("elements",
           [](const siconos::mechanics::fem::Mesh& self) {
             auto span = self.elements();
             return std::vector<std::shared_ptr<siconos::mechanics::fem::MeshElement>>(
                 span.begin(), span.end());
           })
      .def("physical_entities", &siconos::mechanics::fem::Mesh::physical_entities)
      .def("display", &siconos::mechanics::fem::Mesh::display, py::arg("brief") = true);

  py::class_<siconos::mechanics::fem::MeshVertex, py::smart_holder>(m, "MeshVertex")
      .def("num", &siconos::mechanics::fem::MeshVertex::num)
      .def("x", &siconos::mechanics::fem::MeshVertex::x)
      .def("y", &siconos::mechanics::fem::MeshVertex::y)
      .def("z", &siconos::mechanics::fem::MeshVertex::z)
      .def("display", &siconos::mechanics::fem::MeshVertex::display);

  py::class_<siconos::mechanics::fem::MeshElement, py::smart_holder>(m, "MeshElement")
      .def("num", &siconos::mechanics::fem::MeshElement::num)
      .def("vertices", [](const siconos::mechanics::fem::MeshElement& self) {
        auto span = self.vertices();
        return std::vector<std::shared_ptr<siconos::mechanics::fem::MeshVertex>>(span.begin(),
                                                                                 span.end());
      });

  py::class_<siconos::mechanics::fem::FENode, py::smart_holder>(m, "FENode")
      .def("num", &siconos::mechanics::fem::FENode::num)
      .def("global_dof_index",
           [](const siconos::mechanics::fem::FENode& self) {
             return std::vector<siconos::algebra::Index>(self.global_dof_index().begin(),
                                                         self.global_dof_index().end());
           })
      .def("x", &siconos::mechanics::fem::FENode::x)
      .def("y", &siconos::mechanics::fem::FENode::y)
      .def("z", &siconos::mechanics::fem::FENode::z)
      .def("display", &siconos::mechanics::fem::FENode::display);

  // ---- contacts between deformable 3D bodies (node to face) and with planes
  namespace fem = siconos::mechanics::fem;
  using Vector3 = siconos::algebra::SiconosVector3;

  py::class_<fem::FEContactDetection3D, siconos::simulation::InteractionManager,
             py::smart_holder>
      detection(m, "FEContactDetection3D",
                "Interaction manager of the node to face contacts between the bodies of a "
                "FiniteElementLinearTIDS (one connected component of TH4 elements per body), "
                "and of the node to plane contacts with fixed planes or planes of rigid "
                "bodies");
  py::class_<fem::FEContactDetection3D::Body>(detection, "Body")
      .def_readonly("solid", &fem::FEContactDetection3D::Body::solid)
      .def_readonly("nodes", &fem::FEContactDetection3D::Body::nodes)
      .def_readonly("faces", &fem::FEContactDetection3D::Body::faces);
  py::class_<fem::FEContactDetection3D::NodeFaceContact>(detection, "NodeFaceContact")
      .def_readonly("node", &fem::FEContactDetection3D::NodeFaceContact::node)
      .def_readonly("interaction", &fem::FEContactDetection3D::NodeFaceContact::interaction)
      .def_readonly("slave", &fem::FEContactDetection3D::NodeFaceContact::slave)
      .def_readonly("master", &fem::FEContactDetection3D::NodeFaceContact::master)
      .def_readonly("face", &fem::FEContactDetection3D::NodeFaceContact::face);
  detection
      .def(py::init<std::shared_ptr<fem::FiniteElementLinearTIDS>,
                    std::shared_ptr<siconos::modeling::NonSmoothLaw>, double, double, bool>(),
           py::arg("fesolid"), py::arg("nslaw"), py::arg("activation_distance"),
           py::arg("edge_tolerance") = 0., py::arg("two_pass") = false)
      .def("addSolid", &fem::FEContactDetection3D::addSolid, py::arg("fesolid"),
           "add a solid (before the first detection); returns its index")
      .def("solids", &fem::FEContactDetection3D::solids, py::return_value_policy::copy)
      .def("setNonSmoothLaw", &fem::FEContactDetection3D::setNonSmoothLaw, py::arg("i"),
           py::arg("j"), py::arg("nslaw"),
           "nonsmooth law of the contacts between the bodies of solids i and j")
      .def("nonSmoothLaw", &fem::FEContactDetection3D::nonSmoothLaw, py::arg("i"),
           py::arg("j"))
      .def("solidOf", &fem::FEContactDetection3D::solidOf, py::arg("node"))
      .def("nodeKey", &fem::FEContactDetection3D::nodeKey, py::arg("node"),
           "key of a node in feContacts and planeContacts")
      .def("addPlane", &fem::FEContactDetection3D::addPlane, py::arg("candidates"),
           py::arg("origin"), py::arg("normal"), py::arg("nslaw"),
           py::arg("activation_distance"), py::arg("body") = nullptr,
           "add a plane, fixed (body None: origin and normal in the world frame) or of a "
           "rigid body (q = (x, theta) of size 6, origin and normal in its frame); returns "
           "its index")
      .def("bodies", &fem::FEContactDetection3D::bodies, py::return_value_policy::copy,
           "the bodies (nodes and boundary faces), numbered bottom to top")
      .def("bodyOf", &fem::FEContactDetection3D::bodyOf, py::arg("node"))
      .def("feContacts", &fem::FEContactDetection3D::feContacts, py::return_value_policy::copy,
           "current contacts between bodies: {(key of the node, master body): "
           "NodeFaceContact}")
      .def("planeContacts", &fem::FEContactDetection3D::planeContacts, py::arg("plane") = 0,
           py::return_value_policy::copy,
           "current contacts with a plane: {key of the node: Interaction}");

  py::class_<fem::NodeFace3DR, siconos::modeling::LagrangianScleronomousR, py::smart_holder>(
      m, "NodeFace3DR", "contact of a node with a triangular face of another body")
      .def(py::init<std::shared_ptr<fem::FENode>, std::shared_ptr<fem::FENode>,
                    std::shared_ptr<fem::FENode>, std::shared_ptr<fem::FENode>>(),
           py::arg("node"), py::arg("a"), py::arg("b"), py::arg("c"))
      .def("node", &fem::NodeFace3DR::node)
      .def("face", &fem::NodeFace3DR::face)
      .def("position", [](const fem::NodeFace3DR& r) -> Vector3 { return r.position(); })
      .def("contactPoint",
           [](const fem::NodeFace3DR& r) -> Vector3 { return r.contactPoint(); })
      .def("nc", [](const fem::NodeFace3DR& r) -> Vector3 { return r.nc(); })
      .def("tangent1", [](const fem::NodeFace3DR& r) -> Vector3 { return r.tangent1(); })
      .def("tangent2", [](const fem::NodeFace3DR& r) -> Vector3 { return r.tangent2(); })
      .def("gap", &fem::NodeFace3DR::gap)
      .def("barycentric",
           [](const fem::NodeFace3DR& r) -> Vector3 { return r.barycentric(); });

  py::class_<fem::NodePlane3DR, siconos::modeling::LagrangianScleronomousR, py::smart_holder>(
      m, "NodePlane3DR", "contact of a node with a fixed plane or a plane of a rigid body")
      .def(py::init<std::shared_ptr<fem::FENode>, const Vector3&, const Vector3&>(),
           py::arg("node"), py::arg("origin"), py::arg("normal"))
      .def("node", &fem::NodePlane3DR::node)
      .def("nc", [](const fem::NodePlane3DR& r) -> Vector3 { return r.nc(); })
      .def("tangent1", [](const fem::NodePlane3DR& r) -> Vector3 { return r.tangent1(); })
      .def("tangent2", [](const fem::NodePlane3DR& r) -> Vector3 { return r.tangent2(); })
      .def("origin", [](const fem::NodePlane3DR& r) -> Vector3 { return r.origin(); })
      .def("position", [](const fem::NodePlane3DR& r) -> Vector3 { return r.position(); })
      .def("contactPoint",
           [](const fem::NodePlane3DR& r) -> Vector3 { return r.contactPoint(); })
      .def("gap", &fem::NodePlane3DR::gap);
}
