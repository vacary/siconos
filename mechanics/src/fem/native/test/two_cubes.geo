// SPDX-FileCopyrightText: INRIA
//
// SPDX-License-Identifier: Apache-2.0

// Two unit cubes, [0, 1]^3 and [0, 1]^2 x [1.01, 2.01], one solid (SolidLinearTIDSTest):
//   gmsh -3 -format msh22 two_cubes.geo -o two_cubes.msh
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Box(2) = {0, 0, 1.01, 1, 1, 1};
Physical Volume("Bulk Material", 1) = {1, 2};
Mesh.MeshSizeMin = 0.5;
Mesh.MeshSizeMax = 0.5;
