.. SPDX-FileCopyrightText: INRIA
..
.. SPDX-License-Identifier: Apache-2.0

.. _NativeFEM_example:

Deformable bodies meshed with finite elements (backend native_fem of Siconos/Mechanics)
-----------------------------------------------------------------------------------------

The ``native_fem`` backend of :py:class:`MechanicsHdf5Runner` simulates deformable 3D bodies
in contact with Coulomb friction. The bodies are meshed with linear tetrahedra (TH4). The
scene is written in the HDF5 file and run as for the rigid bodies (:ref:`BulletIO_example`),
with three differences:

* an object with a ``material`` and a mesh is a finite element object;
* the contacts are found by the finite element contact detection, not by Bullet;
* the time integration is done on the global problem (MoreauJeanGOSI and
  GlobalFrictionContact 3D).

The example in the siconos-tutorials repository is
``examples/mechanics/Masonry/Ollantaytambo/fem/inca4_fem.py``: four stone blocks of an Inca
wall under gravity, then a horizontal load. The same simulation is written in C++ in
``inca4_fem.cpp``. The test ``io/python/tests/test_native_fem.py`` of Siconos is a smaller
case: two cubes resting on the floor.


The scene
`````````

.. code-block:: python

    from siconos.io.mechanics_run import MechanicsHdf5Runner, RunnerConfig
    from siconos.mechanics.collision.tools import Contactor

    config = RunnerConfig(backend="native_fem")
    with MechanicsHdf5Runner(io_filename="blocks.hdf5", mode="w", config=config) as io:
        io.add_shape_data_from_file("blocks_mesh", "blocks.msh")
        io.add_primitive_shape("Floor", "Box", (12.0, 12.0, 1.0))
        io.add_Newton_impact_friction_nsl("contact", mu=0.6, e=0.0)
        io.add_object("floor", [Contactor("Floor")], translation=[0, 0, -0.5])
        io.add_object("blocks", [Contactor("blocks_mesh")], material=(2600.0, 30e9, 0.2))

* The mesh is a gmsh file in the MSH 2.2 format (``gmsh -3 -format msh22``). Only the
  tetrahedra are kept. Physical volume 1 is the bulk material. Physical tag 2 holds the
  Dirichlet boundary conditions and tag 3 the applied forces
  (``siconos.mechanics.fem.default_tags``).
* ``material=(rho, E, nu)`` gives the density, the Young modulus and the Poisson ratio of an
  isotropic linear elastic material. The object becomes one ``FiniteElementLinearTIDS``.
  Each connected component of its mesh is a body for the contact detection, so several
  blocks can share one mesh, with a gap between them.
* The finite element object is placed by its mesh: give it no translation and no
  orientation.
* ``boundary_conditions=...`` and ``nodal_forces=...`` of ``add_object`` are applied on the
  nodes of physical tags 2 and 3.
* A static object (no mass, no material) whose shape is a ``Box`` primitive is a fixed
  plane. The plane is the top face of the box, and its normal is the z axis of the box.
* Several finite element objects can be added, each with its mesh and its material (e.g.
  one object per block of a wall). The bodies of all the objects are numbered together,
  bottom to top. A contact between two objects links their two dynamical systems: the node
  in the first, the face in the second.
* The nonsmooth laws (``NewtonImpactFrictionNSL``) come from the collision groups of the
  contactors:

  * between two objects: the law of their two groups, required;
  * between the bodies of one object: the law of its group with itself, required when its
    mesh has several bodies;
  * between an object and a plane: the law of their groups; without one, the object does
    not touch the plane.

Current limitation: an object is placed by its mesh (no translation or rotation).


Rigid objects
`````````````

An object with a mass and no material is a rigid body (``RigidBodyDS``), and a static object
is fixed; their shapes are convex shapes (``add_convex_shape``) or ``Box`` primitives, one
convex piece per contactor:

.. code-block:: python

    io.add_convex_shape("Stone", points)  # its convex hull, around the centre of mass
    io.add_object("stone", [Contactor("Stone")], translation=[0.0, 0.0, 0.5], mass=500.0)
    # inertia: given (inertia=...), else that of the pieces of uniform density

They replace Bullet for the contact detection between rigid bodies, with a contact geometry
that does not depend on margins:

* the pairs of pieces are found by the broad phase of ``cxd`` (sweep and prune on their
  boxes enlarged by the activation distance), filtered by a GJK test of ``cxd``;
* the contact points of a pair come from the separating axis of the two convex pieces
  (``siconos::collision::convex::contacts``): the clipping of the two faces in contact gives
  the corners of the contact area, an edge against a face or an edge its end points, two
  crossing edges their closest points; a contact keeps its interaction while the same features
  make it;
* the interactions are ``ContactR``, as with Bullet: point a on the first body (dynamic),
  point b on the second, normal from the second towards the first.

Between a finite element body and a rigid piece, two kinds of contacts:

* the boundary nodes of the finite element body touch the faces of the piece
  (``NodePlane3DR`` on the rigid body): a node is a contact when its largest signed distance
  to the planes of the faces is below the activation distance;
* the vertices of the piece touch the boundary faces of the finite element body
  (``RigidPointFace3DR``), with the face chosen as for a node against another finite element
  body: the corners of a rigid block stand on a deformable face even where no node of the
  face is under the block (option ``rigid_vertex_contacts``).

A static box remains a plane for the finite element bodies. The laws come from the collision
groups as above; without a law between two groups, their objects do not touch.

Two options set the contact points of the rigid pairs: ``max_points`` and ``edge_bias``
(below). The ``dynamic`` and ``velocities`` tables hold the rigid bodies, and their contacts
are rows of ``cf`` (ids of the two objects: the first one dynamic).


The run
```````

.. code-block:: python

    import siconos.integrators as si
    import siconos.numerics as sn
    from siconos.io.mechanics_run import MechanicsHdf5Runner_run_options

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_IPM_FP)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-8

    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=0.2,
        h=1e-3,
        theta=1.0,
        osi=si.MoreauJeanGOSI,  # required
        solver_options=solver,
        Newton_max_iter=1,
        native_fem_options={"activation_distance": 1e-3, "edge_tolerance": 1e-3,
                            "plane_candidate_distance": 1e-3},
        output_frequency=20,
    )
    with MechanicsHdf5Runner(io_filename="blocks.hdf5", mode="r+", config=config) as io:
        io.run(options)

``native_fem_options`` sets the contact detection
(``siconos.mechanics.fem.FEContactDetection3D``):

============================== ======= =========================================================
option                         default meaning
============================== ======= =========================================================
``activation_distance``        1e-3    a node to face or node to plane contact is created when
                                       the gap is below this distance
``edge_tolerance``             1e-3    the faces are extended by this distance beyond their
                                       edges, so that a node on an edge finds a face
``two_pass``                   False   each pair of bodies is searched in both directions (the
                                       nodes of each body against the faces of the other)
``plane_candidate_distance``   None    the nodes that may touch a plane are the boundary nodes
                                       within this distance of it at the start (None: all the
                                       boundary nodes)
``max_points``                 0       at most this number of contact points per pair of rigid
                                       pieces (the ones spanning the contact area best; 0: all)
``edge_bias``                  1e-6    the normal of a rigid pair is that of a face unless an
                                       edge pair separates the pieces more by this length
``rigid_vertex_contacts``      True    the vertices of the rigid pieces touch the faces of the
                                       finite element bodies (False: only the finite element
                                       nodes on the rigid faces)
============================== ======= =========================================================

External forces. By default the weight is applied as body forces consistent with the mass
matrix (``FiniteElementLinearTIDS.bodyForce``). Otherwise the ``set_external_forces`` run
option is called with the solid. A time-dependent load can use ``setComputeFextFunction``,
whose function gets the time and the force vector to fill in place:

.. code-block:: python

    def load(solid):
        Mz = np.array(solid.bodyForce(np.array([0.0, 0.0, 1.0])))
        Mx = np.array(solid.bodyForce(np.array([1.0, 0.0, 0.0])))

        def fext(t, f):
            f[:] = -9.81 * Mz + a(t) * 9.81 * Mx

        load.fext = fext  # keep the function alive
        solid.setComputeFextFunction(fext)

    options["set_external_forces"] = load


Outputs
```````

In the ``data`` group of the HDF5 file, ``<id>`` being the id of the finite element object
(``data/input/<name>`` attribute ``id``):

=============================== ===============================================================
dataset                         content
=============================== ===============================================================
``fem_coords_<id>``             x, y, z of the nodes (written once)
``fem_dof_indices_<id>``        the 3 dofs of each node in the state vector
``fem_bodies_<id>``             the body of each node in the contact detection, numbered over
                                all the objects (-1: a node of no tetrahedron)
``fem_faces_<id>``              the boundary triangles of its bodies, as node indices, outward
``fem_displacements_<id>``      t, id, then ux, uy, uz of each node, at each output (float64)
``fem_velocities_<id>``         t, id, then vx, vy, vz of each node, at each output (float64)
``cf``                          one row per contact, as for the rigid bodies: t, mu, the node
                                (point a), its projection on the face or the plane (point b),
                                the normal (outward normal of the face, normal of the plane),
                                the reaction impulse in the world frame, the gap and relative
                                velocity in the local frame, the reaction impulse in the local
                                frame, the interaction number, then the ids of the objects
                                of the node and of the face (or of the static object of the
                                plane); a rigid vertex on a finite element face: the vertex,
                                its projection, the outward normal of the face, the ids of the
                                rigid object and of the finite element object
=============================== ===============================================================

The columns of ``fem_displacements_`` and ``fem_velocities_`` follow the nodes in the order of
``fem_coords_``. The reaction is an impulse: divide it by the time step to get a force. The
rigid bodies are in ``dynamic`` and ``velocities``; the contact work and energy outputs are
not written for this backend.
