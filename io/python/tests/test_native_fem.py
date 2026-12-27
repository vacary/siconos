# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""The native_fem backend of mechanics_run: two_cubes.msh (cubes [0, 1]^3 and
[0, 1]^2 x [1.01, 2.01], one finite element object, one body per cube) under gravity on a
static ground box whose top face is z = -0.01, as SolidLinearTIDSTest::testTwoCubesAtRest
and mechanics/python/tests/test_fem_contact3d.py, but written with add_object(...,
material=...) and run by MechanicsHdf5Runner.run: the cubes land and come to rest, the
contacts between the cubes carry the weight of the upper one, the floor both weights."""

import os

import h5py
import numpy as np
import siconos.integrators as si
import siconos.numerics as sn
from siconos.io.mechanics_run import (
    MechanicsHdf5Runner,
    MechanicsHdf5Runner_run_options,
    RunnerConfig,
)
from siconos.mechanics.collision.tools import Contactor

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
RHO, G, H, T = 1000.0, 9.81, 1e-3, 0.5


def test_two_cubes_native_fem(tmp_path):
    config = RunnerConfig(backend="native_fem")
    filename = str(tmp_path / "two_cubes.hdf5")
    with MechanicsHdf5Runner(io_filename=filename, mode="w", config=config) as io:
        io.add_shape_data_from_file("cubes_mesh", os.path.join(DATA, "two_cubes.msh"))
        io.add_primitive_shape("Ground", "Box", (4.0, 4.0, 0.1))
        io.add_Newton_impact_friction_nsl("contact", mu=0.5, e=0.0)
        io.add_object("ground", [Contactor("Ground")], translation=[0.5, 0.5, -0.06])
        io.add_object("cubes", [Contactor("cubes_mesh")], material=(RHO, 1e8, 0.3))

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=T,
        h=H,
        theta=1.0,
        osi=si.MoreauJeanGOSI,
        solver_options=solver,
        native_fem_options={"activation_distance": 0.02, "edge_tolerance": 0.05},
        Newton_max_iter=1,
        output_frequency=10,
        verbose=False,
        verbose_progress=False,
    )
    with MechanicsHdf5Runner(io_filename=filename, mode="r+", config=config) as io:
        io.run(options)

    with h5py.File(filename, "r") as f:
        data = f["data"]
        ds_id = int(f["data/input/cubes"].attrs["id"])
        coords = data[f"fem_coords_{ds_id}"][()]
        bodies = data[f"fem_bodies_{ds_id}"][()]
        faces = data[f"fem_faces_{ds_id}"][()]
        u = data[f"fem_displacements_{ds_id}"][()]
        v = data[f"fem_velocities_{ds_id}"][()]
        cf = data["cf"][()]
    assert set(bodies) == {0, 1}
    assert coords[bodies == 1, 2].min() > 1.0
    assert faces.shape[1] == 3 and faces.max() < len(coords)
    assert u.shape[1] == 2 + 3 * len(coords) and v.shape == u.shape

    # at rest, every node of the upper cube down by the two gaps at most (and a little
    # elastic shortening)
    assert np.abs(v[-1, 2:]).max() < 1e-2
    uz = u[-1, 2:].reshape(-1, 3)[:, 2]
    assert -0.03 < uz.min() and uz.max() < 0.0

    # normal forces (reaction_local[0] / h), mean over the outputs of the last 0.1 s:
    # between the cubes (point b at z = 1) and on the floor (point b at z = -0.01)
    last = cf[cf[:, 0] > T - 0.1 + 1e-9]
    steps = len(np.unique(last[:, 0]))
    between = np.abs(last[:, 7] - 1.0) < 0.05
    floor = np.abs(last[:, 7] + 0.01) < 0.005
    fn = last[between, 20].sum() / (H * steps)
    ff = last[floor, 20].sum() / (H * steps)
    weight = RHO * G  # one cube
    print(
        f"{between.sum() // steps} contacts between the cubes, {floor.sum() // steps} on the "
        f"floor; normal force between the cubes {fn:.1f} (weight {weight:.1f}), on the "
        f"floor {ff:.1f} ({2 * weight:.1f})"
    )
    assert between.sum() + floor.sum() == len(last)
    assert np.allclose(last[:, 1], 0.5)  # mu
    assert abs(fn - weight) < 2e-2 * weight
    assert abs(ff - 2 * weight) < 2e-2 * 2 * weight


def test_two_objects_native_fem(tmp_path):
    """The two cubes as two finite element objects (cube_lower.msh, cube_upper.msh), the
    upper one softer, in collision groups 1 and 2, the ground in group 0, with a law for
    each pair: the forces carry the weights, the contact rows give mu of the pair and the
    ids of the objects (ds1: the node, ds2: the face or the ground)."""
    config = RunnerConfig(backend="native_fem")
    filename = str(tmp_path / "two_objects.hdf5")
    with MechanicsHdf5Runner(io_filename=filename, mode="w", config=config) as io:
        io.add_shape_data_from_file("lower_mesh", os.path.join(DATA, "cube_lower.msh"))
        io.add_shape_data_from_file("upper_mesh", os.path.join(DATA, "cube_upper.msh"))
        io.add_primitive_shape("Ground", "Box", (4.0, 4.0, 0.1))
        io.add_Newton_impact_friction_nsl(
            "floor", mu=0.5, e=0.0, collision_group1=0, collision_group2=1
        )
        io.add_Newton_impact_friction_nsl(
            "joint", mu=0.3, e=0.0, collision_group1=1, collision_group2=2
        )
        io.add_object("ground", [Contactor("Ground")], translation=[0.5, 0.5, -0.06])
        io.add_object(
            "lower",
            [Contactor("lower_mesh", collision_group=1)],
            material=(RHO, 1e8, 0.3),
        )
        io.add_object(
            "upper",
            [Contactor("upper_mesh", collision_group=2)],
            material=(RHO, 2e7, 0.3),
        )

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=T,
        h=H,
        theta=1.0,
        osi=si.MoreauJeanGOSI,
        solver_options=solver,
        native_fem_options={"activation_distance": 0.02, "edge_tolerance": 0.05},
        Newton_max_iter=1,
        output_frequency=10,
        verbose=False,
        verbose_progress=False,
    )
    with MechanicsHdf5Runner(io_filename=filename, mode="r+", config=config) as io:
        io.run(options)

    with h5py.File(filename, "r") as f:
        data = f["data"]
        ids = {
            n: int(data[f"input/{n}"].attrs["id"]) for n in ("ground", "lower", "upper")
        }
        u = {n: data[f"fem_displacements_{ids[n]}"][()] for n in ("lower", "upper")}
        bodies = {n: data[f"fem_bodies_{ids[n]}"][()] for n in ("lower", "upper")}
        coords_upper = data[f"fem_coords_{ids['upper']}"][()]
        cf = data["cf"][()]
    # one body each, numbered over the objects: the lower cube 0, the upper one 1
    assert set(bodies["lower"]) == {0} and set(bodies["upper"]) == {1}
    assert u["lower"].shape[1] == u["upper"].shape[1] == 2 + 3 * 45

    last = cf[cf[:, 0] > T - 0.1 + 1e-9]
    steps = len(np.unique(last[:, 0]))
    between = np.abs(last[:, 7] - 1.0) < 0.05
    floor = np.abs(last[:, 7] + 0.01) < 0.005
    assert between.sum() + floor.sum() == len(last)
    fn = last[between, 20].sum() / (H * steps)
    ff = last[floor, 20].sum() / (H * steps)
    weight = RHO * G
    print(
        f"two objects: {between.sum() // steps} contacts between the cubes, "
        f"{floor.sum() // steps} on the floor; normal forces {fn:.1f} ({weight:.1f}), "
        f"{ff:.1f} ({2 * weight:.1f})"
    )
    assert abs(fn - weight) < 2e-2 * weight
    assert abs(ff - 2 * weight) < 2e-2 * 2 * weight
    # mu and the objects of each row
    assert np.allclose(last[between, 1], 0.3) and np.allclose(last[floor, 1], 0.5)
    assert set(map(tuple, last[between][:, 24:26].astype(int))) <= {
        (ids["lower"], ids["upper"]),
        (ids["upper"], ids["lower"]),
    }
    assert set(map(tuple, last[floor][:, 24:26].astype(int))) == {
        (ids["lower"], ids["ground"])
    }
    # the softer upper cube: its top down by more than the gap (0.01)
    uz = u["upper"][-1, 2:].reshape(-1, 3)[:, 2]
    top = coords_upper[:, 2] > 2.0
    assert -0.03 < uz[top].min() and uz[top].max() < -0.01


def test_rigid_boxes_native_fem(tmp_path):
    """two rigid boxes (mass, convex shape / Box primitive, no material) on a static
    ground box, the upper one overhanging: the contacts of the native_fem detection
    between rigid bodies (cxd broad phase, convex contact points, ContactR), four points
    per face contact, the forces carry the weights; dynamic, velocities and cf tables."""
    config = RunnerConfig(backend="native_fem")
    filename = str(tmp_path / "rigid_boxes.hdf5")
    lower = [[x, y, z] for x in (-0.5, 0.5) for y in (-0.5, 0.5) for z in (-0.25, 0.25)]
    with MechanicsHdf5Runner(io_filename=filename, mode="w", config=config) as io:
        io.add_convex_shape("Lower", lower)
        io.add_primitive_shape("Upper", "Box", (0.5, 0.5, 0.5))
        io.add_primitive_shape("Ground", "Box", (4.0, 4.0, 1.0))
        io.add_Newton_impact_friction_nsl("contact", mu=0.5, e=0.0)
        io.add_object("ground", [Contactor("Ground")], translation=[0.0, 0.0, -0.5])
        io.add_object(
            "lower", [Contactor("Lower")], translation=[0.0, 0.0, 0.251], mass=500.0
        )
        io.add_object(
            "upper", [Contactor("Upper")], translation=[0.4, 0.0, 0.752], mass=125.0
        )

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=T,
        h=H,
        theta=0.5,
        osi=si.MoreauJeanGOSI,
        solver_options=solver,
        native_fem_options={"activation_distance": 0.01},
        Newton_max_iter=1,
        output_frequency=10,
        verbose=False,
        verbose_progress=False,
    )
    with MechanicsHdf5Runner(io_filename=filename, mode="r+", config=config) as io:
        io.run(options)

    with h5py.File(filename, "r") as f:
        ids = {
            name: int(f[f"data/input/{name}"].attrs["id"])
            for name in ("ground", "lower", "upper")
        }
        dynamic = f["data/dynamic"][()]
        velocities = f["data/velocities"][()]
        cf = f["data/cf"][()]
    t_end = dynamic[-1, 0]
    last = dynamic[np.abs(dynamic[:, 0] - t_end) < 1e-9]
    assert sorted(last[:, 1].astype(int)) == sorted([ids["lower"], ids["upper"]])
    upper = last[last[:, 1] == ids["upper"]][0]
    assert abs(upper[4] - 0.75) < 1e-4  # resting on the lower box
    assert np.abs(velocities[velocities[:, 0] == t_end][:, 2:]).max() < 1e-3

    times = np.unique(cf[:, 0])
    rows = cf[np.abs(cf[:, 0] - times[-1]) < 1e-6]
    # ds1, ds2: bodies A, B (A dynamic, the lower id if both are), normal from B to A
    on_ground = rows[rows[:, 25] == ids["ground"]]
    between = rows[rows[:, 25] != ids["ground"]]
    assert len(between) == 4 and len(on_ground) == 4
    assert np.all(rows[:, 1] == 0.5)
    assert np.all(on_ground[:, 24] == ids["lower"])
    pair = sorted([ids["lower"], ids["upper"]])
    assert np.all(between[:, 24] == pair[0]) and np.all(between[:, 25] == pair[1])
    assert np.allclose(on_ground[:, 8:11], [0.0, 0.0, 1.0], atol=1e-6)
    # normal impulses (reaction_local[0]) / h
    assert abs(between[:, 20].sum() / H - 125.0 * G) < 1e-3 * 125.0 * G
    assert abs(on_ground[:, 20].sum() / H - 625.0 * G) < 1e-3 * 625.0 * G


def test_cube_on_rigid_box_native_fem(tmp_path):
    """a finite element cube (cube_lower.msh, [0, 1]^3) on a rigid box (mass, Box
    primitive) lying on the static ground box: node to rigid face contacts between the
    cube and the box, rigid contacts between the box and the ground; at rest, they carry
    the weights."""
    config = RunnerConfig(backend="native_fem")
    filename = str(tmp_path / "cube_on_box.hdf5")
    with MechanicsHdf5Runner(io_filename=filename, mode="w", config=config) as io:
        io.add_shape_data_from_file("cube_mesh", os.path.join(DATA, "cube_lower.msh"))
        io.add_primitive_shape("Slab", "Box", (2.0, 2.0, 0.5))
        io.add_primitive_shape("Ground", "Box", (4.0, 4.0, 1.0))
        io.add_Newton_impact_friction_nsl("contact", mu=0.5, e=0.0)
        io.add_object("ground", [Contactor("Ground")], translation=[0.5, 0.5, -1.011])
        io.add_object(
            "slab", [Contactor("Slab")], translation=[0.5, 0.5, -0.26], mass=2000.0
        )
        io.add_object("cube", [Contactor("cube_mesh")], material=(RHO, 1e8, 0.3))

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=T,
        h=H,
        theta=1.0,
        osi=si.MoreauJeanGOSI,
        solver_options=solver,
        native_fem_options={"activation_distance": 0.02, "edge_tolerance": 0.05},
        Newton_max_iter=1,
        output_frequency=10,
        verbose=False,
        verbose_progress=False,
    )
    with MechanicsHdf5Runner(io_filename=filename, mode="r+", config=config) as io:
        io.run(options)

    with h5py.File(filename, "r") as f:
        ids = {
            name: int(f[f"data/input/{name}"].attrs["id"])
            for name in ("ground", "slab", "cube")
        }
        cf = f["data/cf"][()]
        dynamic = f["data/dynamic"][()]
    assert set(dynamic[:, 1].astype(int)) == {ids["slab"]}
    times = np.unique(cf[:, 0])
    last = times[times > T - 0.1 + 1e-9]
    f_box, f_ground = [], []
    for t in last:
        rows = cf[np.abs(cf[:, 0] - t) < 1e-6]
        on_box = rows[(rows[:, 24] == ids["cube"]) & (rows[:, 25] == ids["slab"])]
        on_ground = rows[(rows[:, 24] == ids["slab"]) & (rows[:, 25] == ids["ground"])]
        assert len(on_box) >= 4 and len(on_ground) == 4
        assert np.allclose(on_box[:, 8:11], [0.0, 0.0, 1.0], atol=1e-6)
        f_box.append(on_box[:, 20].sum() / H)
        f_ground.append(on_ground[:, 20].sum() / H)
    w_cube, w_all = RHO * G, (RHO + 2000.0) * G
    assert abs(np.mean(f_box) - w_cube) < 1e-2 * w_cube
    assert abs(np.mean(f_ground) - w_all) < 1e-2 * w_all


def test_rigid_box_on_cube_native_fem(tmp_path):
    """a small rigid box (Box primitive, 10 kg) on the top face of a finite element cube
    (cube_lower.msh, [0, 1]^3) over (0.05, 0.25)^2, where no node of the face is under it:
    its corners stand on the faces of the cube (rigid vertex to finite element face
    contacts); the cube on the static ground box (a plane for it)."""
    config = RunnerConfig(backend="native_fem")
    filename = str(tmp_path / "box_on_cube.hdf5")
    m = 10.0
    with MechanicsHdf5Runner(io_filename=filename, mode="w", config=config) as io:
        io.add_shape_data_from_file("cube_mesh", os.path.join(DATA, "cube_lower.msh"))
        io.add_primitive_shape("Small", "Box", (0.2, 0.2, 0.2))
        io.add_primitive_shape("Ground", "Box", (4.0, 4.0, 1.0))
        io.add_Newton_impact_friction_nsl("contact", mu=0.5, e=0.0)
        io.add_object("ground", [Contactor("Ground")], translation=[0.5, 0.5, -0.511])
        io.add_object(
            "box", [Contactor("Small")], translation=[0.15, 0.15, 1.105], mass=m
        )
        io.add_object("cube", [Contactor("cube_mesh")], material=(RHO, 1e8, 0.3))

    solver = sn.SolverOptions(sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC)
    solver.dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    options = MechanicsHdf5Runner_run_options()
    options.update(
        T=T,
        h=H,
        theta=1.0,
        osi=si.MoreauJeanGOSI,
        solver_options=solver,
        native_fem_options={"activation_distance": 0.02, "edge_tolerance": 0.05},
        Newton_max_iter=1,
        output_frequency=10,
        verbose=False,
        verbose_progress=False,
    )
    with MechanicsHdf5Runner(io_filename=filename, mode="r+", config=config) as io:
        io.run(options)

    with h5py.File(filename, "r") as f:
        ids = {
            name: int(f[f"data/input/{name}"].attrs["id"])
            for name in ("ground", "box", "cube")
        }
        cf = f["data/cf"][()]
    times = np.unique(cf[:, 0])
    last = times[times > T - 0.1 + 1e-9]
    f_box = []
    for t in last:
        rows = cf[np.abs(cf[:, 0] - t) < 1e-6]
        on_cube = rows[(rows[:, 24] == ids["box"]) & (rows[:, 25] == ids["cube"])]
        assert len(on_cube) == 4
        assert not np.any((rows[:, 24] == ids["cube"]) & (rows[:, 25] == ids["box"]))
        assert np.allclose(on_cube[:, 8:11], [0.0, 0.0, 1.0], atol=1e-3)
        f_box.append(on_cube[:, 20].sum() / H)
    assert abs(np.mean(f_box) - m * G) < 1e-2 * m * G
