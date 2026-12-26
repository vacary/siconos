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
