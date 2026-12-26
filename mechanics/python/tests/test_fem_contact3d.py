# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.

"""FEContactDetection3D from Python: two_cubes.msh (cubes [0, 1]^3 and [0, 1]^2 x [1.01, 2.01],
one solid, one connected component per cube) under gravity on a fixed floor z = -0.01,
MoreauJeanGOSI and GFC3D, as SolidLinearTIDSTest::testTwoCubesAtRest: the cubes fall, land
and come to rest; the normal forces between the cubes carry the weight of the upper one and
the floor carries both weights."""

import os

import numpy as np
import siconos.integrators as si
import siconos.modeling as sm
import siconos.nonsmooth_formulations as snf
import siconos.numerics as sn
import siconos.simulation as ss
from siconos.mechanics import fem

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def test_two_cubes_at_rest():
    rho, g, h, T, T_mean = 1000.0, 9.81, 1e-3, 0.5, 0.1
    mesh = fem.createMeshFromGMSH2(os.path.join(DATA, "two_cubes.msh"))
    solid = fem.FiniteElementLinearTIDS(mesh, {1: fem.Material(rho, 1e8, 0.3)})
    solid.setConstantFext(-g * solid.bodyForce(np.array([0.0, 0.0, 1.0])), sm.copy_t)

    nsds = sm.NonSmoothDynamicalSystem(0.0, T)
    nsds.insertDynamicalSystem(solid)
    osi = si.MoreauJeanGOSI(1.0)
    td = ss.TimeDiscretisation(0.0, h)
    osnspb = snf.GlobalFrictionContact(
        3, sn.solver_ids.SICONOS_GLOBAL_FRICTION_3D_NSN_AC
    )
    osnspb.numericsSolverOptions().dparam[sn.params.SICONOS_DPARAM_TOL] = 1e-10
    s = ss.TimeStepping(nsds, td, osi, osnspb)

    nslaw = sm.NewtonImpactFrictionNSL(0.0, 0.0, 0.5, 3)
    detection = fem.FEContactDetection3D(solid, nslaw, 0.02, 0.05)
    bodies = detection.bodies()
    assert len(bodies) == 2
    lower = bodies[0].nodes
    assert all(detection.bodyOf(n) == 0 for n in lower)
    assert min(n.z() for n in bodies[1].nodes) > 1.0
    assert (
        detection.addPlane(lower, [0.0, 0.0, -0.01], [0.0, 0.0, 1.0], nslaw, 0.02) == 0
    )
    s.insertInteractionManager(detection)

    fn = ff = 0.0
    n_mean = 0
    while s.hasNextEvent():
        s.computeOneStep()
        if s.nextTime() > T - T_mean + 1e-12:
            fn += sum(
                c.interaction.lambda_python(1)[0]
                for c in detection.feContacts().values()
            )
            ff += sum(i.lambda_python(1)[0] for i in detection.planeContacts().values())
            n_mean += 1
        s.nextStep()
    fn /= n_mean * h
    ff /= n_mean * h

    contacts = detection.feContacts()
    weight = rho * g  # one cube
    vmax = np.abs(solid.velocity()).max()
    print(
        f"contacts between the cubes: {len(contacts)}, with the floor: "
        f"{len(detection.planeContacts())}, max |v| {vmax:.2e}, normal force between the "
        f"cubes {fn:.1f} (weight {weight:.1f}), on the floor {ff:.1f} ({2 * weight:.1f})"
    )
    assert len(contacts) >= 4
    assert vmax < 1e-2
    assert abs(fn - weight) < 1e-2 * weight
    assert abs(ff - 2 * weight) < 1e-2 * 2 * weight

    # the contact records and their relations
    (node_dof, master), c = next(iter(contacts.items()))
    assert master == c.master and {c.slave, c.master} == {0, 1}
    assert node_dof == c.node.global_dof_index()[0]
    assert detection.bodyOf(c.node) == c.slave
    r = c.interaction.relation()
    assert isinstance(r, fem.NodeFace3DR)
    # outward normal of the master face: up from the lower cube, down from the upper one
    assert np.allclose(r.nc(), [0.0, 0.0, 1.0 if c.master == 0 else -1.0], atol=1e-3)
    assert abs(r.gap()) < 1e-4
    rp = next(iter(detection.planeContacts().values())).relation()
    assert isinstance(rp, fem.NodePlane3DR)
    assert np.allclose(rp.nc(), [0.0, 0.0, 1.0])
    assert np.allclose(rp.origin(), [0.0, 0.0, -0.01])
