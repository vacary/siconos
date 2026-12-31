# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
"""The attributes of a bullet body given to add_object are applied by the runner:
fext replaces the constant external force (the weight), as setConstantFext;
allow_self_collide: the bodies jointed to a body that does not allow it do not
collide with it. Rejection of a step with contacts detected by Bullet."""

import numpy as np
import pytest
import siconos.simulation as ss

has_bullet = False
try:
    import siconos.io.mechanics_run as smrun
    import siconos.mechanics.collision.bullet  # noqa: F401
    import siconos.mechanics.collision.tools as smct

    has_bullet = True
except ImportError:
    pass

pytestmark = pytest.mark.skipif(not has_bullet, reason="Only if bullet is available")


def run(filename, build, T=0.2, h=5e-3):
    """The scene written by build, run; its dynamic, velocities and cf tables."""
    config = smrun.RunnerConfig(backend="bullet")
    with smrun.MechanicsHdf5Runner(io_filename=filename, config=config) as io:
        build(io)
    options = smrun.MechanicsHdf5Runner_run_options()
    options["T"], options["h"], options["verbose"] = T, h, False
    with smrun.MechanicsHdf5Runner(
        io_filename=filename, mode="r+", config=config
    ) as io:
        io.run(options)
        cf = io.contact_forces_data()
        return (
            io.dynamic_data()[()],
            io.velocities_data()[()],
            None if cf is None else cf[()],
        )


def ball(fext):
    def build(io):
        io.add_primitive_shape("Ball", "Sphere", (0.1,))
        io.add_object(
            "ball",
            [smct.Contactor("Ball")],
            translation=[0, 0, 1],
            mass=1,
            inertia=[1, 1, 1],
            fext=fext,
        )

    return build


def test_fext_replaces_the_weight_3d(tmp_path):
    # fext = 0: no force at all, the ball does not move
    dynamic, _, _ = run(str(tmp_path / "zero.hdf5"), ball([0, 0, 0]))
    assert np.abs(dynamic[:, 2:5] - [0, 0, 1]).max() < 1e-9
    # fext = (1, 0, 0), mass 1: x(t) = t^2 / 2, z constant
    dynamic, _, _ = run(str(tmp_path / "push.hdf5"), ball([1, 0, 0]))
    t = dynamic[-1, 0]
    assert dynamic[-1, 2] == pytest.approx(t * t / 2, abs=2e-3)
    assert np.abs(dynamic[:, 4] - 1).max() < 1e-9


def test_fext_2d(tmp_path):
    # fext = (fx, fy, torque) = (0, 0, 0.5), inertia 0.5: y constant, w(t) = t
    def build(io):
        io.add_primitive_shape("Disk", "Disk", (0.1,))
        io.add_object(
            "disk",
            [smct.Contactor("Disk")],
            translation=[0, 1],
            orientation=[0],
            velocity=[0, 0, 0],
            mass=1,
            inertia=0.5,
            fext=[0, 0, 0.5],
        )

    dynamic, velocities, _ = run(str(tmp_path / "disk.hdf5"), build)
    assert np.abs(dynamic[:, 3] - 1).max() < 1e-9
    assert velocities[-1, -1] == pytest.approx(dynamic[-1, 0], abs=1e-2)


def pair(allow_self_collide):
    """Two balls in contact, jointed by a pivot that allows self collision."""

    def build(io):
        io.add_primitive_shape("Ball", "Sphere", (0.1,))
        io.add_Newton_impact_friction_nsl("contact", mu=0.3, e=0.0)
        kw = (
            {}
            if allow_self_collide is None
            else {"allow_self_collide": allow_self_collide}
        )
        io.add_object(
            "a", [smct.Contactor("Ball")], translation=[0, 0, 0], mass=1, **kw
        )
        io.add_object(
            "b", [smct.Contactor("Ball")], translation=[0.15, 0, 0], mass=1, **kw
        )
        io.add_joint(
            "pivot",
            "a",
            "b",
            [[0.075, 0, 0]],
            [[0, 1, 0]],
            "PivotJointR",
            absolute=True,
            allow_self_collide=True,
        )

    return build


@pytest.mark.parametrize("allow_self_collide, collide", [(None, True), (False, False)])
def test_allow_self_collide(tmp_path, allow_self_collide, collide):
    # default (True, as in C++): the jointed balls collide; False: they do not
    _, _, cf = run(str(tmp_path / "pair.hdf5"), pair(allow_self_collide), T=0.05)
    contacts = 0 if cf is None else cf.shape[0]
    assert (contacts > 0) == collide


@pytest.mark.parametrize("mu_s", [None, 0.01])
def test_spinning_friction(tmp_path, mu_s):
    """A ball resting on the ground and spinning about the vertical, rolling friction
    law without (size 5) and with (size 6) spinning friction: the spin is kept, or
    decreases as I dw/dt = -mu_s m g (docs/devel/FRICTION_CONTACT.md#spinning-friction).
    The contact table has the 6 rolling columns (31 after t), the spin in the last
    of each 3-vector."""
    R, m, inertia, w0, g = 0.1, 1.0, 0.004, 10.0, 9.81

    def build(io):
        io.add_primitive_shape("Ball", "Sphere", (R,))
        io.add_primitive_shape("Ground", "Box", (2, 2, 0.5))
        io.add_Newton_impact_rolling_friction_nsl(
            "contact", mu=0.3, mu_r=0.001, e=0.0, mu_s=mu_s
        )
        io.add_object(
            "ball",
            [smct.Contactor("Ball")],
            translation=[0, 0, R],
            velocity=[0, 0, 0, 0, 0, w0],
            mass=m,
            inertia=[inertia] * 3,
        )
        io.add_object("ground", [smct.Contactor("Ground")], translation=[0, 0, -0.25])

    _, velocities, cf = run(str(tmp_path / "spin.hdf5"), build, T=0.2, h=1e-3)
    t, w = velocities[-1, 0], velocities[-1, 7]
    expected = w0 if mu_s is None else w0 - mu_s * m * g * t / inertia
    assert w == pytest.approx(expected, rel=1e-3)
    # no sliding, no rolling
    assert np.abs(velocities[-1, 2:7]).max() < 1e-6
    assert cf.shape[1] == 32
    spin_velocity, spin_reaction = cf[-1, 28], cf[-1, 31]
    if mu_s is None:
        # size 5: no spin row, zero columns
        assert spin_velocity == 0.0 and spin_reaction == 0.0
    else:
        # n . (omega_1 - omega_2): its sign depends on the order of the bodies
        assert abs(spin_velocity) == pytest.approx(expected, rel=1e-3)
        # sliding spin: |r_S| = mu_s r_N (impulses), opposed to the spin
        assert spin_reaction == pytest.approx(
            -np.sign(spin_velocity) * mu_s * cf[-1, 20], rel=1e-6
        )


def test_rejected_steps(tmp_path, monkeypatch):
    """Each step computed, rejected and computed again: same trajectory, bit for bit. The
    contact points of Bullet are not detected again. The step is rejected with its
    nominal length h: timeStep() = t_{k+1} - t_k differs from it by round-off."""
    h = 5e-3

    def build(io):
        io.add_convex_shape(
            "Box", [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-0.5, 0.5)]
        )
        io.add_primitive_shape("Ground", "Box", (10, 10, 1))
        io.add_Newton_impact_friction_nsl("contact", mu=0.3, e=0.3)
        io.add_object("ground", [smct.Contactor("Ground")], translation=[0, 0, -0.5])
        for i in range(2):
            io.add_object(
                f"box{i}",
                [smct.Contactor("Box")],
                translation=[0.3 * i, 0, 0.6 + 1.1 * i],
                velocity=[1, 0, 0, 0, 0.2, 0],
                mass=1,
            )

    dynamic, velocities, contacts = run(str(tmp_path / "ref.hdf5"), build, T=0.5, h=h)
    assert len(contacts) > 0
    compute = ss.TimeStepping.computeOneStep
    rejections = []

    def compute_twice(simulation):
        compute(simulation)
        simulation.rejectStep(h)
        rejections.append(simulation.nextTime())
        compute(simulation)

    monkeypatch.setattr(ss.TimeStepping, "computeOneStep", compute_twice)
    again = run(str(tmp_path / "rejected.hdf5"), build, T=0.5, h=h)
    assert len(rejections) >= 99
    assert np.array_equal(dynamic, again[0])
    assert np.array_equal(velocities, again[1])
    assert np.array_equal(contacts, again[2])
