# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
"""Python tests of the rejection of a step, of AdaptiveTimeStepping and of HybridTimeStepping."""

import math

import numpy as np
import pytest
import siconos.integrators as si
import siconos.modeling as sm
import siconos.nonsmooth_formulations as nsf
import siconos.numerics as sn
import siconos.simulation as ss

G, E, HEIGHT = 9.81, 0.9, 1.0


def bouncing_ball(final_time):
    ball = sm.LagrangianLinearTIDS(
        np.array([HEIGHT]), np.zeros(1), np.eye(1), sm.copy_t
    )
    ball.setConstantFext(np.array([-G]), sm.copy_t)
    H = np.ones((1, 1), order="F")
    inter = sm.Interaction(sm.NewtonImpactNSL(E), sm.LagrangianLinearTIR(H))
    nsds = sm.NonSmoothDynamicalSystem(0.0, final_time)
    nsds.insertDynamicalSystem(ball)
    nsds.link(inter, ball)
    return nsds, ball, inter


def exact(t):
    start = math.sqrt(2.0 * HEIGHT / G)
    if t < start:
        return HEIGHT - 0.5 * G * t * t
    v = E * G * start
    while t >= start + 2.0 * v / G:
        start += 2.0 * v / G
        v *= E
    return v * (t - start) - 0.5 * G * (t - start) ** 2


def test_rejected_step():
    nsds, ball, _ = bouncing_ball(1.0)
    s = ss.TimeStepping(
        nsds, ss.TimeDiscretisation(0.0, 0.01), si.MoreauJeanOSI(0.5), nsf.LCP()
    )
    q = ball.q()  # a view: it follows the state, rejected steps included
    s.computeOneStep()
    assert s.stepSucceeded()
    trial = q[0]
    s.rejectStep(0.005)
    assert q[0] == HEIGHT
    s.computeOneStep()
    assert trial < q[0] < HEIGHT
    assert s.nextTime() == 0.005
    s.nextStep()
    s.setNextTimeStep(0.02)
    s.computeOneStep()
    assert s.nextTime() == pytest.approx(0.025, abs=1e-15)
    assert q[0] == pytest.approx(exact(0.025), abs=1e-14)
    # the simulation is kept usable after a refused call
    with pytest.raises(Exception, match="nextStep"):
        s.setNextTimeStep(0.01)
    s.nextStep()


def test_adaptive_bouncing_ball():
    nsds, ball, _ = bouncing_ball(3.0)
    tol = 1e-4
    options = ss.AdaptiveStepOptions(h_min=1e-9, h_max=0.05, violation_tolerance=tol)
    s = ss.AdaptiveTimeStepping(nsds, 0.05, options, si.MoreauJeanOSI(0.5), nsf.LCP())
    s.setStepCriterion(lambda simulation: simulation.timeStep() / 0.04)
    error = 0.0
    while s.hasNextEvent():
        s.computeOneStep()
        error = max(error, abs(ball.q()[0] - exact(s.nextTime())))
        s.nextStep()
    stat = s.statistics
    assert s.startingTime() == 3.0
    assert error < 20 * tol
    assert stat.rejected_violation > 0 and stat.rejected_user > 0
    assert stat.rejected == stat.rejected_violation + stat.rejected_user
    assert stat.largest_step <= 0.04 and stat.largest_violation <= tol


def test_halving():
    """Comparison with two steps h/2: the accepted trajectory is the one of the half steps."""
    nsds, ball, _ = bouncing_ball(1.0)
    options = ss.AdaptiveStepOptions(h_min=1e-9, h_max=0.05, violation_tolerance=1e-4)
    assert not options.halving
    options.halving = True
    options.position_tolerance = 1e-5
    s = ss.AdaptiveTimeStepping(nsds, 0.05, options, si.MoreauJeanOSI(0.5), nsf.LCP())
    while s.hasNextEvent():
        s.computeOneStep()
        assert s.acceptedTimeStep() == pytest.approx(2 * s.timeStep(), abs=1e-14)
        assert abs(ball.q()[0] - exact(s.nextTime())) < 2e-3
        s.nextStep()
    stat = s.statistics
    assert stat.rejected_error == 0  # exact flights
    assert stat.computed > 3 * stat.accepted
    options.position_tolerance = math.nan
    with pytest.raises(Exception, match="position_tolerance"):
        ss.AdaptiveTimeStepping(nsds, 0.05, options)


def test_hybrid_time_stepping():
    # q'' + q = 0, order of the Runge-Kutta method
    def error(table, n):
        oscillator = sm.LagrangianLinearTIDS(
            np.ones(1), np.zeros(1), np.eye(1), sm.copy_t
        )
        oscillator.setStiffnessMatrix(np.eye(1), sm.copy_t)
        nsds = sm.NonSmoothDynamicalSystem(0.0, 2.0)
        nsds.insertDynamicalSystem(oscillator)
        td = ss.TimeDiscretisation(0.0, 2.0 / n)
        s = ss.HybridTimeStepping(nsds, td, table, si.MoreauJeanOSI(0.5))
        while s.hasNextEvent():
            s.computeOneStep()
            s.nextStep()
        assert s.statistics.runge_kutta_steps == n
        return abs(oscillator.q()[0] - math.cos(2.0))

    heun = ss.ButcherTable([[0, 0], [1, 0]], [0.5, 0.5], [0, 1], 2)
    for table in (ss.explicitMidpoint(), heun, ss.classicalRK4(), ss.fehlberg45()):
        order = math.log2(error(table, 20) / error(table, 40))
        assert order == pytest.approx(table.order, abs=0.3)

    # step chosen from the estimate of an embedded pair
    assert ss.classicalRK4().b_embedded.size == 0
    for table in (ss.fehlberg45(), ss.dormandPrince54()):
        oscillator = sm.LagrangianLinearTIDS(
            np.ones(1), np.zeros(1), np.eye(1), sm.copy_t
        )
        oscillator.setStiffnessMatrix(np.eye(1), sm.copy_t)
        nsds = sm.NonSmoothDynamicalSystem(0.0, 2.0)
        nsds.insertDynamicalSystem(oscillator)
        options = ss.RungeKuttaStepOptions(1e-8, 1.0, 1e-8)
        options.velocity_tolerance = 1e-8
        s = ss.HybridTimeStepping(nsds, 1e-3, options, table, si.MoreauJeanOSI(0.5))
        while s.hasNextEvent():
            s.computeOneStep()
            s.nextStep()
        assert abs(oscillator.q()[0] - math.cos(2.0)) < 1e-6
        assert s.statistics.largest_step > 1e-2

    # impacts of the bouncing ball (exact flights: only the critical intervals have an error)
    nsds, ball, inter = bouncing_ball(3.0)
    s = ss.HybridTimeStepping(
        nsds,
        ss.TimeDiscretisation(0.0, 0.05),
        ss.classicalRK4(),
        si.MoreauJeanOSI(0.5),
        nsf.LCP(),
    )
    with pytest.raises(Exception, match="setCriticalIntervalOptions"):
        s.computeOneStep()
    s.setCriticalIntervalOptions(ss.CriticalIntervalOptions(1.0))
    error = 0.0
    while s.hasNextEvent():
        s.computeOneStep()
        error = max(error, abs(ball.q()[0] - exact(s.nextTime())))
        assert (inter.lambda_python(1)[0] > 0.0) == s.isCriticalInterval()
        s.nextStep()
    assert error < 1e-5
    assert s.statistics.critical_intervals == 4

    # accumulation of the impacts until t = 8.6, then rest: the impulses balance the weight
    nsds, ball, inter = bouncing_ball(10.0)
    s = ss.HybridTimeStepping(
        nsds,
        ss.TimeDiscretisation(0.0, 0.05),
        ss.classicalRK4(),
        si.MoreauJeanOSI(0.5),
        nsf.LCP(),
    )
    s.setCriticalIntervalOptions(ss.CriticalIntervalOptions(1.0, max_per_step=500))
    impulse = 0.0
    while s.hasNextEvent():
        s.computeOneStep()
        impulse += inter.lambda_python(1)[0]
        s.nextStep()
    assert len(s.closedContacts()) == 1
    assert abs(ball.q()[0]) < 1e-14 and abs(ball.velocity()[0]) < 1e-14
    assert inter.lambda_python(1)[0] == pytest.approx(G * 0.05, rel=1e-9)
    assert impulse == pytest.approx(G * 10.0, rel=1e-9)

    # friction: a point slides on the ground from v = 1, stops at t = 1 / (mu g), then sticks
    mu = 0.25
    point = sm.LagrangianLinearTIDS(
        np.zeros(2), np.array([1.0, 0.0]), np.eye(2), sm.copy_t
    )
    point.setConstantFext(np.array([0.0, -G]), sm.copy_t)
    H = np.array([[0.0, 1.0], [1.0, 0.0]], order="F")
    inter = sm.Interaction(
        sm.NewtonImpactFrictionNSL(0.5, 0.0, mu, 2), sm.LagrangianLinearTIR(H)
    )
    nsds = sm.NonSmoothDynamicalSystem(0.0, 1.0)
    nsds.insertDynamicalSystem(point)
    nsds.link(inter, point)
    s = ss.HybridTimeStepping(
        nsds,
        ss.TimeDiscretisation(0.0, 0.05),
        ss.classicalRK4(),
        si.MoreauJeanOSI(0.5),
        nsf.FrictionContact(2, sn.solver_ids.SICONOS_FRICTION_2D_LEMKE),
    )
    s.setCriticalIntervalOptions(ss.CriticalIntervalOptions(1.0))
    directions = []
    while s.hasNextEvent():
        s.computeOneStep()
        if s.slidingDirections() and s.slidingDirections()[0] not in directions:
            directions.append(s.slidingDirections()[0])
        s.nextStep()
    assert directions == [1, 0]
    assert point.q()[0] == pytest.approx(0.5 / (mu * G), rel=1e-6)
