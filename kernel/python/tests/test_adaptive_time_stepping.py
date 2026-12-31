# SPDX-FileCopyrightText: INRIA
#
# SPDX-License-Identifier: Apache-2.0
#
# Siconos is a program dedicated to modeling, simulation and control
# of non smooth dynamical systems.
"""Python tests of the rejection of a step and of AdaptiveTimeStepping."""

import math

import numpy as np
import pytest
import siconos.integrators as si
import siconos.modeling as sm
import siconos.nonsmooth_formulations as nsf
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
