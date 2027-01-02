# Rock fall: contacts of convex blocks with a terrain, and hybrid scheme

**Status** (2027-01-02): `TerrainCollisionManager` and the detection mode of `HybridTimeStepping` are implemented. The
[high-order mode](#order) in contact is a plan.

Contents:

- [Goal](#goal)
- [Contacts](#contacts)
- [Hybrid scheme with a detection](#scheme)
- [Use](#use)
- [Measurements](#measurements)
- [Trajectories are sensitive](#sensitive)
- [Limits](#limits)
- [Plan: a given order in contact](#order)

<a name="goal"></a>
## Goal

Trajectory of blocks falling on a digital elevation model, with two possible requests:

- **(a)** a given global order;
- **(b)** a good ratio between accuracy and CPU time: Runge-Kutta (RK) method of high order when no event occurs, and
  events crossed with a small step of Moreau's scheme.

This note is about (b).

<a name="contacts"></a>
## Contacts

`TerrainCollisionManager` (mechanics) replaces Bullet. Only the contacts between *the vertices of the convex hulls* and
*the triangles of the terrain* are found.

**Search.** The terrain is a surface z = s(x, y), without overhang. The triangle under a vertex is found with a horizontal
grid: the cost does not depend on the number of triangles. No bounding volume hierarchy or broad phase is needed.

**Relation** (`VertexPlaneR.hpp`). With p the vertex in the frame of the body, A a point of the triangle and n its normal:

    g(q) = n . (x_G + R(q) p - A)

- g is a smooth function of q, exact: no margin, no contact point frozen at the beginning of the step.
- g = 0 exactly on the terrain. At an edge, the gradient of g jumps.

**Edges of the terrain** (`TerrainSurface::constraints()`):

| Edge | Contacts of a vertex |
|---|---|
| ridge (convex) | the plane under the vertex only |
| valley (concave) | the plane under the vertex, and the other plane if it is close |
| between two coplanar triangles | one contact, kept when the vertex crosses the edge |

"Close" is a distance that the vertex may travel in the step, computed from the velocity and the weight of the body. There is
no parameter to choose; `setMargin()` adds a distance.

<a name="scheme"></a>
## Hybrid scheme with a detection

`HybridTimeStepping` uses this algorithm when its interaction manager gives the gaps
(`InteractionManager::providesGaps()`).

**Flight**: RK method, adaptive or not, without any interaction. After each step, the gaps are computed. If one of them is
negative, the step is shortened to end just before the contact.

**Contact**: steps of Moreau's scheme with the one-step problem of the user (friction in 3D, rolling and spinning friction).
The error of a step of length h on the positions is estimated by

    max(h |dv|, penetration created in the step)

with dv the change of the velocities.

- *Impact*: dv does not depend on h. The step is reduced to tolerance / |dv|.
- *Lasting contact*: dv is proportional to h. The step grows up to about sqrt(tolerance / acceleration).

A step is accepted if the estimate is smaller than `tolerance`, or if h = `h_min`. Otherwise it is computed again with h / 4.
With `tolerance = 0`, all the steps with contacts have the length `h_min`.

The flight starts again after a step without any reaction.

Three choices, each made after a failure in the trials:

- *A contact with a gap smaller than the tolerance is closed* (activation threshold of the integrator). Otherwise a lasting
  contact with a gap of the order of the round-off errors has a reaction in one step of two, and a flight is tried each time:
  up to 900 000 RK steps for 3 s.
- *The first contact step is computed from the closing velocity of the contacts*, not from the velocity of the block.
- *The penetration is in the estimate*. Otherwise a vertex which reaches another triangle during a step may penetrate by
  6e-5 m with a tolerance of 1e-6 m.

A failure of the one-step solver does not reject the step. This was tried: the errors are the same, and a solver which
stagnates just above its tolerance makes a simulation up to 100 times slower. These failures are counted in
`HybridStatistics::unsolved`: **check it**.

<a name="use"></a>
## Use

```python
detection = TerrainCollisionManager()  # siconos.mechanics.collision
simulation = HybridTimeStepping(
    nsds,
    1e-2,
    RungeKuttaStepOptions(h_min=1e-7, h_max=0.05, position_tolerance=1e-7),
    dormandPrince54(),
    MoreauJeanOSI(0.5),
    osnspb,
)
simulation.setContactStepOptions(
    ContactStepOptions(h_min=1e-6, h_max=1e-2, tolerance=1e-5)
)
simulation.insertInteractionManager(detection)
```

With `MechanicsHdf5Runner`, three run options: `interaction_manager` (a function of the Bullet options which returns the
manager), `build_simulation` (a function which returns the simulation), and `output_period` (results written at regular times,
whatever the steps are).

Example: `examples/mechanics/RockFall/simu_rockfall_biplan_hybrid.py` in the tutorials, with `--scheme moreau` for the
comparison.

**One simulation for each block.** The blocks do not interact. In a single simulation, all of them would follow the small
steps of the one in contact.

<a name="measurements"></a>
## Measurements

Terrain and blocks of the tutorial (4802 triangles, 10 blocks of about 40 vertices, e = 0), 3 s of motion, C++ program without
output, Apple arm64, one thread. *Error*: distance between the final position of the centre and the one of a hybrid simulation
with a tolerance of 3e-8 m. CPU: sum over the 10 blocks.

**Coulomb friction**

| Scheme | median error (m) | largest error (m) | CPU (s) |
|---|---|---|---|
| Moreau, h = 1e-3 | 1.3e-1 | 1.1 | 0.26 |
| Moreau, h = 3e-4 | 2.0e-2 | 6.5e-1 | 0.69 |
| Moreau, h = 1e-4 | 5.9e-3 | 3.9e-2 | 1.9 |
| Moreau, h = 3e-5 | 3.0e-3 | 3.4e-2 | 5.2 |
| Moreau, h = 1e-5 | 1.1e-3 | 1.2e-2 | 15.0 |
| hybrid, tolerance 1e-4 | 2.2e-2 | 2.4e-1 | 0.073 |
| hybrid, tolerance 1e-5 | 2.9e-3 | 5.2e-2 | 0.14 |
| hybrid, tolerance 1e-6 | 3.2e-4 | 1.1e-2 | 0.37 |
| hybrid, tolerance 1e-7 | 2.9e-4 | 2.5e-3 | 0.95 |

**With rolling friction** (mu_r = 0.4 m and 0.1 m)

| Scheme | median error (m) | 3rd quartile (m) | CPU (s) |
|---|---|---|---|
| Moreau, h = 1e-3 | 4.5e-2 | 2.0e-1 | 0.81 |
| Moreau, h = 3e-4 | 3.7e-2 | 3.6e-1 | 1.9 |
| Moreau, h = 1e-4 | 9.9e-2 | 2.7e-1 | 4.2 |
| Moreau, h = 3e-5 | 8.5e-3 | 1.4e-1 | 11.7 |
| hybrid, tolerance 1e-4 | 8.7e-2 | 2.9e-1 | 0.31 |
| hybrid, tolerance 1e-5 | 1.9e-2 | 1.2e-1 | 0.77 |
| hybrid, tolerance 1e-6 | 4.1e-2 | 2.6e-1 | 1.75 |
| hybrid, tolerance 1e-7 | 5.8e-3 | 1.7e-1 | 3.8 |

For the same median error:

- *Coulomb friction*: the hybrid scheme is about 10 times faster for 2 cm, and about 40 times faster for 1 to 3 mm.
- *Rolling friction*: **the errors do not decrease regularly, for both schemes** (see [below](#sensitive)), and no precise gain can
  be given. For the smallest errors, below 1 cm, the hybrid scheme is about 3 times faster. The blocks are in contact during a
  large part of the time, and the flights are short.

The gain depends on the part of the time spent in flight.

<a name="sensitive"></a>
## Trajectories are sensitive

With rolling friction, the reduction of the step does not always lead to *one* limit, for both schemes. Two cases were studied,
with the blocks of `rocks_generator.py` before the correction of their mass and inertia (2027-01-02; the trajectories are
different now):

- *Block 3*: two final positions at a distance of 1 m. For 8 steps between 2e-3 s and 6e-5 s, Moreau's scheme gives one or the
  other, in no order, and so does the hybrid scheme with its tolerance. They separate after an impact near t = 1.92 s.
- *Block 0*: after t = 1.22 s, with two contacts on the same plane, the same position and the same velocity, **two different
  sets of reactions satisfy the contact laws**: normal reactions of (0.37, 0.49) or (0.02, 0.85) times the weight. The
  decelerations differ. The friction problem has several solutions there, and the solver gives one of them.

On 20 s, the final positions of some of the 10 blocks vary by metres, with both schemes. **The useful result of a rock fall
study is then the distribution over many blocks**, not one trajectory. A large tolerance may be enough for that; this was not
checked on a large number of blocks. In the tutorial, on 6 s with rolling friction, the steps of the 10 blocks take 1.3 s
with a tolerance of 1e-5 m, against 13.1 s with Moreau's scheme and h = 1e-4 s.

<a name="limits"></a>
## Limits

- *Not detected*: an edge or a face of a block against a ridge or a peak between its vertices; contacts between blocks.
  Overhangs and vertical faces are not possible. The vertices of the block must be close compared with the size of the
  triangles.
- *Moving terrain*: no.
- *Order*: p in the flights only. The impacts and the contacts add an error which depends on the contact tolerance.
- *Output*: writing the results with `MechanicsHdf5Runner` takes about 5 ms each time, more than most of the steps. Choose
  `output_period` accordingly.
- *Not measured*: e > 0 on the terrain, accumulations of impacts included.

<a name="order"></a>
## Plan: a given order in contact

Option (a). *Not implemented.* The closed contacts would be constraints of the RK method, as in
[HYBRID_TIME_STEPPING_FRICTION.md](HYBRID_TIME_STEPPING_FRICTION.md). What is missing:

1. **Edges of the triangles as events**: the plane of a contact changes when the vertex crosses an edge. The velocity jumps at
   a valley, and the vertex may take off at a ridge.
2. **Friction in 3D** (stage H6d): the direction of sliding is singular when the sliding velocity vanishes.
3. **Redundant contacts in 3D** (stage H6e): a face on a plane. To be designed.
4. **Rolling friction**: two more states for each contact (rolling or not). Not studied.

The several solutions found for block 0 are a question for this plan: an order of convergence has a meaning only towards one
solution. *Proposal: start with Coulomb friction only, and one block sliding on a plane then across an edge.*
