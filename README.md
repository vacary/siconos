# Siconos

[![Pipeline Status](https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/badges/main/pipeline.svg)](https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos/-/commits/main)
[![Release](https://img.shields.io/badge/release-2026--12--1-blue.svg)](RELEASE_NOTES.md)
[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://github.com/siconos/siconos/blob/main/COPYING)

**A software package for the modeling and simulation of nonsmooth dynamical systems in C++ and Python.**

**Current release: 2026-12-1** (version 2026.12.1), see the [release notes](RELEASE_NOTES.md) and
the [Changelog](Changelog). Use the same version of
[siconos-tutorials](https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials).

> 📚 **Examples and Tutorials**: Most examples and tutorials are in the separate **[siconos-tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials)** repository. Please ensure you use **consistent versions** of siconos and siconos-tutorials (e.g., both `main` branch or both same release version).

> 📖 **Documentation**: check **[getting started, install, user or developer guides, complete (C++ and python) API reference ...](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos)**

[Homepage](http://siconos.org) |
[Documentation](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos) |
[Tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials) |
[GitLab](https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos)

---

## What is Siconos?

Siconos is an open-source scientific software package designed for modeling and simulating **nonsmooth dynamical systems** - systems where the dynamics are not continuous due to phenomena like impacts, friction, switches, or constraints.

### Key Application Areas

| Domain | Examples |
|--------|----------|
| **Mechanical Systems** | Rigid body dynamics with contact and friction, multibody systems, granular materials |
| **Electrical Circuits** | Power converters, rectifiers, PLLs, ADCs with ideal components |
| **Control Systems** | Sliding mode control, hybrid systems |
| **Biology** | Gene regulatory networks |
| **Optimization** | Complementarity systems, variational inequalities |

---

## Quick Start

### Option 1: Try Online (No Installation)

Run Siconos directly in your browser via Binder:

[![Binder](https://plmbinder.math.cnrs.fr/binder/badge_logo.svg)](https://plmbinder.math.cnrs.fr/binder/v2/git/https%3A%2F%2Fgricad-gitlab.univ-grenoble-alpes.fr%2Fnonsmooth%2Fsiconos-tutorials.git/HEAD)

**Best for:** Testing the software, tutorials, lightweight demos

### Option 2: Docker (Recommended for Development)

Prerequisite: [Docker](https://docs.docker.com/get-docker/)

```bash
# Jupyter Lab with Siconos and tutorials
docker run --rm -p 8888:8888 -ti \
  gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials/siconoslab-main:latest

# Or command-line only
docker run --rm --entrypoint /bin/bash -ti \
  gricad-registry.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials/siconoslab-main:latest
```

### Option 3: Build from Source

```bash
# Clone the repository
git clone https://github.com/siconos/siconos.git
cd siconos

# Configure and build
cmake -S . -B build
cmake --build build -j$(nproc)

# Or select components with WITH_<component> options, e.g. only numerics and kernel:
# cmake -S . -B build -DWITH_control=OFF -DWITH_mechanics=OFF -DWITH_io=OFF
# (externals, numerics, kernel, control, mechanics and io are ON by default,
#  mechanisms and vkernel are OFF; dependencies are added automatically)

# Or use a configuration file:
# cmake -S . -B build -DUSER_OPTIONS_FILE=config_samples/default.cmake

# Run tests (optional)
ctest --test-dir build

# Install
cmake --install build
```

📖 [Detailed installation guide](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos/install_guide/index.html)

---

## Main Components

The components have a C or C++ API; those marked *Python* also have a Python API, which may cover
only part of the classes.
Design notes on the schemes and solvers are in [docs/devel](docs/devel).

### [siconos/numerics](numerics) (C, Python)

Solvers for the nonsmooth problems of a time step, usable on their own:
- **Friction-contact problems**: 2D/3D Coulomb friction, rolling friction, cohesive zones, in
  reduced (Delassus operator) or [global](docs/devel/GLOBAL_FRICTION_CONTACT.md) form, the
  latter for sparse FEM and large granular systems
- **Complementarity problems, variational inequalities, cones**: LCP, MLCP, NCP, relay, AVI, VI,
  second-order cone complementarity, convex QP
- **[Plasticity](docs/devel/PLASTICITY.md) and [mixed problems](docs/devel/MIXED_PROBLEMS.md)**:
  von Mises, Mohr-Coulomb and Drucker-Prager criteria, alone or coupled with frictional contacts
- **Algorithms**: nonsmooth Gauss-Seidel, semi-smooth Newton, interior point methods, ADMM and
  projected gradient methods, direct (pivoting, enumerative) solvers
- **[Sparse linear solvers](docs/devel/SPARSE_LINEAR_SOLVERS.md)**: CSparse by default; KLU,
  CHOLMOD, SuperLU, MUMPS or UMFPACK depending on the build
- A [scaled error measure](docs/devel/NATURAL_MAP_ERROR.md) common to these problems, and an
  existence check for global friction-contact problems
- Some solvers in parallel (OpenMP, PETSc) or on GPU (CUDA), optional

📖 [Numerics documentation](numerics/README.md)

### [siconos/kernel](kernel) (C++, Python)

Modeling and simulation of nonsmooth dynamical systems:
- **Dynamical systems**: Lagrangian, Newton-Euler (3D rigid bodies), first-order, with dense or
  sparse operators
- **Nonsmooth laws**: Newton impact, impact with Coulomb or rolling friction, Fremond impact with
  friction, multiple impacts, complementarity, relay, normal cone, equality constraints
- **[Time-stepping](docs/devel/TIME_STEPPING_SCHEMES.md)**: Moreau-Jean, reduced or global
  (`MoreauJeanGOSI`), with projection on the constraints, Moreau-Jean-Bilbao, Schatzman-Paoli,
  D1MinusLinear, Euler-Moreau, zero-order hold
- **[Event-driven](docs/devel/EVENT_DRIVEN_INTEGRATORS.md)**: SUNDIALS CVODE or generalized-alpha
  integration between the events

The Python API covers the most used classes; among others, the Schatzman-Paoli, D1MinusLinear,
zero-order hold and generalized-alpha integrators are only available in C++.

### [siconos/mechanics](mechanics) (C++, Python)

Bodies, contact detection and joints:
- **Collision detection**: native 2D/3D primitives, and [Bullet](https://github.com/bulletphysics/bullet3)
  for boxes, spheres, convex hulls, meshes, height maps...
- **Joints**: pivot, prismatic, cylindrical, knee, fixed, with stops, friction and couplings
- **[Finite elements](docs/devel/FEM_PLASTICITY_SCHEME.md)**: elastic and elasto-plastic solids
  with frictional contact
- **Cohesive zones** between bodies
- **CAD shapes**: contacts between [Open CASCADE](https://dev.opencascade.org) shapes, optional

### [siconos/control](control) (C++)

Control and observation of nonsmooth systems, with implicit discretizations: sliding mode
control, twisting, PID, Luenberger and sliding mode observers.

### [siconos/io](io) (C++, Python)

Mechanical scenes described in Python and stored, with their results, in versioned HDF5 files:
- `siconos_run` runs a scene, `siconos_vview` displays it (VTK), `siconos_vtkhdf` and
  `siconos_vexport` export it for ParaView, `siconos_svg` draws 2D scenes
- `siconos_info`, `siconos_filter`, `siconos_compare`: contents of these files
- `siconos_fclib_bench`: [benchmarks of the friction-contact solvers](docs/devel/FCLIB_BENCHMARK.md)
  on FCLIB problems, with performance profiles

The `siconos` command builds and runs C++ or Python user programs with their plugins.

### [siconos/mechanisms](mechanisms) (C++, optional)

Multibody systems built from CAD models (Open CASCADE), with the `siconos_mechanisms` script; no
Python bindings. `WITH_mechanisms=ON`.

### [siconos/vkernel](vkernel) (C++23, Python, experimental, optional)

Vectorized kernel for large-scale systems: structure-of-arrays storage, disks, polytopes and FEM
bodies, several time-stepping schemes. `WITH_vkernel=ON`, GCC 14 or later.

---

## Examples by Domain

The [siconos-tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials) repository contains comprehensive examples for each application area:

| Domain | Example Topics | Link |
|--------|---------------|------|
| **Mechanics** | Bouncing ball, slider-crank, gear transmission, robotics, granular materials | [Mechanics Tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials/tutorials/mechanics.html) |
| **Electronics** | Power converters, rectifiers, PLLs, circuit simulation | [Electronics Tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials/tutorials/electronics.html) |
| **Control** | Sliding mode control, state observers, hybrid systems | [Control Tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials/tutorials/control.html) |
| **Numerics** | LCP solvers, friction contact, optimization problems | [Numerics Tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials/tutorials/numerics.html) |

📁 **Browse all examples**: [siconos-tutorials repository](https://gricad-gitlab.univ-grenoble-alpes.fr/nonsmooth/siconos-tutorials/-/tree/main/examples)

---

## Example: Bouncing Ball

```python
import numpy as np
import siconos.integrators as si
import siconos.modeling as sm
import siconos.nonsmooth_formulations as snf
import siconos.simulation as ss

# Parameters
t0, T, h = 0, 10, 0.005  # Time settings
r, g, m = 0.1, 9.81, 1  # Ball properties
e = 0.9  # Restitution coefficient

# Create dynamical system (ball)
position = np.array([1.0, 0, 0])
velocity = np.zeros(3)
mass = m * np.eye(3, order="F")  # matrices in column-major order
mass[2, 2] = 2.0 / 5 * r * r

ball = sm.LagrangianLinearTIDS(position, velocity, mass, sm.alias_t)
ball.setConstantFext(np.array([-m * g, 0, 0]), sm.alias_t)

# Interaction with floor
nslaw = sm.NewtonImpactNSL(e)
relation = sm.LagrangianLinearTIR(np.array([[1.0, 0, 0]], order="F"))
interaction = sm.Interaction(nslaw, relation)

# Model
model = sm.NonSmoothDynamicalSystem(t0, T)
model.insertDynamicalSystem(ball)
model.link(interaction, ball)

# Simulation
osi = si.MoreauJeanOSI(0.5)
td = ss.TimeDiscretisation(t0, h)
osnspb = snf.LCP()
sim = ss.TimeStepping(model, td, osi, osnspb)

# Run simulation
while sim.hasNextEvent():
    sim.computeOneStep()
    sim.nextStep()

print(ball.q())
```

---

## Documentation & Resources

| Resource | Link |
|----------|------|
| **User Guide** | [https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos/users_guide/index.html](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos/users_guide/index.html) |
| **Tutorials** | [https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos-tutorials) |
| **API Reference** | [https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos/reference/index.html](https://nonsmooth.gricad-pages.univ-grenoble-alpes.fr/siconos/reference/index.html) |
| **Bug Reports** | [GitHub Issues](https://github.com/siconos/siconos/issues) |

---

## Citation

If you use Siconos in your research, please cite:

```bibtex
@software{siconos,
  title = {Siconos: A Software Package for Modeling and Simulation of Nonsmooth Dynamical Systems},
  author = {{Siconos Team}},
  url = {http://siconos.org},
  version = {2026-12-1},
  year = {2026}
}
```

---

## License

Siconos is distributed under the [Apache License, Version 2.0](COPYING).

---

**Maintained by:** The Siconos Development Team
**Contact:** [GitHub Issues](https://github.com/siconos/siconos/issues)
