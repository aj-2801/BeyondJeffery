<h1 align="center">BeyondJeffery</h1>

<p align="center">
  <b>Finite-inertia dynamics of a slender fiber in any linear flow</b><br>
  inertial slender-body theory &nbsp;·&nbsp; transient Fourier-space outer solution &nbsp;·&nbsp; Fortran + MPI
</p>

<p align="center">
  <img alt="Fortran" src="https://img.shields.io/badge/Fortran-90%2B-734F96?logo=fortran&logoColor=white">
  <img alt="MPI" src="https://img.shields.io/badge/parallel-MPI-0B5394">
  <img alt="Method" src="https://img.shields.io/badge/method-inertial%20SBT%20%2B%20Fourier%20characteristics-2E7D32">
  <a href="https://arxiv.org/abs/2612.27686"><img alt="arXiv" src="https://img.shields.io/badge/arXiv-2612.27686-B31B1B?logo=arxiv&logoColor=white"></a>
  <img alt="Source" src="https://img.shields.io/badge/source-released%20on%20journal%20publication-lightgrey">
</p>

<p align="center">
  <img src="media/bj_settling_shear.gif" width="100%" alt="Orientation paths of a settling fiber in simple shear at three shear Reynolds numbers, ending in three different states">
</p>
<p align="center"><sub><b>Same fiber, same gravity, three different fates.</b> A fiber (aspect ratio κ = 20, Archimedes number Ar = 0.1) settles along the flow direction of a vertical simple shear flow and is released on the same Jeffery orbit (C = 1) every time. Only the shear Reynolds number Re<sub>Γ</sub> changes. The curves are the paths traced by the two fiber ends on the unit sphere of orientations.</sub></p>

---

In 1922 Jeffery showed that a rigid ellipsoid in Stokes flow rotates on closed, periodic orbits. A century later, the **Jeffery orbit** is still the textbook answer for how elongated particles turn in a flow. It assumes zero Reynolds number, though. Fibers in paper-making suspensions, ice crystals in clouds and microplastic filaments in the ocean settle and are sheared at Reynolds numbers of order one. There, **fluid inertia** selects the orbit, sets the settling orientation and changes the rotation rate.

`BeyondJeffery` computes the translation, rotation, force distribution and disturbance flow of a rigid slender fiber that moves through **any linear flow** u<sup>∞</sup> = **r**·**Γ**(t): shear, extension, rotation or any combination, with or without gravity. Fluid inertia is retained at both the fiber-length and the fiber-diameter scales. The fiber is never meshed. A transient, linearized Navier–Stokes outer solution at the scale of the fiber length is solved in Fourier space along wave-vector characteristics. It is matched to a quasi-two-dimensional Navier–Stokes inner solution at the scale of the fiber diameter through an inertial slender-body theory (SBT) integral equation.

## What it captures

<table>
  <tr>
    <td width="50%"><img src="media/bj_settling_quiescent.gif" width="100%" alt="A fiber released at 45 degrees turning broadside as it settles"></td>
    <td width="50%" valign="middle">
      <h3>Settling in still fluid</h3>
      In Stokes flow a settling fiber keeps whatever orientation it starts with. At finite Reynolds number an inertial torque turns it broadside. Here a fiber with κ = 50 and Ar = 10 (settling Reynolds number Re<sub>l</sub> ≈ 6), released at 45°, becomes horizontal within about 2&nbsp;l²/ν.<br><br>
      The solver follows the whole transient: the fiber accelerates, the disturbance flow develops from rest, and the fiber turns. It does not assume that the flow is quasi-steady.
    </td>
  </tr>
  <tr>
    <td valign="middle">
      <h3>Rotation in planar extension</h3>
      Jeffery's theory has a fiber in the extensional plane turn towards the stretching axis at a rate proportional to sin&nbsp;2φ. Fluid inertia changes that angular dependence by adding higher harmonics, starting at O(Re<sub>E</sub>).<br><br>
      At Re<sub>E</sub> = 10 a κ = 100 fiber first rotates about 5% <i>slower</i> than Jeffery's rate (near φ ≈ 60°) and then up to 50% <i>faster</i> as it nears the stretching axis. At Re<sub>E</sub> = 0.1 the solver recovers Jeffery's rate to within 1%. The dots and grey lines show the imposed flow only.
    </td>
    <td><img src="media/bj_extension.gif" width="100%" alt="A fiber rotating towards the stretching axis of a planar extensional flow, with an inset of rotation rate relative to Jeffery's prediction"></td>
  </tr>
  <tr>
    <td><img src="media/bj_shear_drift.gif" width="100%" alt="The two ends of a fiber in simple shear tracing paths on the unit sphere as the fiber drifts onto the tumbling orbit"></td>
    <td valign="middle">
      <h3>Drift across Jeffery orbits in shear</h3>
      In Stokes flow a fiber in simple shear repeats the same Jeffery orbit forever, and which orbit depends only on how it started. Fluid inertia removes this degeneracy.<br><br>
      At a shear Reynolds number Re<sub>Γ</sub> = 10, a neutrally buoyant κ = 20 fiber drifts across orbits and within Γt ≈ 175 ends up <b>tumbling in the flow–gradient plane</b>.
    </td>
  </tr>
</table>

## How it works

<p align="center"><img src="media/sbt_concept.png" width="80%" alt="Standard, weakly inertial and inertial slender-body theory compared through their inner and outer regions"></p>

<sub>Slender-body theories split the flow into an outer region at the scale of the fiber length and an inner region at the scale of the diameter. Standard SBT (Batchelor) uses Stokes flow in both; weakly inertial SBT (Khayat &amp; Cox) adds inertia in the outer region only. The inertial SBT of <a href="https://arxiv.org/abs/2607.02993">Joshi et al.</a> (right) also keeps inertia in the inner region, through a two-dimensional Navier–Stokes solution, for a fiber translating steadily. <b>This code extends it to a fiber that translates and rotates in a time-dependent linear flow</b> (<a href="https://arxiv.org/abs/2612.27686">Joshi &amp; Koch</a>): the outer problem becomes the transient linearized Navier–Stokes equations in a frame attached to the fiber, including convection by the imposed flow.</sub>

```mermaid
flowchart TB
    FT["<b>Line force</b><br/>f(s) along the fiber,<br/>Fourier transformed"]
    CH["<b>Characteristics</b><br/>advance k and û in Fourier space;<br/>subtract the analytic Stokeslet"]
    IFT["<b>Inverse transform</b><br/>on the fiber axis only,<br/>MPI-distributed quadrature"]
    SBT["<b>Inertial SBT</b><br/>integral equation and<br/>force/torque balance"]
    P["<b>Fiber motion</b><br/>new U, Ω; advance<br/>orientation p"]
    FT --> CH --> IFT --> SBT
    SBT -- "iterate until U and Ω<br/>converge each step" --> FT
    SBT --> P
```

1. The current force distribution along the fiber is transformed to Fourier space.
2. Wave vectors and the Fourier-space disturbance are advanced along characteristics. Each point of the spherical k-grid evolves independently, so the update parallelizes naturally.
3. The singular Stokes contribution, which the inner solution already contains, is subtracted analytically. Only the smooth remainder is transformed back.
4. The inverse transform is evaluated only at points on the fiber axis, not on a 3-D grid.
5. The SBT integral equation, with Reynolds-number-dependent inner matching coefficients, returns a new force distribution together with the fiber's translational and angular velocities. Steps 1 to 5 repeat until these converge, and then the fiber moves.

The full formulation is in [`docs/theory.md`](docs/theory.md), the discretization, quadrature, MPI layout and convergence checks are in [`docs/numerics.md`](docs/numerics.md), and every input parameter is described in [`docs/input_parameters.md`](docs/input_parameters.md).

## Validation against experiment

<p align="center"><img src="media/bj_settling_results.png" width="100%" alt="Tilt angle against time, and rotation rate and settling speed against inclination compared with experiments"></p>

<sub><b>(a)</b> Tilt of a κ = 50, Ar = 10 fiber released at 45°. The full transient calculation, which follows the disturbance flow as it develops from rest, turns more slowly than either quasi-steady model. <b>(b, c)</b> Rotation rate and settling speed of a κ = 20 cylinder (settling Reynolds number ≈ 1.6 based on the half-length) against its inclination φ from the vertical, compared with the experiments of Roy et al. (2019). All three models capture the settling speed. The rotation rate separates them: QS-1, a quasi-steady model with Stokes-flow resistance to rotation, over-predicts it, while QS-2 and the full transient calculation agree with experiment. QS-2 is an improved quasi-steady model, proposed with this work, that uses Oseen-flow rotational resistance and so accounts for the settling motion carrying away the disturbance that the rotation creates. For a κ = 100 fiber (Re ≈ 8.6) the gap between QS-1 and experiment widens. Experimental rotation rates are inferred from the quasi-steady torques reported by Roy et al.</sub>

<details>
<summary><b>More: comparison with small-Reynolds-number theory in shear</b></summary>
<br>
<p align="center"><img src="examples/neutrally%20buoyant%20fiber%20in%20simple%20shear/trajectory_comp_asp20_Re1.jpg" width="60%" alt="Orientation trajectory of a fiber in shear from the solver and from small-Reynolds-number theory"></p>
<sub>Orientation trajectory of a neutrally buoyant κ = 20 fiber in simple shear at Re<sub>Γ</sub> = 1: linear-flow SBT (red) against small-Re<sub>Γ</sub> asymptotic theory (blue, dashed). Further result figures are in <a href="examples/"><code>examples/</code></a>.</sub>
</details>

## At a glance

| | |
|---|---|
| **Imposed flow** | Any linear flow u<sup>∞</sup> = **r**·**Γ**(t) with tr **Γ** = 0 (shear, planar or axisymmetric extension, solid-body rotation and their combinations), plus a uniform stream, gravity, and external forces and torques |
| **Fiber** | Rigid slender body (κ ≫ 1; κ = 20 to 100 in the examples), freely moving or with prescribed motion, with or without particle inertia |
| **Fluid inertia** | Length-scale Reynolds numbers for translation, rotation and the imposed flow, from 0.01 to about 10 in the examples. Diameter-scale inertia enters through Re<sub>D</sub>-dependent matching coefficients, with a Stokes inner solution as an option |
| **Outer solver** | Transient linearized Navier–Stokes in a fiber-attached frame, solved in Fourier space along wave-vector characteristics (Crank–Nicolson for **k**, implicit Euler for û) |
| **Grid and quadrature** | Spherical (k, θ, φ) Fourier grid with radial clustering near k = 0; Simpson's rule on uniform and non-uniform spacing; velocity evaluated only on the fiber axis |
| **Parallelism** | MPI decomposition of the Fourier grid in all three directions, with the inverse transform reduced across ranks |
| **Validated against** | Jeffery's rotation rate as Re → 0 (within 1% at Re<sub>E</sub> = 0.1), small-Re<sub>Γ</sub> asymptotic theory in shear, and the settling-fiber experiments of Roy et al. (2019) |
| **Code** | About 2,300 lines of Fortran (source to be released on journal publication, see [Code availability](#code-availability)) |

## Repository contents

```text
.
├── docs/
│   ├── theory.md             fiber-attached frame, inertial SBT integral equation, Fourier-space outer problem
│   ├── numerics.md           characteristics, singular-part removal, spherical grid, quadrature, MPI, iteration
│   └── input_parameters.md   parameter-by-parameter reference, with shear and extension examples
├── examples/                 result figures for settling, shear and settling-in-shear cases
├── input/input_file          representative namelist input
├── media/                    figures and animations used in this README
├── scripts/                  Makefile and example MPI run script
└── CITATION.cff
```

## Code availability

The paper describing the theory implemented in this code is available as [arXiv:2612.27686](https://arxiv.org/abs/2612.27686) and has been submitted to the *Journal of Fluid Mechanics*. The Fortran source is kept in a private repository for now and will be released here once that paper has been published in the journal. This repository already holds the full theoretical and numerical documentation, a representative input file, example results and the build and run scripts. If you would like to use the code for research before then, please get in touch.

<details>
<summary><b>Build and run (once the source is released)</b></summary>
<br>

**Requirements:** an MPI Fortran compiler (e.g. `mpifort`), an MPI implementation, BLAS, LAPACK, ScaLAPACK and Make; MATLAB or Python for optional post-processing. The supplied Makefile targets Ubuntu or WSL (`-lscalapack-openmpi -llapack -lblas`); adjust the library names for your system. The code is written for distributed-memory Linux machines.

The Makefile in `scripts/` compiles the `.f90` files in the folder it is run from, so place it next to the source files:

```bash
make          # builds ./FiberLinearFlow_prog
make clean    # removes objects, modules and the executable
```

The number of MPI ranks must equal `Nproc_k × Nproc_theta × Nproc_phi` from the input file (32 in the sample input):

```bash
mpirun -np 32 ./FiberLinearFlow_prog   # or: bash scripts/run_example.sh
```

The namelist sets the MPI decomposition, time step and end time, restart options, fluid and fiber properties, inner drag model, fiber inertia and motion mode, Fourier-grid size and clustering, fiber-axis resolution, initial orientation and velocities, imposed uniform flow and velocity gradient, gravity, external force and torque, and the output directory. [`docs/input_parameters.md`](docs/input_parameters.md) gives worked inputs for simple shear and planar extension.

**Before trusting a new regime,** check convergence with respect to the Fourier-grid extent and resolution, radial clustering, fiber-axis resolution, time step and iteration tolerances. The Fourier-space calculation can be expensive, so production cases may need many MPI ranks and substantial memory.
</details>

## Publications

- A. Joshi and D. L. Koch, *Inertial slender-body theory for a particle translating and rotating in a linear velocity field*, [arXiv:2612.27686](https://arxiv.org/abs/2612.27686) (2026), submitted to the *Journal of Fluid Mechanics*. The theory implemented in this code.
- A. Joshi, A. Roy, A. Sharma and D. L. Koch, *An inertial slender-body theory*, [arXiv:2607.02993](https://arxiv.org/abs/2607.02993) (2026). The steady-translation theory that this code extends, including the inner matching coefficients.

**Companion code:** [Fiber_DNS_SBT](https://github.com/aj-2801/Fiber_DNS_SBT) couples the same inertial SBT to a pseudo-spectral DNS to simulate many fibers settling through homogeneous isotropic turbulence, with two-way coupling.

## Citation

If this work is useful to you, please cite the papers above. GitHub's **Cite this repository** button (generated from [`CITATION.cff`](CITATION.cff)) gives a citation for the code; it will be updated with the journal reference once the linear-flow paper is published.

## Authors

**Anmol Joshi** and **Donald L. Koch**<br>
Robert Frederick Smith School of Chemical and Biomolecular Engineering, Cornell University, Ithaca, NY, USA

## License

No license has been assigned yet. You may view the material here, but reuse, modification or redistribution needs the authors' permission. A license will be added when the source code is released.
