# Input parameters

This document describes the parameters in the Fortran namelist input used by the linear-flow inertial slender-body theory solver.

The example input file uses a namelist named `parameters`:

```fortran
&parameters
    ...
/
```

Blank lines and lines beginning with `!` are ignored. Fortran namelist variables are generally case-insensitive, but using the capitalization shown in the sample input is recommended for consistency.

All dimensional quantities must be supplied in a mutually consistent system of units. If the solver is run in nondimensional form, all quantities must use the same nondimensionalization.

---

## 1. MPI decomposition

| Parameter | Type | Description |
|---|---:|---|
| `Nproc_k` | Integer | Number of MPI partitions in the radial-wavenumber direction. |
| `Nproc_theta` | Integer | Number of MPI partitions in the polar-angle direction. |
| `Nproc_phi` | Integer | Number of MPI partitions in the azimuthal-angle direction. |

The intended total number of MPI processes is typically

$$N_{\mathrm{MPI}}=Nproc\_k\times Nproc\_theta\times Nproc\_phi.$$

For the sample input,

$$N_{\mathrm{MPI}}=8\times4\times1=32.$$

The number of MPI ranks used to launch the executable should match this decomposition. The grid dimensions should also be compatible with the selected partitioning; depending on the implementation, divisibility of the grid sizes by the corresponding process counts may be required.

Example:

```bash
mpirun -np 32 ./linear_flow_sbt input_file
```

---

## 2. Time integration

| Parameter | Type | Description |
|---|---:|---|
| `MaxStep` | Integer | Maximum number of physical time steps. |
| `EndTime` | Real | Final simulation time. |
| `deltat` | Real | Physical time-step size. |

The simulation is limited by both `MaxStep` and `EndTime`. Choose `deltat` using a temporal-convergence study.

Example:

```fortran
MaxStep = 20000
EndTime = 2000.d0
deltat = 1.d-2
```

---

## 3. Restart controls

| Parameter | Type | Allowed values | Description |
|---|---:|---:|---|
| `restart` | Integer | `0`, `1` | Selects a new calculation or a restart calculation. |
| `timestep_restart` | Integer | Non-negative integer | Time-step index from which the calculation is restarted. Used only when `restart = 1`. |

Interpretation:

- `restart = 0`: begin a new simulation.
- `restart = 1`: read a previously saved state and continue from `timestep_restart`.

The restart-file naming convention and required files depend on the solver implementation and output directory structure.

---

## 4. Fluid and fiber properties

| Parameter | Type | Description |
|---|---:|---|
| `mu` | Real | Dynamic viscosity of the fluid, $\mu$. |
| `rho_fluid` | Real | Fluid density, $\rho_f$. |
| `kappa` | Real | Fiber aspect ratio, $\kappa=l/a_0$, where $l$ is the fiber half-length and $a_0$ is the characteristic cross-sectional radius. |
| `l_fiber` | Real | Fiber half-length, $l$. |
| `rho_fiber` | Real | Fiber density, $\rho_p$. |

The kinematic viscosity is

$$\nu=\frac{\mu}{\rho_f}.$$

The fiber aspect ratio is

$$\kappa=\frac{l}{a_0}.$$

Therefore, the characteristic radius associated with the specified values is

$$a_0=\frac{l}{\kappa}.$$

Example:

```fortran
mu = 1.d0
rho_fluid = 1.d0
kappa = 50.d0
l_fiber = 1.d0
rho_fiber = 2.d0
```

---

## 5. Inner SBT drag model

| Parameter | Type | Allowed values | Description |
|---|---:|---:|---|
| `inner_SBT_drag` | Integer | `0`, `1` | Selects the drag model used in the inner SBT problem. |

Interpretation:

- `inner_SBT_drag = 0`: use the Stokes drag relation.
- `inner_SBT_drag = 1`: use the finite-inertia drag relation.

This option selects the inner drag relation used by the inertial SBT model.

---

## 6. Fiber inertia and motion mode

### 6.1 Fiber inertia

| Parameter | Type | Allowed values | Description |
|---|---:|---:|---|
| `fiber_inertia` | Integer | `0`, `1` | Determines whether the finite mass and moment of inertia of the fiber are retained. |

Interpretation:

- `fiber_inertia = 0`: neglect particle inertia and determine the fiber motion from instantaneous force and torque balances.
- `fiber_inertia = 1`: retain particle inertia and advance the translational and angular velocities using Newton's equations.

### 6.2 Prescribed or freely evolving motion

| Parameter | Type | Allowed values | Description |
|---|---:|---:|---|
| `moveatprescribed` | Integer | `0`, `1` | Selects prescribed fiber motion or dynamically determined motion. |

Interpretation:

- `moveatprescribed = 1`: impose the translational and angular velocities specified by `Ufiber`, `Vfiber`, `Wfiber`, `OmegaX`, `OmegaY`, and `OmegaZ`.
- `moveatprescribed = 0`: allow the fiber velocity and rotation rate to evolve dynamically.

The main combinations are:

| `moveatprescribed` | `fiber_inertia` | Fiber motion |
|---:|---:|---|
| `1` | `0` or `1` | Prescribed translation and rotation. |
| `0` | `1` | Motion obtained from Newton's translational and rotational equations. |
| `0` | `0` | Motion obtained from the instantaneous force-free and torque-free constraints, together with any imposed body force, external force, or external torque. |

When `moveatprescribed = 0`, the specified velocity components may serve as initial conditions or initial guesses, depending on the implementation.

---

## 7. Fourier-space grid

| Parameter | Type | Description |
|---|---:|---|
| `N_k` | Integer | Number of retained radial grid points in Fourier space. |
| `N_theta` | Integer | Number of retained polar-angle grid points. |
| `N_phi` | Integer | Number of retained azimuthal-angle grid points. |
| `delta_k_min` | Real | Minimum radial grid increment near $k=0$. |
| `cluster_param` | Real or Integer | User-specified parameter controlling radial clustering near $k=0$. |

The Fourier domain is a spherical grid described by the radial coordinate $k$, polar angle $\vartheta_k$, and azimuthal angle $\varphi_k$.

The angular grids are uniform. The radial grid may be nonuniform and clustered near $k=0$.

According to the supplied input-file comments, the radial increment is defined as

$$\Delta k(n)=\Delta k_{\min}+\frac{(n-1)^2}{C},$$

where $\Delta k_{\min}$ is `delta_k_min` and $C$ is `cluster_param`.

With this definition:

- `delta_k_min` controls the smallest radial increment;
- a smaller positive `cluster_param` produces more rapid growth of $\Delta k(n)$ away from $k=0$;
- a larger `cluster_param` produces weaker variation in the radial spacing.

The exact construction of the cumulative radial coordinates from these increments should follow the implementation.

Example:

```fortran
N_k = 50
N_theta = 40
N_phi = 50

delta_k_min = 0.002d0
cluster_param = 10000
```

The inverse Fourier transform uses all retained grid points with the code's Simpson quadrature. Do not manually remove points to create a textbook `1-4-2-...-4-1` pattern unless the implementation explicitly requires it.

Grid-convergence studies should vary:

- `N_k`, `N_theta`, and `N_phi`;
- `delta_k_min`;
- `cluster_param`;
- the resulting minimum and maximum represented wavenumbers.

---

## 8. Fiber-axis discretization

| Parameter | Type | Description |
|---|---:|---|
| `N_fiber` | Integer | Number of numerical points used along the fiber axis. |

These points are used to represent the axial force distribution and to evaluate the non-singular real-space velocity disturbance entering the SBT integral equation.

Example:

```fortran
N_fiber = 20
```

Convergence with respect to `N_fiber` should be checked, particularly for strongly varying force distributions or high-aspect-ratio fibers.

---

## 9. Initial fiber orientation

| Parameter | Type | Description |
|---|---:|---|
| `px` | Real | Initial $x$-component of the fiber orientation vector. |
| `py` | Real | Initial $y$-component of the fiber orientation vector. |
| `pz` | Real | Initial $z$-component of the fiber orientation vector. |

The initial orientation is

$$\mathbf{p}(0)=\begin{bmatrix}px\\py\\pz\end{bmatrix}.$$

The components should satisfy

$$px^2+py^2+pz^2=1.$$

The sample values are normalized to within rounding error:

```fortran
px = 0.433d0
py = 0.5d0
pz = 0.75d0
```

---

## 10. Initial or prescribed angular velocity

| Parameter | Type | Description |
|---|---:|---|
| `OmegaX` | Real | $x$-component of the fiber angular velocity. |
| `OmegaY` | Real | $y$-component of the fiber angular velocity. |
| `OmegaZ` | Real | $z$-component of the fiber angular velocity. |

The angular-velocity vector is

$$\mathbf{\Omega}=\begin{bmatrix}OmegaX\\OmegaY\\OmegaZ\end{bmatrix}.$$

When `moveatprescribed = 1`, these values prescribe the fiber angular velocity. When `moveatprescribed = 0`, they are used as the initial angular velocity or initial iterative estimate, depending on the solver implementation.

The present SBT formulation considers the component of rotation that changes the fiber orientation; spin about the fiber symmetry axis is outside the modeled outer disturbance.

---

## 11. Initial or prescribed translational velocity

| Parameter | Type | Description |
|---|---:|---|
| `Ufiber` | Real | $x$-component of the fiber translational velocity. |
| `Vfiber` | Real | $y$-component of the fiber translational velocity. |
| `Wfiber` | Real | $z$-component of the fiber translational velocity. |

The translational velocity is

$$\mathbf{U}=\begin{bmatrix}Ufiber\\Vfiber\\Wfiber\end{bmatrix}.$$

When `moveatprescribed = 1`, these values prescribe the fiber velocity. When `moveatprescribed = 0`, they are used as initial values or initial iterative estimates.

---

## 12. Imposed uniform fluid velocity

| Parameter | Type | Description |
|---|---:|---|
| `U_far_Imposed` | Real | Imposed uniform far-field velocity in the $x$ direction. |
| `V_far_Imposed` | Real | Imposed uniform far-field velocity in the $y$ direction. |
| `W_far_Imposed` | Real | Imposed uniform far-field velocity in the $z$ direction. |

The uniform imposed velocity is

$$\mathbf{U}_{\infty,0}=\begin{bmatrix}U\_far\_Imposed\\V\_far\_Imposed\\W\_far\_Imposed\end{bmatrix}.$$

These components supplement the imposed linear velocity field.

---

## 13. Imposed fluid-velocity gradient

The nine parameters below specify the Cartesian components of the imposed velocity-gradient tensor.

| Parameter | Meaning |
|---|---|
| `Fardudx` | $\partial u^\infty/\partial x$ |
| `Fardudy` | $\partial u^\infty/\partial y$ |
| `Fardudz` | $\partial u^\infty/\partial z$ |
| `Fardvdx` | $\partial v^\infty/\partial x$ |
| `Fardvdy` | $\partial v^\infty/\partial y$ |
| `Fardvdz` | $\partial v^\infty/\partial z$ |
| `Fardwdx` | $\partial w^\infty/\partial x$ |
| `Fardwdy` | $\partial w^\infty/\partial y$ |
| `Fardwdz` | $\partial w^\infty/\partial z$ |

The tensor represented by these inputs is

$$\mathbf{\Gamma}=\nabla\mathbf{u}^{\infty}=\begin{bmatrix}Fardudx&Fardudy&Fardudz\\Fardvdx&Fardvdy&Fardvdz\\Fardwdx&Fardwdy&Fardwdz\end{bmatrix}.$$

For an incompressible imposed flow,

$$Fardudx+Fardvdy+Fardwdz=0.$$

### Example: simple shear

For a simple shear with flow in $x$, gradient in $y$, and shear rate $\dot{\gamma}$,

$$u^\infty=\dot{\gamma}y,\qquad v^\infty=0,\qquad w^\infty=0.$$

The corresponding entries are

```fortran
Fardudx = 0.d0
Fardudy = shear_rate
Fardudz = 0.d0

Fardvdx = 0.d0
Fardvdy = 0.d0
Fardvdz = 0.d0

Fardwdx = 0.d0
Fardwdy = 0.d0
Fardwdz = 0.d0
```

### Example: planar extensional flow

For planar extension with extension rate $\dot{\epsilon}$,

$$u^\infty=\dot{\epsilon}x,\qquad v^\infty=-\dot{\epsilon}y,\qquad w^\infty=0.$$

The corresponding entries are

```fortran
Fardudx = extension_rate
Fardudy = 0.d0
Fardudz = 0.d0

Fardvdx = 0.d0
Fardvdy = -extension_rate
Fardvdz = 0.d0

Fardwdx = 0.d0
Fardwdy = 0.d0
Fardwdz = 0.d0
```

---

## 14. Gravity

| Parameter | Type | Description |
|---|---:|---|
| `gravity_Imposed` | Real | Magnitude of the gravitational acceleration used by the solver. Set to zero to disable gravity. |
| `gx` | Real | $x$-component of the gravity direction. |
| `gy` | Real | $y$-component of the gravity direction. |
| `gz` | Real | $z$-component of the gravity direction. |

The gravity vector is interpreted as

$$\mathbf{g}=gravity\_Imposed\begin{bmatrix}gx\\gy\\gz\end{bmatrix}.$$

The direction components should satisfy

$$gx^2+gy^2+gz^2=1.$$

When `gravity_Imposed = 0`, the direction components do not affect the dynamics.

The net gravitational or buoyancy-corrected force appearing in the particle equation is

$$(\rho_p-\rho_f)V_p\mathbf{g}.$$

---

## 15. External force

| Parameter | Type | Description |
|---|---:|---|
| `F_ext_X` | Real | $x$-component of the externally applied force on the fiber. |
| `F_ext_Y` | Real | $y$-component of the externally applied force on the fiber. |
| `F_ext_Z` | Real | $z$-component of the externally applied force on the fiber. |

The external-force vector is

$$\mathbf{F}_{\mathrm{ext}}=\begin{bmatrix}F\_ext\_X\\F\_ext\_Y\\F\_ext\_Z\end{bmatrix}.$$

These values must use the same dimensional or nondimensional force scale as the rest of the solver.

---

## 16. External torque

| Parameter | Type | Description |
|---|---:|---|
| `T_ext_X` | Real | $x$-component of the externally applied torque on the fiber. |
| `T_ext_Y` | Real | $y$-component of the externally applied torque on the fiber. |
| `T_ext_Z` | Real | $z$-component of the externally applied torque on the fiber. |

The external-torque vector is

$$\mathbf{T}_{\mathrm{ext}}=\begin{bmatrix}T\_ext\_X\\T\_ext\_Y\\T\_ext\_Z\end{bmatrix}.$$

These values must use the same dimensional or nondimensional torque scale as the rest of the solver.

---

## 17. Output directory

| Parameter | Type | Description |
|---|---:|---|
| `out_path` | Character string | Directory in which simulation results are written. |

Example:

```fortran
out_path = 'Results'
```

A relative path is interpreted relative to the working directory from which the executable is launched, unless the implementation handles paths differently. Create the directory in advance if the solver does not create it automatically.

---

## 18. Sample input

```fortran
&parameters

Nproc_k = 8
Nproc_theta = 4
Nproc_phi = 1

MaxStep = 20000
EndTime = 2000.d0
deltat = 1.d-2

restart = 0
timestep_restart = 30

mu = 1.d0
rho_fluid = 1.d0
kappa = 50.d0
l_fiber = 1.d0
rho_fiber = 2.d0

inner_SBT_drag = 1
fiber_inertia = 0

N_k = 50
N_theta = 40
N_phi = 50

delta_k_min = 0.002d0
cluster_param = 10000

N_fiber = 20

px = 0.433d0
py = 0.5d0
pz = 0.75d0

OmegaX = 0.d0
OmegaY = 0.d0
OmegaZ = 0.d0

Ufiber = 0.d0
Vfiber = 0.d0
Wfiber = 0.d0

moveatprescribed = 0

U_far_Imposed = 0.d0
V_far_Imposed = 0.d0
W_far_Imposed = 0.d0

Fardudx = 0.d0
Fardudy = 0.d0
Fardudz = 0.d0

Fardvdx = 0.d0
Fardvdy = 0.d0
Fardvdz = 0.d0

Fardwdx = 0.d0
Fardwdy = 0.d0
Fardwdz = 0.d0

gravity_Imposed = 0.d0
gx = 0.48295d0
gy = -0.2588d0
gz = 0.8365d0

F_ext_X = 0.d0
F_ext_Y = 0.d0
F_ext_Z = 0.d0

T_ext_X = 0.d0
T_ext_Y = 0.d0
T_ext_Z = 0.d0

out_path = 'Results'

/
```

---

## 19. Pre-run checks

Before launching a calculation, verify that:

1. `Nproc_k * Nproc_theta * Nproc_phi` matches the MPI rank count.
2. The Fourier-grid dimensions are compatible with the MPI decomposition.
3. The initial orientation satisfies $|\mathbf{p}|=1$.
4. The gravity direction satisfies $|\mathbf{g}|/gravity\_Imposed=1$ when gravity is enabled.
5. The imposed velocity-gradient tensor is trace-free for incompressible flow.
6. `delta_k_min`, `cluster_param`, and `N_k` provide adequate radial coverage and resolution.
7. `N_fiber`, the Fourier-grid resolution, and `deltat` have been checked for convergence.
8. Restart files exist when `restart = 1`.
9. The output directory is writable.
10. All dimensional or nondimensional quantities use a consistent scaling.
