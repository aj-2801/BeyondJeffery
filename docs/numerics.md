# Numerical methods

This document describes the computational procedure used to solve the linear-flow inertial slender-body theory. It follows the numerical formulation in Section 2 of the associated paper.

## 1. Computational workflow

At each physical time step, the solver couples four components:

1. the fiber force distribution $\mathbf{f}(s,t)$;
2. the Fourier-space fiber forcing $\widehat{\mathbf{F}}(\mathbf{k},t)$;
3. the Fourier-space velocity disturbance $\widehat{\mathbf{u}}(\mathbf{k},t)$; and
4. the fiber translational and rotational velocities.

For a force-free and torque-free fiber, these quantities are mutually dependent and are obtained iteratively.

A high-level time-step sequence is:

1. predict the fiber force $\mathbf{f}$, velocity $\mathbf{U}$, and rotation rate $\mathbf{\Omega}$;
2. compute $\widehat{\mathbf{F}}$;
3. advance the wave-vector characteristics;
4. advance the Fourier-space disturbance;
5. subtract the singular Stokes contribution;
6. evaluate the inverse Fourier transform on the fiber axis;
7. solve the discretized SBT equation;
8. update $\mathbf{f}$, $\mathbf{U}$, $\mathbf{\Omega}$, and $\mathbf{p}$; and
9. repeat until the velocity and rotation-rate tolerances are satisfied.

## 2. Axial discretization and Fourier transform of the force

The fiber axis is discretized using axial points $s_n\in[-1,1]$. The SBT integral equation is solved using a finite-difference discretization.

The Fourier transform of the line-force distribution is

$$\widehat{\mathbf{F}}(\mathbf{k},t)=\int_{-1}^{1}\mathbf{f}(s,t)e^{-2\pi i(\mathbf{k}\cdot\mathbf{p})ls}l\,ds.$$

In the code, this integral is approximated using the midpoint rule:

$$\widehat{F}_i(\mathbf{k},t)\approx\sum_n f_i(s_n,t)e^{-2\pi i(\mathbf{k}\cdot\mathbf{p})ls_n}l\,\Delta s_n.$$ 

## 3. Characteristic integration in Fourier space

The wave vector satisfies

$$\frac{d\mathbf{k}}{d\tau}=-\mathbf{\Gamma}_R\cdot\mathbf{k}.$$

It is advanced with a second-order Crank-Nicolson discretization:

$$\frac{\mathbf{k}^{n+1}-\mathbf{k}^{n}}{\Delta\tau}=\frac{1}{2}\left[(-\mathbf{\Gamma}_R\cdot\mathbf{k})^{n+1}+(-\mathbf{\Gamma}_R\cdot\mathbf{k})^{n}\right].$$

The Fourier-space velocity disturbance along each characteristic is advanced with a fully implicit Euler method:

$$\frac{\widehat{\mathbf{u}}^{\,n+1}-\widehat{\mathbf{u}}^{\,n}}{\Delta\tau}=\mathrm{RHS}^{n+1}.$$

Here, $\mathrm{RHS}^{n+1}$ contains translation, imposed-flow convection, frame rotation, viscous diffusion, and fiber forcing evaluated at the new characteristic time.

Each Fourier-grid point can be advanced independently once the current fiber state and forcing are known. This makes the characteristic update naturally suited to domain decomposition.

## 4. Removal of the singular Stokes contribution

Resolving the logarithmic singularity of the line-force solution directly would require prohibitively large wave numbers. Instead, the code subtracts the analytically known singular Stokes contribution:

$$\widehat{\mathbf{u}}^{I}=\widehat{\mathbf{u}}-\frac{1}{\mu(2\pi k)^2}\left(\mathbf{I}-\frac{\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\widehat{\mathbf{F}}.$$

Only the non-singular field $\widehat{\mathbf{u}}^{I}$ is inverse transformed. This avoids attempting to resolve numerically the common logarithmic divergence of the inner and outer solutions.

## 5. Spherical Fourier grid

The Fourier-space domain is a truncated sphere. A grid point is represented by

$$\mathbf{k}=k\begin{bmatrix}\sin\vartheta_k\cos\varphi_k\\\sin\vartheta_k\sin\varphi_k\\\cos\vartheta_k\end{bmatrix},$$

with

$$0\leq\vartheta_k\leq\pi,\qquad 0\leq\varphi_k<2\pi.$$

The radial limits should satisfy

$$k_{\max}\gg\max\left(\frac{1}{l},\frac{|\mathbf{U}|+|\mathbf{\Omega}|l+|\mathbf{\Gamma}|l}{\nu}\right),$$

and

$$k_{\min}\ll\frac{1}{l}.$$

These conditions allow the grid to resolve both the flow disturbance variations near the fiber and disturbances varying over distances comparable with the fiber length.

### 5.1 Angular coordinates

The polar and azimuthal coordinates are uniformly spaced.

### 5.2 Radial clustering

The radial grid may be nonuniform. A user-specified clustering parameter can concentrate radial points near

$$k=0.$$

This improves resolution of the small-wave-number region without requiring uniform refinement across the entire spherical domain.

The precise mapping between a uniformly indexed computational coordinate and the physical radial coordinate should be documented alongside the corresponding input parameter in `input_parameters.md`.

## 6. Inverse Fourier transform

The non-singular real-space disturbance is

$$\mathbf{u}^{I}(\mathbf{r},t)=\int_{k_{\min}}^{k_{\max}}\int_{0}^{\pi}\int_{0}^{2\pi}\widehat{\mathbf{u}}^{I}(k,\vartheta_k,\varphi_k,t)e^{2\pi i\mathbf{k}\cdot\mathbf{r}}k^2\sin\vartheta_k d\varphi_k d\vartheta_k dk.$$

The factor $k^2\sin\vartheta_k$ is the spherical-coordinate Jacobian.

The transform is evaluated as a tensor-product quadrature:

$$\mathbf{u}^{I}(\mathbf{r},t)\approx\sum_{i=0}^{N_k-1}\sum_{j=0}^{N_\vartheta-1}\sum_{m=0}^{N_\varphi-1}w_i^{(k)}w_j^{(\vartheta)}w_m^{(\varphi)}\widehat{\mathbf{u}}^{I}(k_i,\vartheta_j,\varphi_m,t)e^{2\pi i\mathbf{k}_{ijm}\cdot\mathbf{r}}k_i^2\sin\vartheta_j.$$

Here, $w_i^{(k)}$, $w_j^{(\vartheta)}$, and $w_m^{(\varphi)}$ are the one-dimensional quadrature weights.

## 7. Simpson quadrature on uniform and nonuniform grids

The three-dimensional inverse transform uses a tensor product of one-dimensional Simpson quadratures.

For uniformly spaced points, the standard Simpson one-third rule is used:

$$\int_{\xi_0}^{\xi_2}g(\xi)\,d\xi\approx\frac{h}{3}\left[g(\xi_0)+4g(\xi_1)+g(\xi_2)\right].$$

For a nonuniform three-point panel, define

$$h_0=\xi_1-\xi_0,\qquad h_1=\xi_2-\xi_1.$$

The code uses the generalized Simpson rule obtained by integrating the quadratic interpolant through the three points:

$$\int_{\xi_0}^{\xi_2}g(\xi)\,d\xi\approx\frac{(h_0+h_1)(2h_0-h_1)}{6h_0}g(\xi_0)+\frac{(h_0+h_1)^3}{6h_0h_1}g(\xi_1)+\frac{(h_0+h_1)(2h_1-h_0)}{6h_1}g(\xi_2).$$

When $h_0=h_1=h$, this reduces to the usual 1-4-1 Simpson weights.

The nonuniform form is required for the clustered radial grid. The angular directions use the uniform-grid form.

## 8. Evaluation only on the fiber axis

The inverse transform is not evaluated on a three-dimensional real-space mesh. It is needed only at the axial locations entering the SBT equation:

$$\mathbf{r}_q=s_ql\mathbf{p}.$$

Therefore, the code directly computes

$$\mathbf{u}^{I}(s_ql\mathbf{p},t)$$

at the fiber-axis collocation points.

This substantially reduces storage and computation compared with reconstructing the complete physical-space disturbance field.

## 9. MPI domain decomposition

The spherical Fourier grid is partitioned across MPI processes.

Each process:

1. stores its assigned subset of Fourier-grid points;
2. advances the local wave-vector characteristics;
3. advances the local Fourier-space disturbance;
4. subtracts the local singular Stokes contribution; and
5. computes its local weighted contribution to the inverse transform at every fiber-axis point.

The local inverse-transform contributions are summed across MPI processes to obtain

$$\mathbf{u}^{I}(s_ql\mathbf{p},t).$$

Most MPI communication occurs during this global assembly of the inverse Fourier transform. The evolution of the characteristic equations is otherwise primarily local to each process.

A typical parallel pattern is:

```text
local Fourier-space evolution
        |
        v
local IFT contribution at each axial point
        |
        v
MPI reduction / summation
        |
        v
global disturbance on the fiber axis
```

## 10. Iteration for a force-free and torque-free fiber

When the fiber velocity and rotation rate are prescribed, or when finite fiber inertia is retained, the governing equations can be advanced in time directly.

For a freely moving fiber with negligible particle inertia, the following iteration is performed at each time step.

### Step 1: Initial guess

Use the non-singular disturbance from the previous time step in the SBT equation to obtain initial guesses for:

- $\mathbf{f}^{(0)}(s)$,
- $\mathbf{U}^{(0)}$, and
- $\mathbf{\Omega}^{(0)}$.

### Step 2: Transform the force

Compute $\widehat{\mathbf{F}}^{(q)}$ from the current axial force distribution.

### Step 3: Update the Fourier disturbance

Advance the characteristic and disturbance equations using the current force, velocity, rotation rate, and orientation.

### Step 4: Compute the non-singular field

Form $\widehat{\mathbf{u}}^{I,(q)}$ by subtracting the singular Stokes contribution.

### Step 5: Inverse transform

Evaluate $\mathbf{u}^{I,(q)}(s_ql\mathbf{p})$ on the fiber axis using the distributed spherical quadrature.

### Step 6: Solve the coupled fiber equations

Use the updated axial disturbance in:

- the discretized inertial SBT equation;
- the force-free condition; and
- the torque-free condition.

This gives new estimates

$$\mathbf{f}^{(q+1)},\qquad \mathbf{U}^{(q+1)},\qquad \mathbf{\Omega}^{(q+1)}.$$

### Step 7: Convergence test

Continue until the user-defined tolerances for the translational and angular velocities are met. Representative convergence tests are

$$\left|\mathbf{U}^{(q+1)}-\mathbf{U}^{(q)}\right|<\varepsilon_U,$$

and

$$\left|\mathbf{\Omega}^{(q+1)}-\mathbf{\Omega}^{(q)}\right|<\varepsilon_\Omega.$$ 

## 11. Updating fiber velocities

### 11.1 Finite fiber inertia

A fully implicit update is used:

$$\mathbf{U}^{n+1}=\mathbf{U}^{n}+\frac{\Delta t}{\rho_pV_p}\mathbf{F}_{\mathrm{net}}^{n+1},$$

$$\mathbf{\Omega}^{n+1}=\mathbf{\Omega}^{n}+\Delta t \mathbf{I}_p^{-1}\cdot\mathbf{T}_{\mathrm{net}}^{n+1},$$

where

$$\mathbf{F}_{\mathrm{net}}^{n+1}=\mathbf{F}_{\mathrm{hyd}}^{n+1}+\mathbf{F}_{\mathrm{ext}}+(\rho_p-\rho_f)V_p\mathbf{g},$$

and

$$\mathbf{T}_{\mathrm{net}}^{n+1}=\mathbf{T}_{\mathrm{hyd}}^{n+1}+\mathbf{T}_{\mathrm{ext}}.$$

### 11.2 Negligible fiber inertia

The solver instead imposes

$$\mathbf{F}_{\mathrm{net}}^{n+1}=\mathbf{0},\qquad \mathbf{T}_{\mathrm{net}}^{n+1}=\mathbf{0}.$$

These algebraic constraints are solved together with the discretized SBT equation.

## 12. Orientation update

After determining the angular velocity,

$$\dot{\mathbf{p}}=\mathbf{\Omega}\times\mathbf{p}.$$

The orientation is advanced through the angular variables $\theta$ and $\phi$. The implementation preserves

$$|\mathbf{p}|=1$$

## 13. Recommended numerical checks

Before using a new parameter set, verify convergence with respect to:

- axial resolution along the fiber;
- $N_k$, $N_\vartheta$, and $N_\varphi$;
- $k_{\min}$ and $k_{\max}$;
- radial clustering strength;
- physical time step $\Delta t$;
- iterative tolerances for $\mathbf{U}$ and $\mathbf{\Omega}$; and
- number of MPI processes.

Useful consistency checks include:

- $\mathbf{k}\cdot\widehat{\mathbf{u}}\approx 0$;
- $|\mathbf{p}|\approx 1$;
- the imaginary part of the reconstructed physical velocity is negligible;
- force and torque residuals satisfy the requested tolerances;
- results are insensitive to further expansion of the spherical Fourier domain; and
- parallel runs reproduce serial or lower-process-count results within roundoff and reduction-order differences.

## 14. Compact pseudocode

```text
initialize fiber state and Fourier-space disturbance

for each physical time step:

    predict f(s), U, Omega

    repeat until converged:

        compute F_hat(k) from f(s)

        for each local Fourier-grid point:
            advance k along its characteristic
            advance u_hat implicitly
            subtract the singular Stokes contribution
            accumulate local IFT contribution at all fiber-axis points

        sum IFT contributions across MPI processes

        solve the discretized SBT equation

        update f(s), U, and Omega
        evaluate force and torque residuals
        evaluate velocity and rotation-rate convergence

    update fiber position and orientation
    write requested output
```

## 15. Implementation notes

- The current public repository may provide documentation and example inputs before the main solver source is released.
- Input-variable names in this document are mathematical labels; they should be cross-referenced with the actual namelist variables in `input_parameters.md`.
- The associated paper should be used for the full derivation, physical assumptions, and validation.
