# Theory: inertial slender-body dynamics in a general linear flow

This document summarizes the mathematical formulation used by the linear-flow inertial slender-body theory (SBT) solver. It is intended as an implementation-oriented companion to the associated paper rather than a replacement for the full derivation.

## 1. Physical problem

We consider a rigid slender fiber with:

- half-length $l$,
- characteristic cross-sectional radius $a_0$,
- aspect ratio $$\kappa=\frac{l}{a_0}\gg 1,$$
- centroidal translational velocity $\mathbf{U}(t)$,
- angular velocity $\mathbf{\Omega}(t)$, and
- orientation unit vector $\mathbf{p}(t)$.

The imposed ambient flow is linear:

$$\mathbf{u}^{\infty}(\mathbf{r},t)=\mathbf{r}\cdot\mathbf{\Gamma}(t).$$

Here, $\mathbf{r}$ is measured from the fiber centroid. For an incompressible imposed flow, the velocity-gradient tensor satisfies

$$\mathrm{tr}(\mathbf{\Gamma})=0.$$

The Reynolds numbers based on the fiber half-length are

$$Re_U=\frac{|\mathbf{U}|l}{\nu},\qquad Re_\Omega=\frac{|\mathbf{\Omega}|l^2}{\nu},\qquad Re_\Gamma=\frac{|\mathbf{\Gamma}|l^2}{\nu},$$

where $\nu=\mu/\rho$ is the fluid kinematic viscosity.

The method separates the hydrodynamic problem into:

1. an **outer region**, at distances comparable with the fiber length, where the fiber is represented by a line distribution of force and the disturbance satisfies transient linearized Navier-Stokes equations; and
2. an **inner region**, at distances comparable with the local fiber radius, where the flow is described by a steady quasi-two-dimensional Navier-Stokes problem.

The two descriptions are asymptotically matched through the inertial SBT integral equation.

## 2. Fiber-attached reference frame

The calculation is formulated in a frame that translates and rotates with the fiber. Define

$$\mathbf{r}\cdot\mathbf{\Gamma}_R=\mathbf{r}\cdot\mathbf{\Gamma}-\mathbf{\Omega}\times\mathbf{r},$$

so that the imposed flow relative to the translating and rotating fiber is

$$\mathbf{u}^{\infty,\mathrm{rel}}(\mathbf{r})=\mathbf{r}\cdot\mathbf{\Gamma}_R-\mathbf{U}.$$

Let $\mathbf{u}(\mathbf{r},t)$ denote the fiber-induced disturbance relative to the imposed linear flow. The complete relative fluid velocity is

$$\mathbf{u}^{\mathrm{rel}}=\mathbf{u}+\mathbf{r}\cdot\mathbf{\Gamma}_R-\mathbf{U}.$$

After subtracting the equation satisfied by the imposed flow and neglecting the disturbance-disturbance nonlinear term $\mathbf{u}\cdot\nabla\mathbf{u}$, the outer disturbance satisfies

$$\nabla\cdot\mathbf{u}=0,$$

and

$$\rho\left[\frac{\partial\mathbf{u}}{\partial t}-\mathbf{U}\cdot\nabla\mathbf{u}+(\mathbf{r}\cdot\mathbf{\Gamma}_R)\cdot\nabla\mathbf{u}+\mathbf{u}\cdot\mathbf{\Gamma}_R+2\mathbf{\Omega}\times\mathbf{u}\right]=-\nabla p+\mu\nabla^2\mathbf{u}+\mathbf{F}.$$

This outer linearization retains the leading inertial effects caused by:

- translation of the fiber relative to the fluid,
- convection by the imposed linear flow,
- rotation of the fiber-attached frame, and
- viscous diffusion of the disturbance.

The approximation is appropriate in the outer region because the fiber-induced disturbance is small relative to the imposed relative flow for $\kappa\gg 1$.

## 3. Line distribution of force

The fiber is represented in the outer problem by a line distribution of force:

$$\mathbf{F}(\mathbf{r},t)=\int_{-1}^{1}l \mathbf{f}(s,t) \delta \left(\mathbf{r}-sl\mathbf{p}(t)\right) ds.$$

Here, $s\in[-1,1]$ is the dimensionless axial coordinate and $\mathbf{f}(s,t)$ is the force per unit length exerted by the fiber on the fluid.

The far-field condition is satisfied by the Fourier-space outer solution. The no-slip condition near the fiber is enforced through matching with the inner problem.

## 4. Inertial slender-body integral equation

The force distribution is related to the relative velocity on the fiber axis by

$$4\pi\left[\eta_\perp(s)(\mathbf{I}-\mathbf{p}\mathbf{p})+\eta_\parallel(s)\mathbf{p}\mathbf{p}\right]\cdot\left[\mathbf{U}+\mathbf{\Omega}\times sl\mathbf{p}-\mathbf{u}^{\infty}(sl\mathbf{p})-\mathbf{u}^{I}(sl\mathbf{p})\right]=\mathbf{f}(s)\left[\ln(2\kappa)+\ln\left(\frac{\sqrt{1-s^2}}{a(s)}\right)\right]+\frac{1}{2}\int_{-1}^{1}\frac{\mathbf{f}(s')-\mathbf{f}(s)}{|s-s'|}\,ds'+\frac{1}{2}(\mathbf{I}-2\mathbf{p}\mathbf{p})\cdot\mathbf{f}(s).$$

Here:

- $\mathbf{u}^{I}$ is the non-singular, inertia-dependent part of the outer disturbance evaluated on the fiber axis;
- $a(s)$ describes the local cross-sectional radius; and
- $\eta_\perp(s)$ and $\eta_\parallel(s)$ are inner-outer matching coefficients.

The matching coefficients depend on the local diameter Reynolds number based on the relative imposed flow perpendicular to the fiber:

$$Re_{D\perp}^{\mathrm{rel}}(s)=\frac{\left|(\mathbf{I}-\mathbf{p}\mathbf{p})\cdot\mathbf{u}^{\infty,\mathrm{rel}}(sl\mathbf{p})\right|D(s)}{\nu},\qquad D(s)=2a(s).$$

These coefficients incorporate finite-inertia effects at the scale of the fiber diameter (see Joshi et. al. arXiv: 2607.02993 [physics.flu-dyn]). 

## 5. Fourier-space outer problem

The Fourier transform convention is

$$\widehat{\mathbf{g}}(\mathbf{k},t)=\int_{\mathbb{R}^3}\mathbf{g}(\mathbf{r},t)e^{-2\pi i\mathbf{k}\cdot\mathbf{r}} d\mathbf{r},$$

with inverse transform

$$\mathbf{g}(\mathbf{r},t)=\int_{\mathbb{R}^3}\widehat{\mathbf{g}}(\mathbf{k},t)e^{2\pi i\mathbf{k}\cdot\mathbf{r}} d\mathbf{k}.$$

In Fourier space, incompressibility gives

$$\mathbf{k}\cdot\widehat{\mathbf{u}}=0.$$

After eliminating pressure with the solenoidal projection operator, the disturbance equation becomes

$$\frac{\partial\widehat{\mathbf{u}}}{\partial t}-\mathbf{k}\cdot\mathbf{\Gamma}_R^T\cdot\nabla_{\mathbf{k}}\widehat{\mathbf{u}}=(2\pi i\mathbf{k}\cdot\mathbf{U})\widehat{\mathbf{u}}-\left(\mathbf{I}-\frac{2\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\mathbf{\Gamma}_R^T\cdot\widehat{\mathbf{u}}-2\left(\mathbf{I}-\frac{2\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\mathbf{W}^T\cdot\widehat{\mathbf{u}}-\nu(2\pi k)^2\widehat{\mathbf{u}}+\frac{1}{\rho}\left(\mathbf{I}-\frac{\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\widehat{\mathbf{F}},$$

where

$$W_{ij}=\epsilon_{ijk}\Omega_k.$$

The Fourier transform of the line forcing is

$$\widehat{\mathbf{F}}(\mathbf{k},t)=\int_{-1}^{1}\mathbf{f}(s,t)e^{-2\pi i\mathbf{k}\cdot sl\mathbf{p}(t)}l ds.$$

## 6. Method of characteristics

The hyperbolic velocity disturbance PDE is solved using the method of charactersistics. The wave vector evolves along characteristics according to

$$\frac{d\mathbf{k}}{d\tau}=-\mathbf{\Gamma}_R\cdot\mathbf{k}.$$

Along each characteristic, the partial differential equation in $(\mathbf{k},t)$-space becomes

$$\frac{d\widehat{\mathbf{u}}}{d\tau}=(2\pi i\mathbf{k}\cdot\mathbf{U})\widehat{\mathbf{u}}-\left(\mathbf{I}-\frac{2\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\mathbf{\Gamma}_R^T\cdot\widehat{\mathbf{u}}-2\left(\mathbf{I}-\frac{2\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\mathbf{W}^T\cdot\widehat{\mathbf{u}}-\nu(2\pi k)^2\widehat{\mathbf{u}}+\frac{1}{\rho}\left(\mathbf{I}-\frac{\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\widehat{\mathbf{F}}.$$

For a flow initiated from an undisturbed state,

$$\widehat{\mathbf{u}}(\mathbf{k}_0,0)=\mathbf{0}.$$

## 7. Non-singular disturbance

The outer solution contains the same logarithmic Stokes singularity that appears in the inner solution. Because the singular contributions match automatically, the numerical calculation retains only the non-singular part:

$$\widehat{\mathbf{u}}^{I}(\mathbf{k},t)=\widehat{\mathbf{u}}(\mathbf{k},t)-\frac{1}{\mu(2\pi k)^2}\left(\mathbf{I}-\frac{\mathbf{k}\mathbf{k}}{k^2}\right)\cdot\widehat{\mathbf{F}}(\mathbf{k},t).$$

The inverse transform of $\widehat{\mathbf{u}}^{I}$ is evaluated only on the fiber axis and inserted into the SBT integral equation.

## 8. Hydrodynamic force and torque

Since $\mathbf{f}$ is defined as the force exerted by the fiber on the fluid, the force and torque exerted by the fluid on the fiber are

$$\mathbf{F}_{\mathrm{hyd}}(t)=-\int_{-1}^{1}\mathbf{f}(s,t)l ds,$$

and

$$\mathbf{T}_{\mathrm{hyd}}(t)=-\int_{-1}^{1}\left[sl\mathbf{p}(t)\times\mathbf{f}(s,t)\right]l ds.$$

## 9. Fiber motion

### 9.1 Finite fiber inertia

When fiber inertia is retained,

$$\rho_pV_p\frac{d\mathbf{U}}{dt}=\mathbf{F}_{\mathrm{hyd}}+\mathbf{F}_{\mathrm{ext}}+(\rho_p-\rho_f)V_p\mathbf{g},$$

and

$$\mathbf{I}_p\cdot\frac{d\mathbf{\Omega}}{dt}=\mathbf{T}_{\mathrm{hyd}}+\mathbf{T}_{\mathrm{ext}}.$$

For a prolate spheroid,

$$V_p=\frac{4}{3}\pi a_0^3\kappa,$$

and

$$\mathbf{I}_p=\frac{1}{5}\rho_pV_pa_0^2\left[(1+\kappa^2)(\mathbf{I}-\mathbf{p}\mathbf{p})+2\mathbf{p}\mathbf{p}\right].$$

For a circular cylinder,

$$V_p=2\pi a_0^3\kappa,$$

and

$$\mathbf{I}_p=\frac{1}{12}\rho_pV_pa_0^2\left[(3+4\kappa^2)(\mathbf{I}-\mathbf{p}\mathbf{p})+6\mathbf{p}\mathbf{p}\right].$$

### 9.2 Negligible fiber inertia

When particle inertia is neglected, the instantaneous force-free and torque-free constraints are

$$\mathbf{F}_{\mathrm{hyd}}+\mathbf{F}_{\mathrm{ext}}+(\rho_p-\rho_f)V_p\mathbf{g}=\mathbf{0},$$

and

$$\mathbf{T}_{\mathrm{hyd}}+\mathbf{T}_{\mathrm{ext}}=\mathbf{0}.$$

Equivalently,

$$\int_{-1}^{1}\mathbf{f}(s,t)l ds=\mathbf{F}_{\mathrm{ext}}+(\rho_p-\rho_f)V_p\mathbf{g},$$

and

$$\int_{-1}^{1}\left[sl\mathbf{p}(t)\times\mathbf{f}(s,t)\right]l ds=\mathbf{T}_{\mathrm{ext}}.$$

These constraints are solved simultaneously with the SBT integral equation.

## 10. Orientation kinematics

Only rotations that change the fiber orientation are retained. Rotation about the fiber symmetry axis is excluded from the present approximation.

The orientation evolves according to

$$\frac{d\mathbf{p}}{dt}=\mathbf{\Omega}\times\mathbf{p}.$$

Using polar and azimuthal angles,

$$\mathbf{p}=\begin{bmatrix}\sin\theta\cos\phi\\\sin\theta\sin\phi\\\cos\theta\end{bmatrix}.$$

A fiber-aligned orthonormal basis may be defined by

$$\mathbf{e}_{1'}=\mathbf{p},$$

$$\mathbf{e}_{2'}=\begin{bmatrix} \cos\theta\cos\phi \\\ \cos\theta\sin\phi \\\ -\sin\theta \end{bmatrix},\qquad \mathbf{e}_{3'}=\begin{bmatrix} -\sin\phi \\\ \cos\phi \\\ 0 \end{bmatrix}.$$

The rate of change of the polar $\theta$ and the azimuthal $\phi$ angles can be defined in terms of the components of $$\dot{\mathbf{p}}$$ along the 2' and 3'-axis, 

$$\frac{d\theta}{dt}=\dot{p}_{2'},\qquad \frac{d\phi}{dt}=\frac{\dot{p}_{3'}}{\sin\theta}.$$ 

## 11. Scope of the formulation

The formulation is designed for slender fibers for which:

- $\kappa\gg1$;
- the outer disturbance can be linearized;
- finite-inertia effects at the diameter scale are represented by the matching coefficients;
- the fiber is represented by a line force in the outer region; and
- potential-flow corrections that become important for some large-$$Re_D$$ torque calculations are not included.

The associated paper should be consulted for the formal asymptotic restrictions, validation, and application-specific parameter ranges.
