# Earth–Moon CR3BP: Theory & Implementation Guide

Comprehensive notes for studying symmetric 3D periodic orbit families (halo, axial/planar Lyapunov, vertical) near Earth–Moon L1/L2 in the circular restricted three-body problem (CR3BP), following Grebow (2006) and standard differential-correction practice. All code lives in `Project/sljl.py`.

## 1) Model (nondimensional, rotating frame)
- Mass ratio: $\mu = m_2 / (m_1 + m_2) \approx 0.0121505856$ (Moon smaller). Earth at $(-\mu, 0, 0)$, Moon at $(1-\mu, 0, 0)$.
- State: $\mathbf{x} = (x, y, z, \dot x, \dot y, \dot z)^T$.
- Effective potential: $\Omega = \tfrac12(x^2 + y^2) + \frac{1-\mu}{r_1} + \frac{\mu}{r_2}$ with $r_1 = \|[x+\mu, y, z]\|$, $r_2 = \|[x-1+\mu, y, z]\|$.
- Equations of motion:
$$\ddot x = 2\dot y + \frac{\partial \Omega}{\partial x}, \quad \ddot y = -2\dot x + \frac{\partial \Omega}{\partial y}, \quad \ddot z = \frac{\partial \Omega}{\partial z}.$$
- Variational equations propagate the 6×6 STM $\Phi$: $\dot \Phi = A \Phi$, where $A$ contains second partials of $\Omega$ (see `cr3bp_variational`).

## 2) Symmetries & reduced initial conditions
Reflection operators: `sym_xz` (mirror y, vy, vz), `sym_xy` (mirror z, vz), `sym_yz` (mirror x, vx).

Families and symmetry planes (start at $t=0$, enforce $y=0$):
- **Halo** (xz-symmetric, northern branch): $y=0$, $\dot x=0$, $\dot z=0$; free $(x_0, z_0, \dot y_0)$. Constraints at next $y=0$: $y=\dot x=\dot z=0$. Half-period search.
- **Axial (planar Lyapunov-like)**: $y=0$, $z=0$, $\dot x=0$, $\dot z=0$; free $(x_0, \dot y_0)$. Constraints: $y=\dot x=0$. Half-period search.
- **Vertical** (xy-symmetric): $y=0$, $z=0$, $\dot x=0$; free $(x_0, \dot y_0, \dot z_0)$ captured via $(x_0, z_0, \dot y_0)$ in code; constraints at quarter-period: $y=\dot x=\dot y=0$.

Period reduction: symmetry lets us integrate one leg (T/2 for halo/axial; T/4 for vertical) and reflect to reconstruct the full orbit.

## 3) Differential correction (symmetric shooting)
1. Build reduced initial guess via `family_reduced_state`.
2. Integrate state+STM to the next $y=0$ crossing (event), ignoring the trivial $t=0$ hit.
3. Form constraint vector $F$ (e.g., $[y, \dot x, \dot z]$) and sensitivity matrix $dF$ from STM columns tied to free variables.
4. Solve $dF \Delta = -F$ to update $(x_0, z_0, \dot y_0)$; iterate until $\|F\|_\infty < \text{tol}$.
5. Return corrected state and half-period. See `differential_correction`.


### Detailed symmetry derivation (why those components go to zero)

The CR3BP is invariant under reflection about the coordinate planes with some velocity sign flips. A symmetry can be expressed as a map S that acts on the state s=(x,y,z,xdot,ydot,zdot) so that if s(t) is a solution, then S s(-t) is also a solution. For example, the xz-plane reflection

	S_xz: (x,y,z,xdot,ydot,zdot) -> (x,-y,z,-xdot,ydot,-zdot)

is a symmetry of the equations. If a trajectory is invariant under S_xz, then x(t)=x(-t), z(t)=z(-t), and y(t)=-y(-t) for all times t. Evaluating at t=0 yields y(0)=0, and differentiating shows x˙(0)=0 and z˙(0)=0. This is the formal reason why we set y=0, x˙=0, z˙=0 at t=0 for halo-family symmetric orbits.

Vertical orbits exploit a different symmetry (xy-plane reflection) and often are constructed via a quarter-period shooting: the orbit returns to the complementary symmetry plane after T/4 and only a quarter leg must be corrected.


### Constructing the constraint vector F and Jacobian dF (practical recipe)

Let p denote the vector of free design variables in the reduced initial guess. For a halo family run p could be p=[x0, z0, vy0]^T. The reduced initial state is s0(p) and, after integrating to a symmetry plane at time τ(p), the propagated state s(τ; p) is available. We want certain components of s(τ; p) to be zero by symmetry; these components form the constraint vector F(p).

Example for halo: F(p) = [ y(τ;p), x˙(τ;p), z˙(τ;p) ]^T.

The Jacobian dF = ∂F/∂p maps small changes in the design variables to small changes in the constraint. We compute dF via the state transition matrix Φ(τ) = ∂s(τ)/∂s0 and the known mapping between p and s0 (s0 = M p + s_fixed). Then

	dF = S_rows ⋅ Φ(τ) ⋅ M_cols,

where S_rows picks the rows of interest (the indices of y, x˙, z˙), and M_cols picks the columns corresponding to the free initial-state components (x0, z0, vy0). In code, we sample these rows and columns directly from the STM.


### Newton step and damping

The differential correction solves the linear system dF Δ = −F for the corrective step Δ, updating p ← p + Δ. Since the system is nonlinear and dF can be ill-conditioned, the code uses a damping factor α (0<α≤1) and may fall back to a regularized least-squares solution if dF is singular:

- If dF is full-rank: Δ = dF^{-1} (−F)
- If dF is near singular: solve (dF^T dF + λ I) Δ = −dF^T F with small λ (Tikhonov regularization)
- Apply p ← p + α Δ, with α like 0.3–0.7 for robust convergence in hard cases.


### Event detection & robust propagation

Because a reduced initial condition may start exactly on the symmetry plane (y(0)=0), the event detector may report t=0 as a root. The solver uses a small initial y offset and ignores t=0 trivial events. If the integrator doesn’t report a crossing, the code samples dense output and looks for a sign change in y(t) to locate the next crossing via bisection.


### Natural parameter continuation update logic (detailed)

After obtaining a converged corrected solution p*, we move along the family by perturbing one design variable (natural parameter) and re-running the corrector:

	p_next = p* + s e_j

where e_j picks the parameter to change (for example, vy) and s is a small continuation step. Implementation details:
- Use the last corrected p* to form the baseline for the next step.
- Choose s small and adapt: if correction diverges, halve s and retry; if correction converges quickly, consider slightly increasing s to reach more family extent faster.
- The list named 'history' stores the corrected orbits; each 'leg' in the plot corresponds to one corrected solution (one p*). This is the meaning of 'leg' in the code and plots.


### Example correction iteration (quick numeric sketch)

Assume halo family and current p = [x0, z0, vy0] with F(p) = [3e-6, -2e-4, 1e-4]. If dF is

	dF = [[a,b,c],[d,e,f],[g,h,i]],

we solve for Δ = dF^{-1} (−F) and update p ← p + α Δ; if Δ is large or the correction increases ‖F‖, reduce α and retry.

If convergence stalls: increase `max_time`, reduce step size in continuation, or re-seed from a nearby known converged solution.

Common failure cause: no nontrivial $y=0$ crossing within the allowed time (`max_time`), yielding “No valid plane crossing found away from t=0”. Fix by smaller steps, better seeds, or larger `max_time`.

## 4) Natural parameter continuation
`continuation` perturbs one design variable (default vy) from the last corrected solution, re-corrects, and logs each leg (time, trajectory, half-period). Stop if correction fails. Plot with `plot_family`.

Practical tips:
- Use small steps (e.g., 0.0005–0.005) near L1/L2.
- Start from a converged orbit, not the raw literature seed.
- Increase `max_time` when stepping far to let the trajectory reach the symmetry plane.

## 5) Files and key functions
- `sljl.py`
	- Model: `cr3bp_eom`, `cr3bp_variational`, `effective_potential`
	- Symmetry helpers: `sym_xz`, `sym_xy`, `sym_yz`, `family_reduced_state`, `symmetry_period_fraction`
	- Shooting: `differential_correction`, `symmetric_leg`, `full_orbit`
	- Continuation: `continuation`
	- Seeds/tables: `example_seed`, `design_table`, `render_table`, `print_model_summary`
	- Plotting: `plot_family`
- `README.md` — this guide.

## 6) Running the code
From `Project` (venv active):
```bash
python sljl.py
```
To change family: edit `fam` in `__main__` (`"axial"`, `"halo"`, `"vertical"`).

Requirements (install once if not in venv):
```bash
pip install numpy scipy matplotlib
```

## 7) Typical design set-up (matches Grebow-style framing)
- **Design variables**: $(x_0, z_0, \dot y_0)$ subset per family (see Section 2).
- **Constraints**: symmetry-plane conditions at the shooting endpoint (halo/axial: $y=\dot x=\dot z=0$; vertical: $y=\dot x=\dot y=0$).
- **Parameters**: $\mu$, chosen libration point (L1/L2), desired branch (north/south), continuation step size, tolerances.

## 8) Troubleshooting checklist
- "No valid plane crossing found away from t=0": shrink continuation `step`; raise `max_time`; relax event `direction` if needed (`0.0` catches any crossing); start from a corrected orbit.
- Correction diverges: re-seed closer to literature values; lower `step`; ensure the right family symmetry is used.
- Empty plots: correction failed for all legs—check terminal messages; consider `n=1` to just validate the base orbit.

## 9) References
- D. J. Grebow, *Generating Periodic Orbits in the Circular Restricted Three-Body Problem with Applications to Lunar South Pole Coverage*, MS Thesis, Purdue, 2006.
- Standard CR3BP and halo-orbit generation literature (Gómez et al., Howell, etc.).

Happy orbit hunting!
