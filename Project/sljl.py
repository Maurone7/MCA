"""
Tools for symmetric periodic orbits in the Earth–Moon CR3BP.

Focus: halo, axial (planar Lyapunov-like), and vertical families at L1/L2.
Implements equations of motion, symmetry maps, differential correction with
half-period shooting, natural parameter continuation, and plotting helpers.

References
---------
- Grebow, D. J., "Generating Periodic Orbits in the Circular Restricted
  Three-Body Problem with Applications to Lunar South Pole Coverage," MS
  Thesis, Purdue, 2006.
- Gómez et al., "Generating quasi-periodic solutions from dynamical
  substitutes," 2001.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Dict, Iterable, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp


# Earth–Moon nondimensional mass ratio (Moon is the smaller primary).
MU_EM = 0.0121505856


# ---------------------------------------------------------------------------
# Task 1: CR3BP model and symmetry conditions
# ---------------------------------------------------------------------------
def effective_potential(x: float, y: float, z: float, mu: float = MU_EM) -> float:
	"""Return the rotating-frame effective potential Ω."""

	r1 = math.sqrt((x + mu) ** 2 + y**2 + z**2)
	r2 = math.sqrt((x - 1 + mu) ** 2 + y**2 + z**2)
	return 0.5 * (x**2 + y**2) + (1 - mu) / r1 + mu / r2


def cr3bp_eom(t: float, state: np.ndarray, mu: float = MU_EM) -> np.ndarray:
	"""Spatial CR3BP equations of motion in the rotating frame."""

	x, y, z, dx, dy, dz = state
	r1 = math.sqrt((x + mu) ** 2 + y**2 + z**2)
	r2 = math.sqrt((x - 1 + mu) ** 2 + y**2 + z**2)

	dUdx = x - (1 - mu) * (x + mu) / r1**3 - mu * (x - 1 + mu) / r2**3
	dUdy = y - (1 - mu) * y / r1**3 - mu * y / r2**3
	dUdz = -(1 - mu) * z / r1**3 - mu * z / r2**3

	ddx = 2 * dy + dUdx
	ddy = -2 * dx + dUdy
	ddz = dUdz

	return np.array([dx, dy, dz, ddx, ddy, ddz], dtype=float)


def cr3bp_variational(
	t: float, augmented: np.ndarray, mu: float = MU_EM
) -> np.ndarray:
	"""Equations for state and 6x6 STM dΦ/dt = A Φ, flattened in column-major."""

	state = augmented[:6]
	phi = augmented[6:].reshape((6, 6))

	x, y, z, _, _, _ = state
	r1 = math.sqrt((x + mu) ** 2 + y**2 + z**2)
	r2 = math.sqrt((x - 1 + mu) ** 2 + y**2 + z**2)

	mu1 = 1 - mu
	mu2 = mu

	# Second partials of the potential (A-matrix entries).
	Uxx = 1 - mu1 / r1**3 - mu2 / r2**3 + 3 * mu1 * (x + mu) ** 2 / r1**5 + 3 * mu2 * (x - 1 + mu) ** 2 / r2**5
	Uyy = 1 - mu1 / r1**3 - mu2 / r2**3 + 3 * mu1 * y**2 / r1**5 + 3 * mu2 * y**2 / r2**5
	Uzz = 3 * mu1 * z**2 / r1**5 + 3 * mu2 * z**2 / r2**5 - mu1 / r1**3 - mu2 / r2**3
	Uxy = 3 * mu1 * (x + mu) * y / r1**5 + 3 * mu2 * (x - 1 + mu) * y / r2**5
	Uxz = 3 * mu1 * (x + mu) * z / r1**5 + 3 * mu2 * (x - 1 + mu) * z / r2**5
	Uyz = 3 * mu1 * y * z / r1**5 + 3 * mu2 * y * z / r2**5

	A = np.array(
		[
			[0, 0, 0, 1, 0, 0],
			[0, 0, 0, 0, 1, 0],
			[0, 0, 0, 0, 0, 1],
			[Uxx, Uxy, Uxz, 0, 2, 0],
			[Uxy, Uyy, Uyz, -2, 0, 0],
			[Uxz, Uyz, Uzz, 0, 0, 0],
		],
		dtype=float,
	)

	dstate = cr3bp_eom(t, state, mu)
	dphi = A @ phi

	return np.concatenate([dstate, dphi.reshape(-1, order="C")])


# Symmetry maps: reflect about coordinate planes.
def sym_xz(state: np.ndarray) -> np.ndarray:
	return np.array([state[0], -state[1], state[2], -state[3], state[4], -state[5]], dtype=float)


def sym_xy(state: np.ndarray) -> np.ndarray:
	return np.array([state[0], state[1], -state[2], state[3], state[4], -state[5]], dtype=float)


def sym_yz(state: np.ndarray) -> np.ndarray:
	return np.array([-state[0], state[1], state[2], -state[3], state[4], state[5]], dtype=float)


def family_reduced_state(
	family: str, x0: float, z0: float, vy0: float, mu: float = MU_EM
) -> np.ndarray:
	"""Return symmetry-reduced initial state at y=0.

	family:
		"halo": symmetric w.r.t xz-plane ⇒ x,z even, y odd ⇒ vx=vz=0, y=0.
		"axial": planar Lyapunov-like ⇒ z=0, vx=0, y odd ⇒ y=0.
		"vertical": z-symmetric ⇒ initial z=0, vz=vy0 argument, vy=z0 argument.
	"""

	if family == "halo":
		return np.array([x0, 0.0, z0, 0.0, vy0, 0.0], dtype=float)
	if family == "axial":
		return np.array([x0, 0.0, 0.0, 0.0, vy0, 0.0], dtype=float)
	if family == "vertical":
		# For vertical: x0=x, z0=vy, vy0=vz (launch from z=0 with vz nonzero)
		return np.array([x0, 0.0, 0.0, 0.0, z0, vy0], dtype=float)
	raise ValueError(f"Unknown family {family}")


def symmetry_period_fraction(family: str) -> float:
	"""Return fraction of full period covered by one symmetric shooting leg."""

	if family in ("halo", "axial"):
		return 0.5  # xz-plane symmetry halves the search interval
	if family == "vertical":
		return 0.25  # exploit both xz and xy crossings
	raise ValueError(f"Unknown family {family}")


# ---------------------------------------------------------------------------
# Task 2: integration and symmetric differential correction
# ---------------------------------------------------------------------------
def integrate_with_events(
	f: Callable[[float, np.ndarray], np.ndarray],
	t_span: Tuple[float, float],
	y0: np.ndarray,
	event: Callable[[float, np.ndarray], float],
	**kwargs,
) -> solve_ivp:
	"""Integrate until an event triggers (zero-crossing)."""

	event.terminal = True
	event.direction = kwargs.pop("direction", 0.0)
	kwargs.setdefault("dense_output", False)
	return solve_ivp(f, t_span, y0, events=event, **kwargs)


def y_plane_event(_t: float, state: np.ndarray) -> float:
	if _t < 1e-6:
		return 1.0  # avoid root at start
	return state[1]


def symmetric_leg(
	family: str,
	x0: float,
	z0: float,
	vy0: float,
	mu: float = MU_EM,
	rtol: float = 1e-11,
	atol: float = 1e-12,
	max_time: float = 20.0,
) -> Tuple[float, np.ndarray]:
	"""Integrate from symmetry plane to the next y=0 crossing.

	Returns the elapsed time and final state at the crossing.
	"""

	state0 = family_reduced_state(family, x0, z0, vy0, mu)

	def y_event(t: float, s: np.ndarray) -> float:
		return s[1]
	y_event.terminal = True
	y_event.direction = -1.0 if vy0 > 0 else 1.0

	sol = solve_ivp(
		lambda t, s: cr3bp_eom(t, s, mu),
		(0.0, max_time),
		state0,
		events=y_event,
		method="DOP853",
		rtol=rtol,
		atol=atol,
	)

	if sol.t_events[0].size == 0:
		raise RuntimeError("Symmetry plane not reached; adjust guess or max_time")

	return sol.t_events[0][0], sol.y_events[0][0]


def differential_correction(
	family: str,
	guess: np.ndarray,
	mu: float = MU_EM,
	max_iter: int = 100,
	tol: float = 1e-10,
	max_time: float = 20.0,
) -> Tuple[np.ndarray, float]:
	"""Half-period symmetric differential corrector for halo/axial.

	guess = [x0, z0, vy0]. Returns corrected initial state and full period.
	- For axial (planar): z0=0 fixed, correct x0,vy0 to enforce vx=0 at y=0
	- For halo (3D): vy0 fixed, correct x0,z0 to enforce vx=0,vz=0 at y=0
	
	For vertical orbits, use vertical_correction() instead.
	"""
	if family == "vertical":
		return vertical_correction(guess, mu, max_iter, tol, max_time)

	x0, z0, vy0 = guess.astype(float)
	initial_vy0 = vy0  # remember initial sign for event direction

	for iteration in range(max_iter):
		state0 = family_reduced_state(family, x0, z0, vy0, mu)
		phi0 = np.eye(6)
		aug0 = np.concatenate([state0, phi0.reshape(-1, order="C")])

		# For halo/axial: y=0 crossing
		def crossing_event(t: float, s: np.ndarray) -> float:
			if t < 0.1:
				return 1.0  # avoid t=0 trigger
			return s[1]
		crossing_event.terminal = True
		crossing_event.direction = -1.0 if initial_vy0 > 0 else 1.0

		sol = solve_ivp(
			lambda t, s: cr3bp_variational(t, s, mu),
			(0.0, max_time),
			aug0,
			events=crossing_event,
			method="DOP853",
			rtol=1e-12,
			atol=1e-14,
		)

		if sol.t_events[0].size == 0:
			raise RuntimeError(f"No crossing found (iter {iteration})")

		tf = sol.t_events[0][0]
		yf = sol.y_events[0][0]
		xf = yf[:6]
		phi_tf = yf[6:].reshape((6, 6))

		if family == "halo":
			# Halo: enforce vx=0 AND vz=0 at y=0 crossing
			# Free variables: x0 (col 0), z0 (col 2)
			F = np.array([xf[3], xf[5]])  # vx, vz
			dF = phi_tf[[3, 5]][:, [0, 2]]  # derivatives w.r.t. x0, z0
		else:
			# Axial (planar): only enforce vx=0
			# Free variables: x0 (col 0), vy0 (col 4)
			F = np.array([xf[3]])  # vx
			dF = phi_tf[[3]][:, [0, 4]]

		err = np.linalg.norm(F, ord=np.inf)
		if err < tol:
			# tf is the half-period; return full period = 2*tf
			return state0, 2 * tf

		# Newton update
		if family == "halo":
			# 2 constraints, 2 variables -> direct solve
			try:
				delta = np.linalg.solve(dF, -F)
			except np.linalg.LinAlgError:
				delta = np.linalg.lstsq(dF, -F, rcond=None)[0]
			delta = np.clip(delta, -0.02, 0.02)
			x0 += 0.5 * delta[0]
			z0 += 0.5 * delta[1]
		else:
			# 1 constraint, 2 variables -> pseudoinverse
			delta = -dF.T @ np.linalg.inv(dF @ dF.T) @ F
			x0 += delta[0]
			vy0 += delta[1]

	raise RuntimeError("Differential correction did not converge")


def vertical_correction(
	guess: np.ndarray,
	mu: float = MU_EM,
	max_iter: int = 50,
	tol: float = 1e-10,
	max_time: float = 20.0,
) -> Tuple[np.ndarray, float]:
	"""Quarter-period differential corrector for vertical Lyapunov orbits.

	guess = [x0, z0, vy0] where z0 is the z-amplitude (held fixed) and vy0 is
	the initial in-plane velocity. The orbit starts at (x0, 0, z0, 0, vy0, 0)
	and we shoot to the z=0 crossing, enforcing y=0 and vx=0 there.
	
	Returns corrected initial state and full period (4 * quarter_period).
	"""
	x0, z0, vy0 = guess.astype(float)

	for iteration in range(max_iter):
		# Vertical orbit: start at z=z0, vz=0, and shoot to z=0 crossing
		state0 = np.array([x0, 0.0, z0, 0.0, vy0, 0.0], dtype=float)
		phi0 = np.eye(6)
		aug0 = np.concatenate([state0, phi0.reshape(-1, order="C")])

		# Event: z=0 crossing (after minimum time to avoid t=0)
		def z_event(t: float, s: np.ndarray) -> float:
			if t < 0.1:
				return 1.0  # avoid triggering near start
			return s[2]  # z
		z_event.terminal = True
		z_event.direction = -1.0  # z decreasing through zero

		sol = solve_ivp(
			lambda t, s: cr3bp_variational(t, s, mu),
			(0.0, max_time),
			aug0,
			events=z_event,
			method="DOP853",
			rtol=1e-12,
			atol=1e-14,
		)

		if sol.t_events[0].size == 0:
			raise RuntimeError(f"No z=0 crossing found (iter {iteration})")

		tf = sol.t_events[0][0]
		yf = sol.y_events[0][0]
		xf = yf[:6]
		phi_tf = yf[6:].reshape((6, 6))

		# Constraints at z=0 crossing: y=0 and vx=0
		F = np.array([xf[1], xf[3]])  # y, vx
		# Sensitivity to x0 (column 0) and vy0 (column 4)
		dF = phi_tf[[1, 3]][:, [0, 4]]

		err = np.linalg.norm(F, ord=np.inf)
		if err < tol:
			# Quarter period is tf; full period is 4*tf
			return state0, 4 * tf

		# Newton update: 2 constraints, 2 free variables
		try:
			delta = np.linalg.solve(dF, -F)
		except np.linalg.LinAlgError:
			delta = np.linalg.lstsq(dF, -F, rcond=None)[0]
		
		# Damped update to improve convergence
		delta = np.clip(delta, -0.1, 0.1)
		x0 += 0.5 * delta[0]
		vy0 += 0.5 * delta[1]

	raise RuntimeError("Vertical correction did not converge")


def full_orbit(
	family: str, corrected_state: np.ndarray, period: float, mu: float = MU_EM
) -> Tuple[np.ndarray, np.ndarray]:
	"""Propagate a full orbit using symmetry.
	
	For halo/axial: period is 2*half_period, uses xz-plane symmetry.
	For vertical: period is full period (4*quarter_period), uses xy-plane symmetry.
	"""
	
	if family == "vertical":
		# For vertical: propagate full period directly (already have full period)
		t_full = np.linspace(0.0, period, 800)
		sol = solve_ivp(
			lambda t, s: cr3bp_eom(t, s, mu),
			(0.0, period),
			corrected_state,
			t_eval=t_full,
			method="DOP853",
			rtol=1e-11,
			atol=1e-12,
		)
		if not sol.success or sol.y is None:
			raise RuntimeError("Vertical orbit propagation failed")
		return np.asarray(sol.t), np.asarray(sol.y).T

	# For halo/axial: half_period is period/2, use symmetry
	half_period = period / 2
	t_half = np.linspace(0.0, half_period, 400)
	sol_half = solve_ivp(
		lambda t, s: cr3bp_eom(t, s, mu),
		(0.0, half_period),
		corrected_state,
		t_eval=t_half,
		method="DOP853",
		rtol=1e-11,
		atol=1e-12,
	)

	if not sol_half.success or sol_half.y is None:
		raise RuntimeError("Half-period propagation failed; adjust step/rtol")

	traj_half = np.asarray(sol_half.y).T
	t_half = np.asarray(sol_half.t)

	reflected = np.array([sym_xz(s) for s in traj_half[::-1]])

	full_traj = np.vstack([traj_half, reflected])
	full_t = np.concatenate([t_half, half_period + t_half[::-1]])
	return full_t, full_traj


# ---------------------------------------------------------------------------
# Task 3: Design variable table
# ---------------------------------------------------------------------------
def design_table(mu: float = MU_EM) -> List[Dict[str, str]]:
	"""Return design variable/constraint/parameter entries for each family."""

	return [
		{
			"family": "halo",
			"design": "x0, z0, vy0 at y=0, vx=vz=0",
			"constraints": "y=0, vx=0, vz=0 at half period; Jacobi constant optional",
			"parameters": f"mu={mu}, chosen libration point L1/L2, symmetry about xz-plane",
		},
		{
			"family": "axial (planar Lyapunov)",
			"design": "x0, vy0 at y=0, z=vx=vz=0",
			"constraints": "y=0, vx=0 at half period; minimize z excursion",
			"parameters": f"mu={mu}, selected L-point, planar symmetry",
		},
		{
			"family": "vertical",
			"design": "x0, vy0, z0 with z dot free at y=z=0 crossing",
			"constraints": "y=0, vx=0, vy=0 at quarter-period; enforce z symmetry",
			"parameters": f"mu={mu}, xy-plane symmetry, continuation in z-amplitude",
		},
	]


def render_table(rows: List[Dict[str, str]]) -> str:
	"""Create a fixed-width table string."""

	headers = ["Family", "Design variables", "Constraints", "Parameters"]
	col_widths = [12, 28, 36, 22]

	def fmt_row(items: Iterable[str]) -> str:
		return " | ".join(item.ljust(w)[:w] for item, w in zip(items, col_widths))

	lines = [fmt_row(headers), "-" * (sum(col_widths) + 9)]
	for r in rows:
		lines.append(
			fmt_row(
				[
					r["family"],
					r["design"],
					r["constraints"],
					r["parameters"],
				]
			)
		)
	return "\n".join(lines)


# ---------------------------------------------------------------------------
# Task 4: Natural parameter continuation
# ---------------------------------------------------------------------------
def continuation(
	family: str,
	seed: np.ndarray,
	step: float,
	n: int,
	param_index: int = 2,
	mu: float = MU_EM,
) -> List[Dict[str, np.ndarray]]:
	"""Simple natural parameter continuation on one design variable.

	param_index chooses which component of [x0, z0, vy0] to vary. Returns a
	list of dictionaries holding corrected states and metadata.
	"""

	history: List[Dict[str, np.ndarray]] = []
	current = seed.copy()

	for _ in range(n):
		try:
			corrected, period = differential_correction(family, current, mu=mu)
		except RuntimeError as exc:
			print(f"Continuation stopped: {exc}")
			break
		full_t, full_traj = full_orbit(family, corrected, period, mu=mu)
		history.append(
			{
				"design": current.copy(),
				"state0": corrected,
				"half_period": period / 2 if family != "vertical" else period / 4,
				"t": full_t,
				"traj": full_traj,
			}
		)
		# Use the corrected design as the new baseline before stepping.
		current = np.array([corrected[0], corrected[2], corrected[4]])
		current[param_index] += step

	return history


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------
def plot_family(
	family_results: List[Dict[str, np.ndarray]],
	title: str = "Orbit family",
	save_path: str | None = None,
	family_name: str | None = None,
	libration: str | None = "L1",
) -> None:
	"""3D plot of multiple trajectories; saves to file instead of showing."""

	if not family_results:
		print("No trajectories to plot.")
		return

	fig = plt.figure(figsize=(7, 6))
	ax = fig.add_subplot(111, projection="3d")
	for i, res in enumerate(family_results):
		traj = res["traj"]
		hp = res.get("half_period", None)
		label = f"leg {i}"
		if hp is not None:
			label += f" (T/2={hp:.4f})"
		ax.plot(traj[:, 0], traj[:, 1], traj[:, 2], label=label)
		ax.scatter(traj[0, 0], traj[0, 1], traj[0, 2], color="red", s=25, marker="o")
		ax.scatter(traj[-1, 0], traj[-1, 1], traj[-1, 2], color="black", s=18, marker="x")

	ax.set_xlabel("x (nondim)")
	ax.set_ylabel("y (nondim)")
	ax.set_zlabel("z (nondim)")

	stit = family_name or title
	if libration:
		stit += f" @ {libration}"
	ax.set_title(stit)
	ax.legend(title="Continuation legs (start • / end ×)")
	ax.grid(True, alpha=0.3)

	# Improve aspect ratio for readability.
	ax.set_box_aspect([1, 1, 0.7])

	save_stem = save_path or f"{stit.lower().replace(' ', '_')}"
	save_name = save_stem if save_stem.endswith(".png") else save_stem + ".png"
	plt.tight_layout()
	plt.savefig(save_name, dpi=240)
	plt.show()
	plt.close(fig)


# ---------------------------------------------------------------------------
# Example seeds and helper text outputs
# ---------------------------------------------------------------------------
def example_seed(family: str, libration: str = "L1") -> np.ndarray:
	"""Crude literature-based seeds near Earth–Moon L1/L2.

	Values are approximate and meant to be refined by the corrector.
	For halo: [x0, z0, vy0] where vy0 is fixed during correction.
	For axial: [x0, z0=0, vy0] where z0=0 is fixed during correction.
	For vertical: [x0, z0 (z-amplitude), vy0].
	"""

	if family == "halo":
		if libration == "L1":
			# x0, z0, vy0 - vy0 is held fixed, x0 and z0 are corrected
			return np.array([0.82, 0.08, -0.15])
		return np.array([1.10, 0.08, 0.15])
	if family == "axial":
		if libration == "L1":
			return np.array([0.836914, 0.0, 0.199800])  # x0, z0=0, vy0
		return np.array([1.040000, 0.0, 0.200000])
	if family == "vertical":
		if libration == "L1":
			# x0, z0 (z-amplitude), vy0 (in-plane velocity)
			return np.array([0.84, 0.05, 0.1])
		return np.array([1.05, 0.05, 0.1])
	raise ValueError(f"Unknown family {family}")


def print_model_summary(mu: float = MU_EM) -> None:
	"""Print equations, symmetry, and design table."""

	print("Earth–Moon CR3BP, rotating frame, nondimensional.")
	print(f"Mass ratio mu = {mu:.10f}; primaries at x=-mu (Earth) and x=1-mu (Moon).")
	print("State x = (x, y, z, xdot, ydot, zdot)^T")
	print("Effective potential Ω = 0.5*(x^2 + y^2) + (1-mu)/r1 + mu/r2")
	print("EOM: xdd = 2*ydot + dΩ/dx; ydd = -2*xdot + dΩ/dy; zdd = dΩ/dz")
	print("Symmetry: halo/axial even in x,z; odd in y ⇒ xdot=zdot=0 at y=0.")
	print("Vertical: z odd, y odd ⇒ z=0, y=0 at launch; vx=0, vy free, vz free.")
	print()
	print(render_table(design_table(mu)))


if __name__ == "__main__":
	print_model_summary()

	# Auto-generate plots for halo, axial, and vertical families at L1.
	families = ["axial", "halo", "vertical"]
	for fam in families:
		seed = example_seed(fam, "L1")
		print(f"\n--- Attempting {fam} at L1 ---")
		try:
			corrected, period = differential_correction(fam, seed)
			t, traj = full_orbit(fam, corrected, period)
			
			# Verify closure
			closure_err = np.linalg.norm(corrected - traj[-1])
			print(f"Corrected {fam} at L1: period={period:.6f}, state0={corrected}")
			print(f"Closure error: {closure_err:.2e}")

			base_design = np.array([corrected[0], corrected[2], corrected[4]])
			cont = continuation(fam, base_design, step=0.005, n=3, param_index=2 if fam != "vertical" else 1)
			plot_family(
				cont,
				title=f"{fam.capitalize()} family",
				save_path=f"{fam}_L1.png",
				family_name=fam.capitalize(),
				libration="L1",
			)
		except RuntimeError as exc:
			print(f"Example {fam} correction failed: {exc}")
