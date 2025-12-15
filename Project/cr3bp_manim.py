from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, '.')

import numpy as np
from scipy.spatial.transform import Rotation
from manimlib import *

from sljl import MU_EM, differential_correction, example_seed, full_orbit


def load_full_trajectory(family: str = "halo", libration: str = "L1", *, use_cache: bool = True) -> np.ndarray:
    """Load or compute the full corrected trajectory and cache it once per family/libration."""

    cache_dir = Path(__file__).resolve().parent / "tools" / "trajectory_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"{family}_{libration}_full.npy"

    if use_cache and cache_file.exists():
        return np.load(cache_file)

    seed = example_seed(family, libration)
    corrected, period = differential_correction(family, seed)
    _, traj = full_orbit(family, corrected, period)

    if use_cache:
        np.save(cache_file, traj)

    return traj


def sample_trajectory(family: str = "halo", libration: str = "L1", samples: int = 500, *, use_cache: bool = True) -> np.ndarray:
    """Downsample cached full trajectory to requested sample count."""

    traj = load_full_trajectory(family, libration, use_cache=use_cache)
    idx = np.linspace(0, traj.shape[0] - 1, samples).astype(int)
    return traj[idx, :3]


def interp_points(points: np.ndarray, alpha: float) -> np.ndarray:
    s = alpha * (len(points) - 1)
    i = int(np.floor(s))
    j = min(i + 1, len(points) - 1)
    f = s - i
    return (1.0 - f) * points[i] + f * points[j]


def find_collinear_point(mu: float, which: str = "L1") -> float | None:
    """Find x-coordinate of collinear Lagrange points (L1 or L2) in normalized units."""
    x2 = 1 - mu

    def f(x: float) -> float:
        return x - (1 - mu) * (x + mu) / abs(x + mu) ** 3 - mu * (x - 1 + mu) / abs(x - 1 + mu) ** 3

    if which == "L1":
        a, b = x2 - 0.5, x2 - 1e-6
    elif which == "L2":
        a, b = x2 + 1e-6, x2 + 1.5
    else:
        return None

    fa, fb = f(a), f(b)
    expand = 0
    while fa * fb > 0 and expand < 8:
        a -= 0.5
        b += 0.5
        fa, fb = f(a), f(b)
        expand += 1
    if fa * fb > 0:
        return None

    for _ in range(80):
        m = 0.5 * (a + b)
        fm = f(m)
        if abs(fm) < 1e-12:
            return m
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def play_cr3bp_scene(scene: ThreeDScene, *, family: str, libration: str, scale: float, phi_deg: float, theta_deg: float) -> None:
    """Common animation flow; only the trajectory params differ.

    Earth/Moon are placed at their physical CR3BP x-locations (scaled), keeping
    the camera focal point at their midpoint for correct relative positions.
    """
    # Set camera orientation from arguments (phi_deg, theta_deg)
    scene.frame.set_phi(phi_deg * DEGREES)
    scene.frame.set_theta(theta_deg * DEGREES)

    earth_x = -MU_EM * scale
    moon_x = (1 - MU_EM) * scale

    l1_center = find_collinear_point(MU_EM, "L1")
    l2_center = find_collinear_point(MU_EM, "L2")

    center = np.array([(l1_center * scale) if l1_center is not None else (earth_x + moon_x) / 2.0, 0.0, 0.0])
    cam_pos = center + np.array([0.0, -0.8 * scale, 0.2 * scale])
    v = cam_pos - center
    dist = np.linalg.norm(v)
    if dist == 0:
        rot = Rotation.identity()
    else:
        u = v / dist
        out = np.array([0.0, 0.0, 1.0])
        if np.allclose(u, out):
            rot = Rotation.identity()
        else:
            axis = np.cross(out, u)
            axis = axis / np.linalg.norm(axis)
            angle = np.arccos(np.clip(np.dot(out, u), -1.0, 1.0))
            rot = Rotation.from_rotvec(axis * angle)

    scene.frame.move_to(center)
    scene.frame.set_focal_distance(dist)

    earth_pos_x = earth_x
    moon_pos_x = moon_x

    earth = Sphere(radius=0.09, color=BLUE)
    earth.shift(np.array([earth_pos_x, 0, 0]))
    moon = Sphere(radius=0.06, color=WHITE)
    moon.shift(np.array([moon_pos_x, 0, 0]))
    earth_label = Text("Earth", color=BLUE).scale(0.4)
    earth_label.next_to(earth, DOWN)
    earth_label.add_updater(lambda m: m.next_to(earth, DOWN))
    moon_label = Text("Moon", color=WHITE).scale(0.35)
    moon_label.next_to(moon, DOWN)
    moon_label.add_updater(lambda m: m.next_to(moon, DOWN))

    l1_marker = l1_label = l2_marker = l2_label = None
    if l1_center is not None:
        l1_marker = Sphere(radius=0.3 if scale > 5 else 0.02, color=GREEN)
        l1_marker.shift(np.array([l1_center * scale, 0, 0]))
        l1_label = Text("L1", color=GREEN).scale(0.35 if scale > 5 else 0.3)
        l1_label.next_to(l1_marker, UP)
        l1_label.add_updater(lambda m, marker=l1_marker: m.next_to(marker, UP))
    if l2_center is not None:
        l2_marker = Sphere(radius=0.3 if scale > 5 else 0.02, color=GREEN)
        l2_marker.shift(np.array([l2_center * scale, 0, 0]))
        l2_label = Text("L2", color=GREEN).scale(0.35 if scale > 5 else 0.3)
        l2_label.next_to(l2_marker, UP)
        l2_label.add_updater(lambda m, marker=l2_marker: m.next_to(marker, UP))


    alpha = ValueTracker(0.0)

    scene.wait(0.5)
    scene.play(FadeIn(Group(earth, moon, earth_label, moon_label)), run_time=1.5)
    title = Text("Earth–Moon System", color=WHITE).scale(0.4 if scale > 5 else 0.35)
    title.to_corner(UP)
    scene.play(FadeIn(title), run_time=0.8)
    scene.wait(1.0)
    scene.play(FadeOut(title), run_time=0.8)

    mu = Text(f"μ =", color=WHITE).scale(0.4 if scale > 5 else 0.35)
    mu_value = Text(f"{MU_EM:.5f}", color=WHITE).scale(0.4 if scale > 5 else 0.35)
    mu.to_corner(UP + RIGHT)
    mu_value.next_to(mu, RIGHT, buff=0.05)
    scene.play(FadeIn(mu), FadeIn(mu_value), run_time=0.8)
    scene.wait(1.0)
    scene.play(FadeOut(mu_value), run_time=0.8)
    mu_nondim = Text("1", color=WHITE).scale(0.4 if scale > 5 else 0.35)
    mu_nondim.next_to(mu, RIGHT, buff=0.05)
    scene.play(FadeIn(mu_nondim), run_time=0.8)


    extras = []
    if l1_marker is not None:
        extras += [l1_marker, l1_label]
    if l2_marker is not None:
        extras += [l2_marker, l2_label]

    samples = 420 if family == "halo" else 380
    points = sample_trajectory(family, libration, samples=samples) * scale

    orbit_color = YELLOW if family == "halo" else RED
    orbit = VMobject(color=orbit_color)
    orbit.set_points_smoothly(points)

    if l1_center is not None:
        l1_focus = np.array([l1_center * scale, 0.0, 0.0])

        # Prefer transforming geometry around L1 so the mover (which samples
        # from the numeric `points` array) remains consistent. We compute a
        # zoom factor and animate transforms for the VMobjects while mutating
        # the numeric arrays in-place so `mover` follows the transformed path.
        zoom_factor = 9.2 if scale > 5 else 9.2

        # New numeric points (in world coords)
        rel = points - l1_focus
        new_points = l1_focus + rel * zoom_factor


        # Compute new positions for Earth/Moon/axis
        new_earth_pos = l1_focus + (np.array([earth_pos_x, 0.0, 0.0]) - l1_focus) * zoom_factor
        new_moon_pos = l1_focus + (np.array([moon_pos_x, 0.0, 0.0]) - l1_focus) * zoom_factor


        anims = [
                 ApplyMethod(earth.move_to, new_earth_pos), ApplyMethod(moon.move_to, new_moon_pos),
                 ApplyMethod(earth_label.scale, zoom_factor), ApplyMethod(moon_label.scale, zoom_factor),
                 FadeOut(mu), FadeOut(mu_nondim)]
        if l1_marker is not None:
            new_l1_pos = l1_focus + (np.array([l1_center * scale, 0.0, 0.0]) - l1_focus) * zoom_factor
            anims.append(l1_marker.animate.move_to(new_l1_pos).scale(zoom_factor))
            anims.append(ApplyMethod(l1_label.scale, zoom_factor))
        if l2_marker is not None:
            new_l2_pos = l1_focus + (np.array([l2_center * scale, 0.0, 0.0]) - l1_focus) * zoom_factor
            anims.append(l2_marker.animate.move_to(new_l2_pos).scale(zoom_factor))
            anims.append(ApplyMethod(l2_label.scale, zoom_factor))

        # Animate geometry morph and update numeric points for mover continuity
        scene.play(*anims, run_time=1.2)
        anims = [FadeOut(earth_label), FadeOut(moon_label), FadeOut(moon), FadeOut(earth)]
        scene.play(*anims, run_time=0.8)
        square = Square(side_length=2.0, color=WHITE).move_to(new_l1_pos).rotate(80*DEGREES, axis=X_AXIS)
        square.set_fill(WHITE, 0.5)
        square.opacity = 0.3
        scene.play(FadeIn(square), run_time=0.8)
        points[:] = new_points
        orbit.set_points_smoothly(new_points[:len(new_points)//2])

    alpha = ValueTracker(0.0)
    mover = always_redraw(
        lambda: Sphere(radius=0.05, color=WHITE)
        .move_to(interp_points(points, alpha.get_value() % 1.0))
    )

    scene.play(ShowCreation(orbit), run_time=(2.5 if scale > 5 else 2.0))
    scene.add(mover)
    scene.play(alpha.animate.set_value(1.0), run_time=(10.0 if scale > 5 else 9.0), rate_func=linear)
    scene.wait(1.0)

    scene.play(FadeOut(Group(orbit, mover, square, mover)), run_time=1.0)

    matrix = Matrix([[r"x_0", r"y_0", r"z_0", r"\dot{x}", r"\dot{y}", r"\dot{z}"]])
    scene.play(FadeIn(matrix), run_time=1.0)
    scene.wait(2.0)
    scene.play(FadeOut(matrix), run_time=1.0)

class CR3BPHaloOrbit(ThreeDScene):
    def construct(self) -> None:
        play_cr3bp_scene(
            self,
            family="halo",
            libration="L1",
            scale=10.0,
            phi_deg=0,
            theta_deg=-0,
        )


class CR3BPAxialOrbit(ThreeDScene):
    def construct(self) -> None:
        play_cr3bp_scene(
            self,
            family="axial",
            libration="L1",
            scale=3.0,
            phi_deg=0,
            theta_deg=-0,
        )
