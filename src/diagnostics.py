"""Conservation-law diagnostics, tidal tensor metrics, and dt-convergence checks."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .integrator import compute_potential_energy, integrate_nbody


@dataclass
class DiagnosticsSeries:
    """Time series of physical diagnostics along the simulation."""

    times: np.ndarray
    kinetic: np.ndarray
    potential: np.ndarray
    total_energy: np.ndarray
    rel_energy_drift: np.ndarray
    angular_momentum: np.ndarray
    rel_ang_mom_drift: np.ndarray
    separation: np.ndarray
    tidal_eigenvalue_max: np.ndarray
    detached_fraction_primary: np.ndarray
    detached_fraction_secondary: np.ndarray


def compute_kinetic_energy(velocities: np.ndarray, masses: np.ndarray) -> float:
    """Total kinetic energy K = 0.5 * sum_i m_i |v_i|^2."""
    return float(0.5 * np.sum(masses * np.sum(velocities * velocities, axis=-1)))


def compute_angular_momentum_z(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
) -> float:
    """Total z-component of orbital angular momentum L_z = sum_i m_i (x vy - y vx)."""
    lz = masses * (
        positions[:, 0] * velocities[:, 1] - positions[:, 1] * velocities[:, 0]
    )
    return float(np.sum(lz))


def compute_tidal_tensor_max_eigenvalue(
    rel_pos: np.ndarray,
    perturber_mass: float,
    G: float = 1.0,
    softening: float = 0.022,
) -> float:
    """Maximum stretching eigenvalue of the Newtonian tidal tensor T_ij.

    T_ij = (G * M / (R^2 + eps^2)^(5/2)) * (3 R_i R_j - (R^2 + eps^2) delta_ij)
    """
    r_sq = float(np.dot(rel_pos, rel_pos)) + softening * softening
    coeff = G * perturber_mass / (r_sq ** 2.5)
    t_mat = coeff * (3.0 * np.outer(rel_pos, rel_pos) - r_sq * np.eye(len(rel_pos)))
    eigvals = np.linalg.eigvalsh(t_mat)
    return float(np.max(eigvals))


def evaluate_diagnostics(
    times: np.ndarray,
    pos_history: np.ndarray,
    vel_history: np.ndarray,
    masses: np.ndarray,
    labels: np.ndarray,
    total_m1: float,
    total_m2: float,
    r_mantle1: float,
    r_mantle2: float,
    G: float = 1.0,
    softening: float = 0.022,
    cohesive_accel: float = 0.05,
) -> DiagnosticsSeries:
    """Compute conservation laws, separation, tidal eigenvalues, and detachment."""
    n_snap = len(times)
    kinetic = np.empty(n_snap, dtype=np.float64)
    potential = np.empty(n_snap, dtype=np.float64)
    ang_mom = np.empty(n_snap, dtype=np.float64)
    separation = np.empty(n_snap, dtype=np.float64)
    tidal_eig = np.empty(n_snap, dtype=np.float64)
    detached_1 = np.empty(n_snap, dtype=np.float64)
    detached_2 = np.empty(n_snap, dtype=np.float64)

    mask_m1 = labels == 2
    mask_m2 = labels == 3
    n_m1 = max(int(np.sum(mask_m1)), 1)
    n_m2 = max(int(np.sum(mask_m2)), 1)

    for s in range(n_snap):
        pos = pos_history[s]
        vel = vel_history[s]
        kinetic[s] = compute_kinetic_energy(vel, masses)
        potential[s] = compute_potential_energy(pos, masses, G=G, softening=softening)
        ang_mom[s] = compute_angular_momentum_z(pos, vel, masses)

        rel = pos[1] - pos[0]
        dist = float(np.linalg.norm(rel))
        separation[s] = dist
        tidal_eig[s] = compute_tidal_tensor_max_eigenvalue(
            rel, total_m1, G=G, softening=softening
        )

        # Detachment criterion: tidal tension > self-gravity + cohesion OR
        # particle radial excursion beyond 1.35 * initial mantle radius.
        d_eff = max(dist, softening)
        if np.any(mask_m1):
            r_local_1 = np.linalg.norm(pos[mask_m1] - pos[0], axis=-1)
            a_tidal_1 = 2.0 * G * total_m2 * r_local_1 / (d_eff ** 3)
            a_self_1 = G * total_m1 / (r_local_1 ** 2 + softening ** 2) + cohesive_accel
            det1 = (a_tidal_1 > a_self_1) | (r_local_1 > 1.35 * r_mantle1)
            detached_1[s] = float(np.sum(det1)) / n_m1
        else:
            detached_1[s] = 0.0

        if np.any(mask_m2):
            r_local_2 = np.linalg.norm(pos[mask_m2] - pos[1], axis=-1)
            a_tidal_2 = 2.0 * G * total_m1 * r_local_2 / (d_eff ** 3)
            a_self_2 = G * total_m2 / (r_local_2 ** 2 + softening ** 2) + cohesive_accel
            det2 = (a_tidal_2 > a_self_2) | (r_local_2 > 1.35 * r_mantle2)
            detached_2[s] = float(np.sum(det2)) / n_m2
        else:
            detached_2[s] = 0.0

    total_e = kinetic + potential
    e0 = total_e[0]
    l0 = ang_mom[0]
    rel_e_drift = np.abs(total_e - e0) / max(abs(e0), 1e-12)
    rel_l_drift = np.abs(ang_mom - l0) / max(abs(l0), 1e-12)

    return DiagnosticsSeries(
        times=times,
        kinetic=kinetic,
        potential=potential,
        total_energy=total_e,
        rel_energy_drift=rel_e_drift,
        angular_momentum=ang_mom,
        rel_ang_mom_drift=rel_l_drift,
        separation=separation,
        tidal_eigenvalue_max=tidal_eig,
        detached_fraction_primary=detached_1,
        detached_fraction_secondary=detached_2,
    )


def run_timestep_convergence(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    total_time: float,
    base_steps: int,
    G: float = 1.0,
    softening: float = 0.022,
) -> dict[str, list[float]]:
    """Verify O(dt^2) convergence by halving the time step (dt -> dt/2 -> dt/4).

    Compares the final maximum relative energy error across resolutions for
    the same physical integration window [0, total_time].
    """
    dts: list[float] = []
    max_rel_e: list[float] = []
    max_rel_l: list[float] = []

    e0 = compute_kinetic_energy(velocities, masses) + compute_potential_energy(
        positions, masses, G=G, softening=softening
    )
    l0 = compute_angular_momentum_z(positions, velocities, masses)

    for factor in (1, 2, 4):
        steps = base_steps * factor
        dt = total_time / steps
        snap = max(1, steps // 25)
        _, p_hist, v_hist = integrate_nbody(
            positions,
            velocities,
            masses,
            dt=dt,
            steps=steps,
            G=G,
            softening=softening,
            snapshot_every=snap,
        )
        e_vals = np.array(
            [
                compute_kinetic_energy(v_hist[k], masses)
                + compute_potential_energy(p_hist[k], masses, G=G, softening=softening)
                for k in range(len(p_hist))
            ]
        )
        l_vals = np.array(
            [
                compute_angular_momentum_z(p_hist[k], v_hist[k], masses)
                for k in range(len(p_hist))
            ]
        )
        dts.append(float(dt))
        max_rel_e.append(float(np.max(np.abs(e_vals - e0) / max(abs(e0), 1e-12))))
        max_rel_l.append(float(np.max(np.abs(l_vals - l0) / max(abs(l0), 1e-12))))

    return {
        "dt": dts,
        "max_rel_energy_error": max_rel_e,
        "max_rel_ang_mom_error": max_rel_l,
    }
