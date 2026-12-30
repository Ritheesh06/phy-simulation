"""Symplectic N-body gravitational integrator with Plummer softening.

Uses the Velocity-Verlet (kick-drift-kick Leapfrog) scheme, which is
second-order accurate, time-reversible, and symplectic — preserving
phase-space volume and bounding long-term energy oscillation far better
than explicit Euler integration.
"""

from __future__ import annotations

import numpy as np


def compute_accelerations(
    positions: np.ndarray,
    masses: np.ndarray,
    G: float = 1.0,
    softening: float = 0.025,
) -> np.ndarray:
    """Compute pairwise softened Newtonian gravitational accelerations.

    Equation:
        a_i = -G * sum_{j != i} m_j * (r_i - r_j) / (|r_i - r_j|^2 + eps^2)^(3/2)

    Parameters
    ----------
    positions : np.ndarray, shape (N, D)
        Cartesian coordinates of all N bodies (D = 2 or 3).
    masses : np.ndarray, shape (N,)
        Mass of each body.
    G : float, default=1.0
        Gravitational constant in simulation units.
    softening : float, default=0.025
        Plummer softening length eps preventing numerical singularities.

    Returns
    -------
    np.ndarray, shape (N, D)
        Gravitational acceleration vectors for all N bodies.
    """
    # diff[i, j, k] = r_i[k] - r_j[k]
    diff = positions[:, np.newaxis, :] - positions[np.newaxis, :, :]
    dist_sq = np.sum(diff * diff, axis=-1) + softening * softening
    # Zero out self-interaction explicitly for clarity (diff[i,i]=0 anyway).
    np.fill_diagonal(dist_sq, np.inf)
    inv_dist3 = dist_sq ** (-1.5)
    # Weighted sum over j: (N, N) * (N,) -> (N, N), contracted with diff (N, N, D)
    weights = -G * inv_dist3 * masses[np.newaxis, :]
    accelerations = np.einsum("ij,ijk->ik", weights, diff)
    return accelerations


def compute_potential_energy(
    positions: np.ndarray,
    masses: np.ndarray,
    G: float = 1.0,
    softening: float = 0.025,
) -> float:
    """Compute total softened gravitational potential energy U.

    Equation:
        U = -G * sum_{i < j} m_i * m_j / sqrt(|r_i - r_j|^2 + eps^2)
    """
    diff = positions[:, np.newaxis, :] - positions[np.newaxis, :, :]
    dist_sq = np.sum(diff * diff, axis=-1) + softening * softening
    inv_dist = 1.0 / np.sqrt(dist_sq)
    # Use strict upper triangle to count each pair (i, j) once.
    i_idx, j_idx = np.triu_indices(len(masses), k=1)
    pair_energy = -G * masses[i_idx] * masses[j_idx] * inv_dist[i_idx, j_idx]
    return float(np.sum(pair_energy))


def velocity_verlet_step(
    positions: np.ndarray,
    velocities: np.ndarray,
    accelerations: np.ndarray,
    masses: np.ndarray,
    dt: float,
    G: float = 1.0,
    softening: float = 0.025,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Advance the N-body system by one Velocity-Verlet (Leapfrog) step.

    Kick-drift-kick formulation:
        v_{n+1/2} = v_n + 0.5 * a_n * dt
        r_{n+1}   = r_n + v_{n+1/2} * dt
        a_{n+1}   = a(r_{n+1})
        v_{n+1}   = v_{n+1/2} + 0.5 * a_{n+1} * dt
    """
    v_half = velocities + 0.5 * accelerations * dt
    r_next = positions + v_half * dt
    a_next = compute_accelerations(r_next, masses, G=G, softening=softening)
    v_next = v_half + 0.5 * a_next * dt
    return r_next, v_next, a_next


def integrate_nbody(
    positions: np.ndarray,
    velocities: np.ndarray,
    masses: np.ndarray,
    dt: float,
    steps: int,
    G: float = 1.0,
    softening: float = 0.025,
    snapshot_every: int = 10,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Integrate the N-body system and record trajectory snapshots.

    Parameters
    ----------
    positions : np.ndarray, shape (N, D)
        Initial positions.
    velocities : np.ndarray, shape (N, D)
        Initial velocities.
    masses : np.ndarray, shape (N,)
        Body masses.
    dt : float
        Fixed integration time step.
    steps : int
        Total number of Velocity-Verlet steps.
    G : float, default=1.0
        Gravitational constant.
    softening : float, default=0.025
        Plummer softening length eps.
    snapshot_every : int, default=10
        Save system state every `snapshot_every` steps (always includes
        initial and final states).

    Returns
    -------
    times : np.ndarray, shape (S,)
    pos_history : np.ndarray, shape (S, N, D)
    vel_history : np.ndarray, shape (S, N, D)
    """
    r = positions.astype(np.float64, copy=True)
    v = velocities.astype(np.float64, copy=True)
    m = masses.astype(np.float64, copy=True)
    a = compute_accelerations(r, m, G=G, softening=softening)

    saved_indices = set(range(0, steps + 1, max(1, snapshot_every)))
    saved_indices.add(steps)
    n_snapshots = len(saved_indices)

    times = np.empty(n_snapshots, dtype=np.float64)
    pos_history = np.empty((n_snapshots, r.shape[0], r.shape[1]), dtype=np.float64)
    vel_history = np.empty((n_snapshots, v.shape[0], v.shape[1]), dtype=np.float64)

    snap_idx = 0
    times[snap_idx] = 0.0
    pos_history[snap_idx] = r
    vel_history[snap_idx] = v
    snap_idx += 1

    for step in range(1, steps + 1):
        r, v, a = velocity_verlet_step(r, v, a, m, dt, G=G, softening=softening)
        if step in saved_indices:
            times[snap_idx] = step * dt
            pos_history[snap_idx] = r
            vel_history[snap_idx] = v
            snap_idx += 1

    return times, pos_history, vel_history
