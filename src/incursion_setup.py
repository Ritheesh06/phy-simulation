"""Initial conditions and Roche-limit physics for the tidal encounter.

Sets up two planetary bodies (a dense primary core and a secondary core,
each surrounded by concentric rubble-mantle shells) on a classical Keplerian
close-encounter orbit characterized by periapsis distance r_p, eccentricity e,
and mass ratio q = M_2 / M_1.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class RocheLimits:
    """Classical rigid and fluid/rubble Roche limits."""

    rigid: float
    fluid: float
    density_primary: float
    density_secondary: float


@dataclass
class EncounterSystem:
    """Complete initial state and metadata for the N-body encounter."""

    positions: np.ndarray
    velocities: np.ndarray
    masses: np.ndarray
    labels: np.ndarray  # 0=core1, 1=core2, 2=mantle1, 3=mantle2
    roche: RocheLimits
    G: float
    softening: float
    mass_ratio: float
    eccentricity: float
    periapsis: float
    r_core1: float
    r_core2: float
    r_mantle1: float
    r_mantle2: float
    total_m1: float
    total_m2: float
    cohesive_accel: float


def compute_roche_limits(
    r_primary: float,
    m_primary: float,
    r_secondary: float,
    m_secondary: float,
    fluid_coeff: float = 2.44,
) -> RocheLimits:
    """Compute rigid and fluid/rubble Roche limits.

    Equations:
        d_{R,rigid} = R_p * (2 * rho_p / rho_s)^(1/3)
        d_{R,fluid} = 2.44 * R_p * (rho_p / rho_s)^(1/3)
    """
    vol_p = (4.0 / 3.0) * np.pi * r_primary**3
    vol_s = (4.0 / 3.0) * np.pi * r_secondary**3
    rho_p = m_primary / vol_p
    rho_s = m_secondary / vol_s

    rigid = r_primary * (2.0 * rho_p / rho_s) ** (1.0 / 3.0)
    fluid = fluid_coeff * r_primary * (rho_p / rho_s) ** (1.0 / 3.0)
    return RocheLimits(
        rigid=float(rigid),
        fluid=float(fluid),
        density_primary=float(rho_p),
        density_secondary=float(rho_s),
    )


def _kepler_initial_state(
    mu: float,
    periapsis: float,
    eccentricity: float,
    initial_sep_factor: float = 3.2,
) -> tuple[np.ndarray, np.ndarray]:
    """Return relative position and velocity at an incoming true anomaly.

    Places the two bodies separated by r_0 = min(initial_sep_factor * r_p,
    0.88 * r_apo) for bound orbits (e < 1), or initial_sep_factor * r_p for
    parabolic/hyperbolic orbits (e >= 1), approaching periapsis counter-clockwise.
    """
    p = periapsis * (1.0 + eccentricity)  # semi-latus rectum

    if eccentricity < 1.0:
        r_apo = periapsis * (1.0 + eccentricity) / (1.0 - eccentricity)
        r_target = min(initial_sep_factor * periapsis, 0.88 * r_apo)
    else:
        r_target = initial_sep_factor * periapsis

    cos_nu = np.clip((p / r_target - 1.0) / max(eccentricity, 1e-8), -1.0, 1.0)
    # Negative true anomaly => approaching periapsis (vr < 0)
    nu = -np.arccos(cos_nu)

    r_rel = np.array([r_target * np.cos(nu), r_target * np.sin(nu)], dtype=np.float64)

    # Radial and tangential velocities from Keplerian orbit equations:
    v_fac = np.sqrt(mu / p)
    vr = v_fac * eccentricity * np.sin(nu)
    vt = v_fac * (1.0 + eccentricity * np.cos(nu))

    er = np.array([np.cos(nu), np.sin(nu)], dtype=np.float64)
    et = np.array([-np.sin(nu), np.cos(nu)], dtype=np.float64)
    v_rel = vr * er + vt * et
    return r_rel, v_rel


def _build_rubble_shell(
    center_pos: np.ndarray,
    center_vel: np.ndarray,
    core_mass: float,
    total_mantle_mass: float,
    r_inner: float,
    r_outer: float,
    n_particles: int,
    G: float,
    softening: float,
    rng: np.random.Generator,
    prograde_spin_factor: float = 0.25,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Generate concentric quasi-equilibrium rubble-mantle rings around a core.

    Particles are distributed in concentric shells between r_inner and r_outer
    with a small prograde tangential velocity to represent planetary spin and
    radial stability prior to the close encounter.
    """
    if n_particles <= 0:
        return (
            np.empty((0, 2), dtype=np.float64),
            np.empty((0, 2), dtype=np.float64),
            np.empty((0,), dtype=np.float64),
        )

    n_rings = max(2, min(4, int(round(np.sqrt(n_particles / 18.0)))))
    ring_radii = np.linspace(r_inner, r_outer, n_rings)
    # Allocate more particles to outer rings for roughly uniform arc spacing.
    weights = ring_radii / np.sum(ring_radii)
    counts = np.floor(weights * n_particles).astype(int)
    remainder = n_particles - int(np.sum(counts))
    for k in range(remainder):
        counts[-(k % n_rings) - 1] += 1

    m_particle = total_mantle_mass / n_particles
    pos_list = []
    vel_list = []

    for ring_idx, (rad, count) in enumerate(zip(ring_radii, counts)):
        if count <= 0:
            continue
        angles = np.linspace(0.0, 2.0 * np.pi, count, endpoint=False)
        angles += rng.uniform(-0.08, 0.08, size=count) + ring_idx * (np.pi / count)
        # Small radial jitter for natural rubble appearance
        radii = rad * (1.0 + rng.uniform(-0.025, 0.025, size=count))

        # Enclosed mass inside this ring (core + inner mantle fraction)
        inner_frac = ring_idx / max(n_rings, 1)
        m_enc = core_mass + total_mantle_mass * inner_frac
        # Softened circular orbital speed
        v_circ = np.sqrt(G * m_enc * radii / (radii**2 + softening**2) ** 1.5) * radii
        v_tan = v_circ * (0.85 + prograde_spin_factor * (rad / r_outer))

        dx = radii * np.cos(angles)
        dy = radii * np.sin(angles)
        vx = -v_tan * np.sin(angles)
        vy = v_tan * np.cos(angles)

        pos_list.append(np.column_stack([center_pos[0] + dx, center_pos[1] + dy]))
        vel_list.append(np.column_stack([center_vel[0] + vx, center_vel[1] + vy]))

    positions = np.vstack(pos_list)
    velocities = np.vstack(vel_list)
    masses = np.full(n_particles, m_particle, dtype=np.float64)
    return positions, velocities, masses


def build_encounter_system(
    mass_ratio: float = 1.0,
    eccentricity: float = 0.85,
    periapsis: float = 0.36,
    n_mantle_primary: int = 96,
    n_mantle_secondary: int = 128,
    mantle_mass_fraction: float = 0.16,
    G: float = 1.0,
    softening: float = 0.022,
    cohesive_accel: float = 0.05,
    seed: int = 42,
) -> EncounterSystem:
    """Construct the two-planet + rubble-mantle initial condition.

    Parameters
    ----------
    mass_ratio : float, default=1.0
        Ratio q = M_2 / M_1 of secondary to primary total mass.
    eccentricity : float, default=0.85
        Keplerian encounter eccentricity (e < 1 bound, e = 1 parabolic, e > 1 hyperbolic).
    periapsis : float, default=0.36
        Target closest-approach separation r_p (chosen inside the fluid Roche limit).
    n_mantle_primary : int, default=96
        Number of self-gravitating rubble-mantle particles around the primary.
    n_mantle_secondary : int, default=128
        Number of self-gravitating rubble-mantle particles around the secondary.
    mantle_mass_fraction : float, default=0.16
        Fraction of each planet's total mass placed in its rubble mantle.
    G : float, default=1.0
        Gravitational constant.
    softening : float, default=0.022
        Plummer softening length.
    cohesive_accel : float, default=0.05
        Cohesive/tensile acceleration threshold added to self-gravity for
        detachment classification.
    seed : int, default=42
        Random seed for reproducible rubble shells.
    """
    if mass_ratio <= 0.0:
        raise ValueError("mass_ratio must be positive.")
    if eccentricity < 0.0:
        raise ValueError("eccentricity must be non-negative.")

    rng = np.random.default_rng(seed)

    total_m1 = 1.0
    total_m2 = total_m1 * mass_ratio

    # Assign a slightly lower bulk density to the secondary rubble body
    # (e.g., silicate/icy mantle vs. denser iron-rich primary) for a clear
    # Roche-crossing demonstration even at q = 1.0.
    r_mantle1 = 0.165
    r_mantle2 = r_mantle1 * (mass_ratio ** (1.0 / 3.0)) * 1.12
    r_core1 = 0.065
    r_core2 = r_core1 * (mass_ratio ** (1.0 / 3.0))

    roche = compute_roche_limits(
        r_primary=r_mantle1,
        m_primary=total_m1,
        r_secondary=r_mantle2,
        m_secondary=total_m2,
    )

    mu = G * (total_m1 + total_m2)
    r_rel, v_rel = _kepler_initial_state(
        mu=mu,
        periapsis=periapsis,
        eccentricity=eccentricity,
        initial_sep_factor=3.3,
    )

    # Center-of-mass frame for the two planetary bodies
    f1 = total_m2 / (total_m1 + total_m2)
    f2 = total_m1 / (total_m1 + total_m2)
    r1 = -f1 * r_rel
    v1 = -f1 * v_rel
    r2 = f2 * r_rel
    v2 = f2 * v_rel

    m_mantle1 = total_m1 * mantle_mass_fraction
    m_core1 = total_m1 - m_mantle1
    m_mantle2 = total_m2 * mantle_mass_fraction
    m_core2 = total_m2 - m_mantle2

    p_m1, v_m1, mass_m1 = _build_rubble_shell(
        center_pos=r1,
        center_vel=v1,
        core_mass=m_core1,
        total_mantle_mass=m_mantle1,
        r_inner=r_mantle1 * 0.56,
        r_outer=r_mantle1 * 1.05,
        n_particles=n_mantle_primary,
        G=G,
        softening=softening,
        rng=rng,
        prograde_spin_factor=0.32,
    )
    p_m2, v_m2, mass_m2 = _build_rubble_shell(
        center_pos=r2,
        center_vel=v2,
        core_mass=m_core2,
        total_mantle_mass=m_mantle2,
        r_inner=r_mantle2 * 0.54,
        r_outer=r_mantle2 * 1.05,
        n_particles=n_mantle_secondary,
        G=G,
        softening=softening,
        rng=rng,
        prograde_spin_factor=0.36,
    )

    positions = np.vstack([r1[np.newaxis, :], r2[np.newaxis, :], p_m1, p_m2])
    velocities = np.vstack([v1[np.newaxis, :], v2[np.newaxis, :], v_m1, v_m2])
    masses = np.concatenate([[m_core1, m_core2], mass_m1, mass_m2])
    labels = np.concatenate(
        [
            np.array([0, 1], dtype=np.int32),
            np.full(n_mantle_primary, 2, dtype=np.int32),
            np.full(n_mantle_secondary, 3, dtype=np.int32),
        ]
    )

    # Shift to exact system barycenter (positions and velocities) to eliminate
    # any tiny drift from discrete shell sampling.
    total_mass = np.sum(masses)
    r_cm = np.sum(positions * masses[:, np.newaxis], axis=0) / total_mass
    v_cm = np.sum(velocities * masses[:, np.newaxis], axis=0) / total_mass
    positions -= r_cm
    velocities -= v_cm

    return EncounterSystem(
        positions=positions,
        velocities=velocities,
        masses=masses,
        labels=labels,
        roche=roche,
        G=G,
        softening=softening,
        mass_ratio=mass_ratio,
        eccentricity=eccentricity,
        periapsis=periapsis,
        r_core1=r_core1,
        r_core2=r_core2,
        r_mantle1=r_mantle1,
        r_mantle2=r_mantle2,
        total_m1=total_m1,
        total_m2=total_m2,
        cohesive_accel=cohesive_accel,
    )
