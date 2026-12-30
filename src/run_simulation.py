"""CLI entrypoint for the Multiverse-Incursion Tidal Catastrophe Simulator.

Example:
    python src/run_simulation.py --mass-ratio 1.0 --steps 5000
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
import numpy as np

# Ensure the project root is importable when executed as `python src/run_simulation.py`
_PROJECT_ROOT = Path(__file__).resolve().parent.parent
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from src.diagnostics import evaluate_diagnostics, run_timestep_convergence
from src.incursion_setup import build_encounter_system
from src.integrator import integrate_nbody
from src.plots import (
    plot_conservation_drift,
    plot_encounter_snapshots,
    plot_separation_vs_roche,
    save_encounter_animation,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "N-body Velocity-Verlet simulation of two planetary bodies crossing "
            "the Roche limit and forming tidal debris tails."
        )
    )
    parser.add_argument(
        "--eccentricity",
        type=float,
        default=0.85,
        help="Orbital eccentricity of the close encounter (default: 0.85).",
    )
    parser.add_argument(
        "--mass-ratio",
        type=float,
        default=1.0,
        help="Secondary-to-primary mass ratio q = M2 / M1 (default: 1.0).",
    )
    parser.add_argument(
        "--steps",
        type=int,
        default=5000,
        help="Number of Velocity-Verlet integration steps (default: 5000).",
    )
    parser.add_argument(
        "--dt",
        type=float,
        default=None,
        help="Fixed time step (default: auto-set to total_time / steps).",
    )
    parser.add_argument(
        "--total-time",
        type=float,
        default=3.2,
        help="Physical simulation duration when --dt is omitted (default: 3.2).",
    )
    parser.add_argument(
        "--periapsis",
        type=float,
        default=0.29,
        help="Target closest-approach separation r_p inside fluid Roche limit (default: 0.29).",
    )
    parser.add_argument(
        "--n-primary",
        type=int,
        default=96,
        help="Number of rubble-mantle particles around the primary (default: 96).",
    )
    parser.add_argument(
        "--n-secondary",
        type=int,
        default=128,
        help="Number of rubble-mantle particles around the secondary (default: 128).",
    )
    parser.add_argument(
        "--softening",
        type=float,
        default=0.022,
        help="Plummer gravitational softening length eps (default: 0.022).",
    )
    parser.add_argument(
        "--out-dir",
        type=str,
        default="outputs",
        help="Directory to write plots and animation (default: outputs).",
    )
    parser.add_argument(
        "--no-gif",
        action="store_true",
        help="Skip generating encounter_animation.gif.",
    )
    parser.add_argument(
        "--convergence-steps",
        type=int,
        default=800,
        help="Base step count for dt -> dt/2 -> dt/4 convergence check (default: 800).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducible rubble shells (default: 42).",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    out_dir = Path(args.out_dir)
    if not out_dir.is_absolute():
        out_dir = _PROJECT_ROOT / out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    dt = args.dt if args.dt is not None else args.total_time / args.steps
    total_time = dt * args.steps

    print("=== Multiverse-Incursion Tidal Catastrophe Simulator ===")
    print(f"Parameters: mass_ratio={args.mass_ratio:.2f}, eccentricity={args.eccentricity:.2f}, "
          f"periapsis={args.periapsis:.3f}, steps={args.steps}, dt={dt:.6f}, T={total_time:.3f}")

    system = build_encounter_system(
        mass_ratio=args.mass_ratio,
        eccentricity=args.eccentricity,
        periapsis=args.periapsis,
        n_mantle_primary=args.n_primary,
        n_mantle_secondary=args.n_secondary,
        softening=args.softening,
        seed=args.seed,
    )
    n_total = len(system.masses)
    print(f"Total N-body particles: {n_total} (2 cores + {args.n_primary} primary + {args.n_secondary} secondary)")
    print(f"Roche limits: rigid={system.roche.rigid:.4f}, fluid={system.roche.fluid:.4f}")

    t0 = time.perf_counter()
    snapshot_every = max(1, args.steps // 200)
    times, pos_hist, vel_hist = integrate_nbody(
        system.positions,
        system.velocities,
        system.masses,
        dt=dt,
        steps=args.steps,
        G=system.G,
        softening=system.softening,
        snapshot_every=snapshot_every,
    )
    elapsed = time.perf_counter() - t0
    print(f"Main integration completed in {elapsed:.2f} s ({len(times)} snapshots saved).")

    diag = evaluate_diagnostics(
        times=times,
        pos_history=pos_hist,
        vel_history=vel_hist,
        masses=system.masses,
        labels=system.labels,
        total_m1=system.total_m1,
        total_m2=system.total_m2,
        r_mantle1=system.r_mantle1,
        r_mantle2=system.r_mantle2,
        G=system.G,
        softening=system.softening,
        cohesive_accel=system.cohesive_accel,
    )

    conv_window = min(total_time, 1.4)
    conv = run_timestep_convergence(
        system.positions,
        system.velocities,
        system.masses,
        total_time=conv_window,
        base_steps=args.convergence_steps,
        G=system.G,
        softening=system.softening,
    )
    dts = np.array(conv["dt"])
    errs = np.array(conv["max_rel_energy_error"])
    order = float(np.polyfit(np.log(dts), np.log(np.maximum(errs, 1e-16)), 1)[0])

    # Generate visual deliverables
    snap_path = plot_encounter_snapshots(
        times, pos_hist, system.labels, system.roche, diag.separation,
        out_dir / "encounter_snapshots.png", args.mass_ratio, args.eccentricity,
    )
    roche_path = plot_separation_vs_roche(
        diag, system.roche, out_dir / "separation_vs_roche.png",
    )
    drift_path = plot_conservation_drift(
        diag, conv, out_dir / "conservation_drift.png",
    )

    gif_path = None
    if not args.no_gif:
        gif_path = save_encounter_animation(
            times, pos_hist, system.labels, system.roche, diag.separation,
            out_dir / "encounter_animation.gif",
        )

    i_min = int(np.argmin(diag.separation))
    print("\n--- Scientific Diagnostics Summary ---")
    print(f"Minimum separation d_min        : {diag.separation[i_min]:.4f} at t = {diag.times[i_min]:.3f}")
    print(f"d_min / d_R (fluid)             : {diag.separation[i_min] / system.roche.fluid:.3f}")
    print(f"Peak tidal eigenvalue lambda_max: {np.max(diag.tidal_eigenvalue_max):.3f}")
    print(f"Final detached mantle (primary) : {100.0 * diag.detached_fraction_primary[-1]:.1f}%")
    print(f"Final detached mantle (second.) : {100.0 * diag.detached_fraction_secondary[-1]:.1f}%")
    print(f"Max relative energy drift       : {np.max(diag.rel_energy_drift):.3e}")
    print(f"Max relative ang. mom. drift    : {np.max(diag.rel_ang_mom_drift):.3e}")
    print(f"Convergence order (dt->dt/2->/4): {order:.2f}")
    print("\n--- Saved Outputs ---")
    print(f"  - {snap_path}")
    print(f"  - {roche_path}")
    print(f"  - {drift_path}")
    if gif_path is not None:
        print(f"  - {gif_path}")


if __name__ == "__main__":
    main()
