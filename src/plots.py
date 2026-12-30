"""Publication-grade static figures and animation for the tidal catastrophe."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Circle

from .diagnostics import DiagnosticsSeries
from .incursion_setup import RocheLimits


# High-contrast astrophysics palette
_SPACE_BG = "#080c16"
_PANEL_BG = "#0d1321"
_PRIMARY_CORE = "#e0f2fe"
_PRIMARY_MANTLE = "#38bdf8"
_SECONDARY_CORE = "#fef3c7"
_SECONDARY_MANTLE = "#fb923c"
_ROCHE_FLUID = "#f43f5e"
_ROCHE_RIGID = "#a78bfa"


def plot_encounter_snapshots(
    times: np.ndarray,
    pos_history: np.ndarray,
    labels: np.ndarray,
    roche: RocheLimits,
    separation: np.ndarray,
    out_path: Path,
    mass_ratio: float,
    eccentricity: float,
) -> Path:
    """Save a 2x3 panel figure tracking approach, Roche crossing, and debris tails."""
    n_snap = len(times)
    i_peri = int(np.argmin(separation))
    # Select 6 dramatic, evenly meaningful frames spanning the whole encounter.
    indices = [
        0,
        max(1, int(i_peri * 0.65)),
        i_peri,
        min(n_snap - 1, int(i_peri + (n_snap - 1 - i_peri) * 0.25)),
        min(n_snap - 1, int(i_peri + (n_snap - 1 - i_peri) * 0.60)),
        n_snap - 1,
    ]
    stage_titles = [
        "1. Initial Approach",
        "2. Entering Fluid Roche Limit",
        "3. Periapsis / Peak Tidal Shear",
        "4. Tidal Bridge & Detachment",
        "5. Debris Stream Elongation",
        "6. Late-Stage Tails / Ring Arc",
    ]

    # Consistent view box centered on the barycenter (0, 0).
    all_xy = pos_history[indices].reshape(-1, 2)
    q98 = float(np.percentile(np.abs(all_xy), 98.5))
    lim = max(1.15, min(2.35, q98 * 1.18))

    fig, axes = plt.subplots(2, 3, figsize=(15, 10), facecolor=_SPACE_BG)
    fig.subplots_adjust(wspace=0.08, hspace=0.22, top=0.88, bottom=0.06, left=0.04, right=0.96)

    mask_m1 = labels == 2
    mask_m2 = labels == 3

    for ax, idx, title in zip(axes.flat, indices, stage_titles):
        ax.set_facecolor(_PANEL_BG)
        pos = pos_history[idx]
        d_now = separation[idx]

        # Fluid Roche circle around the primary core
        roche_circle = Circle(
            (pos[0, 0], pos[0, 1]),
            roche.fluid,
            fill=False,
            linestyle="--",
            linewidth=1.1,
            edgecolor=_ROCHE_FLUID,
            alpha=0.55,
            zorder=1,
        )
        ax.add_patch(roche_circle)

        # Mantle debris
        if np.any(mask_m1):
            ax.scatter(
                pos[mask_m1, 0],
                pos[mask_m1, 1],
                s=11,
                c=_PRIMARY_MANTLE,
                alpha=0.78,
                edgecolors="none",
                zorder=2,
            )
        if np.any(mask_m2):
            ax.scatter(
                pos[mask_m2, 0],
                pos[mask_m2, 1],
                s=11,
                c=_SECONDARY_MANTLE,
                alpha=0.78,
                edgecolors="none",
                zorder=2,
            )

        # Planetary cores
        ax.scatter(
            pos[0, 0], pos[0, 1], s=110, c=_PRIMARY_CORE,
            edgecolors=_PRIMARY_MANTLE, linewidths=1.8, zorder=4,
        )
        ax.scatter(
            pos[1, 0], pos[1, 1], s=95, c=_SECONDARY_CORE,
            edgecolors=_SECONDARY_MANTLE, linewidths=1.8, zorder=4,
        )

        # Subtle trajectory trails up to current snapshot
        ax.plot(
            pos_history[: idx + 1, 0, 0],
            pos_history[: idx + 1, 0, 1],
            color=_PRIMARY_MANTLE,
            alpha=0.25,
            linewidth=0.9,
            zorder=1,
        )
        ax.plot(
            pos_history[: idx + 1, 1, 0],
            pos_history[: idx + 1, 1, 1],
            color=_SECONDARY_MANTLE,
            alpha=0.25,
            linewidth=0.9,
            zorder=1,
        )

        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_edgecolor("#1e293b")
            spine.set_linewidth(1.0)

        badge = "INSIDE ROCHE" if d_now < roche.fluid else "OUTSIDE ROCHE"
        badge_color = _ROCHE_FLUID if d_now < roche.fluid else "#64748b"
        ax.set_title(title, color="#f1f5f9", fontsize=11, fontweight="bold", pad=7)
        ax.text(
            0.03,
            0.04,
            f"t = {times[idx]:.2f}   d = {d_now:.3f}   [{badge}]",
            transform=ax.transAxes,
            fontsize=8.2,
            color="#e2e8f0",
            family="monospace",
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#020617", edgecolor=badge_color, alpha=0.8),
        )

    fig.suptitle(
        "Multiverse-Incursion Tidal Catastrophe Simulator — Encounter Evolution",
        color="#f8fafc",
        fontsize=16,
        fontweight="bold",
        y=0.96,
    )
    fig.text(
        0.5,
        0.92,
        f"q = M₂/M₁ = {mass_ratio:.2f}   |   e = {eccentricity:.2f}   |   "
        f"d_R (fluid) = {roche.fluid:.3f}   |   d_R (rigid) = {roche.rigid:.3f}   |   "
        "Dashed crimson ring: fluid Roche limit around Primary",
        ha="center",
        color="#94a3b8",
        fontsize=10.5,
    )

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180, facecolor=_SPACE_BG)
    plt.close(fig)
    return out_path


def plot_separation_vs_roche(
    diag: DiagnosticsSeries,
    roche: RocheLimits,
    out_path: Path,
) -> Path:
    """Plot core separation vs. Roche limits, tidal eigenvalue, and detachment."""
    plt.style.use("default")
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(10.5, 7.6), sharex=True, gridspec_kw={"height_ratios": [1.25, 1.0]}
    )
    fig.patch.set_facecolor("white")

    t = diag.times
    d = diag.separation

    # Top panel: separation vs Roche limits
    ax1.plot(t, d, color="#0f172a", linewidth=2.2, label="Core-to-core separation d(t)")
    ax1.axhline(
        roche.fluid,
        color="#e11d48",
        linestyle="--",
        linewidth=1.8,
        label=f"Fluid / rubble Roche limit d_R = {roche.fluid:.3f}",
    )
    ax1.axhline(
        roche.rigid,
        color="#7c3aed",
        linestyle=":",
        linewidth=1.8,
        label=f"Rigid Roche limit d_R = {roche.rigid:.3f}",
    )
    ax1.fill_between(
        t,
        0.0,
        roche.fluid,
        where=d <= roche.fluid,
        color="#fecdd3",
        alpha=0.55,
        label="Roche-crossing regime (d ≤ d_R,fluid)",
    )

    i_min = int(np.argmin(d))
    ax1.scatter([t[i_min]], [d[i_min]], color="#e11d48", s=55, zorder=5)
    ax1.annotate(
        f"Periapsis\nd_min = {d[i_min]:.3f} at t = {t[i_min]:.2f}",
        xy=(t[i_min], d[i_min]),
        xytext=(t[i_min] + 0.12 * (t[-1] - t[0]), d[i_min] + 0.18),
        arrowprops=dict(arrowstyle="->", color="#475569", lw=1.2),
        fontsize=9.2,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff1f2", edgecolor="#fb7185"),
    )

    ax1.set_ylabel("Separation d (sim. units)", fontsize=11, fontweight="bold")
    ax1.set_ylim(0.0, max(float(np.max(d)) * 1.12, roche.fluid * 1.6))
    ax1.set_title(
        "Orbital Separation, Roche Limit Crossing & Tidal Disruption Metrics",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )
    ax1.grid(True, linestyle="--", alpha=0.35)
    ax1.legend(loc="upper left", fontsize=9.2, framealpha=0.95)

    # Bottom panel: tidal tensor max eigenvalue & detached mantle fraction
    l_eig = ax2.plot(
        t,
        diag.tidal_eigenvalue_max,
        color="#0284c7",
        linewidth=2.0,
        label="Max tidal tensor eigenvalue λ_max(t) ≈ 2GM/d³",
    )
    ax2.set_xlabel("Simulation Time t (dimensionless units)", fontsize=11, fontweight="bold")
    ax2.set_ylabel("Tidal Tensor λ_max", fontsize=11, fontweight="bold", color="#0284c7")
    ax2.tick_params(axis="y", labelcolor="#0284c7")
    ax2.grid(True, linestyle="--", alpha=0.35)

    ax2_r = ax2.twinx()
    l_d1 = ax2_r.plot(
        t,
        100.0 * diag.detached_fraction_primary,
        color="#0891b2",
        linestyle="--",
        linewidth=1.7,
        label="Primary mantle detached (%)",
    )
    l_d2 = ax2_r.plot(
        t,
        100.0 * diag.detached_fraction_secondary,
        color="#ea580c",
        linestyle="-.",
        linewidth=1.9,
        label="Secondary mantle detached (%)",
    )
    ax2_r.set_ylabel("Detached Mantle Fraction (%)", fontsize=11, fontweight="bold", color="#ea580c")
    ax2_r.set_ylim(-3, 105)
    ax2_r.tick_params(axis="y", labelcolor="#ea580c")

    lines = l_eig + l_d1 + l_d2
    ax2.legend(lines, [ln.get_label() for ln in lines], loc="center right", fontsize=8.8, framealpha=0.95)

    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def plot_conservation_drift(
    diag: DiagnosticsSeries,
    convergence: dict[str, list[float]],
    out_path: Path,
) -> Path:
    """Plot energy budget, relative E/L drift, and O(dt^2) convergence check."""
    plt.style.use("default")
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9))
    fig.patch.set_facecolor("white")

    t = diag.times

    # Panel 1: Mechanical Energy Components
    ax = axes[0]
    ax.plot(t, diag.kinetic, color="#ef4444", linewidth=1.7, label="Kinetic K(t)")
    ax.plot(t, diag.potential, color="#2563eb", linewidth=1.7, label="Potential U(t)")
    ax.plot(t, diag.total_energy, color="#0f172a", linewidth=2.1, linestyle="--", label="Total E(t) = K + U")
    ax.set_title("Mechanical Energy Budget", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("Time t")
    ax.set_ylabel("Energy (sim. units)")
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(fontsize=8.8, loc="best")

    # Panel 2: Relative Conservation Drift (log scale)
    ax = axes[1]
    e_drift = np.maximum(diag.rel_energy_drift, 1e-16)
    l_drift = np.maximum(diag.rel_ang_mom_drift, 1e-16)
    ax.semilogy(t, e_drift, color="#dc2626", linewidth=1.8, label="|E(t) − E₀| / |E₀|")
    ax.semilogy(t, l_drift, color="#059669", linewidth=1.8, label="|L_z(t) − L_z,0| / |L_z,0|")
    ax.set_title("Symplectic Conservation Drift", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("Time t")
    ax.set_ylabel("Relative Drift (log scale)")
    ax.grid(True, which="both", linestyle="--", alpha=0.32)
    ax.legend(fontsize=8.8, loc="best")

    # Panel 3: Time-step refinement convergence
    ax = axes[2]
    dts = np.array(convergence["dt"], dtype=np.float64)
    errs = np.array(convergence["max_rel_energy_error"], dtype=np.float64)
    ax.loglog(dts, errs, "o-", color="#7c3aed", linewidth=2.1, markersize=7, label="Measured max |ΔE/E₀|")

    # Theoretical O(dt^2) reference slope anchored at coarsest dt
    ref = errs[0] * (dts / dts[0]) ** 2
    ax.loglog(dts, ref, "--", color="#64748b", linewidth=1.6, label="Reference slope O(Δt²)")

    if len(dts) >= 2 and errs[0] > 0 and errs[-1] > 0:
        slope = float(np.polyfit(np.log(dts), np.log(errs), 1)[0])
        ax.text(
            0.06,
            0.84,
            f"Empirical order ≈ {slope:.2f}",
            transform=ax.transAxes,
            fontsize=9.5,
            fontweight="bold",
            color="#5b21b6",
            bbox=dict(boxstyle="round,pad=0.28", facecolor="#f5f3ff", edgecolor="#c4b5fd"),
        )

    ax.set_title("Time-Step Refinement (dt → dt/2 → dt/4)", fontsize=11.5, fontweight="bold")
    ax.set_xlabel("Time step Δt (log scale)")
    ax.set_ylabel("Max Relative Energy Error (log scale)")
    ax.grid(True, which="both", linestyle="--", alpha=0.32)
    ax.legend(fontsize=8.8, loc="lower right")

    fig.suptitle(
        "Velocity-Verlet Verification: Conservation Laws & Second-Order Convergence",
        fontsize=13.5,
        fontweight="bold",
        y=0.99,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=180)
    plt.close(fig)
    return out_path


def save_encounter_animation(
    times: np.ndarray,
    pos_history: np.ndarray,
    labels: np.ndarray,
    roche: RocheLimits,
    separation: np.ndarray,
    out_path: Path,
    max_frames: int = 90,
    fps: int = 18,
) -> Path:
    """Export an animated GIF showing tidal stretching, Roche crossing, and tails."""
    n_snap = len(times)
    frame_idx = np.linspace(0, n_snap - 1, min(max_frames, n_snap)).astype(int)
    mask_m1 = labels == 2
    mask_m2 = labels == 3

    all_xy = pos_history[frame_idx].reshape(-1, 2)
    lim = max(1.15, min(2.35, float(np.percentile(np.abs(all_xy), 98.5)) * 1.18))

    fig, ax = plt.subplots(figsize=(7.2, 7.2), facecolor=_SPACE_BG)
    ax.set_facecolor(_PANEL_BG)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_edgecolor("#1e293b")

    roche_circle = Circle(
        (pos_history[0, 0, 0], pos_history[0, 0, 1]),
        roche.fluid,
        fill=False,
        linestyle="--",
        linewidth=1.2,
        edgecolor=_ROCHE_FLUID,
        alpha=0.55,
    )
    ax.add_patch(roche_circle)

    sc_m1 = ax.scatter([], [], s=14, c=_PRIMARY_MANTLE, alpha=0.82, edgecolors="none")
    sc_m2 = ax.scatter([], [], s=14, c=_SECONDARY_MANTLE, alpha=0.82, edgecolors="none")
    sc_c1 = ax.scatter([], [], s=125, c=_PRIMARY_CORE, edgecolors=_PRIMARY_MANTLE, linewidths=2.0, zorder=5)
    sc_c2 = ax.scatter([], [], s=110, c=_SECONDARY_CORE, edgecolors=_SECONDARY_MANTLE, linewidths=2.0, zorder=5)
    trail1, = ax.plot([], [], color=_PRIMARY_MANTLE, alpha=0.28, linewidth=1.0)
    trail2, = ax.plot([], [], color=_SECONDARY_MANTLE, alpha=0.28, linewidth=1.0)

    hud = ax.text(
        0.03,
        0.95,
        "",
        transform=ax.transAxes,
        va="top",
        color="#f1f5f9",
        fontsize=9.5,
        family="monospace",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#020617", edgecolor="#334155", alpha=0.85),
    )
    ax.set_title(
        "Multiverse-Incursion Tidal Catastrophe",
        color="#f8fafc",
        fontsize=13,
        fontweight="bold",
        pad=10,
    )

    def _update(k: int):
        idx = frame_idx[k]
        pos = pos_history[idx]
        roche_circle.center = (float(pos[0, 0]), float(pos[0, 1]))
        if np.any(mask_m1):
            sc_m1.set_offsets(pos[mask_m1])
        if np.any(mask_m2):
            sc_m2.set_offsets(pos[mask_m2])
        sc_c1.set_offsets(pos[0:1])
        sc_c2.set_offsets(pos[1:2])
        trail1.set_data(pos_history[: idx + 1, 0, 0], pos_history[: idx + 1, 0, 1])
        trail2.set_data(pos_history[: idx + 1, 1, 0], pos_history[: idx + 1, 1, 1])
        d_now = separation[idx]
        state = "ROCHE CROSSING" if d_now < roche.fluid else "ORBITAL PASS"
        hud.set_text(f"t = {times[idx]:5.2f} | d = {d_now:.3f} | d_R = {roche.fluid:.3f}\n{state}")
        return sc_m1, sc_m2, sc_c1, sc_c2, trail1, trail2, roche_circle, hud

    anim = FuncAnimation(fig, _update, frames=len(frame_idx), interval=1000 / fps, blit=False)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    anim.save(out_path, writer=PillowWriter(fps=fps), savefig_kwargs={"facecolor": _SPACE_BG})
    plt.close(fig)
    return out_path
