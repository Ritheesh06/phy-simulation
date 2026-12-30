# Multiverse-Incursion-Tidal-Catastrophe-Simulator

A scientifically defensible, symplectic **N-body gravitational simulation** modeling two planetary bodies entering a close encounter, crossing the **Roche limit**, undergoing **tidal disruption**, and forming a sweeping debris stream/ring while tracking conservation laws ($E$, $L_z$) and verifying second-order time-step convergence ($\Delta t \to \Delta t/2 \to \Delta t/4$).

> **Scientific Framing:** *"Multiverse Incursion"* is used strictly as the scenario hook/title. All equations, diagnostics, and claims are grounded in classical Newtonian orbital mechanics, Roche tidal-disruption theory, and symplectic Velocity-Verlet numerics. Relativistic spacetime metrics, full hydrodynamical shocks, and thermal vaporization are explicitly out of scope.

---

## Repository Structure

```text
Multiverse-Incursion-Tidal-Catastrophe-Simulator/
├── README.md
├── requirements.txt
├── src/
│   ├── __init__.py
│   ├── integrator.py          # Velocity-Verlet / Leapfrog N-body + Plummer softening
│   ├── incursion_setup.py     # Two-planet + rubble-mantle initial conditions & Roche limit
│   ├── diagnostics.py         # Total energy, angular momentum drift, tidal tensor & convergence
│   ├── plots.py               # Encounter snapshots, separation vs. Roche, drift & GIF export
│   └── run_simulation.py      # CLI entrypoint
├── outputs/
│   ├── encounter_snapshots.png
│   ├── separation_vs_roche.png
│   ├── conservation_drift.png
│   └── encounter_animation.gif
├── docs/
│   └── report_draft_notes.md
└── matlab/
    ├── compute_accelerations_3d.m  # Vectorized 3D softened Newtonian gravity
    ├── incursion_setup_3d.m        # 3D inclined worlds + Fibonacci rubble shells
    ├── integrate_verlet_3d.m       # 3D symplectic Velocity-Verlet integrator
    ├── diagnostics_3d.m            # E, 3D ||L|| drift, 3D tidal tensor & dt convergence
    ├── render_incursion_3d.m       # Cinematic 3D renderer (planets, halos, rift ring, MP4/GIF)
    ├── run_incursion_3d.m          # One-click MATLAB entrypoint
    └── outputs/
        ├── incursion_3d_hero.png
        ├── incursion_3d_snapshots.png
        ├── incursion_3d_diagnostics.png
        └── incursion_3d_cinematic.mp4
```

---

## Quick Start (MATLAB 3D Cinematic Simulation)

Tested on **MATLAB R2026a** (uses only base MATLAB graphics & `VideoWriter`, no extra toolboxes required).

```matlab
cd('path/to/Multiverse-Incursion-Tidal-Catastrophe-Simulator/matlab')
run_incursion_3d
```

Produces an *Avengers: Doomsday*-inspired 3D visualization (procedural Earth vs. molten Counter-Earth, emerald incursion marker ring, translucent 3D Roche sphere, and glowing detached ejecta streams) while preserving strict classical 3D Newtonian physics (`402` self-gravitating particles, `||ΔL||/||L₀|| ~ 4.3e-15`, bounded energy drift `~2.8e-4`).

---

## Quick Start (Python 2D Simulation)

```bash
python -m venv .venv
# Linux / macOS:
source .venv/bin/activate
# Windows PowerShell:
# .venv\Scripts\Activate.ps1

pip install -r requirements.txt
python src/run_simulation.py --mass-ratio 1.0 --steps 5000
```

### Optional CLI Flags

| Flag | Default | Description |
|------|---------|-------------|
| `--eccentricity` | `0.85` | Orbital eccentricity ($e < 1$ bound, $e = 1$ parabolic, $e > 1$ hyperbolic) |
| `--mass-ratio` | `1.0` | Secondary-to-primary mass ratio $q = M_2 / M_1$ |
| `--steps` | `5000` | Number of Velocity-Verlet integration steps |
| `--total-time` | `3.2` | Physical simulation duration when `--dt` is omitted |
| `--dt` | auto | Explicit fixed time step (`total_time / steps`) |
| `--periapsis` | `0.29` | Target closest-approach separation $r_p$ |
| `--n-primary` | `96` | Rubble-mantle particles around the primary core |
| `--n-secondary` | `128` | Rubble-mantle particles around the secondary core |
| `--softening` | `0.022` | Plummer gravitational softening length $\varepsilon$ |
| `--out-dir` | `outputs` | Output directory for figures and animation |
| `--no-gif` | off | Skip exporting `encounter_animation.gif` |
| `--convergence-steps` | `800` | Base step count for $\Delta t \to \Delta t/2 \to \Delta t/4$ convergence test |

### Example Parameter Sweeps

```bash
# Unequal-mass encounter (more asymmetric disruption and capture ring)
python src/run_simulation.py --mass-ratio 0.5 --eccentricity 0.90 --steps 5000

# Hyperbolic flyby incursion
python src/run_simulation.py --mass-ratio 1.0 --eccentricity 1.15 --steps 5000
```

---

## Coupled Physics & Mathematical Model

### 1. Softened Newtonian N-Body Dynamics (Velocity-Verlet)

$$\mathbf{a}_i = -G \sum_{j \neq i} \frac{m_j (\mathbf{r}_i - \mathbf{r}_j)}{\left(|\mathbf{r}_i - \mathbf{r}_j|^2 + \varepsilon^2\right)^{3/2}}$$

- **Plummer softening ($\varepsilon$)** regularizes close passes and suppresses artificial numerical singularities.
- **Velocity-Verlet (kick-drift-kick Leapfrog)** is time-reversible, symplectic, and second-order accurate $\mathcal{O}(\Delta t^2)$, preventing the secular energy blow-up characteristic of explicit Euler methods.
- All mantle particles interact via exact pairwise action-reaction forces ($\mathbf{F}_{ij} = -\mathbf{F}_{ji}$), preserving total angular momentum $L_z$ to near machine precision.

### 2. Roche Limit & Tidal Disruption Criterion

- **Rigid Roche limit:** $d_{R,\text{rigid}} \approx R_p \left(\frac{2\rho_p}{\rho_s}\right)^{1/3}$
- **Fluid / rubble-pile Roche limit:** $d_{R,\text{fluid}} \approx 2.44 R_p \left(\frac{\rho_p}{\rho_s}\right)^{1/3}$
- **Newtonian tidal tensor:**
  $$T_{ij} = \frac{GM}{(R^2 + \varepsilon^2)^{5/2}} \left(3 R_i R_j - (R^2 + \varepsilon^2)\delta_{ij}\right)$$
  with stretching eigenvalue $\lambda_{\max} \approx +2GM/d^3$.
- Mantle particles are flagged as **detached** when the differential tidal acceleration $a_{\text{tidal}} = 2GM_{\text{comp}}r/d^3$ exceeds the local self-gravity plus cohesive threshold $a_{\text{self}} = GM_{\text{parent}}/(r^2+\varepsilon^2) + a_{\text{coh}}$, or when radial excursion exceeds $1.35 R_{\text{mantle}}$.

### 3. Conservation & Convergence Verification

- Tracks total mechanical energy $E(t) = K(t) + U(t)$ and total orbital angular momentum $L_z(t)$ at every snapshot.
- Automatically runs a time-step refinement study ($\Delta t \to \Delta t/2 \to \Delta t/4$) and plots the empirical convergence slope alongside the theoretical $\mathcal{O}(\Delta t^2)$ reference line.

---

## Visual Showcase

### 3D MATLAB Cinematic Incursion (`matlab/outputs/`)

![3D Hero Frame — Multiverse Incursion Tidal Catastrophe](matlab/outputs/incursion_3d_hero.png)

![3D Encounter Evolution — 6-Stage Snapshots](matlab/outputs/incursion_3d_snapshots.png)

![3D Verification Dashboard — Roche Crossing, Tidal Tensor & Conservation Drift](matlab/outputs/incursion_3d_diagnostics.png)

> Full sweeping 3D H.264 animation: [`matlab/outputs/incursion_3d_cinematic.mp4`](matlab/outputs/incursion_3d_cinematic.mp4)

### 2D Python Encounter (`outputs/`)

![2D Animated Tidal Disruption](outputs/encounter_animation.gif)

---

## Visual Deliverables

| File | Description |
|------|-------------|
| `outputs/encounter_snapshots.png` | 2×3 multi-stage evolution from initial approach through Roche crossing and tidal-tail formation |
| `outputs/separation_vs_roche.png` | Core separation $d(t)$ vs. fluid/rigid Roche limits, tidal tensor $\lambda_{\max}(t)$, and detached mantle fraction |
| `outputs/conservation_drift.png` | Energy budget $K, U, E$, relative drift $|E-E_0|/|E_0|$ & $|L_z-L_{z,0}|/|L_{z,0}|$, and $\mathcal{O}(\Delta t^2)$ convergence |
| `outputs/encounter_animation.gif` | Animated sequence showing tidal stretching, bridge formation, and debris dispersal |

---

## Limitations

- Purely Newtonian gravity (no general-relativistic spacetime curvature or gravitational-wave emission).
- Collisionless rubble-mantle particles with Plummer softening (no smoothed-particle hydrodynamics, shock heating, phase changes, or vaporization).
- Planar 2D encounter geometry for clarity and rapid parameter sweeps (the pairwise integrator itself generalizes directly to 3D).

---

## Software & References

- **Python** (`>=3.10`), **NumPy** (`>=1.26`), **Matplotlib** (`>=3.8`), **Pillow** (`>=10.0`)
- Murray, C. D., & Dermott, S. F. (1999). *Solar System Dynamics*. Cambridge University Press.
- Hairer, E., Lubich, C., & Wanner, G. (2006). *Geometric Numerical Integration*. Springer.
- Roche, É. (1849). *La figure d'une masse fluide soumise à l'attraction d'un point éloigné*. Académie des sciences et lettres de Montpellier.
