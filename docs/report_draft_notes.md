# Multiverse-Incursion-Tidal-Catastrophe-Simulator

**Competition:** Physics Simulation Online Hackathon (Unstop Drive Report + GitHub Repository)  
**Scenario Framing:** Classical N-Body Tidal Disruption & Roche-Limit Crossing

---

## 1. Exact Title

**Multiverse-Incursion-Tidal-Catastrophe-Simulator**

---

## 2. Team Name, Members & Contributions

> *Replace placeholders below before exporting to PDF.*

- **Team Name:** `[Insert Team Name]`
- **Member 1 (`[Name]`):** Gravitational integrator (`src/integrator.py`), Plummer softening, and Velocity-Verlet verification.
- **Member 2 (`[Name]`):** Orbital & rubble-mantle initial conditions (`src/incursion_setup.py`), Roche-limit model, and parameter sweeps.
- **Member 3 (`[Name]`):** Diagnostics (`src/diagnostics.py`), tidal tensor analysis, visualization & animation (`src/plots.py`), and report assembly.

---

## 3. Physical Phenomenon Description

When two self-gravitating planetary bodies enter a close gravitational encounter (here framed narratively as a *"Multiverse Incursion"*), the gravitational acceleration exerted by the companion varies strongly across the diameter of each body. As the core-to-core separation $d(t)$ plunges below the **fluid/rubble Roche limit**, this differential tidal pull overwhelms the body's self-gravity and modest cohesive strength.

The encounter unfolds in three distinct stages:

1. **Keplerian Approach:** Two differentiated bodies (dense cores surrounded by concentric, self-gravitating rubble mantles) approach along a high-eccentricity trajectory ($e = 0.85$) toward periapsis.
2. **Roche-Limit Crossing & Peak Tidal Shear:** At $t \approx 0.48$, the separation reaches $d_{\min} = 0.2842$, deep inside the fluid Roche limit ($d_{R,\text{fluid}} = 0.4509$, i.e. $d_{\min} / d_{R,\text{fluid}} = 0.630$) while remaining outside the rigid limit ($d_{R,\text{rigid}} = 0.2328$). The maximum stretching eigenvalue of the Newtonian tidal tensor spikes sharply to $\lambda_{\max} = 85.60$.
3. **Detachment & Debris Tail Formation:** Outer rubble-mantle particles detach from their parent potential wells when tidal tension exceeds local self-gravity plus cohesion. As the cores recede, detached debris stretches into asymmetric tidal streams and dispersed orbital arcs.

---

## 4. Mathematical Model & Equations

### 4.1 Softened Newtonian N-Body Equations

Every particle $i \in \{1, \dots, N\}$ (both planetary cores and rubble-mantle particles) interacts via pairwise softened Newtonian gravity:

$$\mathbf{a}_i = -G \sum_{j \neq i} \frac{m_j \left(\mathbf{r}_i - \mathbf{r}_j\right)}{\left(\left|\mathbf{r}_i - \mathbf{r}_j\right|^2 + \varepsilon^2\right)^{3/2}}$$

- **Softening length ($\varepsilon = 0.022$):** Plummer softening prevents force divergence during tight particle passes while preserving long-range Newtonian behavior ($r \gg \varepsilon$).
- **Exact action-reaction symmetry:** Because $\mathbf{F}_{ij} = -\mathbf{F}_{ji}$ holds across all pairs, total linear and angular momentum are conserved analytically.

### 4.2 Symplectic Time Integration (Velocity-Verlet / Leapfrog)

The system is advanced using the kick-drift-kick Velocity-Verlet scheme:

$$\mathbf{v}_{n+1/2} = \mathbf{v}_n + \frac{1}{2}\mathbf{a}_n\,\Delta t$$
$$\mathbf{r}_{n+1} = \mathbf{r}_n + \mathbf{v}_{n+1/2}\,\Delta t$$
$$\mathbf{a}_{n+1} = \mathbf{a}(\mathbf{r}_{n+1})$$
$$\mathbf{v}_{n+1} = \mathbf{v}_{n+1/2} + \frac{1}{2}\mathbf{a}_{n+1}\,\Delta t$$

Velocity-Verlet is time-reversible, symplectic (preserves phase-space volume), and second-order accurate $\mathcal{O}(\Delta t^2)$, avoiding the secular energy growth seen in explicit Euler integration.

### 4.3 Roche Limits & Tidal Disruption Criterion

- **Rigid Roche limit:**
  $$d_{R,\text{rigid}} \approx R_p \left(\frac{2\rho_p}{\rho_s}\right)^{1/3}$$
- **Fluid / rubble-pile Roche limit:**
  $$d_{R,\text{fluid}} \approx 2.44\,R_p \left(\frac{\rho_p}{\rho_s}\right)^{1/3}$$
- **Newtonian tidal tensor** at relative vector $\mathbf{R} = \mathbf{r}_2 - \mathbf{r}_1$:
  $$T_{ij} = \frac{G M}{\left(R^2 + \varepsilon^2\right)^{5/2}}\left(3 R_i R_j - (R^2 + \varepsilon^2)\delta_{ij}\right)$$
  with peak stretching eigenvalue $\lambda_{\max} \approx +2GM/d^3$.
- **Detachment condition:** A mantle particle at local radius $r$ from its parent core is flagged as detached when:
  $$a_{\text{tidal}} = \frac{2 G M_{\text{comp}} r}{d^3} > \frac{G M_{\text{parent}}}{r^2 + \varepsilon^2} + a_{\text{coh}}$$
  or when its radial excursion exceeds $1.35\,R_{\text{mantle}}$.

### 4.4 Conservation Laws

$$E(t) = K(t) + U(t) = \frac{1}{2}\sum_i m_i |\mathbf{v}_i|^2 - G \sum_{i < j} \frac{m_i m_j}{\sqrt{|\mathbf{r}_i - \mathbf{r}_j|^2 + \varepsilon^2}}$$
$$L_z(t) = \sum_i m_i (x_i v_{y,i} - y_i v_{x,i})$$

---

## 5. Methodology, Conservation Drift & Time-Step Convergence

### 5.1 Baseline Simulation Setup

Reproducible via:

```bash
python src/run_simulation.py --mass-ratio 1.0 --steps 5000
```

| Parameter | Value | Description |
|-----------|-------|-------------|
| `mass_ratio` ($q = M_2/M_1$) | `1.00` | Equal-mass planetary cores (secondary mantle slightly lower bulk density) |
| `eccentricity` ($e$) | `0.85` | Bound high-eccentricity close encounter |
| `periapsis` ($r_p$) | `0.290` | Target closest approach inside fluid Roche limit |
| `N` (total bodies) | `226` | 2 cores + 96 primary mantle + 128 secondary mantle particles |
| `softening` ($\varepsilon$) | `0.022` | Plummer gravitational softening |
| `steps` / `dt` / `T` | `5000` / `0.000640` / `3.200` | Fixed Velocity-Verlet integration window |

### 5.2 Quantitative Verification Results

| Metric | Measured Value | Interpretation |
|--------|----------------|----------------|
| Fluid Roche limit $d_{R,\text{fluid}}$ | `0.4509` | Disruption threshold for rubble/fluid bodies |
| Rigid Roche limit $d_{R,\text{rigid}}$ | `0.2328` | Disruption threshold for cohesive rigid bodies |
| Minimum separation $d_{\min}$ | `0.2842` (at `t = 0.480`) | $d_{\min}/d_{R,\text{fluid}} = 0.630$ (deep Roche crossing) |
| Peak tidal tensor $\lambda_{\max}$ | `85.600` | Sharp tidal shear impulse at periapsis |
| Final detached mantle (Primary) | `14.6%` | Outer shell stripped by companion |
| Final detached mantle (Secondary) | `28.9%` | Stronger disruption due to lower bulk density |
| Max relative energy drift $\|E-E_0\|/\|E_0\|$ | `5.955e-04` | Bounded symplectic oscillation (no secular blow-up) |
| Max relative angular momentum drift | `6.042e-15` | IEEE-754 double-precision conservation |
| $\Delta t$-refinement convergence order | `2.30` | Confirms $\mathcal{O}(\Delta t^2)$ Velocity-Verlet scaling |

---

## 6. Results & Visual Outputs

1. **Multi-Stage Encounter Evolution:** `../outputs/encounter_snapshots.png`  
   Displays six snapshots spanning initial approach, fluid Roche-limit entry, peak tidal shear at periapsis (`d = 0.284 < 0.451`), bridge/detachment, stream elongation, and late-stage debris tails.
2. **Separation vs. Roche Limits & Tidal Metrics:** `../outputs/separation_vs_roche.png`  
   Shows $d(t)$ crossing beneath $d_{R,\text{fluid}}$ (shaded crimson regime) synchronized with the $\lambda_{\max}(t)$ spike (`85.60`) and the rapid rise in detached mantle fractions (`14.6%` primary, `28.9%` secondary).
3. **Conservation Drift & Convergence Verification:** `../outputs/conservation_drift.png`  
   Demonstrates the flat total energy line $E(t) = K(t) + U(t)$, bounded energy drift ($\sim 10^{-4}$), machine-precision angular momentum conservation ($\sim 10^{-15}$), and log-log $\Delta t \to \Delta t/2 \to \Delta t/4$ convergence slope (`2.30`) matching $\mathcal{O}(\Delta t^2)$.
4. **Animation:** `../outputs/encounter_animation.gif`  
   Provides an animated visual summary of tidal stretching, Roche crossing, and debris dispersal.

---

## 7. Scientific Honesty, Limitations & Judging Defense

- **Narrative vs. Physics:** *"Multiverse Incursion"* is strictly the scenario hook/title. Every equation and claim is grounded in classical Newtonian gravitation, Roche tidal disruption, and geometric (symplectic) numerical integration.
- **Explicit Out-of-Scope Physics:**
  - General-relativistic spacetime metrics, tidal corrections beyond Newtonian order, and gravitational radiation are not modeled.
  - Full hydrodynamical shocks (SPH/Eulerian grids), thermal vaporization, radiative cooling, and equation-of-state phase transitions are excluded.
  - The baseline encounter is 2D planar for visual clarity and rapid sweeps (though the pairwise integrator supports 3D coordinates without architectural changes).

---

## 8. Software, Libraries, Versions & Official References

### Software Stack (Tested Environment)

- **Python:** `3.15.2` (compatible with Python `>=3.10`)
- **NumPy:** `2.5.4` — <https://numpy.org/doc/>
- **Matplotlib:** `3.11.2` — <https://matplotlib.org/stable/>
- **Pillow:** `13.0.0` — <https://pillow.readthedocs.io/>

### Scientific References

1. Roche, É. (1849). *La figure d'une masse fluide soumise à l'attraction d'un point éloigné.* Académie des sciences et lettres de Montpellier.
2. Murray, C. D., & Dermott, S. F. (1999). *Solar System Dynamics.* Cambridge University Press.
3. Hairer, E., Lubich, C., & Wanner, G. (2006). *Geometric Numerical Integration: Structure-Preserving Algorithms for Ordinary Differential Equations* (2nd ed.). Springer.
4. Aarseth, S. J. (2003). *Gravitational N-Body Simulations.* Cambridge University Press.
