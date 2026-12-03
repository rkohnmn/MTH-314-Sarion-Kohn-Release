# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 04)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Stage 04 Objective: Bifurcation Detection & Phase-Line Velocity Arrows

### Mathematical Condition & Numerical Refinement

Mathematically, a nonhyperbolic bifurcation point $(h^*, u^*)$ satisfies:

$$f(u^*, h^*) = 0 \qquad \text{and} \qquad \frac{\partial f}{\partial u}(u^*, h^*) = 0$$

accompanied by a genuine local qualitative change across $h^*$ (branch creation/annihilation or stability exchange). `locate_bifurcations()` implements three steps:

1. **Nelder–Mead Optimization (`optim()`):** Seeds from equilibrium-count jumps, branch minima of $|f_u|$, and branch $f_u$ sign changes to minimize dimensionless $G(u, h) = (f / f_{\text{scale}})^2 + (f_u / f_{u,\text{scale}})^2$.
2. **Residual & Physical Wall Checks (`snap_physical_wall()`):** Verifies $|f| \le 10^{-5} f_{\text{scale}}$ and $|f_u| \le 10^{-5} f_{u,\text{scale}}$, enforces physical domain limits (`domain_min`, `domain_max`) while recovering genuine boundary bifurcations verified directly on the wall, and deduplicates candidates within normalized distance `0.002`.
3. **Local Structural Confirmation (`probe_window()`):** Compares local equilibrium count and stability slightly below and above each candidate $h^*$ without crossing neighboring candidates, plotting confirmed points as `Bifurcation Point`.

### Phase-Line Flow Arrows

Across seven parameter slices, open intervals between consecutive equilibria (`gap >= 0.08 * u_span`) display vertical directional arrows representing $\operatorname{sign}(f(u, h))$ ($\uparrow$ for $du/dt > 0$, $\downarrow$ for $du/dt < 0$).

## Exported Stage Figure

- [`fig_stage04_cubic_bifurcations.png`](fig_stage04_cubic_bifurcations.png) — Cubic hysteresis (`du/dt = u - u^3 + h`) with confirmed folds `(-0.38, 0.58)` and `(0.38, -0.58)` and corridor phase-line arrows. Also computes the boundary transcritical example $hu - u^2$ under biological constraint `domain_min = 0` at $(0, 0)$.

## Required Packages & Usage

Requires `dplyr` and `ggplot2` (alongside Base R `stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 04

- Demonstrates single-model visualization on Cubic Hysteresis plus the biological boundary example prior to the multi-model Logan Section 1.3.2 comparison panel in Stage 05.
- Features narrower than `u_grid` / `h_grid` spacing or steep curves exceeding `max_u_jump` require higher `n_u` / `n_h`.
- Unseeded bifurcations or degenerate flat manifolds ($G \sim \Delta u^6$) rely on local Nelder–Mead seeding and finite confirmation probes.

*History Note:* Retrospectively reconstructed Stage 04 snapshot mapped from original commits `0261e7ff`, `23b08453`, and `20591508` (`2026-12-02` / `2026-12-07`).
