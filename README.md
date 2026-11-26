# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 03a)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94, Def. 1.19)

---

## Stage 03a Objective: Stability Classification, Branch Tracking & Base-R Diagram

This stage builds the first full branch-plotting pipeline using Base R graphics (`plot()`, `lines()`, `legend()`, `png()`):

1. **Linearized & Phase-Line Stability (`classify_stability()`):**
   - Outside `deriv_tol = 1e-6 * df_scale`: $f'(u^*) < 0 \implies \text{Stable}$ (solid `#1B4F72`), $f'(u^*) > 0 \implies \text{Unstable}$ (dashed `#B03A2E`).
   - When linearization is inconclusive ($|f'(u^*)| \le \text{deriv\_tol}$), tests the nonlinear sign of $f$ immediately below and above $u^*$ without crossing adjacent equilibria or explicit **physical** boundaries (`domain_min`, `domain_max`). Plotting bounds `u_range` alone do not confer one-sided stability, and unresolved equilibria remain labeled `"Inconclusive"` (dotted `#7D6608`).
2. **Closest-Pair Branch Tracking (`track_branches()`):** Groups equilibria across strictly adjacent parameter steps (`h_step` gap of `1`) within `max_u_jump` and identical stability class so simultaneous branches do not join vertically.

## Mathematical Examples & Exported Figure

- **Cubic Hysteresis (`du/dt = u - u^3 + h`):** Plotted in [`fig_stage03_cubic_branches.png`](fig_stage03_cubic_branches.png) with stable outer branches and an unstable middle branch.
- **Nonhyperbolic & Domain Examples:** Demonstrates nonlinear stability at the pitchfork origin $(0, 0)$ of $hu - u^3$ (`Stable`) and compares $\frac{du}{dt} = -u^2$ on $\mathbb{R}$ (`Unstable`) vs. physical domain $u \ge 0$ (`Stable`).

## Required Packages & Usage

Base R only (`stats`, `graphics`, `grDevices`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 03a

- Uses Base R graphics prior to the `dplyr` and `ggplot2` upgrade.
- Greedy branch matching assumes equilibrium steps stay below `max_u_jump = 2.5 * diff(search_bounds) / sqrt(n_h)`.
- Does not yet locate/confirm exact bifurcation points (`optim()`) or plot phase-line flow arrows.

*History Note:* Retrospectively reconstructed Stage 03a snapshot mapped from original commit `adbc08a4` (`2026-11-26`).
