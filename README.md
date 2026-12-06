# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 05)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Stage 05 Objective: Four Logan Section 1.3.2 Textbook Models & 2×2 Panel

Adds `patchwork` and `run_demo()` to solve all four benchmark 1D autonomous ODEs from Section 1.3.2 of Logan (2013) and compose them into a combined 2×2 comparison figure (`bifurcation_diagrams_mth314_panel.png`):

| Model | ODE $du/dt = f(u, h)$ | Textbook Reference | Analytical Structure & Bifurcations |
| :--- | :--- | :--- | :--- |
| **Model 1: Cubic Hysteresis** | $u - u^3 + h$ | Ex. 14 ($r = 1$, p. 93; Ex. 6 flips sign) | Bistable outer branches; saddle-node folds at $(\mp \frac{2}{3\sqrt{3}}, \pm\frac{1}{\sqrt{3}}) \approx (\mp 0.38490, \pm 0.57735)$ |
| **Model 2: Supercritical Pitchfork** | $h u - u^3$ | Ex. 8b (p. 92) | Symmetry breaking at $(0, 0)$ into $u^* = \pm\sqrt{h}$; $(0, 0)$ stable by nonlinear $-u^3$ flow |
| **Model 3: Plant–Herbivore Grazing** | $u(1 - u) - \frac{hu}{1 + 3u}$ | Ex. 1.25 ($c = 3$, pp. 83–85) | Transcritical exchange at $(1, 0)$ and fold at $(\frac{4}{3}, \frac{1}{3})$; $u < 0$ is mathematical extension |
| **Model 4: Logistic Harvesting** | $u(1 - u) - h$ | Ex. 1.24 (pp. 81–83) | $u^* = \frac{1 \pm \sqrt{1 - 4h}}{2}$; fold at $(0.25, 0.50)$; collapse for $h > 0.25$ |

![2x2 Bifurcation Diagram Comparison Panel](bifurcation_diagrams_mth314_panel.png)

## Required Packages & Usage

Requires `dplyr`, `ggplot2`, and `patchwork` (alongside Base R `stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 05

- Covers the four Logan textbook examples and exports `bifurcation_diagrams_mth314_panel.png` prior to the 7th-degree nested pitchfork extension and standalone `fig1`–`fig5` exports in Stage 06.
- Subject to finite-grid resolution (`n_h`, `n_u`), empirical tolerance `zero_tol = 1e-14 * f_scale`, greedy branch jump bounds, and slower convergence along degenerate pitchfork manifolds ($u^*$ error $\sim 2 \times 10^{-4}$–$4 \times 10^{-4}$).

*History Note:* Retrospectively reconstructed Stage 05 snapshot mapped from original commits `2b48d946`, `7100a558`, `5bb33c1c`, PR merge `370106e1`, and `24e952a4` (`2026-12-06` / `2026-12-07`).
