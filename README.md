# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 06)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Stage 06 Objective: 7th-Degree Nested Pitchfork Tree & Standalone Figure Exports

Extends the four Logan Section 1.3.2 benchmarks with a higher-degree multi-branching equation to test generality across stacked pitchfork splits:

$$\frac{du}{dt} = -u(u^2 - h)\big((u^2 - h)^2 - (h - 0.4)\big)$$

- **Primary split at $(0, 0)$:** $1 \to 3$ equilibria as $u^2 - h = 0$ opens into upper and lower branches while $u = 0$ loses stability.
- **Secondary splits at $(0.4, \pm \sqrt{0.4}) \approx (0.40, \pm 0.63246)$:** $3 \to 7$ equilibria without vertical connecting artifacts thanks to adjacent-step closest-pair tracking (`step_val - prev_step == 1`, `max_u_jump = 2.5 * diff(search_bounds) / sqrt(n_h)`).

![2x2 Bifurcation Diagram Comparison Panel](bifurcation_diagrams_mth314_panel.png)

## Included Models & Exported Figures

| Figure | Contents |
| :--- | :--- |
| [`bifurcation_diagrams_mth314_panel.png`](bifurcation_diagrams_mth314_panel.png) | 2×2 comparison panel of Logan Models 1–4 |
| [`fig1_cubic_hysteresis.png`](fig1_cubic_hysteresis.png) | Model 1: Cubic Hysteresis ($u - u^3 + h$) |
| [`fig2_supercritical_pitchfork.png`](fig2_supercritical_pitchfork.png) | Model 2: Supercritical Pitchfork ($hu - u^3$) |
| [`fig3_plant_herbivore_grazing.png`](fig3_plant_herbivore_grazing.png) | Model 3: Plant–Herbivore Grazing ($u(1 - u) - \frac{hu}{1 + 3u}$) |
| [`fig4_logistic_harvesting.png`](fig4_logistic_harvesting.png) | Model 4: Logistic Harvesting ($u(1 - u) - h$) |
| [`fig5_nested_pitchfork_tree.png`](fig5_nested_pitchfork_tree.png) | Model 5: Nested Pitchfork Tree (`1 -> 3 -> 7` equilibria) |

## Required Packages & Usage

Requires `dplyr`, `ggplot2`, and `patchwork` (alongside Base R `stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 06

- Finite grid spacing (`n_h`, `n_u`), chosen tolerance `zero_tol = 1e-14 * f_scale`, pole residual decay heuristic, and greedy non-continuation matching apply as documented for the solver.
- Degenerate pitchfork manifolds flatten $G(u, h) \sim \Delta u^6$, giving $\sim 10^{-4}$ precision in $u^*$ at pitchfork vertices versus $\sim 10^{-10}$–$10^{-9}$ at generic saddle-node folds.

*History Note:* Retrospectively reconstructed Stage 06 snapshot mapped from original commits `3e09cabc` and PR `#9` `3d67b6c4` (`2026-12-07`).
