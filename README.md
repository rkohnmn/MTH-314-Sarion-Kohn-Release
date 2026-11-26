# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 03b)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94, Def. 1.19)

---

## Stage 03b Objective: `dplyr` + `ggplot2` Visualization Upgrade

Preserving the symbolic derivative solver, nonlinear phase-line stability classification (`"Inconclusive"` preserved), physical domain separation (`domain_min`, `domain_max`), and closest-pair `track_branches()` algorithm from Stage 03a, this stage transitions data wrangling and plotting to `dplyr` and `ggplot2`:

- **`dplyr` Branch Wrangling:** Combines slice tables with `bind_rows()`, sorts curves with `arrange()`, defines explicit 3-level stability factors (`c("Stable", "Unstable", "Inconclusive")`), and separates continuous lines from isolated points via `count()` and `filter()`.
- **Layered `ggplot2` Rendering:** Plots solid (`#1B4F72`), dashed (`#B03A2E`), and dotted (`#7D6608`) branches with `geom_line()`, `theme_minimal()`, and an inside corner legend, returning the `ggplot` object cleanly in `bifurcation_diagram()`.

## Exported Stage Figure

- [`fig_stage03_cubic_branches.png`](fig_stage03_cubic_branches.png) — Cubic hysteresis (`du/dt = u - u^3 + h`) rendered with `ggplot2`.

## Required Packages & Usage

Requires `dplyr` and `ggplot2` (alongside Base R `stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 03b

- Does not yet automate bifurcation coordinate refinement (`locate_bifurcations()` with `optim()`) or overlay phase-line velocity arrows.
- Shares the finite-grid resolution and non-continuation branch matching limits of Stage 03a.

*History Note:* Retrospectively reconstructed Stage 03b snapshot mapped from original commits `71f33aff`, `cd77238b`, and `5a1e632b` (`2026-11-26` / `2026-12-07`).
