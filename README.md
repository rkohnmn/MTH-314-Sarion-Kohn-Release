# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 01)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, Example 1.24, pp. 81–83)

---

## Stage 01 Objective & Mathematical Setup

This initial prototype investigates numerical equilibrium finding for a first-order autonomous ODE:

$$\frac{du}{dt} = f(u, h) = u(1 - u) - h$$

where $u(t)$ is the scaled population state and $h$ is the constant harvesting parameter. Equilibria $u^*$ satisfy $f(u^*, h) = 0$, giving $u^* = \frac{1 \pm \sqrt{1 - 4h}}{2}$ for $h \le 0.25$ and no equilibria for $h > 0.25$.

## Current Numerical Approach & Findings

- Uses Base R only (`f_harvest()`, `df_harvest()`, `seq()`, `uniroot()`).
- Checks the analytical saddle-node fold point at $(h^*, u^*) = (0.25, 0.50)$ where $f(0.50, 0.25) = 0$ and $\frac{\partial f}{\partial u}(0.50, 0.25) = 0$.
- Demonstrates with `tryCatch(uniroot(...))` that calling `uniroot()` once over a wide interval $[-0.5, 1.5]$ at $h = 0.10$ fails because both endpoints have the same sign ($f(-0.5, 0.10) = f(1.5, 0.10) = -0.85 < 0$) even though two equilibria lie inside.

## Required Packages & Usage

No external R packages are required (Base R `stats` only). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 01

- Hardcoded only to Logistic Harvesting (`f_harvest`, `df_harvest`).
- Single global `uniroot()` cannot isolate multiple equilibria or tangent roots.
- No symbolic differentiation (`D()`), branch tracking, bifurcation detection, or plotting yet.

*History Note:* Retrospectively reconstructed Stage 01 snapshot mapped from original commit `637cbf0c` (`2026-11-11`).
