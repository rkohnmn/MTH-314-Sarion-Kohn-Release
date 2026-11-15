# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 02a)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Stage 02a Objective & Mathematical Method

This stage replaces the harvesting-only script with general equilibrium finding for smooth R `expression()` inputs written in state `u` and parameter `h`:

1. **Symbolic Differentiation (`D()`):** Computes $\frac{\partial f}{\partial u}$ automatically from `f_expr[[1]]`.
2. **Equation Scaling (`estimate_scale()`):** Uses the 75th percentile magnitude of sample $(u, h)$ evaluations so isolated singularities do not distort zero tolerances.
3. **Derivative-Assisted Root Finding (`find_equilibria()`):**
   - Locates sign changes of $\frac{\partial f}{\partial u}$ and solves them with `uniroot()` to subdivide `u_grid` near tangent or closely spaced equilibria.
   - Partitions $f(u, h)$ into nonzero signs ($-1, +1$) and roundoff-zero nodes within `zero_tol = 1e-14 * f_scale`.
   - Resolves strict sign-change brackets first with `solve_bracket()` (filtering vertical poles where `|f(root)| > 1e-4 * max(|f_a|, |f_b|)`), then resolves contiguous roundoff-zero runs.

## Examples Included at Stage 02a

- **Cubic Hysteresis ($\frac{du}{dt} = u - u^3 + h$, $h = 0$):** Recovers $u^* \in \{-1, 0, 1\}$ with $f_u \in \{-2, 1, -2\}$.
- **Logistic Harvesting ($\frac{du}{dt} = u(1 - u) - h$, Logan Ex. 1.24):** Recovers $2$ roots at $h = 0.10$, the repeated fold root $u^* = 0.5$ at $h = 0.25$, and $0$ roots for $h = 0.35$.

## Required Packages & Usage

Base R only (`stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

## Numerical Limitations at Stage 02a

- Evaluates equilibria only at individual parameter slices rather than across full branch curves.
- Equilibria or tangent features finer than `u_grid` without a sign change in $\partial f/\partial u$, or nonzero local minima within the empirical tolerance `zero_tol = 1e-14 * f_scale`, are limited by grid and tolerance resolution.
- No continuous branch tracking, nonhyperbolic stability classification, bifurcation point optimization, or diagram plotting yet.

*History Note:* Retrospectively reconstructed Stage 02a snapshot mapped from original commit `ccbb6d6c` (`2026-11-14`).
