# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R (Stage 02b)

**Authors:** Robert Thomas Kohn (`@rkohnmn`) and Melina Sarion  
**Course:** MTH 314 — Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Stage 02b Summary: Equilibrium Solver Methodology & Examples

`bifurcation_diagram_mth314.R` computes $\frac{\partial f}{\partial u}$ symbolically via `D(f_body, "u")`, estimates typical equation scale `f_scale` via `estimate_scale()`, subdivides `u_grid` at stationary points ($\frac{\partial f}{\partial u} = 0$), prioritizes strict sign-change brackets with `uniroot()` (rejecting poles using midpoint residual decay), and resolves contiguous roundoff-zero runs inside `zero_tol = 1e-14 * f_scale`.

### Available Functions

- `eval_ode(expr_body, u, h)` — Evaluates $f(u, h)$ or $\frac{\partial f}{\partial u}$ across state vector `u` at parameter `h`.
- `solve_bracket(...)` — Refines bracket $[a, b]$ via `uniroot()` with optional midpoint residual filtering.
- `estimate_scale(...)` — Computes 75th-percentile magnitude scale across sampled $(u, h)$ values.
- `find_equilibria(...)` — Finds all isolated equilibria $f(u^*, h) = 0$ on `u_grid` at fixed $h$.
- `summarize_equilibria(...)` — Prints the symbolic derivative, equilibrium roots $u^*$, and derivative values $f'(u^*)$ for a parameter slice.

### Representative Mathematical Results

| Equation $f(u, h)$ | Parameter $h$ | Analytical Equilibria $u^*$ | Stage 02 Numerical Output |
| :--- | :--- | :--- | :--- |
| $u - u^3 + h$ | $0$ | $-1, 0, 1$ ($f_u = -2, 1, -2$) | `-1, 0, 1` (`df/du = -2, 1, -2`) |
| $u(1 - u) - h$ | $0.10$ | $\frac{1 \pm \sqrt{0.6}}{2} \approx 0.112702, 0.887298$ | `0.112702, 0.887298` |
| $u(1 - u) - h$ | $0.25$ | $0.5$ (repeated saddle-node fold) | `0.5` (`df/du = 0`) |
| $u(1 - u) - h$ | $0.35$ | None (harvesting exceeds capacity) | `none` |

## Required Packages & Usage

Base R only (`stats`). Run:

```bash
Rscript bifurcation_diagram_mth314.R
```

Or source the script in R and call `find_equilibria(f_body, df_body, u_grid, h_val, f_scale)`.

## Numerical Limitations at Stage 02b

- Features narrower than `u_grid` spacing without an intervening sign change of $\frac{\partial f}{\partial u}$ require finer `n_u`.
- The chosen tolerance `zero_tol = 1e-14 * f_scale` and endpoint residual filter heuristic assume standard smooth expressions in `u` and `h`.
- Branch tracking across $h$, nonhyperbolic stability classification, automated bifurcation refinement, and graphical output follow in later stages.

*History Note:* Retrospectively reconstructed Stage 02b documentation snapshot mapped from original commit `3412e4eb` (`2026-11-14`).
