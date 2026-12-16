# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R

**Authors:** Robert T. Kohn (`@rkohnmn`) and Melina Sarion (`@AteLina`) 
**Course:** MTH 314 - Applied Math and Modeling (Dr. D'Ovidio)  
**Textbook Reference:** J. David Logan (2013), *Applied Mathematics* (4th ed., Section 1.3.2, pp. 77–94)

---

## Objective & Mathematical Methodology

This project provides a self-contained R script (`bifurcation_diagram_mth314.R`) that automates equilibrium solving, stability classification, branch tracking, bifurcation point detection, and phase-line visualization for first-order autonomous differential equations of the form:

$$\frac{du}{dt} = f(u, h)$$

where $u$ is the state variable and $h$ is the bifurcation parameter. Using Base R `stats` (`D()`, `uniroot()`, `optim()`), `dplyr`, `ggplot2`, and `patchwork`, `bifurcation_diagram()` performs six mathematical steps:

1. **Symbolic Differentiation:** Computes $\frac{\partial f}{\partial u}$ automatically with `D(f_body, "u")`.
2. **Derivative-Assisted Equilibrium Solving:** Sweeps `h_grid` across `h_range`, locates sign changes of $\frac{\partial f}{\partial u}$ via `uniroot()` to subdivide near tangent or close equilibria, partitions $f(u, h)$ into nonzero signs ($-1, +1$) versus roundoff-zero nodes within `zero_tol = 1e-14 * f_scale`, solves strict sign-change brackets first with `uniroot()` (filtering singularities where `|f(root)| > 1e-4 * max(|f_a|, |f_b|)`), and resolves contiguous roundoff-zero runs.
3. **Stability Classification:** Uses linearization ($f_u < 0 \implies \text{Stable}$, $f_u > 0 \implies \text{Unstable}$) outside `deriv_tol = 1e-6 * df_scale`. When linearization is inconclusive ($|f_u| \le$ `deriv_tol`), evaluates the sign of $f$ just below and above $u^*$ without crossing adjacent equilibria or physical domain limits (`domain_min`, `domain_max`). Plotting bounds `u_range` alone never establish one-sided stability, and unresolved points remain explicitly labeled `"Inconclusive"`.
4. **Branch Tracking:** Groups equilibria across consecutive parameter steps (`h_step` gap of `1`) via greedy closest-pair matching within `max_u_jump` among matching stability states so split curves avoid vertical connecting lines.
5. **Bifurcation Refinement & Confirmation:** Minimizes the dimensionless objective $G(u, h) = (f / f_{\text{scale}})^2 + (f_u / f_{u,\text{scale}})^2$ via single-method Nelder–Mead `optim()` seeded from count jumps, branch $|f_u|$ minima, and branch $f_u$ sign changes; verifies both residuals separately (`<= 1e-5 * scale`), enforces physical domain bounds (`domain_min`, `domain_max`) while recovering true boundary bifurcations verified directly on the wall, deduplicates candidates within normalized distance `0.002`, and confirms genuine local changes in equilibrium count or stability across adaptive probes in $h$.
6. **Phase-Line Flow & Diagram Export:** Places vertical flow arrows ($\operatorname{sign}(f(u, h))$) inside open corridors between equilibria, marks confirmed bifurcations as `Bifurcation Point`, prints computed bifurcation coordinates per model alongside exact mathematical references, and exports the 2×2 panel plus five standalone PNG diagrams.

![2x2 Bifurcation Diagram Comparison Panel](bifurcation_diagrams_mth314_panel.png)

---

## Supported Input Format

`bifurcation_diagram()` expects:

- `f_expr`: an R `expression(...)` written strictly in terms of standardized names `u` (state) and `h` (parameter), with fixed constants embedded directly (e.g., `expression(u * (1 - u) - (h * u) / (1 + 3 * u))`).
- `h_range`, `u_range`: length-2 numeric vectors defining the parameter search interval and plotted state window.
- Physical domain bounds (optional): `domain_min = -Inf`, `domain_max = Inf` (for example, `domain_min = 0` for nonnegative biological populations).
- Additional options: `n_h` (`400`), `n_u` (`600`), `title`, `subtitle`, and `legend_pos`.

---

## Included Models, Analytical Comparison & Exported Figures

| Model | Differential Equation | Exact Bifurcation Coordinates & Analytical Structure | Computed $(h_{\text{num}}, u_{\text{num}})$ | Figure |
| :--- | :--- | :--- | :--- | :--- |
| **Model 1: Cubic Hysteresis** (Logan Ex. 14, $r = 1$; Ex. 6 flips sign) | $\frac{du}{dt} = u - u^3 + h$ | Stable outer branches, unstable middle branch; saddle-node folds at $(\mp \frac{2}{3\sqrt{3}}, \pm\frac{1}{\sqrt{3}}) \approx (\mp 0.38490, \pm 0.57735)$ | `(-0.38490, 0.57735)`<br>`(0.38490, -0.57735)` | [fig1_cubic_hysteresis.png](fig1_cubic_hysteresis.png) |
| **Model 2: Supercritical Pitchfork** (Logan Ex. 8b) | $\frac{du}{dt} = hu - u^3$ | Pitchfork at $(0, 0)$ splitting into $u^* = \pm\sqrt{h}$; $(0, 0)$ is stable by nonlinear flow of $-u^3$ | `(0.00000, -0.00037)` | [fig2_supercritical_pitchfork.png](fig2_supercritical_pitchfork.png) |
| **Model 3: Plant–Herbivore Grazing** (Logan Ex. 1.25, $c = 3$) | $\frac{du}{dt} = u(1 - u) - \frac{hu}{1 + 3u}$ | Transcritical at $(1, 0)$ and fold at $(\frac{4}{3}, \frac{1}{3}) \approx (1.33333, 0.33333)$; $u < 0$ is mathematical extension | `(1.00001, 0.00000)`<br>`(1.33333, 0.33333)` | [fig3_plant_herbivore_grazing.png](fig3_plant_herbivore_grazing.png) |
| **Model 4: Logistic Harvesting** (Logan Ex. 1.24) | $\frac{du}{dt} = u(1 - u) - h$ | $u^* = \frac{1 \pm \sqrt{1 - 4h}}{2}$; saddle-node fold at $(0.25, 0.50)$; none for $h > 0.25$ | `(0.25000, 0.50000)` | [fig4_logistic_harvesting.png](fig4_logistic_harvesting.png) |
| **Model 5: Nested Pitchfork Tree** (7th-Degree) | $\frac{du}{dt} = -u(u^2 - h)((u^2 - h)^2 - (h - 0.4))$ | Stacked pitchforks at $(0, 0)$ and $(0.4, \pm\sqrt{0.4}) \approx (0.40000, \pm 0.63246)$ ($1 \to 3 \to 7$ equilibria) | `(0.00000, -0.00019)`<br>`(0.40000, -0.63214)`<br>`(0.40000, 0.63213)` | [fig5_nested_pitchfork_tree.png](fig5_nested_pitchfork_tree.png) |

Generic saddle-node folds match exact textbook coordinates to $\sim 10^{-10}$–$10^{-9}$ in double precision, whereas degenerate pitchfork vertices ($G(u, h) \sim \Delta u^6$) resolve $h^*$ within $5 \times 10^{-7}$ and $u^*$ within $4 \times 10^{-4}$.

---

## Required Packages & Usage

Requires R (`>= 4.x`) with packages `dplyr`, `ggplot2`, and `patchwork` (alongside Base R `stats`). Run the standalone script to reproduce all console summaries and six PNG figures:

```bash
Rscript bifurcation_diagram_mth314.R
```

Or source `bifurcation_diagram_mth314.R` in R to analyze another smooth autonomous equation in `u` and `h`:

```r
source("bifurcation_diagram_mth314.R")
res <- bifurcation_diagram(
  f_expr = expression(u * (1 - u) - h),
  h_range = c(-0.10, 0.40),
  u_range = c(-0.25, 1.25),
  domain_min = 0
)
print(res$plot)
```

---

## Numerical Limitations

This script implements finite-grid numerical methods appropriate for interactive MTH 314 exploration rather than guaranteed global continuation:

- **Finite grid & resolution limits:** Features narrower than `u_grid` spacing (without an intervening sign change of $\partial f/\partial u$) or isolated parameter islands narrower than one `h_grid` step can be missed without finer grids (`n_h`, `n_u`).
- **Selected zero tolerance (`zero_tol = 1e-14 * f_scale`):** `zero_tol` is an empirical solver setting relative to `f_scale`; sufficiently small nonzero local minima falling within `zero_tol` can be indistinguishable from exact tangent zeros under default tolerances.
- **Pole & discontinuity heuristic:** Checking midpoint residual decay (`<= 1e-4 * bracket_max`) filtered all tested singularities, though narrow spikes whose bracket midpoint happens to be small relative to endpoints are not guaranteed to be rejected.
- **Bifurcation seeding, merging & degenerate pitchforks:** Nelder–Mead candidates are seeded only where sampled branches or equilibrium counts exhibit changes, clusters within normalized distance `0.002` are merged, confirmation uses finite local probes in $h$, and flat pitchfork manifolds ($G(u, h) \sim \Delta u^6$) exhibit $u^*$ errors around $2 \times 10^{-4}$–$4 \times 10^{-4}$.
- **Non-continuation branch matching:** Greedy adjacent-step matching avoids vertical branch jumps across the tested models, but very steep branches with steps exceeding `max_u_jump` require higher `n_h`.
- **Differentiability requirement:** `stats::D()` requires $f(u, h)$ to be written using standard differentiable R expressions.
