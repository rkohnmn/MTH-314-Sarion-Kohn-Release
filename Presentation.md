# Automated Bifurcation Diagrams for 1D Autonomous ODEs in R

**By Robbie T. Kohn and Melina Sarion**  
*MTH 314 — Applied Mathematics and Modeling Final Presentation*

---

## Overview

1. **The Problem** — What mathematical issue are we working with?
2. **Our Goal** — What is our desired output?
3. **Our Approach** — How are we going to do this?
4. **Functions** — How is the code broken up?
5. **Results** — How did the output actually end up looking?

---

# 01 | The Mathematical Problem
*(Hint: It's about bifurcation diagrams, as the title said)*

---

## 1D Autonomous ODEs

$$\frac{du}{dt} = f(u, h)$$

*Does not depend explicitly on $t$*

- $u$: State variable
- $h$: Parameter
- $t$: Time
- $\frac{du}{dt}$: Rate of change of $u$
- $f(u, h)$: Function describing the rate of change of $u$ based on current value $u$ and parameter $h$

---

## Equilibria

- An **equilibrium** is a value of $u$ where the system stops changing:
  - Rate of change is $0$
  - $\frac{du}{dt} = 0$
  - $f(u, h) = 0$
- The solutions $u^*$ to this equation are called **equilibrium solutions**.
- An equilibrium depends on the parameter $h$:
  - If $h$ changes, the equilibrium values may change.
- We want to find how equilibria change as parameter $h$ varies.

---

## Bifurcations

- A **bifurcation** occurs when changing parameter $h$ causes a qualitative change in the equilibria or their stability.
- As we vary $h$:
  - **(Saddle-node):** Two equilibria (one stable, one unstable) merge into one half-stable point and disappear (or reverse order).
  - **(Transcritical):** Two equilibrium branches cross and swap stability.
  - **(Pitchfork):** One stable equilibrium loses stability and splits into two new stable branches.
  - **Other types:** Equilibria can emerge, vanish, change stability, or turn into oscillations.

---

## Bifurcation Diagrams

- A **bifurcation diagram** is a graph that visualizes how equilibria change as $h$ varies.
- **Horizontal $x$-axis:** Parameter $h$
- **Vertical $y$-axis:** Equilibrium values $u^*$
- Each curve is a solution to $f(u, h) = 0$:
  - **Solid curves** represent stable equilibria.
  - **Dashed curves** represent unstable equilibria.
- **Bifurcation points** are marked at $h$ values where a bifurcation occurs.

---

## Stability

- For an equilibrium point $u^*$ where $f(u^*, h) = 0$, stability is determined by the partial derivative $\frac{\partial f}{\partial u}(u^*, h)$:
  - If $\frac{\partial f}{\partial u}(u^*, h) < 0$, $u^*$ is **stable**.
  - If $\frac{\partial f}{\partial u}(u^*, h) > 0$, $u^*$ is **unstable**.
  - If $\frac{\partial f}{\partial u}(u^*, h) = 0$, results are **inconclusive**:
    - This often indicates a bifurcation point.
    - We must check phase lines to determine stability.

---

# 02 | Our Project Goals
*(Don't worry, no coding stuff yet!)*

---

## Our Goal

Develop an automated tool in **R** that generates bifurcation diagrams for one-dimensional autonomous differential equations—instead of solving and analyzing equilibria individually for each parameter value.

**Our program aims to:**
- Find equilibrium solutions across a range of parameter values
- Determine the stability of each equilibrium
- Track equilibrium branches as the parameter changes
- Identify and locate bifurcation points
- Visualize these results in a single diagram

---

# 03 | Methodology & Approach

---

## The Process (Phases 1–3)

- **Phase 1: Define the differential equation**
  - Provide $f(u, h)$ along with the ranges of $u$ and $h$ to investigate.
- **Phase 2: Find equilibrium solutions**
  - Solve $f(u^*, h) = 0$ numerically for many values of $h$.
- **Phase 3: Determine stability**
  - Calculate $f_u(u^*, h)$ and classify each equilibrium as stable, unstable, or inconclusive.

---

## The Process (Phases 4–5)

- **Phase 4: Track branches and detect bifurcations**
  - Connect equilibria across parameter values and search for candidates satisfying $f(u, h) = 0$ and $f_u(u, h) = 0$.
- **Phase 5: Generate the bifurcation diagram**
  - Visualize equilibrium branches, stability, bifurcation points, and phase-line arrows.

---

## Five Examples

| Model | Equation $f(u, h)$ |
| :--- | :--- |
| **Cubic Hysteresis** | $u - u^3 + h$ |
| **Supercritical Pitchfork** | $hu - u^3$ |
| **Herbivore Grazing** | $u(1 - u) - \dfrac{hu}{1 + 3u}$ |
| **Logistic Harvesting** | $u(1 - u) - h$ |
| **Nested Pitchfork** | $-u\left(u^2 - h\left((u^2 - h)^2 - (h - 0.4)\right)\right)$ |

---

# 04 | Functions
*(Ok sorry guys, we're about to do a lot of talking about coding now)*

---

## The Main Function: `bifurcation_diagram()`

```r
bifurcation_diagram <- function(f_expr, h_range, u_range,
                                n_h = default_n_h, n_u = default_n_u,
                                domain_min = -Inf, domain_max = Inf,
                                title = NULL, subtitle = NULL,
                                legend_pos = "topleft") {
  ...
}
```

### Helper Functions Overview
- `eval_ode()`
- `find_equilibria()`
- `classify_stability()`
- `track_branches()`
- `locate_bifurcations()`

---

## Helper: `eval_ode()`
*Evaluates the ODE at specified values*

```r
eval_ode <- function(expr_body, u, h) {
  val <- eval(expr = expr_body, envir = list(u = u, h = h))
  if (length(val) == 1 && length(u) > 1) val <- rep(val, length(u))
  as.numeric(val)
}
```

---

## Helper: `find_equilibria()`
*Finds numerical solutions to $f(u, h) = 0$*

```r
find_equilibria <- function(f_body, df_body, u_grid, h_val, f_scale, tol = default_root_tol) {
  df_vals <- eval_ode(expr_body = df_body, u_grid, h_val)
  u_crits <- numeric(0)
  for (j in seq_len(length(u_grid) - 1)) {
    if (is.finite(df_vals[j]) && is.finite(df_vals[j + 1]) && df_vals[j] * df_vals[j + 1] < 0) {
      u_c <- solve_bracket(expr_body = df_body, u_grid[j], u_grid[j + 1], h_val, tol = tol)
      if (!is.null(u_c) && is.finite(eval_ode(expr_body = f_body, u_c, h_val))) {
        u_crits <- c(u_crits, u_c)
      }
    }
  }
  ...
}
```

---

## Helper: `classify_stability()`
*Determines whether each equilibrium is stable or unstable*

```r
classify_stability <- function(f_body, df_body, u_roots, h_val, u_span,
                               domain_min = -Inf, domain_max = Inf, deriv_tol) {
  n_eq <- length(u_roots)
  df_vals <- eval_ode(expr_body = df_body, u_roots, h_val)
  stab <- character(n_eq)
  step_floor <- 1e-12 * max(1, u_span)
  ...
}
```

---

## Helper: `track_branches()`
*Connects equilibria into continuous branches*

```r
track_branches <- function(eq_df, max_u_jump) {
  n_rows <- nrow(eq_df)
  eq_df$branch_id <- integer(n_rows)
  next_id <- 1
  prev_idx <- integer(0)
  prev_step <- NA
  ...
}
```

---

## Helper: `locate_bifurcations()`
*Searches for and verifies bifurcation points*

```r
locate_bifurcations <- function(eq_df, f_body, df_body, h_range, search_bounds,
                                plot_u_span, f_scale, df_scale, deriv_tol,
                                domain_min = -Inf, domain_max = Inf) {
  empty_df <- data.frame(h_bif = numeric(0), u_bif = numeric(0),
                         f_val = numeric(0), df_val = numeric(0))
  ...
}
```

---

## Running Demos

```r
run_demo <- function(f_expr, h_range, u_range, title, subtitle,
                     legend_pos = "topleft", n_h = default_n_h, n_u = default_n_u) {
  res <- bifurcation_diagram(f_expr, h_range, u_range, n_h = n_h, n_u = n_u,
                             title = title, subtitle = subtitle, legend_pos = legend_pos)
  cat("\n---", title, "---\n")
  cat("Derivative df/du =", res$deriv_text, "\n")
  print(round(res$bif_points, digits = 5))
  res
}

# Model 1: Cubic Hysteresis (Logan Ex. 14 with r = 1, p. 93)
# Two saddle-node folds at h = +/-2/(3*sqrt(3)) create a bistable S-shaped curve.
res_cubic <- run_demo(
  f_expr = expression(u - u^3 + h),
  h_range = c(-0.80, 0.80),
  u_range = c(-1.45, 1.45),
  title = "Model 1: Cubic Hysteresis (du/dt = u - u^3 + h)",
  subtitle = "Outer branches stable (solid); middle branch unstable (dashed)",
  legend_pos = "topleft"
)
```

---

## Exporting Results

```r
panel_plot <- (res_cubic$plot | res_pitchfork$plot) /
  (res_grazing$plot | res_harvest$plot) +
  plot_annotation(title = "MTH 314 Final Project: Automated Bifurcation Diagrams in R (Kohn & Sarion)")

ggsave("bifurcation_diagrams_mth314_panel.png", plot = panel_plot, width = 11, height = 8.2, dpi = 220, bg = "white")
ggsave("fig1_cubic_hysteresis.png", plot = res_cubic$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig2_supercritical_pitchfork.png", plot = res_pitchfork$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig3_plant_herbivore_grazing.png", plot = res_grazing$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig4_logistic_harvesting.png", plot = res_harvest$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig5_nested_pitchfork_tree.png", plot = res_tree$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
```

---

# 05 | Results
*(Get ready to see a lot of graphs...)*

---

## Model 1: Cubic Hysteresis

$$\frac{du}{dt} = u - u^3 + h$$

- **Expected results:**
  - Saddle-node bifurcations at $(-0.385, 0.577)$ and $(0.385, -0.577)$
  - Two stable outer branches, unstable in the middle
- **Key findings:**
  - Accurate to hysteresis
  - Region of instability in the center

![Model 1: Cubic Hysteresis](fig1_cubic_hysteresis.png)

---

## Model 2: Supercritical Pitchfork

$$\frac{du}{dt} = hu - u^3$$

- **Expected results:**
  - Pitchfork bifurcation at $(0, 0)$
  - Initial state of one stable equilibrium
  - Two stable branches and one unstable
- **Key findings:**
  - The central equilibrium loses stability
  - Two stable branches emerge as $h$ crosses $0$

![Model 2: Supercritical Pitchfork](fig2_supercritical_pitchfork.png)

---

## Model 3: Plant-Herbivore Grazing

$$\frac{du}{dt} = u(1 - u) - \frac{hu}{1 + 3u}$$

- **Expected results:**
  - Transcritical bifurcation at $(1, 0)$
  - Saddle-node bifurcation at $(1.33, 0.33)$
- **Key findings:**
  - Exchanged stability
  - Disappearance of positive equilibria as $h$ increases

![Model 3: Plant-Herbivore Grazing](fig3_plant_herbivore_grazing.png)

---

## Model 4: Logistic Harvesting

$$\frac{du}{dt} = u(1 - u) - h$$

- **Expected results:**
  - Saddle-node bifurcation at $(0.25, 0.50)$
  - No equilibria for $h > 0.25$
- **Key findings:**
  - Critical harvesting threshold
  - Population will not sustain equilibrium past threshold

![Model 4: Logistic Harvesting](fig4_logistic_harvesting.png)

---

## Model 5: Nested Pitchfork

$$\frac{du}{dt} = -u\left(u^2 - h\left((u^2 - h)^2 - (h - 0.4)\right)\right)$$

- **Expected results:**
  - Primary bifurcation at $(0, 0)$
  - Secondary bifurcation at $(0.4, \pm 0.63)$
  - Transition from $1 \to 3 \to 7$ equilibria
- **Key findings:**
  - Proves strong algorithm
  - Ability to handle multiple bifurcations
  - Successful complex equilibrium structure

![Model 5: Nested Pitchfork](fig5_nested_pitchfork_tree.png)

---

## Overall Result

- **Range of Dynamical Behavior:** This program can handle simple two-equilibria problems up to a complex system with seven equilibrium branches.
- **Consistency Across Models:** The same program written in R successfully identified equilibria, classified stability, and visualized parameter-dependent changes.
- **Mathematical Validation:** These numerical results were consistent with known analytical predictions for each model.

---

## Bibliography

- Brandewinder, M. (2022). *Breaking down Nelder-Mead*. https://brandewinder.com/2022/03/31/breaking-down-Nelder-Mead/
- Logan, J. D. (2013). *Applied mathematics* (4th ed., Section 1.3.2: Stability and Bifurcation, pp. 77–94). John Wiley & Sons.
- MIT OpenCourseWare. (2011). *First-order autonomous differential equations*. Massachusetts Institute of Technology. https://ocw.mit.edu/courses/18-03sc-differential-equations-fall-2011/pages/unit-i-first-order-differential-equations/first-order-autonomous-differential-equations/
- Pedersen, T. (2024). *patchwork: The composer of plots* (R package version 1.3.0). https://CRAN.R-project.org/package=patchwork
- R Core Team. (2026). *R: A language and environment for statistical computing*. R Foundation for Statistical Computing. https://www.R-project.org/
- Wickham, H. (2016). *ggplot2: Elegant graphics for data analysis*. Springer-Verlag New York. https://ggplot2.tidyverse.org
- Wickham, H., François, R., Henry, L., Müller, K., & Vaughan, D. (2023). *dplyr: A grammar of data manipulation* (R package version 1.1.4). https://CRAN.R-project.org/package=dplyr

---

# THANK YOU!
### Any questions?