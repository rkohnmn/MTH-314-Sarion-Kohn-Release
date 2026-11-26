# Project:   Automated Bifurcation Diagrams for 1D Autonomous ODEs in R
# Course:    MTH 314 - Applied Math and Modeling (Dr. D'Ovidio)
# Authors:   Robert Thomas Kohn and Melina Sarion
# Goal:      Automate equilibrium solving, stability classification, branch
#            tracking, bifurcation detection, and phase-line plotting for
#            first-order autonomous ODEs du/dt = f(u, h) (Logan Sec. 1.3.2).
# Input:     R expression() using standardized names u (state) and h (parameter).
# ==============================================================================

# === 1. DEFAULT SETTINGS ======================================================

default_n_h <- 400
default_n_u <- 600
default_root_tol <- 1e-12

# === 2. MATHEMATICAL HELPER FUNCTIONS =========================================

# --- 2.1 Symbolic Evaluation, Root Solving & Equation Scaling -----------------

# Evaluate an expression body for f(u, h) or df/du over vector u at scalar h
eval_ode <- function(expr_body, u, h) {
  val <- eval(expr_body, envir = list(u = u, h = h))
  if (length(val) == 1 && length(u) > 1) val <- rep(val, length(u))
  as.numeric(val)
}

# Refine [a, b] via uniroot(), optionally rejecting poles where |f(root)| stays large
solve_bracket <- function(expr_body, a, b, h_val, f_a = NULL, f_b = NULL,
                          verify_res = FALSE, tol = default_root_tol) {
  fit <- suppressWarnings(tryCatch(
    uniroot(function(u_try) eval_ode(expr_body, u_try, h_val), c(a, b), tol = tol),
    error = function(e) NULL
  ))
  if (is.null(fit)) return(NULL)
  if (!verify_res) return(fit$root)
  f_res <- eval_ode(expr_body, fit$root, h_val)
  b_max <- max(abs(f_a), abs(f_b))
  if (is.finite(f_res) && abs(f_res) <= 1e-4 * b_max) fit$root else NULL
}

# Estimate typical magnitude of f or df/du via 75th percentile over coarse slices
# so isolated vertical asymptotes do not distort stability or root tolerances.
estimate_scale <- function(expr_body, u_vals, h_vals) {
  sample_u <- seq(min(u_vals), max(u_vals), length.out = 60)
  sample_h <- seq(min(h_vals), max(h_vals), length.out = 25)
  vals <- numeric(0)
  for (hv in sample_h) {
    vals <- c(vals, abs(eval_ode(expr_body, sample_u, hv)))
  }
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0) return(1)
  q75 <- as.numeric(quantile(vals, probs = 0.75, names = FALSE))
  if (q75 > 0) q75 else 1
}


# --- 2.2 Derivative-Assisted Equilibrium Solver for f(u, h) = 0 ---------------

# Locate equilibria u* at fixed h using the Intermediate Value Theorem and uniroot():
#   1. Locate stationary points (df/du = 0) to subdivide intervals near tangent or close roots.
#   2. Partition f(u) into nonzero signs (-1, +1) vs roundoff-zero nodes (<= 1e-14 * f_scale)
#      so sign-change brackets are preserved while flat zero crossings collapse cleanly and
#      small nonzero minima (such as +1e-10) are never accepted as equilibria.
find_equilibria <- function(f_body, df_body, u_grid, h_val, f_scale, tol = default_root_tol) {
  df_vals <- eval_ode(df_body, u_grid, h_val)
  u_crits <- numeric(0)
  for (j in seq_len(length(u_grid) - 1)) {
    if (is.finite(df_vals[j]) && is.finite(df_vals[j + 1]) && df_vals[j] * df_vals[j + 1] < 0) {
      u_c <- solve_bracket(df_body, u_grid[j], u_grid[j + 1], h_val, tol = tol)
      if (!is.null(u_c) && is.finite(eval_ode(f_body, u_c, h_val))) u_crits <- c(u_crits, u_c)
    }
  }

  u_pts <- sort(unique(c(u_grid, u_crits)))
  f_pts <- eval_ode(f_body, u_pts, h_val)
  n_pts <- length(u_pts)
  finite_vals <- f_pts[is.finite(f_pts)]
  if (length(finite_vals) == 0) return(numeric(0))

  # Reject identically zero functions (continuum rather than isolated equilibria per Logan Def. 1.19)
  zero_tol <- 1e-14 * f_scale
  if (length(finite_vals) == n_pts && all(abs(finite_vals) <= zero_tol)) return(numeric(0))

  # Three-state sign vector (-1, 0, +1); 0 holds only within floating-point roundoff
  sgn <- rep(NA, n_pts)
  fin_idx <- is.finite(f_pts)
  sgn[fin_idx] <- ifelse(abs(f_pts[fin_idx]) <= zero_tol, 0,
                         ifelse(f_pts[fin_idx] > 0, 1, -1))

  roots <- numeric(0)

  # Strict sign-change brackets (-1 next to +1)
  for (k in seq_len(n_pts - 1)) {
    if (!is.na(sgn[k]) && !is.na(sgn[k + 1]) && sgn[k] * sgn[k + 1] == -1) {
      r_k <- solve_bracket(f_body, u_pts[k], u_pts[k + 1], h_val,
                           f_pts[k], f_pts[k + 1], verify_res = TRUE, tol = tol)
      if (!is.null(r_k)) roots <- c(roots, r_k)
    }
  }

  # Contiguous roundoff-zero runs: flat odd crossings, boundary roots, or tangent roots.
  # Note: an interior minimum with |f| <= zero_tol (chosen tolerance 1e-14 * f_scale)
  # cannot be distinguished from a tangent root under the current solver settings.
  j <- 1
  while (j <= n_pts) {
    if (!is.na(sgn[j]) && sgn[j] == 0) {
      j_start <- j
      while (j < n_pts && !is.na(sgn[j + 1]) && sgn[j + 1] == 0) j <- j + 1
      j_end <- j

      has_l <- j_start > 1 && !is.na(sgn[j_start - 1])
      has_r <- j_end < n_pts && !is.na(sgn[j_end + 1])
      if (has_l && has_r && sgn[j_start - 1] * sgn[j_end + 1] == -1) {
        r_run <- solve_bracket(f_body, u_pts[j_start - 1], u_pts[j_end + 1], h_val,
                               f_pts[j_start - 1], f_pts[j_end + 1], verify_res = TRUE, tol = tol)
        if (!is.null(r_run)) roots <- c(roots, r_run)
      } else if (!has_l || !has_r) {
        roots <- c(roots, u_pts[if (!has_l) j_start else j_end])
      } else {
        best_i <- j_start + which.min(abs(f_pts[j_start:j_end])) - 1
        roots <- c(roots, u_pts[best_i])
      }
    }
    j <- j + 1
  }

  if (length(roots) == 0) return(numeric(0))
  roots <- sort(roots)
  dedup_tol <- 1e-10 * max(1, diff(range(u_grid)))
  if (length(roots) > 1) roots <- roots[c(TRUE, diff(roots) > dedup_tol)]
  roots
}


# --- 2.3 Linearized & Phase-Line Stability Classification ---------------------

# Classify stability per Logan Sec. 1.3.2 (Def. 1.19):
#   - df/du < 0 -> locally asymptotically stable ("Stable")
#   - df/du > 0 -> unstable ("Unstable")
#   - |df/du| <= deriv_tol -> test f immediately below/above u* inside adjacent
#     equilibria and physical domain limits (domain_min, domain_max).
# Search/plot bounds u_range never trigger one-sided stability unless physical bounds are given.
classify_stability <- function(f_body, df_body, u_roots, h_val, u_span,
                               domain_min = -Inf, domain_max = Inf, deriv_tol) {
  n_eq <- length(u_roots)
  df_vals <- eval_ode(df_body, u_roots, h_val)
  stab <- character(n_eq)
  step_floor <- 1e-12 * max(1, u_span)

  for (i in seq_len(n_eq)) {
    if (!is.finite(df_vals[i])) {
      stab[i] <- "Inconclusive"
    } else if (df_vals[i] < -deriv_tol) {
      stab[i] <- "Stable"
    } else if (df_vals[i] > deriv_tol) {
      stab[i] <- "Unstable"
    } else {
      left_wall <- if (i == 1) domain_min else u_roots[i - 1]
      right_wall <- if (i == n_eq) domain_max else u_roots[i + 1]
      eps_l <- min(0.25 * (u_roots[i] - left_wall), 1e-4 * u_span)
      eps_r <- min(0.25 * (right_wall - u_roots[i]), 1e-4 * u_span)

      has_l <- eps_l > step_floor
      has_r <- eps_r > step_floor
      f_l <- if (has_l) eval_ode(f_body, u_roots[i] - eps_l, h_val) else NA
      f_r <- if (has_r) eval_ode(f_body, u_roots[i] + eps_r, h_val) else NA

      if (has_l && has_r && is.finite(f_l) && is.finite(f_r)) {
        if (f_l > 0 && f_r < 0) {
          stab[i] <- "Stable"
        } else if (f_l != 0 || f_r != 0) {
          stab[i] <- "Unstable"
        } else {
          stab[i] <- "Inconclusive"
        }
      } else if (has_r && is.finite(f_r) && !has_l) {
        if (f_r < 0) {
          stab[i] <- "Stable"
        } else if (f_r > 0) {
          stab[i] <- "Unstable"
        } else {
          stab[i] <- "Inconclusive"
        }
      } else if (has_l && is.finite(f_l) && !has_r) {
        if (f_l > 0) {
          stab[i] <- "Stable"
        } else if (f_l < 0) {
          stab[i] <- "Unstable"
        } else {
          stab[i] <- "Inconclusive"
        }
      } else {
        stab[i] <- "Inconclusive"
      }
    }
  }
  list(df_du = df_vals, stability = stab)
}


# --- 2.4 Closest-Pair Branch Tracking Across Consecutive h Steps --------------

# Connect equilibria into continuous branches by closest-pair greedy matching
# strictly across adjacent h steps (gap == 1) and identical stability state.
track_branches <- function(eq_df, max_u_jump) {
  n_rows <- nrow(eq_df)
  eq_df$branch_id <- integer(n_rows)
  next_id <- 1
  prev_idx <- integer(0)
  prev_step <- NA

  for (step_val in unique(eq_df$h_step)) {
    curr_idx <- which(eq_df$h_step == step_val)
    if (length(prev_idx) > 0 && (step_val - prev_step) == 1) {
      pairs <- expand.grid(i = curr_idx, j = prev_idx)
      pairs <- pairs[eq_df$stability[pairs$i] == eq_df$stability[pairs$j], , drop = FALSE]
      if (nrow(pairs) > 0) {
        pairs$dist <- abs(eq_df$u_star[pairs$i] - eq_df$u_star[pairs$j])
        pairs <- pairs[pairs$dist <= max_u_jump, , drop = FALSE]
        pairs <- pairs[order(pairs$dist), , drop = FALSE]
        used_c <- rep(FALSE, n_rows)
        used_p <- rep(FALSE, n_rows)
        for (r in seq_len(nrow(pairs))) {
          ic <- pairs$i[r]
          jp <- pairs$j[r]
          if (!used_c[ic] && !used_p[jp]) {
            eq_df$branch_id[ic] <- eq_df$branch_id[jp]
            used_c[ic] <- TRUE
            used_p[jp] <- TRUE
          }
        }
      }
    }
    for (i in curr_idx) {
      if (eq_df$branch_id[i] == 0) {
        eq_df$branch_id[i] <- next_id
        next_id <- next_id + 1
      }
    }
    prev_idx <- curr_idx
    prev_step <- step_val
  }
  eq_df
}

# === 3. MAIN SOLVER & BASE-R BIFURCATION DIAGRAM FUNCTION =====================

bifurcation_diagram <- function(f_expr, h_range, u_range,
                                n_h = default_n_h, n_u = default_n_u,
                                domain_min = -Inf, domain_max = Inf,
                                title = NULL, subtitle = NULL,
                                legend_pos = "topleft", png_file = NULL) {
  if (!is.expression(f_expr)) stop("f_expr must be an R expression() written in u and h.")

  # 1-2. ODE expression and symbolic derivative df/du
  f_body <- f_expr[[1]]
  df_body <- D(f_body, "u")
  deriv_text <- paste(trimws(deparse(df_body)), collapse = " ")

  # 3. Parameter grid, restricted search grid, and equation scales
  search_bounds <- c(max(u_range[1], domain_min), min(u_range[2], domain_max))
  if (search_bounds[1] >= search_bounds[2]) stop("Restricted state search range is empty.")

  h_grid <- seq(h_range[1], h_range[2], length.out = n_h)
  u_grid <- seq(search_bounds[1], search_bounds[2], length.out = n_u)
  u_span <- diff(u_range)
  f_scale <- estimate_scale(f_body, u_grid, h_grid)
  df_scale <- estimate_scale(df_body, u_grid, h_grid)
  deriv_tol <- 1e-6 * df_scale

  # 4-5. Solve equilibria and classify stability across h_grid
  row_list <- vector("list", n_h)
  for (k in seq_along(h_grid)) {
    roots <- find_equilibria(f_body, df_body, u_grid, h_grid[k], f_scale)
    if (length(roots) > 0) {
      stab <- classify_stability(f_body, df_body, roots, h_grid[k], u_span,
                                 domain_min, domain_max, deriv_tol)
      row_list[[k]] <- data.frame(
        h_step = k, h = rep(h_grid[k], length(roots)), u_star = roots,
        df_du = stab$df_du, stability = stab$stability, stringsAsFactors = FALSE
      )
    }
  }
  non_null <- row_list[!vapply(row_list, is.null, logical(1))]
  equilibria_df <- if (length(non_null) > 0) do.call(rbind, non_null) else data.frame()

  # 6. Track continuous branches
  if (nrow(equilibria_df) > 0) {
    max_u_jump <- 2.5 * diff(search_bounds) / sqrt(n_h)
    equilibria_df <- track_branches(equilibria_df, max_u_jump)
    equilibria_df <- equilibria_df[order(equilibria_df$branch_id, equilibria_df$h), ]
    equilibria_df$stability <- factor(equilibria_df$stability,
                                      levels = c("Stable", "Unstable", "Inconclusive"))
  } else {
    warning("No equilibria f(u*, h) = 0 were found in the specified domain.")
  }

  if (is.null(title)) {
    title <- paste0("Bifurcation Diagram: du/dt = ", paste(trimws(deparse(f_body)), collapse = " "))
  }

  # 7. Base R plotting helper (transitions to ggplot2 in Stage 03b)
  draw_base <- function() {
    plot(NA, NA, xlim = h_range, ylim = u_range,
         xlab = "Parameter (h)", ylab = "Equilibrium State (u*)", main = title)
    if (!is.null(subtitle)) mtext(subtitle, side = 3, line = 0.3, cex = 0.85, col = "gray30")
    grid(col = "gray88", lty = 3)
    abline(h = 0, v = 0, col = "gray75", lty = 3)

    stab_cols <- c("Stable" = "#1B4F72", "Unstable" = "#B03A2E", "Inconclusive" = "#7D6608")
    stab_ltys <- c("Stable" = 1, "Unstable" = 2, "Inconclusive" = 3)
    stab_labels <- c("Stable" = "Stable (solid)",
                     "Unstable" = "Unstable (dashed)",
                     "Inconclusive" = "Inconclusive (dotted)")

    if (nrow(equilibria_df) > 0) {
      for (b_id in unique(equilibria_df$branch_id)) {
        sub_df <- equilibria_df[equilibria_df$branch_id == b_id, ]
        st <- as.character(sub_df$stability[1])
        if (nrow(sub_df) >= 2) {
          lines(sub_df$h, sub_df$u_star, col = stab_cols[[st]], lty = stab_ltys[[st]], lwd = 2.4)
        } else {
          points(sub_df$h, sub_df$u_star, col = stab_cols[[st]], pch = 16, cex = 0.8)
        }
      }
      present_stab <- intersect(names(stab_cols), as.character(unique(equilibria_df$stability)))
      if (length(present_stab) > 0) {
        legend(legend_pos, legend = unname(stab_labels[present_stab]),
               col = unname(stab_cols[present_stab]), lty = unname(stab_ltys[present_stab]),
               lwd = 2.4, bg = "white", cex = 0.85)
      }
    }
  }

  if (!is.null(png_file)) {
    png(filename = png_file, width = 1650, height = 1232, res = 220, bg = "white")
    draw_base()
    dev.off()
  }
  if (interactive()) draw_base()

  invisible(list(equilibria = equilibria_df, deriv_text = deriv_text))
}


# === 4. CUBIC HYSTERESIS & STABILITY EXAMPLES (BASE R) ========================

res_cubic <- bifurcation_diagram(
  expression(u - u^3 + h), c(-0.80, 0.80), c(-1.45, 1.45),
  title = "Stage 03a (Base R): Cubic Hysteresis (du/dt = u - u^3 + h)",
  subtitle = "Outer branches stable (solid); middle branch unstable (dashed)",
  png_file = "fig_stage03_cubic_branches.png"
)
cat("--- Stage 03a: Base-R Branch Tracking & Stability ---\n")
cat("Cubic df/du =", res_cubic$deriv_text, "\n")
cat("Cubic equilibria rows:", nrow(res_cubic$equilibria),
    "| Tracked branches:", length(unique(res_cubic$equilibria$branch_id)), "\n")

# Nonhyperbolic and physical-domain stability examples (Logan Sec. 1.3.2):
# 1. Pitchfork origin (0, 0) of du/dt = h*u - u^3 has df/du = 0 but is stabilized by -u^3.
f_pf <- expression(h * u - u^3)[[1]]
df_pf <- D(f_pf, "u")
cat("Pitchfork (0, 0) stability:", classify_stability(f_pf, df_pf, 0, 0, 2.3, deriv_tol = 1e-6)$stability, "\n")

# 2. Competition decay du/dt = -u^2 is half-stable on R (Unstable) yet Stable on u >= 0.
f_dec <- expression(-u^2 + 0 * h)[[1]]
df_dec <- D(f_dec, "u")
cat("Decay du/dt = -u^2 at u* = 0 on R:", classify_stability(f_dec, df_dec, 0, 0, 1, deriv_tol = 1e-6)$stability,
    "| with domain_min = 0:", classify_stability(f_dec, df_dec, 0, 0, 1, domain_min = 0, deriv_tol = 1e-6)$stability, "\n")
