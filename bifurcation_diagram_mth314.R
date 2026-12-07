# ==============================================================================
# Project:   Automated Bifurcation Diagrams for 1D Autonomous ODEs in R
# Course:    MTH 314 - Applied Math and Modeling (Dr. D'Ovidio)
# Authors:   Robert Thomas Kohn and Melina Sarion
# Goal:      Automate equilibrium solving, stability classification, branch
#            tracking, bifurcation detection, and phase-line plotting for
#            first-order autonomous ODEs du/dt = f(u, h) (Logan Sec. 1.3.2).
# Input:     R expression() using standardized names u (state) and h (parameter).
# ==============================================================================

# === 1. PACKAGES & DEFAULT SETTINGS ===========================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

# Default grid resolution and Brent root tolerance for uniroot()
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


# --- 2.5 Locate & Confirm Bifurcation Points (f = 0 and df/du = 0) ------------

# Minimize dimensionless G(u, h) = (f / f_scale)^2 + (df / df_scale)^2 with Nelder-Mead
# from count-jump steps, branch extrema of |df/du|, and branch df/du sign changes.
# Verify both residuals inside the domain (rejecting exterior folds unless G = 0 holds
# directly on an explicit physical domain boundary) and confirm a local change across h*.
locate_bifurcations <- function(eq_df, f_body, df_body, h_range, search_bounds,
                                plot_u_span, f_scale, df_scale, deriv_tol,
                                domain_min = -Inf, domain_max = Inf) {
  empty_df <- data.frame(h_bif = numeric(0), u_bif = numeric(0),
                         f_val = numeric(0), df_val = numeric(0))

  counts <- as.numeric(table(factor(eq_df$h_step, levels = seq_len(max(eq_df$h_step)))))
  jumps <- which(abs(diff(counts)) > 0)
  seed_idx <- which(eq_df$h_step %in% unique(c(jumps, jumps + 1)))

  for (b_id in unique(eq_df$branch_id)) {
    b_rows <- which(eq_df$branch_id == b_id)
    b_rows <- b_rows[order(eq_df$h_step[b_rows])]
    seed_idx <- c(seed_idx, b_rows[which.min(abs(eq_df$df_du[b_rows]))])
    for (m in seq_len(length(b_rows) - 1)) {
      if (eq_df$df_du[b_rows[m]] * eq_df$df_du[b_rows[m + 1]] <= 0) {
        seed_idx <- c(seed_idx, b_rows[m], b_rows[m + 1])
      }
    }
  }
  seed_idx <- unique(seed_idx)
  if (length(seed_idx) == 0) return(empty_df)

  obj_fn <- function(p) {
    f_v <- eval_ode(f_body, p[1], p[2]) / f_scale
    df_v <- eval_ode(df_body, p[1], p[2]) / df_scale
    if (!is.finite(f_v) || !is.finite(df_v)) return(1e30)
    f_v^2 + df_v^2
  }

  h_span <- diff(h_range)
  search_u_span <- diff(search_bounds)

  # Only rescue a candidate slightly outside a finite physical wall (domain_min / domain_max)
  # if {f = 0, df/du = 0} actually holds directly on that physical wall.
  snap_physical_wall <- function(u_wall, u_hit, h_hit, opt_val) {
    if (abs(u_hit - u_wall) > 1e-4 * search_u_span) return(NULL)
    bnd <- optimize(function(ht) obj_fn(c(u_wall, ht)),
                    interval = c(h_hit - 0.01 * h_span, h_hit + 0.01 * h_span),
                    tol = 1e-12)
    f_b <- eval_ode(f_body, u_wall, bnd$minimum)
    df_b <- eval_ode(df_body, u_wall, bnd$minimum)
    if (is.finite(f_b) && is.finite(df_b) &&
        abs(f_b) <= 1e-8 * f_scale && abs(df_b) <= 1e-8 * df_scale &&
        bnd$objective <= 10 * opt_val + 1e-20) {
      list(h_bif = bnd$minimum, u_bif = u_wall, f_val = f_b, df_val = df_b, obj = bnd$objective)
    } else {
      NULL
    }
  }

  best_hits <- list()

  for (idx in seed_idx) {
    opt <- tryCatch(
      optim(c(eq_df$u_star[idx], eq_df$h[idx]), obj_fn, method = "Nelder-Mead",
            control = list(reltol = 1e-14, maxit = 1000)),
      error = function(e) NULL
    )
    if (is.null(opt)) next

    u_hit <- opt$par[1]
    h_hit <- opt$par[2]
    f_hit <- eval_ode(f_body, u_hit, h_hit)
    df_hit <- eval_ode(df_body, u_hit, h_hit)

    in_h <- h_hit >= h_range[1] - 1e-4 * h_span && h_hit <= h_range[2] + 1e-4 * h_span
    valid_res <- is.finite(f_hit) && is.finite(df_hit) &&
                 abs(f_hit) <= 1e-5 * f_scale && abs(df_hit) <= 1e-5 * df_scale
    if (!in_h || !valid_res) next

    cand <- list(h_bif = h_hit, u_bif = u_hit, f_val = f_hit, df_val = df_hit, obj = opt$value)

    if (is.finite(domain_min) && u_hit < domain_min) {
      cand <- snap_physical_wall(domain_min, u_hit, h_hit, opt$value)
    } else if (u_hit < search_bounds[1] - 1e-4 * search_u_span) {
      cand <- NULL
    }
    if (!is.null(cand)) {
      if (is.finite(domain_max) && cand$u_bif > domain_max) {
        cand <- snap_physical_wall(domain_max, cand$u_bif, cand$h_bif, cand$obj)
      } else if (cand$u_bif > search_bounds[2] + 1e-4 * search_u_span) {
        cand <- NULL
      }
    }
    if (is.null(cand)) next

    matched <- 0
    for (b in seq_along(best_hits)) {
      d <- sqrt(((cand$h_bif - best_hits[[b]]$h_bif) / h_span)^2 +
                ((cand$u_bif - best_hits[[b]]$u_bif) / search_u_span)^2)
      if (d < 0.002) {
        matched <- b
        break
      }
    }
    if (matched == 0) {
      best_hits[[length(best_hits) + 1]] <- cand
    } else if (cand$obj < best_hits[[matched]]$obj) {
      best_hits[[matched]] <- cand
    }
  }
  if (length(best_hits) == 0) return(empty_df)

  probe_window <- function(u_win, h_probe) {
    r <- find_equilibria(f_body, df_body, u_win, h_probe, f_scale)
    s <- if (length(r) > 0) {
      classify_stability(f_body, df_body, r, h_probe, plot_u_span, domain_min, domain_max, deriv_tol)$stability
    } else {
      character(0)
    }
    list(r = r, s = s)
  }

  # Confirm local change without stepping across any neighboring candidate
  all_h <- unlist(lapply(best_hits, function(x) x$h_bif))
  du_chk <- 0.06 * search_u_span
  confirmed <- list()

  for (b in seq_along(best_hits)) {
    pt <- best_hits[[b]]
    other_dh <- abs(all_h[-b] - pt$h_bif)
    distinct_dh <- other_dh[other_dh > 1e-5 * h_span]
    dh_chk <- if (length(distinct_dh) > 0) min(0.0025 * h_span, 0.4 * min(distinct_dh)) else 0.0025 * h_span

    u_win <- seq(max(search_bounds[1], pt$u_bif - du_chk),
                 min(search_bounds[2], pt$u_bif + du_chk), length.out = 120)
    left <- probe_window(u_win, pt$h_bif - dh_chk)
    right <- probe_window(u_win, pt$h_bif + dh_chk)

    changed <- length(left$r) != length(right$r) || !identical(left$s, right$s)
    swapped <- length(left$r) > 0 && length(right$r) > 0 &&
      left$s[which.min(abs(left$r - pt$u_bif))] != right$s[which.min(abs(right$r - pt$u_bif))]
    if (changed || swapped) {
      confirmed[[length(confirmed) + 1]] <- data.frame(
        h_bif = pt$h_bif, u_bif = pt$u_bif, f_val = pt$f_val, df_val = pt$df_val
      )
    }
  }

  if (length(confirmed) == 0) return(empty_df)
  bif_df <- bind_rows(confirmed)
  bif_df <- bif_df[order(bif_df$h_bif, bif_df$u_bif), ]
  rownames(bif_df) <- NULL
  bif_df
}


# === 3. MAIN SOLVER & BIFURCATION DIAGRAM FUNCTION ============================

bifurcation_diagram <- function(f_expr, h_range, u_range,
                                n_h = default_n_h, n_u = default_n_u,
                                domain_min = -Inf, domain_max = Inf,
                                title = NULL, subtitle = NULL,
                                legend_pos = "topleft") {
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
  equilibria_df <- bind_rows(row_list)

  # 6-7. Track continuous branches and locate confirmed bifurcation points
  bif_points_df <- data.frame(h_bif = numeric(0), u_bif = numeric(0),
                              f_val = numeric(0), df_val = numeric(0))
  if (nrow(equilibria_df) > 0) {
    max_u_jump <- 2.5 * diff(search_bounds) / sqrt(n_h)
    equilibria_df <- track_branches(equilibria_df, max_u_jump) %>%
      arrange(branch_id, h) %>%
      mutate(stability = factor(stability, levels = c("Stable", "Unstable", "Inconclusive")))
    bif_points_df <- locate_bifurcations(
      equilibria_df, f_body, df_body, h_range, search_bounds,
      u_span, f_scale, df_scale, deriv_tol, domain_min, domain_max
    )
  } else {
    warning("No equilibria f(u*, h) = 0 were found in the specified domain.")
  }

  # 8. Place vertical phase-line flow arrows inside open intervals between equilibria
  h_slices <- seq(h_range[1] + 0.08 * diff(h_range),
                  h_range[2] - 0.08 * diff(h_range), length.out = 7)
  arrow_len <- 0.045 * u_span
  arrow_rows <- list()
  for (h_s in h_slices) {
    corridors <- c(search_bounds[1], find_equilibria(f_body, df_body, u_grid, h_s, f_scale), search_bounds[2])
    for (m in seq_len(length(corridors) - 1)) {
      gap <- corridors[m + 1] - corridors[m]
      if (gap >= 0.08 * u_span) {
        n_arr <- max(1, min(3, floor(gap / (0.20 * u_span))))
        u_pts <- seq(corridors[m], corridors[m + 1], length.out = n_arr + 2)[2:(n_arr + 1)]
        for (u_a in u_pts) {
          f_here <- eval_ode(f_body, u_a, h_s)
          if (is.finite(f_here) && abs(f_here) > 1e-12 * f_scale) {
            dir_s <- ifelse(f_here > 0, 1, -1)
            arrow_rows[[length(arrow_rows) + 1]] <- data.frame(
              h = h_s, y0 = u_a - 0.45 * dir_s * arrow_len, y1 = u_a + 0.45 * dir_s * arrow_len
            )
          }
        }
      }
    }
  }
  arrow_df <- bind_rows(arrow_rows)

  # 9. Build layered ggplot2 bifurcation diagram
  if (is.null(title)) {
    title <- paste0("Bifurcation Diagram: du/dt = ", paste(trimws(deparse(f_body)), collapse = " "))
  }
  p_diagram <- ggplot() +
    geom_hline(yintercept = 0, color = "gray75", linetype = "dotted") +
    geom_vline(xintercept = 0, color = "gray75", linetype = "dotted")

  if (nrow(arrow_df) > 0) {
    p_diagram <- p_diagram +
      geom_segment(data = arrow_df, aes(x = h, y = y0, xend = h, yend = y1),
                   arrow = arrow(length = unit(0.11, "cm"), angle = 24),
                   color = "gray68", linewidth = 0.45)
  }

  if (nrow(equilibria_df) > 0) {
    branch_counts <- count(equilibria_df, branch_id, name = "n_pts")
    plot_df <- left_join(equilibria_df, branch_counts, by = "branch_id")
    line_df <- filter(plot_df, n_pts >= 2)
    point_df <- filter(plot_df, n_pts == 1)
    if (nrow(line_df) > 0) {
      p_diagram <- p_diagram +
        geom_line(data = line_df, aes(x = h, y = u_star, group = branch_id,
                                      color = stability, linetype = stability), linewidth = 1.1)
    }
    if (nrow(point_df) > 0) {
      p_diagram <- p_diagram +
        geom_point(data = point_df, aes(x = h, y = u_star, color = stability), size = 1.4)
    }
  }

  if (nrow(bif_points_df) > 0) {
    # Round displayed coordinates only; keep underlying numerical results untouched
    bif_plot_df <- bif_points_df %>%
      mutate(
        h_lbl = ifelse(abs(h_bif) < 5e-3, 0, h_bif),
        u_lbl = ifelse(abs(u_bif) < 5e-3, 0, u_bif),
        lbl = sprintf("(%0.2f, %0.2f)", h_lbl, u_lbl),
        hjust = ifelse(abs(u_lbl) < 1e-3 | h_lbl < -1e-3, 1.12, -0.2),
        vjust = ifelse(abs(u_lbl) < 1e-3, -0.8, 0.4)
      )
    p_diagram <- p_diagram +
      geom_point(data = bif_plot_df, aes(x = h_bif, y = u_bif, fill = "Bifurcation Point"),
                 shape = 21, color = "black", size = 3.2, stroke = 0.9) +
      geom_text(data = bif_plot_df, aes(x = h_bif, y = u_bif, label = lbl,
                                        hjust = hjust, vjust = vjust), size = 3.0, fontface = "bold")
  }

  stab_colors <- c("Stable" = "#1B4F72", "Unstable" = "#B03A2E", "Inconclusive" = "#7D6608")
  stab_lines <- c("Stable" = "solid", "Unstable" = "dashed", "Inconclusive" = "dotted")
  stab_labels <- c("Stable" = "Stable (solid)",
                   "Unstable" = "Unstable (dashed)",
                   "Inconclusive" = "Inconclusive (dotted)")
  present_stab <- if (nrow(equilibria_df) > 0) {
    intersect(names(stab_colors), as.character(unique(equilibria_df$stability)))
  } else {
    character(0)
  }

  if (length(present_stab) > 0) {
    p_diagram <- p_diagram +
      scale_color_manual(name = NULL, values = stab_colors, breaks = present_stab,
                         labels = stab_labels[present_stab]) +
      scale_linetype_manual(name = NULL, values = stab_lines, breaks = present_stab,
                            labels = stab_labels[present_stab])
  }
  if (nrow(bif_points_df) > 0) {
    p_diagram <- p_diagram +
      scale_fill_manual(name = NULL, values = c("Bifurcation Point" = "#F39C12"))
  }

  leg_coords <- if (legend_pos == "topright") c(0.98, 0.98) else c(0.02, 0.98)
  leg_just <- if (legend_pos == "topright") c(1, 1) else c(0, 1)

  p_diagram <- p_diagram +
    coord_cartesian(xlim = h_range, ylim = u_range) +
    labs(title = title, subtitle = subtitle, x = "Parameter (h)", y = "Equilibrium State (u*)") +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 10.5),
      plot.subtitle = element_text(size = 8.5, color = "gray30"),
      panel.grid.minor = element_blank(),
      legend.background = element_rect(fill = "white", color = "gray70", linewidth = 0.4),
      legend.margin = margin(2, 5, 2, 5),
      legend.box.spacing = unit(2, "pt"),
      legend.key.height = unit(0.35, "cm"),
      legend.text = element_text(size = 7.5),
      legend.position = "inside",
      legend.position.inside = leg_coords,
      legend.justification = leg_just
    )

  if (interactive()) print(p_diagram)
  invisible(list(equilibria = equilibria_df, bif_points = bif_points_df,
                 plot = p_diagram, deriv_text = deriv_text))
}


# === 4. DEMONSTRATION MODELS (LOGAN SECTION 1.3.2 & EXTENSION) ================

run_demo <- function(f_expr, h_range, u_range, title, subtitle,
                     legend_pos = "topleft", n_h = default_n_h, n_u = default_n_u) {
  res <- bifurcation_diagram(f_expr, h_range, u_range, n_h = n_h, n_u = n_u,
                             title = title, subtitle = subtitle, legend_pos = legend_pos)
  cat("\n---", title, "---\n")
  cat("Derivative df/du =", res$deriv_text, "\n")
  print(round(res$bif_points, 5))
  res
}

# Model 1: Cubic Hysteresis (Logan Ex. 14 with r = 1, p. 93; Ex. 6 uses opposite cubic sign)
# Two saddle-node folds at h = +/-2/(3*sqrt(3)) create a bistable S-shaped curve.
res_cubic <- run_demo(
  expression(u - u^3 + h), c(-0.80, 0.80), c(-1.45, 1.45),
  "Model 1: Cubic Hysteresis (du/dt = u - u^3 + h)",
  "Outer branches stable (solid); middle branch unstable (dashed)", "topleft"
)

# Model 2: Supercritical Pitchfork (Logan Ex. 8b, p. 92)
# At (0, 0), u* = 0 changes from stable to unstable and splits into u* = +/-sqrt(h).
# At h = 0, df/du = 0, but nonlinear flow of -u^3 still pulls states to u* = 0.
res_pitchfork <- run_demo(
  expression(h * u - u^3), c(-0.60, 1.00), c(-1.15, 1.15),
  "Model 2: Supercritical Pitchfork (du/dt = h*u - u^3)",
  "Pitchfork bifurcation at (0, 0) into stable symmetric branches", "topleft"
)

# Model 3: Plant-Herbivore Grazing (Logan Ex. 1.25, c = 3, pp. 83-85)
# Transcritical exchange at (1, 0) and fold at (4/3, 1/3); u < 0 is mathematical extension.
res_grazing <- run_demo(
  expression(u * (1 - u) - (h * u) / (1 + 3 * u)), c(0.00, 1.65), c(-0.20, 1.10),
  "Model 3: Plant-Herbivore Grazing (Logan Ex. 1.25, c = 3)",
  "Transcritical at (1, 0) and fold at (4/3, 1/3); biological domain u >= 0", "topright"
)

# Model 4: Logistic Harvesting (Logan Ex. 1.24, pp. 81-83)
# Equilibria u* = (1 +/- sqrt(1 - 4h))/2 coalesce at (0.25, 0.50); none exist for h > 0.25.
res_harvest <- run_demo(
  expression(u * (1 - u) - h), c(-0.10, 0.40), c(-0.25, 1.25),
  "Model 4: Logistic Harvesting (Logan Ex. 1.24)",
  "Upper branch stable, lower unstable, fold at (0.25, 0.50); none for h > 0.25", "topright"
)

# Model 5: Nested Pitchfork (7th-Degree Tree)
# Factored terms yield u = 0, u^2 = h at (0, 0), and (u^2 - h)^2 = h - 0.4 at (0.4, +/-sqrt(0.4)),
# giving 1 -> 3 -> 7 equilibria (higher grid resolution resolves tight inner curves cleanly).
res_tree <- run_demo(
  expression(-u * (u^2 - h) * ((u^2 - h)^2 - (h - 0.4))), c(-0.20, 0.80), c(-1.40, 1.40),
  "Model 5: Nested Pitchfork (7th-Degree Tree)",
  "Secondary splits at (0.40, +/-0.63) produce 1 -> 3 -> 7 equilibria",
  "topleft", n_h = 600, n_u = 1000
)


# === 5. EXPORT 2x2 COMPARISON PANEL & STANDALONE FIGURES ======================

panel_plot <- (res_cubic$plot | res_pitchfork$plot) /
              (res_grazing$plot | res_harvest$plot) +
  plot_annotation(title = "MTH 314 Final Project: Automated Bifurcation Diagrams in R (Kohn & Sarion)")

ggsave("bifurcation_diagrams_mth314_panel.png", panel_plot, width = 11, height = 8.2, dpi = 220, bg = "white")
ggsave("fig1_cubic_hysteresis.png", res_cubic$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig2_supercritical_pitchfork.png", res_pitchfork$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig3_plant_herbivore_grazing.png", res_grazing$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig4_logistic_harvesting.png", res_harvest$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
ggsave("fig5_nested_pitchfork_tree.png", res_tree$plot, width = 7.5, height = 5.6, dpi = 220, bg = "white")
