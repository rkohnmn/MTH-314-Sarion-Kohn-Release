# Project:   Automated Bifurcation Diagrams for 1D Autonomous ODEs in R
# Course:    MTH 314 - Applied Math and Modeling (Dr. D'Ovidio)
# Authors:   Robert Thomas Kohn and Melina Sarion
# Goal:      Automate equilibrium solving, stability classification, branch
#            tracking, bifurcation detection, and phase-line plotting for
#            first-order autonomous ODEs du/dt = f(u, h) (Logan Sec. 1.3.2).
# Input:     R expression() using standardized names u (state) and h (parameter).
# ==============================================================================

# === 1. DEFAULT SETTINGS ======================================================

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

# === 3. EQUILIBRIUM SOLVER EXAMPLES (CUBIC & LOGISTIC HARVESTING) =============

summarize_equilibria <- function(f_expr, u_range, h_val, label, n_u = default_n_u) {
  f_body <- f_expr[[1]]
  df_body <- D(f_body, "u")
  u_grid <- seq(u_range[1], u_range[2], length.out = n_u)
  f_scale <- estimate_scale(f_body, u_grid, h_val)
  roots <- find_equilibria(f_body, df_body, u_grid, h_val, f_scale)
  df_vals <- if (length(roots) > 0) eval_ode(df_body, roots, h_val) else numeric(0)
  cat("\n---", label, "(h =", h_val, ") ---\n")
  cat("Symbolic df/du =", paste(trimws(deparse(df_body)), collapse = " "), "\n")
  cat("Roots u*:", if (length(roots) > 0) round(roots, 6) else "none", "\n")
  cat("df/du at u*:", if (length(df_vals) > 0) round(df_vals, 6) else "none", "\n")
  invisible(roots)
}

# 1. Cubic hysteresis at h = 0 (analytical equilibria: -1, 0, 1; df/du: -2, 1, -2)
r_cubic_h0 <- summarize_equilibria(expression(u - u^3 + h), c(-1.5, 1.5), 0.0,
                                   "Cubic Hysteresis")

# 2. Logistic harvesting across two-root, fold, and extinction regimes (Logan Ex. 1.24)
r_harv_010 <- summarize_equilibria(expression(u * (1 - u) - h), c(-0.25, 1.25), 0.10,
                                   "Logistic Harvesting (2 roots)")
r_harv_025 <- summarize_equilibria(expression(u * (1 - u) - h), c(-0.25, 1.25), 0.25,
                                   "Logistic Harvesting (fold root)")
r_harv_035 <- summarize_equilibria(expression(u * (1 - u) - h), c(-0.25, 1.25), 0.35,
                                   "Logistic Harvesting (0 roots)")

# 3. Sample parameter sweep across [-0.10, 0.40]
h_preview <- seq(-0.10, 0.40, length.out = 6)
u_harv <- seq(-0.25, 1.25, length.out = default_n_u)
f_harv_b <- expression(u * (1 - u) - h)[[1]]
df_harv_b <- D(f_harv_b, "u")
f_harv_scale <- estimate_scale(f_harv_b, u_harv, h_preview)
counts_harv <- sapply(h_preview, function(hv) {
  length(find_equilibria(f_harv_b, df_harv_b, u_harv, hv, f_harv_scale))
})
cat("\nHarvesting equilibrium counts across h =", round(h_preview, 2), ":", counts_harv, "\n")
