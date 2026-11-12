# ==============================================================================
# Project:   Automated Bifurcation Diagrams for 1D Autonomous ODEs in R
# Course:    MTH 314 - Applied Math and Modeling (Dr. D'Ovidio)
# Authors:   Robert Thomas Kohn and Melina Sarion
# Stage:     01 - Initial Logistic Harvesting Prototype (Logan Ex. 1.24)
# ==============================================================================

# Initial equilibrium test on constant-effort logistic harvesting:
#   du/dt = f(u, h) = u * (1 - u) - h
# Analytical equilibria satisfy u* = (1 +/- sqrt(1 - 4 * h)) / 2 for h <= 0.25,
# coalescing at the saddle-node bifurcation (h*, u*) = (0.25, 0.50).
f_harvest <- function(u, h) u * (1 - u) - h
df_harvest <- function(u, h) 1 - 2 * u

# Parameter grid across [-0.10, 0.40] spanning two-root, fold, and zero-root regimes
h_grid <- seq(-0.10, 0.40, length.out = 200)

cat("--- Stage 01: Logistic Harvesting Equilibrium Check ---\n")
cat("Parameter grid size:", length(h_grid), "points on [", min(h_grid), ",", max(h_grid), "]\n")
cat("Fold check at (h = 0.25, u = 0.50): f =", f_harvest(0.50, 0.25),
    "| df/du =", df_harvest(0.50, 0.25), "\n")

# Endpoint evaluation at h = 0.10 across u in [-0.5, 1.5]
f_left <- f_harvest(-0.5, 0.10)
f_right <- f_harvest(1.5, 0.10)
cat("At h = 0.10: f(-0.5) =", f_left, ", f(1.5) =", f_right, "\n")

# Single-interval uniroot() fails when two roots sit between same-sign endpoints
single_check <- tryCatch(
  uniroot(f_harvest, interval = c(-0.5, 1.5), h = 0.10),
  error = function(e) paste("Expected uniroot limitation:", e$message)
)
cat(single_check, "\n")
