# Independent, fixed-step check of the published Wolfram Language outputs.
# Run from the project root with base R. No package downloads or license needed.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript verify-results.R [results-directory]")
directory <- if (length(args)) args[[1L]] else "results"

# Use the ratio form directly. All states in this particular sweep stay positive.
# Each matrix column is a separate initial condition.
rhs <- function(state, d) {
  tumor <- state[1, ]
  nk <- state[2, ]
  cd8 <- state[3, ]
  ratio <- (cd8 / tumor)^1.25
  loss <- d * tumor * ratio / (0.35 + ratio)
  rbind(
    0.45 * tumor * (1 - tumor) - 0.45 * nk * tumor - loss,
    0.12 - 0.35 * nk + 0.5 * tumor^2 * nk / (0.09 + tumor^2) - 0.35 * nk * tumor,
    -0.25 * cd8 + 0.6 * loss^2 * cd8 / (0.015 + loss^2) - 0.65 * cd8 * tumor + 0.06 * nk * tumor
  )
}

conditions <- c("full", "cd8_loss_disabled")
burdens <- (1:40) / 50
times <- (0:120) / 4
grid <- expand.grid(initial_tumor = burdens, condition = conditions, stringsAsFactors = FALSE)
tracked <- which(grid$initial_tumor == 0.08)
integrate <- function(substeps) {
  step <- 0.25 / substeps
  d <- ifelse(grid$condition == "full", 0.95, 0)
  state <- rbind(grid$initial_tumor, 0.12 / 0.35, 0.04)
  samples <- array(NA_real_, dim = c(3L, length(times), length(tracked)))
  samples[, 1L, ] <- state[, tracked]
  for (i in 2:length(times)) {
    for (j in seq_len(substeps)) {
      k1 <- rhs(state, d)
      k2 <- rhs(state + step * k1 / 2, d)
      k3 <- rhs(state + step * k2 / 2, d)
      k4 <- rhs(state + step * k3, d)
      state <- state + step * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    }
    if (!all(is.finite(state) & state > 0)) stop("Unexpected nonpositive or nonfinite state.")
    samples[, i, ] <- state[, tracked]
  }
  list(endpoint = state[1, ], trajectory = t(matrix(samples, nrow = 3L)))
}

read_results <- function(file, fields) {
  rows <- read.csv(file.path(directory, file), stringsAsFactors = FALSE)
  if (!identical(names(rows), fields) || anyNA(rows) ||
      !all(vapply(rows[-1], is.numeric, logical(1))) || !all(is.finite(as.matrix(rows[-1])))) {
    stop("Invalid schema or nonfinite data in ", file)
  }
  rows
}
endpoints <- read_results("endpoint-sweep.csv",
                          c("condition", "initial_tumor", "final_tumor", "final_to_initial"))
trajectory <- read_results("trajectory.csv",
                           c("condition", "initial_tumor", "time", "tumor", "nk_activity", "cd8_activity"))
# The plot joins rows in file order, so require strictly ordered series.
if (!identical(endpoints$condition, grid$condition) ||
    !identical(endpoints$initial_tumor, grid$initial_tumor)) {
  stop("Expected the complete ordered 40-point sweep for each condition.")
}
if (!identical(trajectory$condition, rep(conditions, each = length(times))) ||
    !all(trajectory$initial_tumor == 0.08) || !identical(trajectory$time, rep(times, 2))) {
  stop("Expected two ordered time series sampled every quarter unit at initial burden 0.08.")
}

compare <- function(label, actual, expected, tolerance) {
  relative <- abs(actual / expected - 1)
  error <- max(relative)
  cat(sprintf("%s: maximum relative difference %.3g\n", label, error))
  if (!is.finite(error) || error > tolerance) {
    stop(sprintf("%s exceeded tolerance %g at row %d", label, tolerance,
                 ((which.max(relative) - 1L) %% NROW(actual)) + 1L))
  }
}

compare("Endpoint ratios", endpoints$final_to_initial,
        endpoints$final_tumor / endpoints$initial_tumor, 1e-12)
compare("Final trajectory samples", trajectory$tumor[trajectory$time == 30],
        endpoints$final_tumor[tracked], 1e-12)
coarse <- integrate(16L)
fine <- integrate(32L)
compare("Step halving, endpoints", coarse$endpoint, fine$endpoint, 1e-7)
compare("Step halving, trajectory", coarse$trajectory, fine$trajectory, 1e-7)
compare("Published endpoints", endpoints$final_tumor, fine$endpoint, 1e-8)
compare("Published trajectories", as.matrix(trajectory[4:6]), fine$trajectory, 1e-8)
cat("Verified 80 endpoints and 242 three-state samples.\n")
