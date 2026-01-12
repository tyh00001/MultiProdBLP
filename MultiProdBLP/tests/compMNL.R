# -----------------------------
# Synthetic data generator
# -----------------------------
nsz = 50
generate_test_data <- function(n = nsz, k = 10, p = 5) {

  # Covariates
  x <- matrix(rnorm(n * k), n, k)

  # Coefficients
  y <- matrix(rnorm(k * p), k, p)

  # Alternative-specific constants
  z <- matrix(rnorm(p), 1, p)

  # List of matrices for MNP_CALC1
  att <- lapply(1:n, function(i) matrix(rnorm(k * p), k, p))

  list(x = x, y = y, z = z, att = att)
}

library(microbenchmark)
# Generate data
dat <- generate_test_data(n = nsz, k = 10, p = 5)

# Run benchmark
res <- microbenchmark(
  MNP_CALC  = myMNL(dat$x, dat$y, dat$z),
  MNP_CALC1 = myMNL2(dat$x, dat$y, dat$z),
  times = 2000
)

print(res)

out1 <- myMNL(dat$x, dat$y, dat$z)
out2 <- myMNL1(dat$x, dat$y, dat$z)

max(abs(out1 - out2))
