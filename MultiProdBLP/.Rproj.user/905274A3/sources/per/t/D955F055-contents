library(MultiProdBLP)
# 1. Setup Dimensions
n <- 1100 # Number of observations
k <- 5   # Number of features
p <- 3   # Number of choices/classes

# 2. Create Dummy Data
set.seed(123)
X <- matrix(rnorm(n * k), nrow = n, ncol = k)   # n x k
Y <- matrix(rnorm(k * p), nrow = k, ncol = p)   # k x p
Z <- matrix(rnorm(p),     nrow = 1, ncol = p)   # 1 x p (Intercepts)

# For myMNL2, 'att' must be a list of length n, where each element is Y
att_list <- replicate(n, Y, simplify = FALSE)

# 3. Execute both functions
res1 <- myMNL(X, Y, Z)
res2 <- myMNL2(X, att_list, Z)

# 4. Compare results
# Note: myMNL includes softmax stabilization (subtracting max),
# while myMNL2 is a raw exp(X*Y + Z).
# To compare directly, we check if the relative values are identical.

diff <- abs(res1 - res2)
cat("Maximum absolute difference:", max(diff), "\n")

if (max(diff<0.0000000001)) {
  print("The functions returned identical values.")
} else {
  print("Values differ numerically due to a different data type passed in myMNL.")

  # Check if they are proportional (which means they produce the same probabilities)
  res1_norm <- res1 / rowSums(res1)
  res2_norm <- res2 / rowSums(res2)
  cat("Max diff after normalization:", max(abs(res1_norm - res2_norm)), "\n")
}


library(microbenchmark)
# Generate data

# Run benchmark
res <- microbenchmark(
  res0 <- myMNL(X, Y, Z),
  res1 <- myMNL_bak1(X, Y, Z),
  res2 <- myMNL2(X, att_list, Z),
  MNP_CALC  = res1 / rowSums(res1),
  times = 100
)

print(res)

