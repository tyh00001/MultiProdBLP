# Small values to avoid overflow
test_x <- matrix(rnorm(4), 2, 2)
test_y <- matrix(rnorm(4), 2, 2)
test_z <- matrix(0, 1, 2)
listY=list(test_y)
# Get results
res1 <- myMNL(test_x, test_y, test_z)
res2 <- myMNL1(test_x, test_y, test_z)
res2 <- myMNL2(test_x, listY, test_z)

# Normalize both manually in R correctly
norm1 <- res1 / rowSums(res1)
norm2 <- res2 / rowSums(res2)

# They should now be identical
all.equal(norm1, norm2)
