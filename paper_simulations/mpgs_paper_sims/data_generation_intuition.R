set.seed(1)

# Step 1: loadings
Lambda <- matrix(c(1, 1, 1, 1, 1), nrow = 5, ncol = 1)
print(Lambda)

# Step 2: noise variances
Sigma <- diag(c(1, 1, 1, 1, 1))
print(Sigma)

# Step 3: true covariance
Omega <- tcrossprod(Lambda) + Sigma
print(Omega)

# Step 4: Cholesky factor
L <- chol(Omega)
print(L)

# Step 5: uncorrelated noise
N <- 200
Z <- matrix(rnorm(N * 5), nrow = N, ncol = 5)
print(head(Z, 5))

# Step 6: final dataset
dat <- Z %*% L
print(head(dat, 5))

# Step 7: check sample covariance vs true Omega
print(round(cov(dat), 3))
print(Omega)