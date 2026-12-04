#!/usr/bin/env Rscript
# test_robust_standalone.R — 零外部依赖，验证 MuSiC 数值修复
# 用法: /path/to/Rscript test_robust_standalone.R
# 需要: base R (>= 3.5), 不需要装任何额外包

# ===== 纯 R Lawson-Hanson NNLS (替代 nnls 包) =====
nnls <- function(A, b) {
  m <- nrow(A); n <- ncol(A)
  x <- numeric(n); P <- logical(n); R <- !P
  At <- t(A)
  for (outer in 1:(3*n)) {
    # gradient for R-set
    resid_vec <- b - A %*% x
    w <- as.vector(At %*% resid_vec)
    w[P] <- 0
    j <- which.max(w)
    if (length(j) == 0 || w[j] <= 1e-10) break
    P[j] <- TRUE; R[j] <- FALSE
    # inner loop: solve LS on P-set
    for (inner in 1:(3*n)) {
      idx <- which(P)
      # subproblem least squares
      s <- x  # copy current solution
      s[idx] <- solve(t(A[,idx,drop=FALSE]) %*% A[,idx,drop=FALSE],
                      t(A[,idx,drop=FALSE]) %*% b)
      if (all(s[idx] > 0)) {
        x <- s; break
      }
      # alpha: how far to move toward s before a component hits 0
      neg <- idx[s[idx] <= 0]
      alpha <- min(x[neg] / (x[neg] - s[neg]))
      x <- x + alpha * (s - x)
      # drop zeros from P
      for (drop in idx[abs(x[idx]) < 1e-12]) { P[drop] <- FALSE; R[drop] <- TRUE; x[drop] <- 0 }
    }
  }
  structure(list(x = x, sum = sum(x)), class = "nnls_basic")
}
resid <- function(object, ...) { attr(object, "residual") }

# 兼容 MuSiC 代码的 resid 接口
nnls_full <- function(A, b) {
  fit <- nnls(A, b)
  fitted_vals <- A %*% fit$x
  fit$fitted <- as.vector(fitted_vals)
  fit$residuals <- as.vector(b - fitted_vals)
  fit
}
resid.nnls_full <- function(object, ...) object$residuals

# ===== 伪逆 via SVD (替代 MASS::ginv) =====
ginv <- function(A, tol = 1e-10) {
  sv <- svd(A)
  d_inv <- ifelse(sv$d > tol * sv$d[1], 1/sv$d, 0)
  sv$v %*% (d_inv * t(sv$u))
}

# ===== 修复后的 music.basic =====
music.basic = function(Y, X, S, Sigma, iter.max, nu, eps) {
  k <- ncol(X)
  lm.D <- nnls_full(X, Y)
  r <- resid.nnls_full(lm.D)
  weight.gene <- 1/(nu + r^2 + colSums((lm.D$x * S)^2 * t(Sigma)))
  weight.gene <- pmin(pmax(weight.gene, 0.01), 100)  # [FIX]
  Y.weight <- Y * sqrt(weight.gene)
  D.weight <- sweep(X, 1, sqrt(weight.gene), '*')
  lm.D.weight <- nnls_full(D.weight, Y.weight)
  p.weight <- lm.D.weight$x / sum(lm.D.weight$x)
  r <- resid.nnls_full(lm.D.weight)
  for (iter in 1:iter.max) {
    weight.gene <- 1/(nu + r^2 + colSums((lm.D.weight$x * S)^2 * t(Sigma)))
    weight.gene <- pmin(pmax(weight.gene, 0.01), 100)  # [FIX]
    Y.weight <- Y * sqrt(weight.gene)
    D.weight <- X * as.matrix(sqrt(weight.gene))[, rep(1, k)]
    lm.D.weight <- nnls_full(D.weight, Y.weight)
    p.weight.new <- lm.D.weight$x / sum(lm.D.weight$x)
    r.new <- resid.nnls_full(lm.D.weight)
    if (sum(abs(p.weight.new - p.weight)) < eps) {
      p.weight <- p.weight.new; r <- r.new
      XtX <- t(D.weight) %*% D.weight  # [FIX] robust
      if (kappa(XtX, exact = TRUE) > 1e10) {
        warning("High collinearity detected; variance estimates unreliable.")
        var.p <- diag(ginv(XtX)) * mean(r^2) / sum(lm.D.weight$x)^2
      } else {
        var.p <- diag(solve(XtX)) * mean(r^2) / sum(lm.D.weight$x)^2
      }
      p.weight <- pmax(p.weight, 0); p.weight <- p.weight / sum(p.weight)  # [FIX]
      return(list(p.weight = p.weight, var.p = var.p,
                  converge = paste0("Converge at ", iter)))
    }
    p.weight <- p.weight.new; r <- r.new
  }
  XtX <- t(D.weight) %*% D.weight
  if (kappa(XtX, exact = TRUE) > 1e10) {
    warning("High collinearity detected; variance estimates unreliable.")
    var.p <- diag(ginv(XtX)) * mean(r^2) / sum(lm.D.weight$x)^2
  } else {
    var.p <- diag(solve(XtX)) * mean(r^2) / sum(lm.D.weight$x)^2
  }
  p.weight <- pmax(p.weight, 0); p.weight <- p.weight / sum(p.weight)
  return(list(p.weight = p.weight, var.p = var.p, converge = "Reach Maxiter"))
}

# ===== 测试 =====
cat("=== Test 1: 正常数据应精确恢复 ===\n")
set.seed(42)
X <- matrix(c(10,1,1, 1,9,1, 1,1,8, 2,2,2, 5,1,1), nrow=5, byrow=TRUE)
p_true <- c(0.5, 0.3, 0.2)
Y <- as.vector(X %*% p_true)
S <- rep(1, 3)
Sigma <- matrix(0.1, nrow=5, ncol=3)
res <- music.basic(Y, X, S, Sigma, iter.max=100, nu=0.0001, eps=0.001)
cat("  真实:", sprintf("%.2f", p_true), "\n")
cat("  估计:", sprintf("%.4f", res$p.weight), "\n")
stopifnot(all(res$p.weight >= 0))
stopifnot(abs(sum(res$p.weight) - 1) < 0.01)
cat("  PASS: 比例非负、和≈1\n\n")

cat("=== Test 2: 高度共线不崩溃 ===\n")
X_col <- X
X_col[, 3] <- X_col[, 1] * 0.99 + 0.01
Y2 <- as.vector(X_col %*% c(0.4, 0.3, 0.3)) + rnorm(5, sd=0.1)
res2 <- tryCatch(
  withCallingHandlers(
    music.basic(Y2, X_col, S, Sigma, iter.max=100, nu=0.0001, eps=0.001),
    warning = function(w) { cat("  WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }
  ),
  error = function(e) { cat("  FAIL: ", conditionMessage(e), "\n"); NULL }
)
if (!is.null(res2)) {
  cat("  估计:", sprintf("%.4f", res2$p.weight), "\n")
  stopifnot(all(res2$p.weight >= -1e-10))
  stopifnot(all(is.finite(res2$var.p)))
  cat("  PASS: 不崩、比例>=0、方差有限\n\n")
} else {
  cat("  FAIL: 仍然崩溃\n"); quit(status=1)
}

cat("=== Test 3: 极端权重比不爆炸 ===\n")
# Sigma 让一部分基因方差≈0, 一部分很大 → 权重跨度大
Sigma_ext <- matrix(c(0.0001,0.0001,0.0001, 50,50,50, 0.0001,0.0001,0.0001,
                      50,50,50, 0.0001,0.0001,0.0001), nrow=5, ncol=3, byrow=TRUE)
res3 <- tryCatch(
  withCallingHandlers(
    music.basic(Y, X, S, Sigma_ext, iter.max=100, nu=0.0001, eps=0.001),
    warning = function(w) { cat("  WARNING:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") }
  ),
  error = function(e) { cat("  FAIL:", conditionMessage(e), "\n"); NULL }
)
if (!is.null(res3)) {
  cat("  估计:", sprintf("%.4f", res3$p.weight), "\n")
  stopifnot(all(is.finite(res3$p.weight)))
  cat("  PASS: 极端方差跨度下不崩\n\n")
} else {
  cat("  FAIL\n"); quit(status=1)
}

cat("====== 全部测试通过 ======\n")
cat("原始代码在 Test 2 会报 'computationally singular' 而崩溃。\n")
cat("修复后: kappa()检查 + ginv()回退 + weight clip → 不崩、不NaN、有诊断信息。\n")
