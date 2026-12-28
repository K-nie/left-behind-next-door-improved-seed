# Two-way fixed-effects estimator with EA-clustered SEs (alternating projections). Sourced by 10 and 13.
# Optional survey weights (weighted demeaning and WLS) and a choice of cluster variable.
demean2 <- function(M, f1, f2, w = NULL, tol = 1e-8, it = 500) {   # alternating projections for two sets of fixed effects
  M <- as.matrix(M); if (is.null(w)) w <- rep(1, nrow(M))
  wav <- function(v, f) { s <- rowsum(v * w, f); sw <- rowsum(w, f); (s / sw)[as.character(f), 1] }
  for (k in seq_len(it)) { M0 <- M
    M <- M - apply(M, 2, wav, f = f1); M <- M - apply(M, 2, wav, f = f2)
    if (max(abs(M - M0)) < tol) break }
  M
}
fe_fit <- function(x, y, xs, weights = NULL, cluster = "ea_id_merge") {
  need <- unique(c(y, xs, "hh_id_merge", "region_wave", cluster, weights))
  x <- x[complete.cases(x[, need]), ]
  x <- x |> mutate(hh_id_merge = paste(country, hh_id_merge), cl_ = paste(country, .data[[cluster]])) |>
    group_by(hh_id_merge) |> filter(n() >= 2) |> ungroup()
  if (nrow(x) < 200) return(NULL)
  w <- if (is.null(weights)) rep(1, nrow(x)) else x[[weights]] / mean(x[[weights]])
  Z <- demean2(cbind(x[[y]], as.matrix(x[, xs])), x$hh_id_merge, x$region_wave, w)
  yy <- Z[, 1]; X <- Z[, -1, drop = FALSE]; colnames(X) <- xs
  b <- solve(crossprod(X * w, X), crossprod(X * w, yy)); e <- as.vector(yy - X %*% b)
  cl <- x$cl_; G <- length(unique(cl)); n <- nrow(X); k <- ncol(X) + length(unique(x$region_wave)) - 1   # household FE nested in clusters are not counted (Cameron and Miller 2015)
  meat <- Reduce(`+`, lapply(split(seq_len(n), cl), function(i) { s <- crossprod(X[i, , drop = FALSE] * w[i], e[i]); s %*% t(s) }))
  bread <- solve(crossprod(X * w, X)); V <- bread %*% meat %*% bread * (G / (G - 1)) * ((n - 1) / (n - k))
  se <- sqrt(diag(V))
  data.frame(term = xs, est = as.vector(b), se = se, p = 2 * pt(-abs(as.vector(b) / se), G - 1),
             households = length(unique(x$hh_id_merge)), obs = n, clusters = G)
}

