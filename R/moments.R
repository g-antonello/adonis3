## Exact first three permutation moments of tr(W G_p), W and G symmetric with
## zero row sums, and p-values from a Pearson type III distribution.
##
## tr(W G_p)^m is a sum over 2m indices. Splitting it by which indices coincide
## gives sums over distinct indices, which average simply over permutations.
## Moebius inversion turns those into unrestricted sums, and zero row sums
## remove every pattern where some index occurs only once.

set_partitions <- function(n)
{
    out <- list(1L)
    for (i in seq_len(n - 1L))
        out <- unlist(lapply(out, function(p)
            lapply(seq_len(max(p) + 1L), function(j) c(p, j))), recursive = FALSE)
    do.call(rbind, out)
}

## Name of the unrestricted sum for a pattern; slots (1,2), (3,4), (5,6) are edges
pattern_name <- function(p)
{
    e <- matrix(p, 2L)
    loop <- e[1L, ] == e[2L, ]
    m <- ncol(e)
    v <- length(unique(p))
    nl <- sum(loop)
    if (m == 1L) return("t1")
    if (m == 2L)
        return(if (v == 1L) "d2" else if (nl == 2L) "t1.t1" else "t2")
    if (v == 1L) return("d3")
    if (v == 3L) return(c("t3", "t1.t2", NA, "t1.t1.t1")[nl + 1L])
    if (nl == 3L) return("t1.d2")
    if (nl == 0L) return("c3")
    if (nl == 2L) return("dcd")
    ## one loop and a double edge: joined or separate
    if (e[1L, loop] %in% e[, !loop]) "dq" else "t1.t2"
}

moment_kernel <- function(m, n)
{
    P <- set_partitions(2L * m)
    size <- apply(P, 1L, max)
    S <- which(apply(P, 1L, function(p) min(tabulate(p))) >= 2L)
    ## Moebius function: how pattern s merges the blocks of p
    M <- matrix(0, nrow(P), length(S))
    for (i in seq_len(nrow(P))) for (j in seq_along(S)) {
        u <- unique(cbind(P[i, ], P[S[j], ]))
        if (nrow(u) != size[i]) next          # p does not refine s
        merged <- tabulate(u[, 2L])
        M[i, j] <- prod((-1)^(merged - 1) * factorial(merged - 1))
    }
    falling <- vapply(size, function(s) prod(n - seq_len(s) + 1), 0)
    list(K = crossprod(M, M / falling),
         names = vapply(S, function(s) pattern_name(P[s, ]), ""))
}

pattern_sums <- function(W, W2diag, t2, t3)
{
    d <- diag(W)
    t1 <- sum(d)
    d2 <- sum(d^2)
    c(t1 = t1, d2 = d2, t1.t1 = t1^2, t2 = t2, d3 = sum(d^3), t3 = t3,
      t1.t2 = t1 * t2, t1.t1.t1 = t1^3, t1.d2 = t1 * d2, c3 = sum(W^3),
      dcd = sum(d * (W %*% d)), dq = sum(d * W2diag))
}

general_sums <- function(G)
{
    G2 <- G %*% G
    pattern_sums(G, diag(G2), sum(diag(G2)), sum(G2 * G))
}

perm_moments <- function(w, g, kernels)
{
    raw <- vapply(kernels, function(k)
        sum(w[k$names] * (k$K %*% g[k$names])), 0)
    v <- raw[2L] - raw[1L]^2
    c(mean = raw[1L], var = v,
      skew = (raw[3L] - 3 * raw[1L] * raw[2L] + 2 * raw[1L]^3) / v^1.5)
}

pearson3_upper <- function(x, mean, var, skew)
{
    z <- (x - mean) / sqrt(var)
    if (abs(skew) < 1e-4) return(pnorm(z, lower.tail = FALSE))
    a <- 4 / skew^2
    if (skew > 0) pgamma(a + sqrt(a) * z, a, lower.tail = FALSE)
    else pgamma(a - sqrt(a) * z, a)
}

moment_pvalues <- function(fit, plan, df, Fval)
{
    n <- nrow(fit$E)
    if (n < 6L)
        stop("test = \"moments\" needs at least six observations")
    ## scale is irrelevant to the p-value: keep the sums near one
    g <- general_sums(fit$E / sqrt(sum(fit$E^2)))
    kernels <- lapply(1:3, moment_kernel, n = n)
    U <- if (plan$type == "seq")
             lapply(unique(plan$grp), function(j) fit$Qx[, plan$grp == j, drop = FALSE])
         else
             lapply(plan$subs, function(B) {
                 full <- qr.Q(qr(B), complete = TRUE)
                 fit$Qx %*% full[, (ncol(B) + 1L):fit$q, drop = FALSE]
             })
    res <- diag(n) - 1 / n - tcrossprod(fit$Qx)
    vapply(seq_along(U), function(i) {
        ## F_p >= F  <=>  tr(W G_p) >= 0;  W has eigenvalues a (df) and b (r)
        a <- 1 / df[i]
        b <- -Fval[i] / fit$r
        H <- tcrossprod(U[[i]])
        w <- pattern_sums(a * H + b * res, a^2 * diag(H) + b^2 * diag(res),
                          df[i] * a^2 + fit$r * b^2, df[i] * a^3 + fit$r * b^3)
        m <- perm_moments(w, g, kernels)
        pearson3_upper(0, m[["mean"]], m[["var"]], m[["skew"]])
    }, 0)
}
