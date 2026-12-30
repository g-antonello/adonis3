## Computing engine. E is the response cross-product matrix (G, or its residuals
## given the conditions Z). Permuting E by p equals permuting the rows of the
## constraints by the inverse of p, so E itself is never rearranged.

centre <- function(X) scale(X, center = TRUE, scale = FALSE)

orthobasis <- function(X)
{
    if (!ncol(X)) return(matrix(0, nrow(X), 0L))
    q <- qr(X)
    qr.Q(q)[, seq_len(q$rank), drop = FALSE]
}

fit_model <- function(G, X, Z, assign)
{
    X <- centre(X)
    n <- nrow(X)
    nz <- 0L
    Qz <- NULL
    E <- G
    XZ <- X
    if (!is.null(Z)) {
        Z <- centre(Z)
        Qz <- orthobasis(Z)
        if (ncol(Qz)) {
            E <- E - Qz %*% crossprod(Qz, E)
            E <- E - tcrossprod(E %*% Qz, Qz)
            nz <- ncol(Z)
            XZ <- cbind(Z, X)
        } else Qz <- NULL
    }
    qxz <- qr(XZ)
    piv <- qxz$pivot[seq_len(qxz$rank)]
    keep <- piv[piv > nz] - nz
    q <- length(keep)
    if (length(alias <- setdiff(seq_len(ncol(XZ)), piv)))
        message("Some constraints or conditions were aliased because they were ",
                "redundant: ", paste(sQuote(colnames(XZ)[alias]), collapse = ", "))
    ## Constraints aliased with the conditions become unaliased when permuted.
    ## Using their residuals keeps the rank of the model fixed.
    overlap <- !is.null(Qz) && qr(X)$rank > q
    if (overlap) X <- X - Qz %*% crossprod(Qz, X)
    Qx <- if (q) qr.Q(qr(X[, keep, drop = FALSE], tol = 0)) else matrix(0, n, 0L)
    list(E = E, tot = sum(diag(E)), Qx = Qx, Qz = Qz, q = q,
         r = n - 1L - qxz$rank, assign = assign[keep], names = colnames(X)[keep],
         overlap = overlap)
}

## Coordinates in Qx of an orthonormal basis for the model with some columns only
sub_basis <- function(fit, cols, X)
{
    X <- centre(X)[, cols, drop = FALSE]
    if (!ncol(X)) return(matrix(0, fit$q, 0L))
    if (fit$overlap) {
        size <- sqrt(colSums(X^2))
        X <- X - fit$Qz %*% crossprod(fit$Qz, X)
        X <- X[, sqrt(colSums(X^2)) > 1e-7 * size, drop = FALSE]
        if (!ncol(X)) return(matrix(0, fit$q, 0L))
    }
    orthobasis(crossprod(fit$Qx, X))
}

run_blocks <- function(perm, fit, plan, parallel, block.size)
{
    nperm <- nrow(perm)
    cluster <- inherits(parallel, "cluster")
    ncores <- if (cluster) length(parallel) else if (is.null(parallel)) 1L else parallel
    if (is.null(block.size)) {
        k <- if (plan$type == "modified") length(plan$n.g) else fit$q
        block.size <- floor(8e6 / (ncol(perm) * k))
        if (ncores > 1) block.size <- min(block.size, ceiling(nperm / ncores))
    }
    if (!is.numeric(block.size) || length(block.size) != 1L || is.na(block.size))
        stop("'block.size' must be a single number")
    block.size <- max(1, floor(block.size))
    perm <- unclass(perm)
    idx <- split(seq_len(nperm), ceiling(seq_len(nperm) / block.size))
    blocks <- lapply(idx, function(i) perm[i, , drop = FALSE])
    if (cluster) {
        res <- parallel::parLapply(parallel, blocks, stat_block, fit = fit, plan = plan)
    } else if (ncores > 1 && .Platform$OS.type == "windows") {
        cl <- parallel::makeCluster(ncores)
        on.exit(parallel::stopCluster(cl))
        res <- parallel::parLapply(cl, blocks, stat_block, fit = fit, plan = plan)
    } else if (ncores > 1) {
        res <- parallel::mclapply(blocks, stat_block, fit = fit, plan = plan,
                                  mc.cores = ncores)
        if (length(bad <- which(!vapply(res, is.list, NA))))
            stop("a parallel process failed: ", as.character(res[[bad[1L]]]))
    } else {
        res <- lapply(blocks, stat_block, fit = fit, plan = plan)
    }
    list(num = do.call(rbind, lapply(res, `[[`, "num")),
         den = unlist(lapply(res, `[[`, "den"), use.names = FALSE))
}

## Numerator sums of squares (permutations x tests) and denominators
stat_block <- function(perm, fit, plan)
{
    n <- ncol(perm)
    b <- nrow(perm)
    inv <- integer(n * b)
    inv[as.vector(t(perm)) + rep((seq_len(b) - 1L) * n, each = n)] <- rep(seq_len(n), b)
    if (any(inv == 0L))
        stop("each row of the permutation matrix must contain every observation once")
    ## columns: permutations fastest, then basis vectors
    spread <- function(Q) matrix(Q[inv, ], n, b * ncol(Q))
    quad <- function(Z, EZ) matrix(colSums(Z * EZ), b)

    if (plan$type == "modified") {
        U <- sweep(plan$ind, 2L, sqrt(plan$n.g), "/")
        Z <- spread(U)
        fitted <- quad(Z, fit$E %*% Z)
        inertia <- pmax(matrix(plan$dG[perm], b) %*% plan$ind - fitted, 0)
        comp <- sweep(inertia, 2L, (1 - plan$n.g / n) / (plan$n.g - 1), "*")
        return(list(num = matrix(rowSums(fitted)), den = rowSums(comp),
                    inertia = inertia, comp = comp))
    }

    k <- fit$q
    Z <- spread(fit$Qx)
    EZ <- fit$E %*% Z
    partial <- !is.null(fit$Qz)
    if (!partial && plan$type == "seq") {
        ss <- quad(Z, EZ)
        return(list(num = t(rowsum(t(ss), plan$grp, reorder = FALSE)),
                    den = fit$tot - rowSums(ss)))
    }
    ## C[p, , ] = Z_p' E Z_p; for partial models also A[p, , ] = Z_p' (I - Pz) Z_p
    cross <- function(L, R) {
        kl <- ncol(L) / b
        L <- aperm(array(L, c(nrow(L), b, kl)), c(1L, 3L, 2L))
        R <- aperm(array(R, c(nrow(R), b, kl)), c(1L, 3L, 2L))
        d <- dim(L)[1:2]
        out <- vapply(seq_len(b), function(p)
            as.vector(crossprod(matrix(L[, , p], d[1L]), matrix(R[, , p], d[1L]))),
            numeric(kl^2))
        array(t(matrix(out, kl^2)), c(b, kl, kl))
    }
    C <- cross(Z, EZ)
    if (!partial) {
        flat <- matrix(C, b)
        full <- drop(flat %*% as.vector(diag(k)))
        num <- vapply(plan$subs, function(B)
            full - drop(flat %*% as.vector(tcrossprod(B))), numeric(b))
        return(list(num = matrix(num, b), den = fit$tot - full))
    }
    S <- crossprod(fit$Qz, Z)
    A <- -cross(S, S)
    for (j in seq_len(k)) A[, j, j] <- A[, j, j] + 1
    solve_ss <- function(B = NULL) {
        out <- if (is.null(B)) sweep_ss(A, C)
               else sweep_ss(sandwich(A, B), sandwich(C, B))
        Q <- if (is.null(B)) fit$Qx else fit$Qx %*% B
        for (p in which(out$bad))
            out$ss[p, ] <- exact_ss(Q[inv[(p - 1L) * n + seq_len(n)], , drop = FALSE], fit)
        out$ss
    }
    ss <- solve_ss()
    full <- rowSums(ss)
    num <- if (plan$type == "seq") t(rowsum(t(ss), plan$grp, reorder = FALSE))
           else matrix(vapply(plan$subs, function(B)
               if (ncol(B)) full - rowSums(solve_ss(B)) else full, numeric(b)), b)
    list(num = num, den = fit$tot - full)
}

## B' M_p B for every p
sandwich <- function(M, B)
{
    d <- dim(M)
    m <- ncol(B)
    M <- array(matrix(M, d[1L] * d[2L]) %*% B, c(d[1L], d[2L], m))
    M <- aperm(M, c(1L, 3L, 2L))
    aperm(array(matrix(M, d[1L] * m) %*% B, c(d[1L], m, m)), c(1L, 3L, 2L))
}

## Sequential sums of squares of the columns by Gaussian elimination, all
## permutations at once. Nearly singular ones are flagged for exact_ss().
sweep_ss <- function(A, C, tol = 1e-6)
{
    b <- dim(A)[1L]
    k <- dim(A)[2L]
    ss <- matrix(0, b, k)
    bad <- logical(b)
    for (j in seq_len(k)) {
        piv <- A[, j, j]
        low <- is.na(piv) | piv < tol
        bad <- bad | low
        piv[low] <- 1
        ss[, j] <- C[, j, j] / piv
        if (j == k) break
        rest <- (j + 1L):k
        w <- matrix(A[, j, rest], b) / piv
        a <- matrix(A[, j, rest], b)
        cj <- matrix(C[, j, rest], b)
        for (l in seq_along(rest)) {
            wl <- w[, l]
            A[, rest, rest[l]] <- matrix(A[, rest, rest[l]], b) - a * wl
            C[, rest, rest[l]] <- matrix(C[, rest, rest[l]], b) - cj * wl -
                w * cj[, l] + w * (wl * C[, j, j])
        }
    }
    list(ss = ss, bad = bad)
}

exact_ss <- function(Q, fit)
{
    out <- numeric(ncol(Q))
    R <- Q - fit$Qz %*% crossprod(fit$Qz, Q)
    R <- R - fit$Qz %*% crossprod(fit$Qz, R)
    ok <- which(sqrt(colSums(R^2)) > 1e-7)
    if (!length(ok)) return(out)
    q <- qr(R[, ok, drop = FALSE])
    U <- qr.Q(q)[, seq_len(q$rank), drop = FALSE]
    out[ok[q$pivot[seq_len(q$rank)]]] <- colSums(U * (fit$E %*% U))
    out
}
