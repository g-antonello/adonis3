#' Fast permutational multivariate analysis of variance
#'
#' Drop-in, faster equivalent of [vegan::adonis2()]. Given the same
#' permutations it returns the same sums of squares, F statistics and p-values,
#' but evaluates the permutations in blocks with matrix products.
#'
#' Write \eqn{G} for the double-centred \eqn{-D^2/2} and \eqn{Q} for an
#' orthonormal basis of the centred predictors. The model sum of squares of a
#' permutation is \eqn{tr(Q'G_\pi Q)}. Permuting \eqn{G} by \eqn{\pi} equals
#' permuting the rows of \eqn{Q} by \eqn{\pi^{-1}}, so \eqn{G} is never
#' reshuffled: the permuted copies of \eqn{Q} are bound together and
#' multiplied by \eqn{G} in one call.
#'
#' @section Partial models:
#' With `Condition()`, the residuals of \eqn{G} are permuted together with the
#' conditions, as in \pkg{vegan}. The one deliberate difference concerns
#' constraints that are partly aliased with the conditions, as in
#' `A * B + Condition(A)`. There \pkg{vegan} lets the aliased columns re-enter
#' the model in the permutations but not in the observed statistic. `adonis3`
#' instead uses the constraints after removing the conditions, so that observed
#' and permuted statistics have the same degrees of freedom.
#'
#' @section Approximate p-values:
#' `test = "moments"` runs no permutations. The event \eqn{F_\pi \ge F} is
#' equivalent to \eqn{tr(WG_\pi) \ge 0} for a fixed matrix \eqn{W}, whose exact
#' permutation mean, variance and skewness are matched to a Pearson type III
#' distribution. The moments are exact, the p-value is an approximation. It is
#' available for free permutations without `Condition()`, and needs at least
#' six observations.
#'
#' @param formula Model formula. The left-hand side is a community matrix or
#'   data frame, a `dist` object, or a symmetric dissimilarity matrix. The
#'   right-hand side can contain `Condition()` terms to be partialled out.
#' @param data Data frame with the right-hand side variables.
#' @param permutations Number of permutations, a [permute::how()] object, or a
#'   matrix with one permutation per row.
#' @param method Dissimilarity index passed to [vegan::vegdist()] when the
#'   left-hand side is not already a dissimilarity.
#' @param sqrt.dist Use square roots of the dissimilarities.
#' @param add Constant added to avoid negative eigenvalues: `FALSE`,
#'   `"lingoes"` (or `TRUE`) or `"cailliez"`.
#' @param by `NULL` for an overall test, `"terms"` for sequential tests,
#'   `"margin"` for marginal tests, `"onedf"` for sequential one-degree-of-freedom
#'   contrasts.
#' @param parallel Number of processes, or a cluster from
#'   [parallel::makeCluster()].
#' @param na.action Handling of missing values in the right-hand side.
#' @param strata Groups within which permutations are restricted.
#' @param ... Passed to [vegan::vegdist()].
#' @param permustat `"pseudo-F"`, or `"modified-F"` for the statistic of
#'   Anderson et al. (2017), which allows groups to differ in dispersion. The
#'   latter needs a one-way or fully crossed factorial model, tested overall.
#' @param groups Grouping factor for `"modified-F"`, evaluated in `data`.
#'   Needed only when the model has several factors, e.g. `interaction(A, B)`.
#' @param test `"permutation"`, or `"moments"` for the approximation.
#' @param block.size Permutations evaluated together. The default limits each
#'   working matrix to about 64 MB.
#'
#' @return A data frame of class `anova.cca`, as from [vegan::adonis2()]. The
#'   permuted statistics are in attribute `"F.perm"`. With no permutations the
#'   p-values are `NA`.
#'
#' @references
#' Anderson, M.J. (2001) A new method for non-parametric multivariate analysis
#' of variance. Austral Ecology 26, 32-46.
#'
#' Anderson, M.J., Walsh, D.C.I., Clarke, K.R., Gorley, R.N. and Guerra-Castro,
#' E. (2017) Some solutions to the multivariate Behrens-Fisher problem for
#' dissimilarity-based analyses. Australian & New Zealand Journal of Statistics
#' 59, 57-79.
#'
#' McArdle, B.H. and Anderson, M.J. (2001) Fitting multivariate models to
#' community data. Ecology 82, 290-297.
#'
#' @examples
#' data(dune, dune.env, package = "vegan")
#' adonis3(dune ~ Management + A1, data = dune.env)
#' adonis3(dune ~ Management + A1, data = dune.env, by = "margin")
#' adonis3(dune ~ A1 + Condition(Management), data = dune.env)
#' adonis3(dune ~ Management, data = dune.env, permustat = "modified-F")
#' adonis3(dune ~ Management + A1, data = dune.env, test = "moments")
#' @importFrom vegan vegdist
#' @importFrom stats terms as.formula as.dist model.frame model.matrix
#'   drop.scope na.fail reformulate delete.response pgamma pnorm
#' @export
adonis3 <- function(formula, data, permutations = 999, method = "bray",
                    sqrt.dist = FALSE, add = FALSE, by = NULL,
                    parallel = getOption("mc.cores"), na.action = na.fail,
                    strata = NULL, ..., permustat = c("pseudo-F", "modified-F"),
                    groups = NULL, test = c("permutation", "moments"),
                    block.size = NULL)
{
    cl <- match.call()
    permustat <- match.arg(permustat)
    test <- match.arg(test)
    if (!is.null(by))
        by <- match.arg(by, c("terms", "margin", "onedf"))
    group.expr <- substitute(groups)
    modified <- permustat == "modified-F"
    if (modified && !is.null(by))
        stop("'by' must be NULL with permustat = \"modified-F\"")
    if (modified && test == "moments")
        stop("test = \"moments\" is not available with permustat = \"modified-F\"")
    if (!inherits(formula, "formula"))
        formula <- as.formula(formula, env = parent.frame())
    if (length(formula) != 3L)
        stop("'formula' needs dissimilarities or community data on the left-hand side")
    data <- if (missing(data)) NULL else as.data.frame(data)

    ## response and model
    D <- response_dist(eval(formula[[2L]], environment(formula)), method, ...)
    nall <- nrow(D)
    mod <- parse_model(formula, data, na.action, nall)
    keep <- if (is.null(mod$nas)) seq_len(nall) else seq_len(nall)[-mod$nas]
    D <- D[keep, keep, drop = FALSE]
    if (anyNA(D))
        stop("missing values are not allowed in the dissimilarities")
    if (any(D < 0))
        stop("dissimilarities must be non-negative")
    n <- nrow(D)
    G <- gower(adjust_dist(D, sqrt.dist, add))
    total <- sum(diag(G))
    fit <- fit_model(G, mod$X, mod$Z, mod$assign)

    ## models with nothing to test
    if (fit$q == 0L || fit$r <= 0L) {
        if (modified)
            stop("the modified-F test needs non-empty model and residual spaces")
        ss <- if (fit$q > 0L) sum(fit$Qx * (fit$E %*% fit$Qx)) else 0
        if (fit$r <= 0L && is.null(fit$Qz)) ss <- total
        head <- if (fit$r <= 0L) "No residual component\n"
                else "No constrained component\n"
        return(make_table("Model", fit$q, ss, NA, NA, max(fit$r, 0L),
                          if (fit$r <= 0L) 0 else fit$tot - ss, n, total, head, cl))
    }

    ## what is tested
    if (modified) {
        g <- if (is.null(group.expr)) NULL
             else eval(group.expr, data, environment(formula))
        if (length(g) == nall) g <- g[keep]
        ginfo <- modified_groups(g, mod, fit)
        plan <- list(type = "modified", n.g = ginfo$size,
                     ind = ginfo$ind, dG = diag(fit$E))
        labels <- "Model"
        df <- fit$q
    } else if (identical(by, "margin")) {
        scope <- which(mod$labels %in% drop.scope(mod$terms))
        subs <- lapply(scope, function(i) sub_basis(fit, mod$assign != i, mod$X))
        labels <- mod$labels[scope]
        df <- fit$q - vapply(subs, ncol, 1L)
        plan <- list(type = "margin", subs = subs[df > 0])
        if (any(df == 0))
            warning("marginal tests have zero degrees of freedom for ",
                    paste(sQuote(labels[df == 0]), collapse = ", "), call. = FALSE)
    } else {
        grp <- if (is.null(by)) rep(1L, fit$q)
               else if (by == "onedf") seq_len(fit$q)
               else match(fit$assign, unique(fit$assign))
        labels <- if (is.null(by)) "Model"
                  else if (by == "onedf") fit$names
                  else mod$labels[unique(fit$assign)]
        df <- tabulate(grp)
        plan <- list(type = "seq", grp = grp)
    }
    tested <- df > 0

    ## observed statistics, from the same code as the permuted ones
    obs <- stat_block(matrix(seq_len(n), 1L), fit, plan)
    ss <- Fval <- P <- rep(NA_real_, length(df))
    ss[tested] <- obs$num
    ss[!tested] <- 0
    if (modified) {
        den.df <- obs$den^2 / sum(obs$comp^2 / (ginfo$size - 1))
        res.ss <- sum(obs$inertia)
        Fval <- drop(obs$num) / obs$den
    } else {
        den.df <- fit$r
        res.ss <- obs$den
        Fval[tested] <- obs$num / df[tested] / (res.ss / fit$r)
    }

    Fperm <- seed <- control <- NULL
    if (test == "moments") {
        if (!is.null(fit$Qz))
            stop("test = \"moments\" is not available with Condition()")
        if (!is.null(strata) || !free_design(permutations))
            stop("test = \"moments\" is available only for free permutations")
        P[tested] <- moment_pvalues(fit, plan, df[tested], Fval[tested])
        permhead <- "P-values approximated by matching permutation moments\n"
    } else {
        if (!is.null(strata)) {
            if (length(strata) == nall) strata <- strata[keep]
            if (length(strata) != n)
                stop("'strata' must have one value per observation")
        }
        perm <- permutation_matrix(permutations, n, strata)
        seed <- attr(perm, "seed")
        control <- attr(perm, "control")
        permhead <- perm_header(control, nrow(perm))
        if (nrow(perm) > 0L && any(tested)) {
            res <- run_blocks(perm, fit, plan, parallel, block.size)
            Fperm <- if (modified) res$num / res$den
                     else sweep(res$num, 2L, df[tested], "/") / (res$den / fit$r)
            hits <- sweep(Fperm, 2L, Fval[tested] - sqrt(.Machine$double.eps), ">=")
            P[tested] <- (colSums(hits | is.na(hits)) + 1) / (nrow(perm) + 1)
        }
    }

    head <- paste0(
        if (test == "moments") "Approximate test" else "Permutation test",
        " for adonis3 under reduced model\n",
        switch(if (is.null(by)) "none" else by, none = "",
               terms = "Terms added sequentially (first to last)\n",
               margin = "Marginal effects of terms\n",
               onedf = "Sequential test for contrasts\n"),
        if (modified) "Modified pseudo-F allowing heterogeneous dispersions\n",
        permhead)
    out <- make_table(labels, df, ss, Fval, P, den.df, res.ss, n, total, head, cl)
    attr(out, "F.perm") <- Fperm
    attr(out, "Random.seed") <- seed
    attr(out, "control") <- control
    if (modified) {
        attr(out, "permustat") <- permustat
        attr(out, "denominator") <- obs$den
        attr(out, "denominator.df") <- den.df
        attr(out, "residual.df") <- fit$r
        attr(out, "groups") <- ginfo$groups
        attr(out, "group.size") <- ginfo$size
        attr(out, "group.dispersion") <- obs$inertia[1L, ] / (ginfo$size - 1)
    }
    out
}

make_table <- function(labels, df, ss, Fval, P, res.df, res.ss, n, total, head, cl)
{
    ss <- c(ss, res.ss, total)
    out <- data.frame(Df = c(df, res.df, n - 1), SumOfSqs = ss, R2 = ss / total,
                      F = c(Fval, NA, NA), P = c(P, NA, NA))
    dimnames(out) <- list(make.unique(c(labels, "Residual", "Total")),
                          c("Df", "SumOfSqs", "R2", "F", "Pr(>F)"))
    structure(out, heading = c(head, paste(deparse(cl, width.cutoff = 500L),
                                           collapse = "\n")),
              class = c("anova.cca", "anova", "data.frame"))
}

## ---- response -------------------------------------------------------------

response_dist <- function(lhs, method, ...)
{
    if ((is.matrix(lhs) || is.data.frame(lhs)) &&
        isSymmetric(unname(as.matrix(lhs))))
        lhs <- as.dist(lhs)
    if (!inherits(lhs, "dist"))
        lhs <- vegan::vegdist(as.matrix(lhs), method = method, ...)
    unname(as.matrix(lhs))
}

gower <- function(D)
{
    A <- -0.5 * D^2
    m <- rowMeans(A)
    A - outer(m, m, "+") + mean(m)
}

adjust_dist <- function(D, sqrt.dist, add)
{
    if (sqrt.dist) D <- sqrt(D)
    if (isFALSE(add)) return(D)
    add <- if (isTRUE(add)) "lingoes"
           else match.arg(add, c("lingoes", "cailliez"))
    tol <- sqrt(.Machine$double.eps)
    if (add == "lingoes") {
        k <- -min(eigen(gower(D), symmetric = TRUE, only.values = TRUE)$values)
        if (k > tol) D <- sqrt(D^2 + 2 * k)
    } else {
        n <- nrow(D)
        i <- seq_len(n)
        M <- matrix(0, 2L * n, 2L * n)
        M[cbind(n + i, i)] <- -1
        M[i, n + i] <- 2 * gower(D)
        M[n + i, n + i] <- -4 * gower(sqrt(D))
        k <- max(Re(eigen(M, symmetric = FALSE, only.values = TRUE)$values))
        if (k > tol) D <- D + k
    }
    diag(D) <- 0
    D
}

## ---- formula --------------------------------------------------------------

parse_model <- function(formula, data, na.action, nall)
{
    env <- environment(formula)
    Terms <- terms(formula, specials = "Condition", data = data)
    if (!is.null(attr(Terms, "offset")))
        stop("offset() is not supported")
    labels <- attr(Terms, "term.labels")
    if (!length(labels))
        stop("needs explanatory variables on the right-hand side")
    special <- attr(Terms, "specials")$Condition
    zlab <- NULL
    if (!is.null(special)) {
        iscond <- colSums(attr(Terms, "factors")[special, , drop = FALSE]) > 0
        if (any(attr(Terms, "order")[iscond] > 1L))
            stop("Condition() cannot be part of an interaction")
        zlab <- vapply(as.list(attr(Terms, "variables"))[1L + special],
                       function(x) paste(deparse(x[[2L]], 500L), collapse = " "), "")
        labels <- labels[!iscond]
        if (!length(labels))
            stop("needs explanatory variables other than Condition()")
    }
    int <- attr(Terms, "intercept") == 1L
    fx <- terms(reformulate(labels, intercept = int, env = env), keep.order = TRUE)
    fz <- if (!is.null(zlab)) terms(reformulate(zlab, env = env))
    fall <- reformulate(c(zlab, labels), env = env)
    mf <- if (is.null(data))
              model.frame(fall, na.action = na.action, drop.unused.levels = TRUE)
          else
              model.frame(fall, data, na.action = na.action,
                          drop.unused.levels = TRUE)
    nas <- attr(mf, "na.action")
    if (nrow(mf) + length(nas) != nall)
        stop(gettextf("the response has %d observations, but the predictors have %d",
                      nall, nrow(mf) + length(nas)), call. = FALSE)
    ## a factor with one level left has no contrasts: make it a constant
    for (i in seq_along(mf)) {
        v <- mf[[i]]
        if ((is.factor(v) || is.character(v)) && length(unique(v)) < 2L)
            mf[[i]] <- factor(v, levels = c(as.character(v[1L]), ".only.one.level"))
    }
    X <- model.matrix(fx, mf)
    assign <- attr(X, "assign")
    Z <- NULL
    if (!is.null(fz)) {
        Z <- model.matrix(fz, mf)
        Z <- Z[, attr(Z, "assign") > 0L, drop = FALSE]
    }
    list(X = X[, assign > 0L, drop = FALSE], Z = Z, assign = assign[assign > 0L],
         terms = fx, labels = attr(fx, "term.labels"), mf = mf, nas = nas)
}

## ---- modified F -----------------------------------------------------------

modified_groups <- function(g, mod, fit)
{
    if (!is.null(mod$Z))
        stop("permustat = \"modified-F\" is not available with Condition()")
    if (!all(vapply(mod$mf, function(v) is.factor(v) || is.character(v), NA)))
        stop("all predictors must be factors for the modified-F test")
    if (is.null(g)) {
        if (length(mod$mf) != 1L)
            stop("'groups' must be supplied for a model with several factors")
        g <- mod$mf[[1L]]
    }
    n <- nrow(mod$X)
    if (length(g) != n)
        stop("'groups' must have one value per observation")
    if (anyNA(g))
        stop("missing values are not allowed in 'groups'")
    g <- droplevels(as.factor(g))
    size <- c(table(g))
    if (length(size) < 2L || any(size < 2L))
        stop("'groups' needs at least two groups with at least two observations each")
    ind <- outer(as.integer(g), seq_along(size), "==") + 0
    U <- scale(ind, scale = FALSE)
    if (fit$q != length(size) - 1L ||
        max(abs(U - fit$Qx %*% crossprod(fit$Qx, U))) > 1e-7)
        stop("the model must be one-way or fully crossed for 'groups'")
    list(groups = g, size = size, ind = ind)
}

## ---- permutations ---------------------------------------------------------

permutation_matrix <- function(perm, n, strata)
{
    if (inherits(perm, "how") || length(perm) == 1L) {
        if (!inherits(perm, "how"))
            perm <- permute::how(nperm = perm)
        if (!is.null(strata) && is.null(permute::getBlocks(perm)))
            permute::setBlocks(perm) <- strata
        if (permute::getNperm(perm) == 0)
            return(matrix(0L, 0L, n))
        return(permute::shuffleSet(n, control = perm))
    }
    if (!is.matrix(perm) || ncol(perm) != n)
        stop(gettextf("the permutation matrix must have %d columns", n))
    if (!is.null(strata))
        warning("'strata' is ignored when 'permutations' is a matrix")
    if (anyNA(perm) || any(perm != round(perm)) || any(perm < 1 | perm > n))
        stop("the permutation matrix must contain indices of observations")
    perm
}

free_design <- function(perm)
{
    if (is.matrix(perm)) return(FALSE)
    if (!inherits(perm, "how")) return(length(perm) == 1L)
    is.null(permute::getBlocks(perm)) &&
        permute::getType(perm, which = "within") == "free" &&
        permute::getType(perm, which = "plots") == "none" &&
        is.null(permute::getStrata(perm, which = "plots"))
}

perm_header <- function(control, nperm)
{
    count <- paste0("Number of permutations: ", nperm, "\n")
    if (nperm == 0L) return(paste0("Permutation: none\n", count))
    if (!inherits(control, "how"))
        return(paste0("Permutation: supplied matrix\n", count))
    plots <- permute::getStrata(control, which = "plots")
    paste0(if (!is.null(permute::getBlocks(control)))
               paste("Blocks: ", control$blocks.name, "\n"),
           if (!is.null(plots))
               paste0("Plots: ", permute::getPlots(control)$plots.name,
                      ", plot permutation: ",
                      permute::getType(control, which = "plots"), "\n"),
           "Permutation: ", permute::getType(control, which = "within"), "\n", count)
}
