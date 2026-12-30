## Agreement with classical results, independent of vegan

test_that("Euclidean univariate tests equal lm", {
    set.seed(1)
    e <- data.frame(g = gl(3, 8), x = rnorm(24))
    y <- rnorm(24)
    d <- dist(y)
    ref <- anova(lm(y ~ g + x, e))
    a <- adonis3(d ~ g + x, e, 9, by = "terms")
    expect_equal(a$SumOfSqs[1:3], ref$`Sum Sq`)
    expect_equal(a$F[1:2], ref$`F value`[1:2])
    ref <- drop1(lm(y ~ g + x, e), test = "F")
    expect_equal(adonis3(d ~ g + x, e, 9, by = "margin")$F[1:2], ref$`F value`[2:3])
    ref <- anova(lm(y ~ g, e), lm(y ~ g + x, e))
    expect_equal(adonis3(d ~ x + Condition(g), e, 9)$F[1], ref$F[2])
})

test_that("two-group modified F is the squared Welch t", {
    set.seed(1)
    g <- factor(rep(1:2, c(6, 15)))
    y <- rnorm(21, sd = as.integer(g) * 2)
    a <- adonis3(dist(y) ~ g, permutations = 9, permustat = "modified-F")
    w <- t.test(y ~ g)
    expect_equal(a$F[1], unname(w$statistic)^2)
    expect_equal(a$Df[2], unname(w$parameter))
})

test_that("permuted statistics equal refitting to reordered data", {
    D <- as.matrix(vegan::vegdist(dune))
    f <- D ~ A1 + Use
    a <- adonis3(f, env, P[1:5, ], by = "margin")
    refit <- t(sapply(1:5, function(i) {
        D <- D[P[i, ], P[i, ]]
        adonis3(D ~ A1 + Use, env, 0, by = "margin")$F[1:2]
    }))
    expect_equal(unname(attr(a, "F.perm")), refit)
})

test_that("constraints overlapping the conditions keep their rank", {
    d <- vegan::vegdist(dune)
    expect_message(a <- adonis3(d ~ Management * Use + Condition(Management), env, P), "aliased")
    b <- suppressMessages(adonis3(d ~ Use + Management:Use + Condition(Management), env, P))
    expect_same(a, b)
    ## Permutation within the condition keeps it fixed, so that partialling out
    ## and sequential fitting have the same permutation distribution
    set.seed(1)
    p <- permute::shuffleSet(20, 99, permute::how(blocks = env$Management))
    a <- suppressMessages(adonis3(d ~ Management * Use + Condition(Management), env, p, by = "terms"))
    b <- suppressMessages(adonis3(d ~ Management * Use, env, p, by = "terms"))
    expect_equal(unname(attr(a, "F.perm")), unname(attr(b, "F.perm")[, -1]))
})

test_that("permutation moments equal full enumeration", {
    set.seed(3)
    sym <- function(n) { m <- matrix(rexp(n^2), n); gower(sqrt(m + t(m))) }
    W <- sym(6); G <- sym(6)
    all <- rbind(1:6, permute::allPerms(6))
    x <- apply(all, 1, function(p) sum(W * G[p, p]))
    v <- mean((x - mean(x))^2)
    m <- perm_moments(general_sums(W), general_sums(G), lapply(1:3, moment_kernel, n = 6))
    expect_equal(unname(m), c(mean(x), v, mean((x - mean(x))^3) / v^1.5))
})

test_that("moment p-values are close to permutation p-values", {
    set.seed(5)
    p <- permute::shuffleSet(20, 9999)
    for (by in list(NULL, "terms", "margin")) {
        a <- adonis3(dune ~ Management + A1, env, p, by = by)$`Pr(>F)`
        b <- adonis3(dune ~ Management + A1, env, test = "moments", by = by)$`Pr(>F)`
        expect_equal(a, b, tolerance = 0.25)
    }
})
