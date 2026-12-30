## Agreement with vegan on the same permutations

test_that("all 'by' tests equal adonis2", {
    for (by in bys) for (f in list(dune ~ Management, dune ~ A1,
                                   dune ~ Management + A1 + Use,
                                   dune ~ Management * A1, dune ~ poly(A1, 2) + Moisture,
                                   dune ~ log(A1) + Management:Use))
        expect_same(suppressMessages(adonis3(f, env, P, by = by)),
                    suppressMessages(vegan::adonis2(f, env, P, by = by)))
})

test_that("response types and distance options equal adonis2", {
    d <- vegan::vegdist(dune, "jaccard")
    m <- as.matrix(d)
    ref <- vegan::adonis2(d ~ Management, env, P)
    expect_same(adonis3(d ~ Management, env, P), ref)
    expect_same(adonis3(m ~ Management, env, P), ref)
    expect_same(adonis3(dune ~ Management, env, P, method = "jaccard"), ref)
    expect_same(adonis3(dune ~ Management, env, P, method = "jaccard", binary = TRUE),
                vegan::adonis2(dune ~ Management, env, P, method = "jaccard", binary = TRUE))
    expect_same(adonis3(dune ~ Management, env, P, sqrt.dist = TRUE),
                vegan::adonis2(dune ~ Management, env, P, sqrt.dist = TRUE))
})

test_that("additive constants equal adonis2", {
    skip_if_not(has28, "older vegan had a bug in 'add'")
    for (add in list(TRUE, "lingoes", "cailliez"))
        expect_same(adonis3(dune ~ Management + A1, env, P, add = add, by = "terms"),
                    vegan::adonis2(dune ~ Management + A1, env, P, add = add, by = "terms"))
})

test_that("the same seed gives the same p-values as adonis2", {
    set.seed(7); a <- adonis3(dune ~ Management, env)
    set.seed(7); b <- vegan::adonis2(dune ~ Management, env)
    expect_same(a, b)
    set.seed(7); a <- adonis3(dune ~ Management, env, strata = env$Use)
    set.seed(7); b <- vegan::adonis2(dune ~ Management, env, strata = env$Use)
    expect_same(a, b)
    h <- permute::how(nperm = 99, within = permute::Within("series"))
    set.seed(7); a <- adonis3(dune ~ A1, env, h)
    set.seed(7); b <- vegan::adonis2(dune ~ A1, env, h)
    expect_same(a, b)
})

test_that("partial models equal dbrda", {
    d <- vegan::vegdist(dune)
    for (by in bys) for (f in list(d ~ A1 + Condition(Management),
                                   d ~ Use + Moisture + Condition(Management + A1),
                                   d ~ A1 * Use + Condition(Moisture)))
        expect_same(suppressMessages(adonis3(f, env, P, by = by)),
                    suppressMessages(anova(vegan::dbrda(f, env), permutations = P, by = by)),
                    r2 = FALSE)
})

test_that("partial models with permutations within the condition equal dbrda", {
    d <- vegan::vegdist(dune)
    set.seed(1)
    p <- permute::shuffleSet(20, 99, permute::how(blocks = env$Management))
    expect_same(adonis3(d ~ A1 + Use + Condition(Management), env, p, by = "terms"),
                anova(vegan::dbrda(d ~ A1 + Use + Condition(Management), env),
                      permutations = p, by = "terms"), r2 = FALSE)
})

test_that("redundant predictors equal adonis2", {
    env$A2 <- 2 * env$A1
    for (by in list(NULL, "terms", "onedf")) {
        expect_message(a <- adonis3(dune ~ A1 + A2 + Use, env, P, by = by), "aliased")
        expect_same(a, suppressMessages(vegan::adonis2(dune ~ A1 + A2 + Use, env, P, by = by)))
    }
    expect_warning(suppressMessages(
        a <- adonis3(dune ~ A1 + A2 + Use, env, P, by = "margin")), "zero degrees")
    expect_equal(a$Df[1:2], c(0, 0))
    expect_true(all(is.na(a[["Pr(>F)"]][1:2])))
    expect_equal(a["Use", ], adonis3(dune ~ A1 + Use, env, P, by = "margin")["Use", ],
                 ignore_attr = TRUE)
})

test_that("modified F equals adonis2", {
    skip_if_not(has28, "needs vegan 2.8")
    a <- adonis3(dune ~ Management, env, P, permustat = "modified-F")
    b <- vegan::adonis2(dune ~ Management, env, P, permustat = "modified-F")
    expect_same(a, b)
    for (i in c("denominator", "denominator.df", "group.dispersion", "group.size"))
        expect_equal(c(attr(a, i)), c(attr(b, i)), ignore_attr = TRUE)
    set.seed(2)
    e <- expand.grid(A = gl(2, 1), B = gl(3, 1), r = 1:4)
    y <- matrix(rexp(24 * 5), 24)
    p <- permute::shuffleSet(24, 99)
    expect_same(adonis3(y ~ A * B, e, p, method = "euclidean",
                        permustat = "modified-F", groups = interaction(A, B)),
                vegan::adonis2(y ~ A * B, e, p, method = "euclidean",
                               permustat = "modified-F", groups = interaction(A, B)))
})

test_that("published Norwegian shelf example is reproduced as in vegan", {
    skip_if_not(has28, "needs vegan 2.8")
    utils::data(norwegianShelf, package = "vegan", envir = environment())
    comm <- 1 * (norwegianShelf$comm > 0)
    area <- norwegianShelf$area
    p <- permute::shuffleSet(nrow(comm), 49)
    expect_same(adonis3(comm ~ area, permutations = p, method = "jaccard",
                        permustat = "modified-F"),
                vegan::adonis2(comm ~ area, permutations = p, method = "jaccard",
                               permustat = "modified-F"))
})
