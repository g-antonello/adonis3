test_that("block size and parallel processing do not change results", {
    for (f in list(dune ~ A1 + Use, dune ~ A1 + Use + Condition(Management))) {
        ref <- adonis3(f, env, P, by = "margin")
        for (b in c(1, 7, 1000))
            expect_same(adonis3(f, env, P, by = "margin", block.size = b), ref)
        if (.Platform$OS.type == "unix")
            expect_same(adonis3(f, env, P, by = "margin", parallel = 2), ref)
    }
})

test_that("a socket cluster works", {
    skip_on_cran()
    skip_if(identical(Sys.getenv("TESTTHAT_LOCAL"), "true"))
    skip_if(!nzchar(system.file("Meta", package = "adonis3")), "package not installed")
    cl <- parallel::makeCluster(2)
    on.exit(parallel::stopCluster(cl))
    expect_same(adonis3(dune ~ A1, env, P, parallel = cl), adonis3(dune ~ A1, env, P))
})

test_that("missing predictor values are dropped", {
    env$A1[c(3, 8)] <- NA
    d <- as.matrix(vegan::vegdist(dune))
    expect_error(adonis3(d ~ A1, env), "missing values")
    keep <- !is.na(env$A1)
    sub <- env[keep, ]
    dsub <- d[keep, keep]
    set.seed(1)
    a <- adonis3(d ~ A1 + Use, env, 99, na.action = na.omit, strata = env$Management)
    set.seed(1)
    b <- adonis3(dsub ~ A1 + Use, sub, 99, strata = sub$Management)
    expect_same(a, b)
})

test_that("variables are found without data and inside functions", {
    ref <- adonis3(dune ~ Management, env, P)
    g <- env$Management
    expect_same(adonis3(dune ~ g, permutations = P), ref)
    inner <- function(resp, grp, perms) adonis3(resp ~ grp, permutations = perms)
    expect_same(inner(dune, g, P), ref)
    sub <- env[c("Management", "A1")]
    expect_same(adonis3(dune ~ ., sub, P, by = "terms"),
                adonis3(dune ~ Management + A1, env, P, by = "terms"))
    expect_same(suppressMessages(adonis3(dune ~ 0 + Management, env, P)), ref)
})

test_that("degenerate models are handled", {
    id <- factor(1:20)
    a <- adonis3(dune ~ id)
    expect_equal(a$Df, c(19, 0, 19))
    expect_equal(a$R2[1:2], c(1, 0))
    expect_true(all(is.na(a$F)))
    a <- suppressMessages(adonis3(dune ~ A1 + Condition(A1), env))
    expect_equal(a$Df, c(0, 18, 19))
    a <- adonis3(dune ~ A1, env, 0)
    expect_false(is.na(a$F[1]))
    expect_true(is.na(a$`Pr(>F)`[1]))
})

test_that("the result prints and works with permustats", {
    a <- adonis3(dune ~ Management + A1, env, P, by = "terms")
    expect_output(print(a), "Permutation test for adonis3")
    expect_output(print(a), "Number of permutations: 199")
    s <- vegan::permustats(a)
    expect_equal(unname(s$statistic), a$F[1:2])
})

test_that("invalid input gives clear errors", {
    expect_error(adonis3(dune ~ 1, env), "explanatory")
    expect_error(adonis3(dune ~ Condition(A1), env), "explanatory")
    expect_error(adonis3(dune ~ A1, env[1:10, ]), "observations")
    expect_error(adonis3(dune ~ A1, env, P[, 1:10]), "columns")
    expect_error(adonis3(dune ~ A1, env, matrix(1L, 2, 20)), "every observation once")
    expect_error(adonis3(dune ~ A1, env, matrix(0:19, 1)), "indices")
    expect_error(adonis3(dune ~ A1, env, permustat = "modified-F"), "factors")
    expect_error(adonis3(dune ~ Management + Use, env, permustat = "modified-F",
                         groups = Management), "one-way or fully crossed")
    expect_error(adonis3(dune ~ Management, env, permustat = "modified-F", by = "terms"), "NULL")
    expect_error(adonis3(dune ~ A1, env, test = "moments", strata = env$Use), "free")
    expect_error(adonis3(dune ~ A1, env, P, test = "moments"), "free")
    expect_error(adonis3(dune ~ A1 + Condition(Use), env, test = "moments"), "Condition")
})
