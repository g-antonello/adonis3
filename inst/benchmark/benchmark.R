## Timings shown in the vignette. Takes about two minutes. Needs vegan >= 2.8
## for Condition() in adonis2(). Run on an otherwise idle computer:
##   Rscript benchmark.R output.csv
suppressMessages({library(vegan); library(adonis3)})
stopifnot(packageVersion("vegan") >= "2.8")
out <- commandArgs(TRUE)[1]
RNGkind("Mersenne-Twister")
set.seed(42)

simulate <- function(n, species = 100) {
    mu <- outer(rep(1, n), rnorm(species, 1, 1.5)) + rnorm(n * species)
    list(D = vegdist(matrix(rpois(n * species, exp(mu)), n)),
         d = data.frame(group = factor(sample(letters[1:4], n, TRUE)),
                        x = rnorm(n), block = factor(sample(1:3, n, TRUE))))
}
tests <- list(Overall = list(D ~ group + x, NULL),
              Sequential = list(D ~ group + x, "terms"),
              Marginal = list(D ~ group + x, "margin"),
              Partial = list(D ~ group + x + Condition(block), NULL))

run <- function(sim, test, nperm, cores, reps) {
    D <- sim$D
    f <- tests[[test]][[1]]
    environment(f) <- environment()
    by <- tests[[test]][[2]]
    P <- permute::shuffleSet(nrow(sim$d), nperm, permute::how(maxperm = 1e6))
    p <- list()
    time <- sapply(c("adonis2", "adonis3"), function(m) {
        fun <- if (m == "adonis2") vegan::adonis2 else adonis3::adonis3
        median(replicate(reps, {
            gc(FALSE)
            system.time(p[[m]] <<- fun(f, sim$d, P, by = by, parallel = cores)$`Pr(>F)`)[["elapsed"]]
        }))
    })
    data.frame(test, n = nrow(sim$d), permutations = nperm, cores,
               method = names(time), seconds = unname(time),
               same_p = isTRUE(all.equal(p$adonis2, p$adonis3)))
}

res <- list()
for (n in c(50, 100, 200, 400, 600)) {
    sim <- simulate(n)
    for (t in names(tests))
        res[[length(res) + 1]] <- run(sim, t, 999, 1, if (n <= 200) 3 else 1)
    if (n == 600) for (t in names(tests))
        res[[length(res) + 1]] <- run(sim, t, 999, 4, 1)
}
sim <- simulate(200)
for (nperm in c(99, 9999))
    res[[length(res) + 1]] <- run(sim, "Overall", nperm, 1, if (nperm < 1000) 3 else 1)
res <- do.call(rbind, res)
write.csv(res, out, row.names = FALSE)
