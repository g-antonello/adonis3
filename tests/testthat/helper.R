utils::data(dune, dune.env, package = "vegan", envir = environment())
env <- dune.env
set.seed(42)
P <- permute::shuffleSet(20, 199)
bys <- list(NULL, "terms", "margin", "onedf")
has28 <- utils::packageVersion("vegan") >= "2.8"

## table and every permuted F must agree; rows can be a subset of columns
expect_same <- function(new, ref, r2 = TRUE) {
    cols <- if (r2) c("Df", "SumOfSqs", "R2", "F", "Pr(>F)")
            else c("Df", "SumOfSqs", "F", "Pr(>F)")
    a <- as.matrix(as.data.frame(new)[seq_len(nrow(ref)), cols])
    b <- as.matrix(as.data.frame(ref)[, cols])
    expect_identical(rownames(a), rownames(b))
    expect_equal(unname(a), unname(b), tolerance = 1e-7)
    expect_equal(unname(as.matrix(attr(new, "F.perm"))),
                 unname(as.matrix(attr(ref, "F.perm"))), tolerance = 1e-7)
}
