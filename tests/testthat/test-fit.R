context("fit / glm.nb.fh resolve MASS without MASS attached")

## chromunity imports only MASS::ginv, so any bare MASS call (glm.nb, theta.ml,
## negative.binomial) only resolves when the user happens to have MASS attached.
## test_chromunity.R attaches MASS, which is why the bug went unnoticed (#22), so
## this file explicitly runs with MASS off the search path.

with.mass.detached = function(expr) {
    had.mass = 'package:MASS' %in% search()
    if (had.mass)
        detach('package:MASS', character.only = TRUE)
    on.exit(if (had.mass) library(MASS), add = TRUE)
    force(expr)
}

## small synthetic annotated binsets: count grows with the two covariates, so the
## negative binomial fit is well behaved
make.annotated.binsets = function(n = 200, seed = 42) {
    set.seed(seed)
    dt = data.table::data.table(bid = 1:n, setid = 1:n,
                                mean.dist = stats::runif(n, 1e4, 1e5),
                                cardinality = sample(2:6, n, TRUE),
                                width = stats::runif(n, 1e3, 1e4))
    mu = exp(0.5 + 0.2 * log(dt$cardinality) + 0.3 * log(dt$width / 1e3))
    dt[, count := stats::rnbinom(n, mu = mu, size = 5)]
    dt
}

test_that("fit returns a fitted negbin model when MASS is not attached (issue #22)", {
    ab = make.annotated.binsets()
    with.mass.detached({
        model = fit(ab)
    })

    expect_false(is.null(model$model))
    expect_s3_class(model$model, 'negbin')
    expect_equal(model$covariates, c('cardinality', 'width'))

    ## sscore dispatches predict() on the negbin model, ie needs MASS's S3 method too
    with.mass.detached({
        scored = sscore(ab, model)
    })
    expect_true(all(c('count.predicted', 'enrichment', 'pval') %in% names(scored)))
    expect_true(all(is.finite(scored$count.predicted)))
})

test_that("glm.nb.fh works with and without a fixed theta when MASS is not attached", {
    ab = make.annotated.binsets()
    ab[, multiway := cardinality > 2]
    ab$count.predicted = ab$count + 1  ## offset must be positive

    with.mass.detached({
        ## fixed theta: the path synergy() takes after fit()
        fh = chromunity:::glm.nb.fh(data = ab, count ~ multiway + offset(log(count.predicted)),
                                     theta = 5, control = glm.control(maxit = 50))
        ## no theta: estimates theta itself (theta.ml); the toy data make that
        ## estimator noisy, we only care that it runs without MASS attached
        fh.est = suppressWarnings(
            chromunity:::glm.nb.fh(data = ab, count ~ multiway + offset(log(count.predicted)),
                                   control = glm.control(maxit = 50)))
    })

    expect_s3_class(fh, 'negbin')
    expect_s3_class(fh.est, 'negbin')
    expect_true(all(is.finite(coef(fh))))
    expect_true(all(is.finite(coef(fh.est))))
})
