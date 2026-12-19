context("igraph API compatibility")

library(GenomicRanges)

test_that("chromunity does not call deprecated igraph functions", {
    ns = asNamespace("chromunity")
    fns = Filter(function(n) is.function(get(n, ns)), ls(ns, all.names = TRUE))
    code = unlist(lapply(fns, function(n) deparse(body(get(n, ns)))))
    expect_false(any(grepl("graph\\.adjacency\\s*\\(", code)))
    expect_false(any(grepl("igraph::clusters\\s*\\(", code)))
    expect_false(any(grepl("igraph::graph\\s*\\(", code)))
})

test_that("gr.peaks resolves tied peaks with connected components", {
    ## two disconnected equal-height peaks: only the component holding the first peak is peeled
    gr = GRanges("chr1", IRanges(start = c(1, 11, 21, 41, 51), width = 10), score = c(1, 2, 1, 2, 1))
    res = suppressWarnings(gr.peaks(gr, field = "score", peel = 1, bootstrap = FALSE, verbose = FALSE))
    expect_equal(length(res), 1)
    expect_equal(as.character(seqnames(res)), "chr1")
    expect_equal(c(start(res), end(res)), c(11, 20))
    expect_true(res$peeled)

    ## two equal-height peaks bridged by a shared segment: merged into one peak spanning both
    gr2 = GRanges("chr1", IRanges(start = c(1, 11, 15, 41, 51), width = c(10, 10, 31, 10, 10)), score = c(1, 2, 1, 2, 1))
    res2 = suppressWarnings(gr.peaks(gr2, field = "score", peel = 1, bootstrap = FALSE, verbose = FALSE))
    expect_equal(length(res2), 1)
    expect_equal(c(start(res2), end(res2)), c(15, 45))
    expect_true(res2$peeled)
})
