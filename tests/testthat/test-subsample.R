context("subsampling controls")

library(testthat)
library(GenomicRanges)

example_gr.path = system.file("extdata", "example_gr.rds", package = "chromunity")
tiles_gr.path = system.file("extdata", "tiles_gr.rds", package = "chromunity")

## subset of the example concatemers (only those with >= 3 monomers)
small_concatemers = function(frac = 0.35, seed = 42) {
    example_gr = readRDS(example_gr.path)
    example_gr$cid = example_gr$read_idx
    tt = table(example_gr$cid)
    keep = as.integer(names(tt)[tt >= 3])
    set.seed(seed)
    example_gr[example_gr$cid %in% sample(keep, round(length(keep) * frac))]
}

test_that("sliding_window_chromunity respects take_sub_sample = FALSE", {
    this.gr = small_concatemers()

    this.chrom = NULL
    msgs = capture_messages({
        this.chrom = sliding_window_chromunity(concatemers = this.gr, chr = "chr12",
            resolution = 1e5, window.size = 5e6, genome = NULL, mc.cores = 2,
            take_sub_sample = FALSE, verbose = TRUE)
    })
    expect_identical(class(this.chrom)[1], "Chromunity")
    expect_false(any(grepl("Taking sub-sample", msgs)))
    expect_gt(length(this.chrom$concatemers), 0)
})

test_that("concatemer_chromunity_sliding caps the subsample at the number of rows", {
    ## 60 concatemers with 3-6 monomers each: fewer than the 1000 minimum sample size
    example_gr = readRDS(example_gr.path)
    example_gr$cid = example_gr$read_idx
    tt = table(example_gr$cid)
    keep = as.integer(names(tt)[tt >= 3 & tt <= 6])
    set.seed(1)
    this.gr = example_gr[example_gr$cid %in% sample(keep, 60)]
    tiles = readRDS(tiles_gr.path)

    this.res = NULL
    msgs = capture_messages({
        this.res = concatemer_chromunity_sliding(this.gr, tiles = tiles,
            take_sub_sample = TRUE, frac = 0.5, verbose = TRUE)
    })
    expect_s4_class(this.res, "GRanges")
    expect_gt(length(unique(this.res$cid)), 0)
    ## 59 rows have > 1 tile: the requested sample was capped at 59, not 1000
    expect_true(any(grepl("Number sampled: 59", msgs)))
})

test_that("take_sub_sample = TRUE requires a subsample.frac", {
    this.gr = small_concatemers()
    expect_error(
        sliding_window_chromunity(concatemers = this.gr, chr = "chr12",
            resolution = 1e5, window.size = 5e6, genome = NULL, mc.cores = 1,
            take_sub_sample = TRUE, subsample.frac = NULL, verbose = FALSE),
        "requires a non-NULL subsample.frac")
})
