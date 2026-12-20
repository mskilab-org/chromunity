library(chromunity)
library(GenomicRanges)
library(data.table)
library(testthat)

context("sliding_window_background on non-standard genomes")

mk_binsets = function(chr = "NC_017276.1") {
    do.call(c, lapply(1:6, function(i) {
        n = 2 + (i %% 3)
        GRanges(seqnames = chr,
                IRanges(i * 10000 + seq(0, by = 5000, length.out = n), width = 1000),
                bid = paste0("b", i))
    }))
}

test_that("sliding_window_background works for a non-human chromosome with genome.to.use = NULL", {
    ## issue #18: .chr2str() coerced the chromosome name to integer NA and the
    ## default region (si2gr(binsets)) was zero width without seqlengths
    bs = mk_binsets()
    res = suppressWarnings(sliding_window_background(chromosome = "NC_017276.1",
                                                     binsets = bs, n = 5, num.cores = 1,
                                                     genome.to.use = NULL))
    expect_true(is.data.table(res))
    expect_gt(nrow(res), 0)
    expect_false(any(is.na(res$seqnames)))
    expect_true(all(res$seqnames == "NC_017276.1"))
    expect_true(all(res$start >= 1))
    expect_true(all(res$start <= max(end(bs))))
    expect_true(all(grepl("^rand_", res$bid)))
})

test_that("sliding_window_background uses an explicit region when genome.to.use = NULL", {
    bs = mk_binsets()
    region = GRanges("NC_017276.1", IRanges(1, 200000))
    res = suppressWarnings(sliding_window_background(chromosome = "NC_017276.1",
                                                     binsets = bs, n = 5, num.cores = 1,
                                                     genome.to.use = NULL, region = region))
    expect_true(is.data.table(res))
    expect_gt(nrow(res), 0)
    expect_true(all(res$start <= 200000))
})

test_that("sliding_window_background fails clearly for an unknown chromosome in a named genome", {
    bs = mk_binsets()
    sizes = tempfile(fileext = ".chrom.sizes")
    writeLines(c("chr1\t249250621", "chr2\t243199373"), sizes)
    expect_error(sliding_window_background(chromosome = "NC_017276.1", binsets = bs, n = 2,
                                           num.cores = 1, genome.to.use = sizes),
                 "not found in seqlengths")
})
