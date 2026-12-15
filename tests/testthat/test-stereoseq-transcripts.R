# Stereo-seq bin1 spots as transcript points: one point per spot and gene at
# the spot's center, with its count.

.bin1_tx_gef <- function() {
    list(
        bin1DT = data.table::data.table(x = c(0L, 0L, 1L, 5L),
            y = c(0L, 0L, 2L, 3L), gene_idx = c(1L, 2L, 1L, 2L),
            count = c(1L, 3L, 2L, 1L)),
        bin1GeneDT = data.table::data.table(geneName = c("g1", "g2"),
            geneID = c("id1", "id2"))
    )
}

test_that("bin1 spots are points at their center, with their count", {
    for (neg in c(TRUE, FALSE)) {
        gp <- .stereoseq_build_transcripts(.bin1_tx_gef(), "geneName",
            negative_y = neg, verbose = FALSE)
        expect_s4_class(gp, "giottoPoints")
        expect_identical(gp@feat_type, "rna")
        dt <- data.table::as.data.table(gp, geom = "XY")
        expect_identical(dt$feat_ID, c("g1", "g2", "g1", "g2"))
        expect_equal(dt$x, c(0.5, 0.5, 1.5, 5.5))
        expect_equal(dt$y, (if (neg) -1 else 1) * c(0.5, 0.5, 2.5, 3.5))
        expect_identical(as.integer(dt$count), c(1L, 3L, 2L, 1L))
    }
    gp <- .stereoseq_build_transcripts(.bin1_tx_gef(), "geneID",
        negative_y = TRUE, verbose = FALSE)
    expect_setequal(featIDs(gp), c("id1", "id2"))
})

test_that("load_transcripts and load_binpoints cannot be combined", {
    d <- tempfile("stereoseq")
    dir.create(d)
    file.create(file.path(d, "C0.tissue.gef"))
    on.exit(unlink(d, recursive = TRUE))
    r <- importStereoSeq(d, type = "bin")
    expect_error(r$create_gobject(load_expression = FALSE, load_image = FALSE,
        load_mask = FALSE, load_binpoints = TRUE, load_transcripts = TRUE),
        "`load_binpoints` and `load_transcripts` both")
})
