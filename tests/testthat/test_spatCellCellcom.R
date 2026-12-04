test_that("spatCellCellcom can export objects with subcellular geometry", {
    skip_if_not_installed("future")
    skip_if_not_installed("future.apply")

    # Exercise serialization in the worker without flagging data.table pointers.
    old_options <- options(
        future.globals.onReference = "ignore",
        giotto.use_conda = FALSE, giotto.no_python_warn = TRUE
    )
    on.exit(options(old_options), add = TRUE)

    cell_ids <- paste0("cell", seq_len(8L))
    expression <- matrix(c(1:8, 8:1), nrow = 2L, byrow = TRUE,
        dimnames = list(c("ligand", "receptor"), cell_ids)
    )
    locations <- data.frame(
        cell_ID = cell_ids, sdimx = rep(1:4, 2L), sdimy = rep(1:2, each = 4L)
    )
    points <- createGiottoPoints(data.frame(
        feat_ID = c("ligand", "receptor"), x = 1:2, y = 1
    ), verbose = FALSE)
    polygons <- createGiottoPolygonsFromDfr(data.frame(
        poly_ID = rep(cell_ids, each = 3L),
        x = rep(locations$sdimx, each = 3L) + c(-0.1, 0.1, 0),
        y = rep(locations$sdimy, each = 3L) + c(-0.1, -0.1, 0.1)
    ), verbose = FALSE)
    gobject <- setGiotto(giotto(), list(
        createExprObj(expression, name = "normalized"),
        createSpatLocsObj(locations, name = "raw", verbose = FALSE),
        points, polygons
    ), verbose = FALSE)
    gobject <- addCellMetadata(gobject,
        new_metadata = rep(c("A", "B"), each = 4L), vector_name = "cell_types"
    )
    gobject <- createSpatialNetwork(gobject)

    serial <- spatCellCellcom(gobject,
        cluster_column = "cell_types", feat_set_1 = "ligand",
        feat_set_2 = "receptor", random_iter = 5L, do_parallel = FALSE,
        verbose = "none"
    )
    expect_gt(nrow(serial), 0L)

    # I(1L) starts a separate process even with only one worker.
    old_plan <- future::plan(future::multisession,
        workers = I(1L),
        rscript_startup = quote(options(giotto.use_conda = FALSE))
    )
    on.exit(future::plan(old_plan), add = TRUE)

    parallel <- spatCellCellcom(gobject,
        cluster_column = "cell_types", feat_set_1 = "ligand",
        feat_set_2 = "receptor", random_iter = 5L, do_parallel = TRUE,
        verbose = "none"
    )
    expect_equal(parallel, serial)
    expect_identical(gobject@feat_info[["rna"]], points)
    expect_identical(gobject@spatial_info[["cell"]], polygons)
})
