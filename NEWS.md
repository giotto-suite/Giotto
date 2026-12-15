# Giotto 4.3.11 (in development)

Requires GiottoClass 0.8.9 (with the Param family classes).

## breaking changes
- HMRF's input defaults to the stored PCA in `runHMRF()`,
  `findSpatialDomains(method = "hmrf")` and the new `param =` route: genes
  are used only when `feats_to_use` is given, an enrichment only with
  `spat_enr_name`, and two inputs at once stop. Before, `runHMRF()` without
  an input fit all genes and `findSpatialDomains()` stopped. `hmrfParam()`'s
  `zscore` now defaults to `NULL`: chosen from the input as `runHMRF()` did
  (`"feature"` for PCs, `"none"` for NMF), `"cell"` on a plain matrix.
- `analyzeData(<giotto>, <spatAutoCorParam>)` always returns the result
  table; its `return_gobject` argument is removed. Use `spatialAutoCor()`,
  which writes the results to the feature metadata as before.

## changes
- `calculateHVF()` marks features that no cell detects as `"no"` in the
  feature metadata. They are left out of the statistics, and were written
  as `NA` before. A feature with an `NA` score (e.g. its `cov_groups`
  z-score) is also marked `"no"`.
- `spatCellCellcom()` (lrmap) needs lrmap >= 0.2.0. p-values are now
  empirical (the share of shifted layouts that reach the observed score)
  instead of a normal tail on z, which made false calls at the niche scale;
  tests the shifts rarely reach get more shifts (`max_shifts`, 1000) and
  then a fitted tail; the new columns `n_shifts` and `tail` report this. A paracrine or niche scale is skipped,
  with a warning, on a section too small for a valid shift null
  (`min_blocks`); `attr(result, "ccc_info")$skipped` lists it.
- `spatCellCellcom()` (lrmap) and `findInteractionChangedFeats()` (edgeicg)
  now remove the same leak: both take the touching cells from the cell
  polygons when the spatial unit has them (`use_polygons`, new in
  `cccParam()`), the leak is estimated on the edges it is removed on, and
  `leak =` accepts the result of `findInteractionChangedFeats()` so one
  estimate serves both. The coefficients removed are kept in the lrmap fit
  and drawn by the new `plotLRmapLeak()`.
- `plotLRmapPair()` shows expression after the leak removal of the fit, the
  values the test was made on.
- `spatCellCellcom()` (lrmap): `log2fc` and `PI` are `NA` when a
  leak-corrected score is negative (before: a log2fc of about -40);
  `threads` defaults to the session's cores (`determine_cores()`) instead
  of 1.
- With edgeicg >= 0.3.3, the paracrine scale of
  `findInteractionChangedFeats()` is calibrated by the same toroidal shifts
  as the niche scale (smooth expression trends gave false paracrine calls),
  and a mistyped engine setting in `icfParam(...)` is an error.
- `findInteractionChangedFeats(expression_values = )` is passed to edgeicg
  (the raw count matrix to use) instead of being reported as ignored.
- `cellProximityMotifs()` needs smotif and smotifrs 0.3.0 or later.
  `set_seed = FALSE` now gives a new seed every run (the seed was always
  set before); engine settings given to `motifParam(...)`, such as
  `cond_temp`, reach the engine (they were stored and never read); with a
  `strata_column` the labels are permuted within strata, and asking for
  `null = "stratified"` without one is an error (before: a plain
  permutation labelled stratified). `z` is `NA` when the null never varies
  and `fold` is `NA` when its mean is 0 (before: values such as 6.7e7).
- The result of `cellProximityMotifs()` records what it was computed on
  (`attr(, "motif_info")`); `spatMotifPlot(motifs = )` reads the cluster
  column, network and size from it. When a motif has more occurrences than
  `max_per_class`, `spatMotifPlot()` draws a random sample and reports the
  true number (before: the first ones in node order, which could make a
  widespread motif look localised).
- Giotto suggests edgeicgrs and lrmaprs, the Rust kernels of edgeicg and
  lrmap.
- `spatCellCellcom(param = )` stops with a clear message for an engine
  that has no `giotto` method (such as CellChat, which runs through
  `runCellChat()` in GiottoConnect).
- The virtual `markersParam` and `cccParam` family classes are now defined
  in GiottoClass too. The `giotto` method of `analyzeData()` for
  cell-cell communication is set on `lrmapCccParam`, the lrmap engine,
  rather than on the family.
- `findSpatialDomains()` takes `param =`: an engine of the spatial domain
  family (`GiottoClass::spatialDomainParam`), also from other packages:
  `hmrfParam()` or `GiottoConnect::bayesspaceParam()`. `hmrfParam` extends
  this family instead of `bluster::BlusterParam`, whose methods cluster the
  rows of a matrix without the spatial context; k-means or Leiden run through
  `clusterData()` and `doLeidenCluster()`. `clusterData()` has a `giotto`
  method for `hmrfParam` that reads its input and spatial network, shared
  with `runHMRF()`.
- `runHMRF()` and `findSpatialDomains()` gain `return_gobject` (default
  `TRUE`), like the other wrappers: `FALSE` returns the domains (for
  `runHMRF()`, one table per setting) without writing them.
- The `param =` routes of `spatialAutoCor()`, `findSpatialDomains()` and
  `spatCellCellcom()` share their checks: the engine must belong to the
  command's family and have a method for a `giotto` object, and inputs
  given to the command that the engine's method does not take are named
  as ignored.
- `spatialAutoCor()` records its step and Param in the history when it
  writes to the object, so engines' citations show in `objCitations()`.
  `analyzeData(<giotto>, <spatAutoCorParam>)` stops when given
  `return_gobject`, pointing to `spatialAutoCor()`.
- `spatialAutoCor()` takes `param =`: any engine of the spatial
  autocorrelation family, also from other packages
  (`spatialAutoCor(g, param = GiottoConnect::nnsvgParam())`). Its
  `expression_values` default is now `NULL`, which means `"normalized"` for
  `method` (as before) and the engine's own default for `param`.
- The virtual `spatAutoCorParam` family class is now defined in GiottoClass,
  so other packages can add engines to it. `moranParam`, `gearyParam` and
  `binSpectParam` stay here and work as before; their `analyzeData()`
  methods are set on each engine rather than on the family.

## bug fixes
- `calculateHVF()` with `zscore_threshold = NULL` (`cov_groups`) or
  `difference_in_cov = NULL` (`cov_loess`) now selects by `n_top_feats`
  alone, as documented, and as `var_threshold = NULL` already did. Before,
  every detected feature got `NA`, and the `cov_loess` plot failed.

# Giotto 4.3.10

Requires GiottoClass 0.8.7.

## breaking changes
- The ONTraC v1 functions are removed: `installGiottoONTraCEnvironment()`,
  `getONTraCv1Input()`, `runONTraCV1()` and `loadOntraCResults()`. Use
  `GiottoConnect::runONTraC()`, which installs ONTraC on first use and stores
  its results in the object. Their plots are removed too, in favour of
  general ones: `plotSpatNicheClusterProb()` to `spatCellPlot2D()`,
  `plotSpatNicheClusterBin()` to `spatPlot2D()`, `plotCellTypeNTScore()` to
  `ridgePlot()`, `plotCTCompositionInNicheCluster()` to
  `plotLabelComposition()` and `plotNicheClusterConnectivity()` to
  `GiottoConnect::plotONTraCConnectivity()`.
- MAST moves to GiottoConnect: `findMastMarkers()` and
  `findMastMarkers_one_vs_all()` are removed, with `method = "mast"` of
  `findMarkers()`, `findMarkers_one_vs_all()` and `findClusterTreeMarkers()`
  and the `adjust_columns` argument. `GiottoConnect::runMAST()` gives the same
  results. MAST is no longer in Suggests.
- `spatCellCellcom()` defaults to `method = "lrmap"`: multi-scale
  ligand-receptor co-location from the lrmap package
  (github: drieslab/lrmap). The original Delaunay test stays available as
  `method = "classic"`; classic-test arguments given with the default method
  are reported as ignored. The lrmap result has one row per pair, cell-type
  pair and `scale`; the classic consumers (`combCCcom()`,
  `plotCCcomHeatmap()`, `plotCCcomDotplot()`) take one scale of it.
- `spatialDE()` and `spatialAEH()` are removed, together with the `"spatialDE"`
  method of `runPatternSimulation()`. Use `binSpect()` for spatially variable
  features.
- `spark()` is removed, with the `"spark"` method of `runPatternSimulation()`,
  and SPARK is no longer in Suggests. `GiottoConnect::runSparkX()` runs
  SPARK-X, the scalable successor of SPARK.
- `runPatternSimulation()` and `simulateOneGenePatternGiottoObject()` are
  retired. Planted spatial patterns with ground truth are planned for CellMix.
- `detectSpatialPatterns()` is removed, with `showPattern()`,
  `showPattern2D()`, `showPattern3D()`, `showPatternGenes()` and
  `selectPatternGenes()`; factoextra is no longer in Suggests. Use spatial
  co-expression modules (`spatialCoexpression()`) or the local statistics of
  `runLocalAutoCor()` for spatial expression patterns.
- The multinet Louvain is removed: `clusterParam("louvain_multinet")`
  (`LouvainMultinetClusParam`), `cluster_method = "louvain_multinet"` of
  `clusterCells()` and `subClusterCells()`, and `version = "multinet"` of
  `doLouvainCluster()` and `doLouvainSubCluster()`. Their `gamma` and `omega`
  (`louvain_gamma`, `louvain_omega`) arguments are deprecated; multinet is no
  longer in Suggests. Use the igraph Louvain or Leiden.
- The ArchR functions move to GiottoConnect: `createArchRProj()` keeps its
  name and `createGiottoObjectfromArchR()` is now
  `GiottoConnect::archrToGiotto()`. ArchR is no longer in Suggests.
- `trendSceek()` is removed, and trendsceek is no longer in Suggests. Use
  `binSpect()` for spatially variable features.
- The legacy HMRF workflow is removed: `doHMRF()`, `initHMRF_V2()`,
  `doHMRF_V2()`, `addHMRF()`, `addHMRF_V2()`, `loadHMRF()`,
  `writeHMRFresults()`, `viewHMRFresults()` (and its `_V2`, `2D`, `3D`
  variants) and the spatial gene selectors `filterSpatialGenes()`,
  `chooseAvailableSpatialGenes()`, `checkAndFixSpatialGenes()`. Use
  `runHMRF()`, which needs neither Python nor smfishHmrf, graphcoloring or
  tidygraph.
- `silhouetteRank()` and `silhouetteRankTest()` are retired, with the
  `"silhouetteRank"` method of `runPatternSimulation()` and their Python scripts.
  Use `binSpect()` for spatially variable features.
- `giottoToAnnData()`, `giottoToSpatialExperiment()` and
  `spatialExperimentToGiotto()` are no longer re-exported; use the
  GiottoConnect versions.
- `doLeidenClusterPython()`, `LeidenPythonClusParam` and
  `clusterParam("leiden_python")` are removed. Use `doLeidenCluster()` or
  `clusterParam("leiden_igraph")`; its default `"modularity"` objective with
  `resolution` is leidenalg's `RBConfigurationVertexPartition`.
- `gefToGiotto()` is no longer re-exported (it is removed from GiottoClass).
  `importStereoSeq()` reads Stereo-seq GEF files.
- `getGEFtxCoords()` is removed. `importStereoSeq()` reads Stereo-seq GEF files.
- `giottoToAnndataZarr()` is retired, and basilisk is no longer imported.
  `GiottoConnect::giottoToAnnData()` writes AnnData (.h5ad) without Python.
- `doScrubletDetect()` moves to GiottoConnect as `runScrublet()`, which gives
  the same scores (columns `scrublet_score` / `scrublet_doublet`) and installs
  Python's scrublet with `reticulate::py_require()` instead of the Giotto
  conda environment.
- Louvain clustering runs through igraph (`igraph::cluster_louvain()`) instead
  of Python's community module: `doLouvainCluster(version = "igraph")` (the
  new default), `clusterParam("louvain_igraph")` (`LouvainIgraphClusParam`),
  `clusterCells(cluster_method = "louvain_igraph")`,
  `subClusterCells(cluster_method = "louvain_igraph")` and
  `doLouvainSubCluster(version = "igraph")`. `"community"` /
  `"louvain_community"`, `LouvainCommunityClusParam` and
  `inst/python/python_louvain.py` are removed, and `louv_random` is
  deprecated. Clusters differ from the Python ones; `doLouvainCluster()` now
  sets a seed by default (`set_seed = TRUE`) for reproducible clusters.

## new
- `runNucleusDeconv()` types every cell of a segmentation, such as H&E
  nuclei, from the spots it lies in. A classifier on per-cell features (e.g.
  image embeddings stored as the expression of the nucleus spatial unit, or
  their PCA with `dim_reduction_to_use`) is trained so that the average
  prediction of each spot's cells matches the spot's deconvolved proportions
  (the learner of HEDeST, Gortana et al. 2026) and explains the spot's
  expression with spatialDWLS's dampened weights. Cells between spots are
  typed too. Writes the probabilities as a spatial enrichment of the cell
  unit and `<name>_type`, `<name>_confidence` and `<name>_spot` to its
  metadata. The method is `deconvParam("nucleus", ...)` (all training
  settings, including the optimizer and the train/validation/test split) on
  `analyzeData()`, which works on plain feature matrices; the fitted model
  is kept in `misc$model` and applies to other cells with `predict()`. The
  test spots are scored (`misc$model$test_loss`). Needs spatialDWLS >= 0.1.2.
  `methodCitation()` gives the HEDeST and spatialDWLS papers for these
  params.
- `hierarchicalCellTypes()` reads out cell type probabilities (from
  `runNucleusDeconv()` or any deconvolution) as a lineage and, when it holds
  at least `tau` of the lineage's probability, a subtype.
- `addStatistics(stats = "shape")` adds polygon `perimeter`, `circularity`
  and `elongation` to the cell metadata, next to `"area"`: per-cell QC for
  segmented images (mIF, H&E), as transcript counts are for RNA.
- `filterParam("outlier")` for `filterGiotto(param =)`: per-cell QC on
  continuous values, such as image intensities and polygon shape. Values are
  features of the filtered matrix and/or `svkey()`s (cell metadata such as
  `svkey("area")`, or features of another feature type), tested one after
  another with a MAD (`side`, `nmads`, `log`) or percentile rule, optionally
  on their per-cell mean (`combine = "mean"`, e.g. erythrocytes) and within
  groups (`by = svkey("core")`). `filterGiotto()` passes the object to
  `filterData()` as `context` for this.
- Marker positivity for protein imaging (mIF, CODEX, IMC):
  `thresholdParam("binarize", threshold = "peak")` (background peak plus
  `sigma` standard deviations, a port of the mifr / supervised-annotation
  rule; `sigma` per marker) and `threshold = "gmm"` (two-component Gaussian
  mixture), both through `histThreshold()`. `fixed =` sets single markers'
  thresholds, numeric thresholds may be named by feature, `by = svkey()`
  finds thresholds within each group (core, sample) through
  `processExpression()`, and the thresholds used are returned as attribute
  `"thresholds"`. `thresholdParam("minmax", quantile = c(NA, 0.9999))`
  clamps each feature at its own quantiles (winsorising).
- `calculateClusterTree()` gains `scale_feats =`. `TRUE` z-scores each feature
  over the cells before the cluster means are correlated, so every feature
  counts equally rather than in proportion to its expression: the tree of
  feature-scaled values, computed from the per-cluster sums and sums of squares,
  so it works for disk-backed expression, which `normalizeGiotto()` does not
  scale. On a fetal liver Xenium section, the scaled tree with average linkage
  matched lineages curated from markers far better (adjusted Rand index 0.88 at
  10 groups) than the unscaled tree with any linkage (0.41-0.61). Default `FALSE`.
- NMF is a Param family on `reduceData()`, like PCA: `nmfParam(method =
  c("auto", "rcppml", "als"))`. `"als"` (alternating least squares with
  RcppML's solvers) runs on in-memory matrices and is streamed over
  disk-backed expression by GiottoDisk, one cell window at a time; `"auto"`
  uses RcppML in memory, and on disk RcppML when the store fits the memory
  budget, the streaming engine otherwise (`dry_run = TRUE` shows the
  choice). `runNMF()` is a thin wrapper over it, with
  `method = "auto"` by default: in-memory results are unchanged.
- `exportImageTiles()` writes training data for image models: a tile
  centred on each polygon, its mask, centroids and labels (cell metadata
  columns, or data.frames and matrices such as cell type proportions) to one
  HDF5 file laid out for Python readers (`tiles` is `(n, h, w, c)`: RGB
  tiles `uint8`, rescaled exactly as for `calculateImageEmbedding()`;
  selected channels `uint8` or `uint16` for integer images), with the image, tile size, pixel size and
  package versions as attributes. The tiles are the ones
  `calculateImageEmbedding()` embeds, cut in batches with one image read per
  block of tiles.
- `filterParam("variance")` removes features without variance across cells
  (or with variance up to `min_var`) and keeps every cell. `filterGiotto()`
  takes it through a new `param` argument, which replaces the detection
  thresholds. Use it on continuous features such as image embeddings before
  `runPCA()`.
- `createGiottoStereoSeqObjectBin()`, `createGiottoStereoSeqObjectCell()` and
  the `create_gobject()` of `importStereoSeq()` gain `load_transcripts`: the
  bin1 spots of the bin GEF as `giottoPoints` of feature type `"rna"`, one
  point per spot and gene at the spot's center, with the spot's count of that
  gene as `count`. It cannot be combined with `load_binpoints`. With
  `backend =` it needs a GiottoDisk whose Stereo-seq reader takes
  `load_transcripts`.
- Image embeddings at scale and with traceable weights:
  `calculateImageEmbedding(h5_file = )` (or `imageFeatParam(h5_file = )`
  for timm engines) writes the embeddings to an HDF5 file (float32) as the
  Python worker computes them, never through R's memory, and stores the
  expression as an HDF5-backed `DelayedMatrix` that `runPCA()` and other
  functions read in blocks. With GiottoDisk installed, `runPCA()` (method
  `"auto"`) uses GiottoDisk's gram-eigen PCA on such dense on-disk
  matrices (GiottoDisk registers that routing for `DelayedArray`): two
  block passes instead of one per Lanczos iteration. timm params gain `revision` (pin hub weights to
  a commit, branch or tag; also for timm names whose weights are on the
  hub) and `checkpoint` (a local weights file, e.g. a fine-tuned model,
  with `checkpoint_strict`). The weights used (hub commit, checkpoint
  sha256, parameter count, timm version) are recorded in the recipe
  (`misc$weights`) and the object history. An existing `h5_file` is an
  error unless `overwrite = TRUE`. Image features computed in memory are
  stored as a dense `Matrix` (they were converted to a sparse one).
- Image modules are extensible by dispatch: timm engines have their own
  `analyzeData()` method, `h5_file` works for every tile engine (custom
  ones too), and
  morphology without an image is its own method. The timm worker and
  `GiottoClass::imageTileApply()` cut tiles with the same
  `tilework::pointTileApply()`. `methodCitation()` covers timm models
  (PyTorch Image Models), Reinhard normalisation, colour deconvolution and
  CLAHE. Reinhard targets given as a file are read like any Giotto image,
  sampled at `sample_size` pixels. Morphology is computed for all polygons
  at once.
- Image processing out of core: `processImages()` (and `processData()` on a
  `giottoLargeImage`) runs pixel operations as one fused pass through
  tilework's `rasterApply()` (each block read and written once, halos with
  replicated edges, global statistics passes, so results do not depend on
  the tiling) and stores a new file-backed image in the same frame, with
  the steps recorded in its `imageMetadata()` history. `imageProcessParam()`
  methods: `"af_subtract"` (autofluorescence subtraction, ratios given or
  from channel exposure times), `"select"`, `"percentile_stretch"` (exact
  global percentiles), `"gamma"`, `"gaussian"`, `"median"`, `"tophat"`
  (background subtraction, cost independent of the radius), `"clahe"`
  (seamless), `"reinhard"` (H&E stain normalisation to a reference image)
  and `"deconvolve"` (H&E/DAB colour deconvolution), plus `"custom"`
  kernels. The kernels are ported from the mifr multiplex IF prototype.
  Value ranges come from `GiottoClass::imageValueRange()`, so 8-bit,
  16-bit and float images are handled alike (percentile histograms use at
  most 65536 bins).
  `asPixelOp()` turns a param into its pixel operation, so other packages
  can add methods. The pixel params `normParam("arcsinh")`,
  `thresholdParam("binarize")` and `thresholdParam("minmax")` stream the
  same way (they ran in memory before). Requires tilework >= 1.0.0.9006.
- `calculateImageEmbedding()`: image embeddings of polygons (cells, nuclei,
  `tessellate()` tiles) from a `giottoLargeImage` or `giottoAffineImage`,
  stored as the expression of the spatial unit
  (`feat_type = "image_<model>"`), ready for `runPCA()`, clustering or
  `runWNN()`. A model runs on tiles centred on each polygon, pooled over its
  mask: any model the Python package `timm` builds, such as Hugging Face
  pathology models, with `"uni2"` (UNI2-h) as a preset; an R function of
  the tiles and masks; or a tile param from another package, since each
  engine is an `analyzeData()` method on the tile array. Per-cell channel
  intensities are `GiottoClass::aggregateFeatures(image_names =,
  fun = "mean")`, polygon shape is `addStatistics(stats = "shape")`. timm models
  run through `GiottoUtils::py_run()`: one worker per image reads the
  tiles with tilework and loads the model once, in an environment (`torch`,
  `timm`, `pillow`) built on first use, or an own Python via `python_env` /
  `options(giotto.py_python = list(timm = ))`; the versions used are kept
  in the object's history.
  Each engine is an `imageFeatParam()` with `analyzeData()` methods on
  plain images and polygons (no giotto object needed) and on a giotto
  object. Tiles come from `GiottoClass::imageTilePlan()` (tilework); affine
  images are read through their transform without resampling, and the
  pixel size comes from the image (`GiottoClass::pixelSize()`). The recipe
  (method, parameters, image, channels, pixel size, transform) is kept with
  the features and the param in the object's history. Adds the polygons'
  centroids as spatial locations when the unit has none.
- `runHMRF()` and `runNeighborhoodPCA()` declare their papers
  (`methodCitation()`; Zhu et al. 2018 and BANKSY, Singhal et al. 2024): the
  citation is shown once per session and `objCitations()` lists it.
- `runLocalAutoCor()` and `localAutoCorParam()`: local spatial
  autocorrelation per cell and feature over a spatial network, with its
  z-score, stored as expression values (`local_moran`, `local_gi`,
  `local_gistar`, each with `_z`). `method = "moran"`: local Moran's I
  (Anselin 1995; `variance = "conditional"` as spdep's default, or
  `"total"`), as `spdep::localmoran()` with `style = "W"`. `"gi"` / `"gi*"`:
  Getis-Ord Gi / Gi* (Getis and Ord 1992), z-scores as `spdep::localG()`.
  Built from the spatial smoothing operator and `featStatsParam` power sums
  (needs the GiottoClass `gsource` with `featStatsParam` `sum3` / `sum4`); a
  disk backend adds its own method for its store.
- `localAutoCorClusters()`: labels cells from a `runLocalAutoCor()` result
  for cluster maps with `spatPlot2D(cell_color = )`: LISA quadrants for local
  Moran's I (high-high, low-low, high-low, low-high, as spdep's `pysal`
  quadrants), hot and cold spots for Gi / Gi*, and "not significant". Reads
  only the given features, so it runs on disk-backed objects.
- `local_autocor_values()`, `local_moran_values()`,
  `local_getis_ord_values()`: the statistic and z-score from values, their
  spatial lag and per-feature sums, exported so backends that work in windows
  of cells (GiottoDisk) use the same formulas.
- `cccParam("lrmap")` and `analyzeData()` methods for ligand-receptor
  co-location (lrmap): contact, paracrine and niche scale, a toroidal-shift
  null, a default test of co-location beyond that of the two cell types,
  removal of transcripts leaked between touching cells (estimated on all
  features), complexes through `lr_table`, and an optional expression-only
  reference scale. Runs on in-memory and GiottoDisk-backed expression.
- `plotLRmapOverview()`, `plotLRmapPair()` (tissue map of per-cell local
  scores, or a zoom with ligand and receptor) and `plotLRmapCompare()`
  (expression-only calls versus spatial support).
- Library normalization accepts `scalefactor = "median"` (in `normParam("library")`,
  `normParam("default")` and `normalizeGiotto()`): values are scaled to the
  median library size of the cells, so they stay on the scale of the counts.
- `runHMRF()` and `findSpatialDomains(method = "hmrf")` gain
  `dim_reduction_to_use` / `dim_reduction_name`: fit HMRF on a stored
  dimension reduction, such as `runNMF()` factors of spatially variable
  genes (`zscore` then defaults to `"none"`). RcppML is now listed in
  Suggests (used by `runNMF()`).
- `runHMRF()` and `findSpatialDomains(method = "hmrf")` gain `spat_enr_name`:
  fit HMRF on a stored spatial enrichment, such as the module scores of
  `spatialCoexpression()`, instead of expression. `hmrfParam(zscore =
  "feature")` scales each input column, the default for an enrichment.
  Needs spatialHMRF >= 0.1.1.
- `calculateHVF(method = "var")` selects the `n_top_feats` features with the
  highest variance of `expression_values`, from the same statistics pass as
  `cov_groups`, so it also runs on GiottoDisk stores.
- `findInteractionChangedFeats()` (edgeicg) gains `region_column`: a cell metadata
  column with a region per cell (spatial domains, niches). Every effect is then
  also estimated within each region, with a test of whether it differs between
  regions (`$ICFregion`: effect, log2 FC, z and q per region; `Q`, `q_het` and a
  `pattern` of `shared`, `specific`, `opposite` or `variable`). The leak model
  stays global. `plotICFRegion()` draws the effect per region. Needs edgeicg
  >= 0.2.0.
- `findInteractionChangedFeats()` (edgeicg) with `selected_feats` now fits the
  leak (transcripts from touching neighbours) on all features and tests only
  the selected ones, so the contact results no longer depend on the selection.
  `leak_genes = "tested"` restores the faster fit on the selected features.
  Needs edgeicg >= 0.3.0 (older versions keep the old behaviour).
- `importCosMx(backend =)` returns `GiottoDisk::importCosMxDisk()`, and
  `createGiottoCosMxObject(backend =)` creates the `giotto` object as a
  managed on-disk project from the same arguments: polygons from the
  `polygons.csv`, the expression matrix, cell metadata, transcripts and
  images. `poly_read_fun` repairs a vendor polygon export as it is read; it
  needs a `backend`.
- `importCosMx()` / `createGiottoCosMxObject()` read CosMx RNA + protein
  (multiomic) runs: `protein_dir` points to the protein flat files. Targets
  become feature type `"protein"`, the isotype controls (`CodeClass`
  "Negative" in the plex file) `"protein_neg"`; the `Channel-*` columns are
  not loaded. `keep_cells = "intersect"` keeps the cells with RNA expression,
  protein expression and a polygon, every feature type in one cell order, and
  warns with the number dropped per reason. Protein metadata goes to feature
  type `"protein"` under protein names (`nCount_protein`, ...). With
  `backend`, the protein arguments are passed to GiottoDisk, which must be
  reinstalled after this version to use `protein_dir`.
- `createGiottoCosMxObject()` gains `meta_cols`: with a `backend`, the cell
  metadata columns to load (ignored with a warning without one).

## changes
- `processImages()` writes into the project of a disk-backed object
  (GiottoClass `imageOutputDir()`), one folder per image (a VRT's tiles
  beside it), registered there and kept by the next snapshot; images of other
  objects still go to `giotto.image_dir`.
- `processData()` works on a `giotto` object: `key =` names its input,
  the `raw` expression by default, and the result is set back.
  `processExpression()` is deprecated in its favour.
- `clusterData()` on an object takes `key =` naming what to cluster, the
  same key `GiottoClass::getGiotto()` reads. Its name params, such as
  `dim_reduction_name`, refine the key.
- `findSpatialDomains(method = "hmrf")` fits the input it is given and
  stops with the steps when there is none, instead of falling back to the
  HVFs or all features. The recommended input is made beforehand: spatially
  variable genes (`spatialAutoCor()`), NMF factors or PCs of those
  (`runNMF()`, `runPCA()`), then `dim_reduction_to_use`. BANKSY keeps the
  HVFs by default.
- `runHMRF()` scales PCs per feature by default (`zscore = "feature"` with
  `dim_reduction_to_use = "pca"`); other dimension reductions stay
  unscaled.
- `runHMRF()` warns when it fits more than 200 features directly: the time
  of a fit grows with the square of the number of features.
- `findSpatialDomains()` defaults to `method = "hmrf"`, and its BANKSY
  method is now called `"banksy"` (was `"neighborhood"`). BANKSY uses the
  HVFs by default, or all features when there is no `"hvf"` feature
  metadata column, instead of failing.
- scater, Seurat and STexampleData are no longer in Suggests; no Giotto code
  used them.
- `runMisty()` draws its cross-validation folds without caret (no longer in
  Suggests); the folds are the same as before.
- Functions with a `cores` argument (`binSpect()` and the other spatial gene
  methods, the Visium reader) set data.table threads only while they run;
  they no longer change the session setting. Requires GiottoUtils 0.2.12.
- `cellProximityMotifs()` needs smotif and smotifrs 0.2.0 or later (both in
  Suggests, installed from GitHub); 0.1.0 fails on disk-backed objects.
- The CosMx reader reads the exprMat in batches of lines and parses only the
  rows of the requested `fovs`, so memory follows the selected cells instead
  of the whole slide (reading the 9-FOV breast subset: 3.0 instead of 7.3 GB).
  In-memory transcripts and polygons with `FOVs` are read the same way (one
  FOV of a 3.8 GB transcript file: 7.2 GB before).
- The in-memory CosMx reader stores `fov` as an integer, as the vendor files,
  the MERSCOPE reader and the GiottoDisk CosMx reader do (it was text).
- The in-memory CosMx reader leaves out a cell with NA values in an exprMat
  as a cell missing from that matrix, with a warning naming it.

## bug fixes
- `processImages()` and `processData(<giottoLargeImage>)` set up each op of
  a list for what the ops before it produce, not for the input image: an op
  reports its output value range and integer-ness, and the next op takes
  its range, histogram bins and `max` from that. `normParam("arcsinh")`
  then `"clahe"` gave a constant image, `percentile_stretch(out_max = 1)`
  then `gamma` gave values up to 256 instead of 1, and a stretch after
  `deconvolve` saw 8-bit instead of optical density values. An automatic
  `thresholdParam("binarize")` threshold after ops that change the values
  is an error (it is taken from the input image), and ops after
  `"custom"` warn that they take the input's range unless `max` is given.
- The default output datatype of `processImages()` follows the values after
  the last op: the smallest integer type holding the range, else `"FLT4S"`.
  `percentile_stretch(out_max = 1)` on a 16-bit image was written as 16-bit
  integers (all 0 or 1), `thresholdParam("minmax", values = FALSE)` on an
  integer image wrote its `NA` as 0 (any op that can give `NA` is now
  written as float), and `"gaussian"` always wrote float. `"binarize"` and
  8-bit stretches (`out_max = 255`) now write `"INT1U"`. A given `datatype`
  still wins. This replaces the exported `preservesValueRange()`.
- `addStatistics(stats = c("area", "shape"), spat_unit = )` writes the
  polygon statistics to the cell metadata of `spat_unit` (and `feat_type`).
  They went to the default spatial unit, with that unit's cell IDs.
- `importCosMx(micron = TRUE)` and `createGiottoCosMxObject(micron = TRUE)`
  scale the polygons read from the CosMx polygon csv (`poly_pref = "csv"`) to
  microns, and with them the cell centers. Only the transcripts, the images
  and the mask polygons were scaled, so the csv polygons stayed in pixels.
- `runPCA()` and `reduceData(<matrix>, pcaParam())` with scaling leave out
  features with zero variance, with a warning naming them. Scaling divided them
  by 0, which filled the matrix with NaN and failed the PCA or later steps
  (for example image embeddings with ReLU features that are 0 in every cell).
- `createGiottoCosMxObject()` with RNA read only as transcripts
  (`load_expression = FALSE, load_transcripts = TRUE`) and no protein kept
  every polygon, including cells with no row in the RNA metadata. It now
  keeps the RNA metadata's cells, as it does with protein.
- `runNMF()` works on disk-backed (GiottoDisk) expression: the selected
  features are read into memory before the factorization.
- Giotto installs from source on Windows again. A leftover configure script
  still set up the removed basilisk dependency and stopped the install.
- `runHMRF()` and `findSpatialDomains()` report a missing spatialHMRF
  before reading the expression values, not after.
- `runNeighborhoodPCA()`, `runHMRF()` and `findSpatialDomains()` name the
  `feats_to_use` entries that are neither a feature metadata column nor a
  feature, instead of failing with "subscript out of bounds".
- `makeSignMatrixDWLS()` works on a disk-backed expression (GiottoDisk). It
  reads only the signature features; results in memory are unchanged.
- `spatialAutoCorLocal()` failed on every network and weighting ("long
  vectors not supported" or an S4 coercion error). On a gobject's expression
  and spatial network, all its methods now run through `localAutoCorParam()`
  ("mean" through the spatial smoothing operator), with neighbour weights
  normalized per cell; `wm_method = "distance"` weights neighbours by the
  network's inverse distance, except for `"gi*"` (equal weights).
- The VisiumHD reader loads data without tissue images (e.g. cropped exports)
  with its default `load_image = TRUE`: it warns and continues without an
  image instead of stopping.
- `plotICFExposure()` works with one feature on an in-memory object; the
  subset dropped to a vector and was sent to `GiottoDisk::storeRead()`.
- `findInteractionChangedFeats()` (edgeicg) returns an empty `ICFscores` table when nothing passes, instead of failing with "non-numeric argument to mathematical function".
- `get10Xmatrix()` reads a `features.tsv` with fewer columns than `gene_column_index` again, using column 1 with a warning (broke in 4.3.7 development, e.g. the VisiumHD workshop data).
- `plotCellProximityFeats()` works with its default `show_plot`, `save_plot` and `return_plot` (`NULL`); it failed with "argument is of length zero".
- `clusterCells(cluster_method = "leiden")`, `subClusterCells(cluster_method =
  "leiden")` and `doLeidenSubCluster()` run again: they passed arguments of the
  retired Python Leiden to igraph's. `pyth_leid_weight_col` names an edge
  attribute; both `pyth_leid_part_type` values use igraph's modularity
  objective. `doLeidenCluster(return_gobject = FALSE)` returns the clusters as
  a table. `python_path` is deprecated in `clusterCells()`,
  `subClusterCells()`, `doLeidenSubCluster()` and `doLouvainSubCluster()`.
- Stereo-seq tissue mask polygons (`load_mask = TRUE`, the default for
  `type = "bin"`) were upside down relative to the image and the spatial
  locations. They now follow the image's rows, negated with `negative_y = TRUE`.
- Stereo-seq square bins (`type = "bin"`) are placed at their center: the GEF's
  coordinates, the bin's lowest x and y, plus half the bin size. They were placed at
  that corner, half a bin off the image. Their cell metadata gets `array_row` and
  `array_col`, the bin's position in the grid.
- Clustering runs on a `giottoMulti`: `doLeidenCluster()` and
  `clusterData()` write clusters to the multi's joint cell metadata.
- `addStatistics()` on a `giottoMulti` computes polygon area per sample.
- CosMx images and label masks of AtoMx exports, whose file names pad the
  FOV number to five digits (`CellComposite_F00033.jpg`), failed to load
  ("No images found matching fov [F033]"). The digits are now read from the
  files, so both these and the three-digit names of older exports load
  without setting `file_fov_fmt`.
- CosMx csv polygons with `FOVs` failed on exports that write a coordinate as
  `1e+05` ("CSV conversion error to int32"); the column types now come from
  the header.
- `createGiottoCosMxObject()` in memory matches the RNA cells to the
  polygons: polygons of cells without expression (e.g. from the CellLabels
  masks) were kept, so the object failed GiottoClass's ID check later. A
  warning names the cells left out.
- CosMx expression splits: a split keyword that matches no feature no longer
  leaves an empty feature type, and splits that match a single feature (or a
  single cell) stay matrices.
- A non-numeric value in a CosMx exprMat stops with the file and column
  instead of an internal Matrix error; a CosMx load with neither expression
  nor transcripts stops with a clear message.

# Giotto 4.3.6

Requires GiottoClass 0.8.0.

## breaking changes
- `findInteractionChangedFeats()` / `findICF()` use `method = "edgeicg"` by
  default (needs the suggested edgeicg package). The original proximity test
  is kept as a baseline with `method = "classic"`; its specific arguments
  (`expression_values`, `diff_test`, `nr_permutations`, ...) are ignored, with
  a message, by the default method. `filterICF()`, `combineICF()`,
  `plotCellProximityFeats()` and the spot variants need a classic result and
  say so; `plotICF()` draws either.
- The legacy Seurat, AnnData and Bento converters are no longer re-exported:
  `seuratToGiotto()`, `giottoToSeurat()`, `anndataToGiotto()` and
  `createBentoAdata()` are in GiottoConnect. `seuratToGiottoV4/V5()` and
  `giottoToSeuratV4/V5()` are replaced by GiottoConnect's `seuratToGiotto()` /
  `giottoToSeurat()`.
- 10x feature names are the same whichever file they come from.
  `get10Xmatrix_h5()` names repeated features like `get10Xmatrix()` and
  GiottoDisk: every copy gets `--N` (`Ptp4a1--1`, `Ptp4a1--2`; it gave
  `Ptp4a1`, `Ptp4a1_1`), and features of every type are named from the name
  column in symbol mode (antibodies gave their ids). With
  `split_by_type = TRUE` (the default) repeats are counted within each
  feature type, so a gene keeps its name when an antibody shares it: CytAssist
  protein runs read from the matrix directory gave `CD4--1` for the gene. This
  reaches the Visium, Visium HD and Xenium readers.
- `get10Xmatrix()` returns a `dgCMatrix` (it gave a `dgTMatrix`) without names
  on its row and column names.

## new
- `findInteractionChangedFeats()` gains `method = "edgeicg"` (and `param =`),
  backed by the suggested [edgeicg](https://github.com/drieslab/edgeicg)
  package: spillover-aware interaction-changed features at contact, paracrine
  and niche scale. Transcripts leaked from touching cells (from the cell
  polygons) are removed per cell before testing; niche hits are calibrated
  with a spatial null and attributed to senders. `icfParam()` /
  `edgeIcfParam` make it an `analyzeData()` verb dispatching on the expression
  object; a GiottoDisk expression store is passed to edgeicg as is and read in
  spatial windows, never loaded. `"edgeicg"` is
  the default method; plots for its results are `plotICFOverview()`,
  `plotICFLeak()`, `plotICFPair()`, `plotICFExposure()` and
  `plotICFAttribution()`.
- `normalizeGiotto()` normalizes intensity data such as protein mean
  intensities (CosMx and other imaging panels, e.g. `feat_type = "protein"`)
  with `norm_methods = "clr"` (centred log-ratio per cell, as for CITE-seq
  antibody tags, in the form of established packages), `"gamma_pearson"`
  (per-feature Gamma GLM Pearson residuals with a total-intensity offset, as
  in Bruker's reference code; `clip_quantile`) or `"arcsinh"` (`cofactor`:
  one value, or one per feature). They write `"normalized"` unless `name` is
  given, are linear in the number of cells, and run on GiottoDisk-backed
  objects by reading the matrix into memory. The same methods are
  `normParam("clr")`, `normParam("gamma_pearson")` and
  `normParam("arcsinh", c =)` for `processData()`; each is cited on its help
  page (`?norm_clr`, `?norm_gamma_pearson`, `?norm_arcsinh`). `log(x + 1)`
  is `normParam("log", base = exp(1))`.
- `runMisty()` explains each target feature (e.g. a protein) from views of
  the same cell, its direct neighbours (juxtaview), the tissue around it
  (paraview) and, optionally, the neighbourhood's cell-type composition and
  other feature types (e.g. RNA), as MISTy (Tanevski et al. 2022) does. Views
  are sparse network products and the meta-model's p-values are computed
  without an N x N matrix, so it runs on whole slides and on GiottoDisk-backed
  objects. On the same views it gives mistyR's results (random forest through
  ranger, or linear models), writes mistyR's result files (read by
  `mistyR::collect_results()`) and stores each target's R2 in the feature
  metadata. `sample_by` fits one model per sample (e.g. per FOV) on views
  built from the whole slide, as mistyR's `run_misty()` per sample and
  `collect_results()`; samples run in parallel on a `future` plan.
- `runBanksy()`, which runs the Bioconductor package \pkg{Banksy} (Singhal
  et al. 2024), is in GiottoConnect (`GiottoConnect::runBanksy()`), where
  connections to outside tools live.
- `runBlockPCA()` integrates two or more feature types by block-weighted PCs:
  each feature type's PCs are scaled to unit total variance, weighted (equally
  by default), concatenated and rotated to their principal axes. Linear in the
  number of cells, so it runs on whole slides and on GiottoDisk-backed
  objects. The joint embedding is stored under every integrated feature type
  (reduction method `"blockpca"`), and its integrated kNN, with an optional
  sNN, under the first, with the same arguments as `runWNN()`
  (`integrated_k`, `integrated_network_name`, `integrated_snn`, ...): cluster
  on the sNN and embed with `runIntegratedUMAP(graph = "knn")`, as for WNN.
- `runWNN()` and `runIntegratedUMAP()` gain `graph`. `"dense"` (default)
  runs their code of Giotto 4.3.6 unchanged: the same weights, N x N
  `theta_weighted_matrix`, integrated kNN and UMAP; from 20,000 cells a
  message gives the size of its N x N matrices. `"knn"` computes the method
  of the WNN paper (Hao et al. 2021) on k-nearest-neighbor lists only
  (memory O(N knn_range), time linear in N), so it runs on whole slides and
  on GiottoDisk-backed objects, for two or more feature types: `runWNN()`
  builds the integrated kNN (`integrated_kNN`, `integrated_k` neighbors)
  that `runIntegratedUMAP(graph = "knn")` embeds directly. Its options:
  `l2_norm`, per-feature-type `dimensions_to_use` and `network_names`,
  `engine = "hnsw"`, `integrated_snn` (a shared nearest neighbor network of
  the integrated kNN for clustering: `"giotto"` as
  `createNearestNetwork(type = "sNN")` builds it, or `"jaccard"`),
  `add_to_metadata` (the weights as cell metadata) and `matrix_result_name`
  (the affinity restricted to the integrated kNN as a sparse matrix). Scores
  are capped and the softmax is computed in log-sum-exp form, so no weight
  is `NaN`. Arguments of the other `graph` are ignored with a warning.
- `runWNN()` `reduction_names` defaults to the stored
  `"<feat_type>.<method>"` embedding, else `"<method>"`, so both the earlier
  default (`"rna.pca"`) and the names `runPCA()` gives (`"pca"`,
  `"protein.pca"`) are found.
- `importVisium()` creates a `VisiumReader` with `load_expression()`,
  `load_tissue_position()`, `load_cellmeta()`, `load_scalefactors()`,
  `load_micron_scale()`, `load_image()`, `load_polygon()` and
  `create_gobject()` for standard Visium
  Space Ranger `outs` directories. `backend =` returns
  `GiottoDisk::importVisiumDisk()`.
- `createGiottoVisiumObject()` is built on `importVisium()` and gains
  `backend =`. Its output is unchanged.

## changes
- `processData()` and `processExpression()` take a list of params for any data
  with a method for each param, applied in order; lists worked only on matrices
  and rasters.
- `findInteractionChangedFeats()` works on GiottoDisk-backed objects: the
  expression of `selected_feats` (all features when `NULL`) is read into
  memory, as `runMisty()` and the intensity methods of `normalizeGiotto()`
  read theirs.
- `runWNN(graph = "knn")` stops on embeddings with NA or infinite values, and
  on a feature type with one dimension with `l2_norm = TRUE`.
- `createGiottoVisiumObject()` folder reading takes `tissue_positions.csv`
  (Space Ranger >= 2) when the spatial folder also holds other
  `tissue_positions*` files, and falls back to the `.h5` when the matrix
  directory is absent. h5 input without `h5_image_png_path` no longer errors.
- Visium and Visium HD share one check of `scalefactors_json.json` (extra
  entries are fine) and one image scalefactor lookup: a Visium image not named
  `hires` / `lowres` loads at scale 1 with a message instead of erroring.
- Stereo-seq bin1 points (`load_binpoints = TRUE`) carry the DNB geometry and
  `bin_overlap = "area"`: `calculateOverlap()` gives each DNB to the cell
  outline that covers it, as the cellbin GEF counts it, instead of testing the
  DNB's corner point. `calculateOverlap(bin_overlap = "inside")` keeps the old
  assignment.
- The Stereo-seq cellbin and `readPolygonVizgenParquet()` polygons are built
  with `createGiottoPolygon()`, so invalid outlines are repaired as in every
  other reader (option `giotto.make_valid`). `readPolygonVizgenParquet()` no
  longer returns `NULL`s when `calc_centroids = FALSE`.

## bug fixes
- `calculateHVF()` shows, saves and returns its plot by default again (a
  `NULL` `show_plot` / `save_plot` / `return_plot` turned the plot off), and the `cov_loess` / `cov_groups` HVF plots no longer fail
  on a missing column.
- `read10xAffineImage()` placed images wrongly when the 10x alignment matrix
  has shear or unequal scale; rotations and uniform scale were unaffected.
- `normParam("arcsinh", c = )` stopped with "invalid name for slot of class
  arcsinhNormParam"; the cofactor is now set, also per feature.
- `findInteractionChangedFeats()` with one `selected_feats` stopped with
  `could not find function ":="`; it now gives one row per cell type pair,
  the same values as for that feature tested with others (t.test, wilcox,
  limma and permutation).
- `runWNN()` stores the second weight as `w_<feat_type>`; it was stored
  under the name `NA`.
- `runIntegratedUMAP()` stops after `subsetGiotto()` instead of embedding the
  integrated kNN of the cells before the subset; rerun `runWNN()` or
  `runBlockPCA()`.
- Visium `micron_scale` is measured on the spot grid (spots two array columns
  apart are 100 um apart) instead of taken as `65 / spot_diameter_fullres`.
  10x documents `spot_diameter_fullres` as a drawing size of 60-70 um, so the
  old value was 8% too large on CytAssist runs. Spot polygons are drawn 55 um
  across from that scale (they were 8% small on CytAssist). Space Ranger 1
  runs change by under 0.3%. Objects without scalefactors now get polygons
  and `micron_scale` too.

# Giotto 4.3.5

Downstream packages that stream PAGE (GiottoDisk) should require
`Giotto (>= 4.3.5)` so both backends compute the same scores.

## new
- `importMerscope()` creates a `MerscopeReader` with `load_transcripts()`,
  `load_polys()`, `load_expression()`, `load_cellmeta()`, `load_spatlocs()`,
  `load_image()` and `create_gobject()` for Vizgen MERSCOPE region
  directories. `backend =` returns `GiottoDisk::importMerscopeDisk()`.
- `createGiottoMerscopeObject()` gains `load_images`: mosaic images (e.g.
  `"DAPI_z3"`) placed with `images/micron_to_mosaic_pixel_transform.csv`.
- Atera docs: Atera v1 output (zarr) is read with `importAtera(backend =)` /
  `createGiottoAteraObject(backend =)`, which use GiottoDisk's Atera reader.
  Atera preview data in the Xenium layout reads with the Xenium readers.
- `findCellTypesFromEnrichment()` (and its bar and pie plots) can leave
  cells unassigned below a `min_score` or above a `max_padj`, and with
  `return_gobject = TRUE` writes the assignment to the cell metadata as
  `<enrichment_name>_type`.
- `plotDimCovariateCor()` correlates each component of a linear reduction
  (PCA, NMF, Harmony, LSI) with numeric cell covariates such as sequencing
  depth, as a bar per component for one covariate or a heatmap for several,
  to show whether a component tracks a technical variable before it is used
  downstream.
- `sweepClusterK()` scores a partition at each k over a range (silhouette,
  within-cluster sum of squares, gap statistic), so the number of clusters is
  chosen from the data. It reads a linear reduction or a spatial enrichment
  (for niches) from the giotto object, or takes a matrix, a `dist`, or a
  `spatialCoexpression(return_gobject = FALSE)` result, whose own tree it cuts
  to choose `n_modules`.

## breaking changes
- Atera has no in-memory reader: `importAtera()` and
  `createGiottoAteraObject()` stop unless `backend =` is given, and read
  through `GiottoDisk::importAteraDisk()`. The `AteraReader` class (a
  `XeniumReader` subclass) is removed. Atera preview data in the Xenium layout
  reads with `importXenium()` / `createGiottoXeniumObject()`.
- `createGiottoMerscopeObject()` loads the vendor outputs through
  `importMerscope()`: transcripts, cell boundaries, the expression matrix from
  `cell_by_gene.csv` and, with `data_to_use = "aggregate"`, cell centers from
  `cell_metadata.csv`. No overlap is calculated; use `calculateOverlap()` and
  `overlapToMatrix()` on the created object. Expression values now match
  `cell_by_gene.csv`. `polygon_format = "parquet"` is the default.
  The y coordinates of transcripts, polygons and cell centers are negated.
  `version`, `flip_axis`, `calculate_overlap`, `overlap_to_matrix`,
  `aggregate_stack`, `aggregate_stack_param` and `cores` are deprecated.
  `version = 1` reads the HDF5 cell boundaries when `polygon_format` is not
  given.
- `runPAGEEnrich(return_gobject = FALSE)` returns a `spatEnrObj`, as the
  other enrichment methods do, instead of `list(DT =, matrix =)`.
- Enrichment `p_value = TRUE` keeps the scores and adds p-values: the
  `run*Enrich()` functions store the scores under `name`, the p-values as
  `<name>_p` and Benjamini-Hochberg adjusted p-values as `<name>_padj`, and
  with `return_gobject = FALSE` return the three as a list. PAGE returned
  `-log10(p)` in place of the scores. P-values come from the unscaled
  scores, so `output_enrichment = "zscore"` no longer distorts them.

## changes
- The Stereo-seq readers (`importStereoSeq()`,
  `createGiottoStereoSeqObjectBin()`, `createGiottoStereoSeqObjectCell()`)
  accept a folder with the GEF and registered image files directly, as
  downloaded from the STOmics demo site, as well as a SAW `outs/` directory
  with `feature_expression/` and `image/`.
- PAGE no longer densifies the expression or melts it into a long table: the
  scores come from per-cell moments and one product with the marker matrix.
- PAGE p-values are the permutation null in closed form instead of a
  normal fit to sampled permutations; `n_times` is no longer used by PAGE.
- All three methods work a block of cells at a time and no longer loop over
  cells in R: much faster and with a bounded memory peak, most of all for
  PAGE p-values and hypergeometric enrichment.
- `analyzeData()` for PAGE and hypergeometric takes a `reference` level per
  feature, and rank takes the features' `ranks` across all cells, so a
  disk-backed engine can score windows of cells against all of them.
- Rank p-values reuse the feature ranks instead of computing them again.

## bug fixes
- `createGiottoVisiumHDObjectCell()` loads cell and nucleus polygons from a
  direct `geojson_path`, and with `micron = TRUE` finds the scale factors in the
  segmented outputs folder; both stopped with an error before.
- `findCellTypesFromEnrichment()` defaults to the `"PAGE"` enrichment that
  `runPAGEEnrich()` stores (it looked for `"PAGE_z_score"`), and gives ties
  to the first type instead of a random one.
- Xenium and Atera readers: genomic control probes named
  `Intergenic_Region_*` (Atera WTA panels) and `DeprecatedCodeword_*`
  features were not matched by the default `split_keyword` and were loaded as
  `rna` transcripts, so aggregation added them to the gene expression. The
  defaults now put them in `GenomicControl` and a new `DeprecatedCodeword`
  feature type, matching how the 10x expression matrix is split.
- Xenium and Atera readers: with the default `load_images = "focus"`, an output
  folder without `morphology_focus/` loaded everything else and then failed
  with "invalid 'path' argument". The focus images are now skipped with a
  warning.
- Hypergeometric enrichment scored every cell against other cells'
  thresholds: the per-cell top-percentage cut was recycled down the
  features. It also tested P(X > x) instead of P(X >= x), and a cell with a
  single selected feature scored 0. Scores change.
- PAGE and hypergeometric share one per-feature reference level, the mean of
  the de-logged values logged back in the same base. PAGE logged it in base
  e while the values are in `logbase`, and hypergeometric mixed linear and
  log scales; PAGE scores shift slightly.
- All enrichment methods count a feature as a marker where its sign-matrix
  value is > 0, and return cells in the order of the expression matrix.
- `makeSignMatrixRank()` ranks ties by `"average"` by default, as documented
  and as `runRankEnrich()` does; it used `"random"`.

# Giotto 4.3.4

## new
- `spatialCoexpression()`: spatial co-expression modules in one command.
  Expression is smoothed over a spatial network, the features are
  correlated on the smoothed values and clustered into modules, and each
  module gets a score per cell. Modules are written to the feature metadata
  and the scores as a spatial enrichment. It is built from
  `spatialSmoothParam()`, `featCorParam()` and `createMetafeats()`, so it
  runs on any backend that provides those. `heatmapCoexpression()` plots
  the correlation by module.

## breaking changes
- Removed `detectSpatialCorFeats()`, `detectSpatialCorFeatsMatrix()`,
  `clusterSpatialCorFeats()`, `clusterSpatialCorGenes()`,
  `showSpatialCorFeats()`, `showSpatialCorGenes()`, `rankSpatialCorGroups()`,
  `heatmSpatialCorFeats()` and `getBalancedSpatCoexpressionFeats()`; use
  `spatialCoexpression()` and `heatmapCoexpression()`. The `"grid"` method,
  which failed on a giotto object, is gone.

## bug fixes
- Xenium focus images from Xenium Onboard Analysis 2.x
  (`morphology_focus_0000.ome.tif`, ...) are named by their channel, read
  from the OME header: `dapi`, `18s`, `atp1a1_cd45_e-cadherin`,
  `alphasma_vimentin`, as the files of later versions are named. They were
  `bound1`-`bound4`, which named the DAPI image `bound1`.
- Network smoothing for spatial co-expression averaged each cell only with
  the neighbours stored as `from` for it, about half of them on undirected
  networks; it now uses every neighbour.
- `initHMRF_V2(use_metagene = TRUE)` failed when building the metagene
  matrix. Its metagenes now use the genes most correlated with their module
  instead of the first genes by name.

# Giotto 4.3.3

Downstream packages that import `spatAutoCorParam`, `histThreshold()` or
provide an `analyzeData()` method for `edgeStatsParam` should require
`Giotto (>= 4.3.3)`.

## new
- `thresholdParam("binarize")` takes a per-feature threshold on matrices: one
  value per row, or the rule `"kmeans"` (exact 1-D 2-means, Otsu's split) or
  `"rank"` (top `percentage_rank` percent). `histThreshold()` is that rule on
  a value histogram, so a streaming backend makes the same call; the raster
  Otsu threshold uses it too.
- `spatAutoCorParam()`: Moran's I, Geary's C and binSpect's join count as
  parameter classes, with significance from the closed-form randomisation
  null instead of shuffling. The statistics are computed from GiottoClass's
  `edgeStatsParam()` sums, so any backend providing those gets all three.
  `analyzeData()` runs them on a matrix, a GiottoDisk store or a `giotto`
  object (`return_gobject = TRUE` adds the results to feature metadata).
  `null = "covariate"` conditions Moran's I and binSpect on a cell grouping
  (library-size quantiles by default, or a cell metadata column), so genes
  that only follow sequencing depth or composition stop scoring as spatial.
- `spatialAutoCor()`: the one command for spatially autocorrelated features,
  `method = "moran"`, `"geary"` or `"binspect"` (also `"joincount"`, the
  same test), with `null = "permutation"` or `"covariate"`. It is a thin
  wrapper over `analyzeData(gobject, spatAutoCorParam(...))`. The help topic
  for `spatialAutoCorGlobal()` and `spatialAutoCorLocal()` is now
  `spatialAutoCorGlobalLocal`.
- `binSpect(implementation = "fast")` runs binSpect as that join-count test:
  sparse throughout, exact 2-means or rank binarization, and works on
  GiottoDisk-backed objects.
- `spatialAutoCorGlobal(test_method = "analytic")`: closed-form significance
  for Moran's I and Geary's C in place of Monte Carlo permutations.

## changes
- `binSpect()` now runs the fast join-count test by default
  (`implementation = "fast"`, as in `spatialAutoCor(method = "binspect")`).
  Its p-values come from the randomisation null instead of a Fisher test that
  treated edges as independent, so they are calibrated and far fewer genes
  reach p ~ 0; the result has `statistic`, `z`, `p.value`, `adj.p.value`,
  `n_on` and `odds_ratio`, ordered by `z` (legacy `estimate` is `odds_ratio`,
  `high_expr` is `n_on`). `binSpect.pval` is still written, so HMRF works,
  but fewer genes pass its 0.01 cut. `implementation = "data.table"` restores
  the old results exactly; `spatial_network_k`, `bin_matrix`,
  `calc_hub = TRUE`, `do_fisher_test = FALSE` and a non-default
  `kmeans_algo` select it automatically, with a message. `subset_feats` now
  works on the fast path, and `spatialAutoCor()` gains `feats`.

# Giotto 4.3.2

spatialDWLS moves to its own package,
[spatialDWLS](https://github.com/drieslab/spatialDWLS) (drieslab), which
Giotto now suggests, the way the motif layer suggests smotif.
`runDWLSDeconv()` and `runSpatialDeconv()` keep their arguments and call it;
install it with `remotes::install_github("drieslab/spatialDWLS")`.
Downstream packages that import `dwlsDeconvParam` or provide an
`analyzeData()` method for it should require `Giotto (>= 4.3.2)`.

## new
- `deconvParam()` / `dwlsDeconvParam`: deconvolution as an `analyzeData()`
  verb, the sibling of `enrichParam()`. Dispatching on the expression object
  lets a disk-backed store (GiottoDisk) supply its own streaming method.
- `runDWLSDeconv()` / `runSpatialDeconv()` gain `BPPARAM` (per-spot solves in
  parallel; defaults to `getOption("giotto.bpparam")`) and `na_as_zero`.

## changes
- DWLS is 12-22x faster on 600-20,000 spots serially. Results match 4.3.1 to
  ~1e-15 except for the fixes below.
- `quadprog` and `Rfast` are no longer suggested; spatialDWLS brings
  `quadprog`.
- The `cutoff` argument is documented as what it is: the PAGE z-score a cell
  type must reach in a cluster to be a candidate there, not an expression
  cutoff.

## bug fixes
- `binSpect()` with `spatial_network_k` failed before running (its network
  sizes were split into separate arguments), and so did passing
  `bin_matrix`; with `return_gobject = TRUE` it also wrote no p-values. All
  three work.
- `binSpectMulti()` combined p-values over `df = k` instead of `2k` in
  Fisher's method, so its combined p-values were too small. It now also
  combines unadjusted p-values by default (`summarize = "p.value"`), as
  `binSpect()` already did.
- binSpect's `"matrix"` implementation failed when run serially, and dropped
  edges between cells at distance 0.
- kmeans binarization calls a constant feature off instead of failing, and
  `kmeans_algo = "kmeans_arma_subset"` draws its subset under the seed and
  works with fewer cells than the subset size.
- Visium HD (`importVisiumHD()` and its wrappers):
  - `load_transcripts = TRUE` at 8 or 16 um no longer leaves the bins with
    empty cell metadata.
  - cell metadata rows follow the expression barcodes instead of arrow scan
    order;
  - a direct `.h5` or matrix-market `expression_path` loads;
  - an `.h5` source gives the `rna` feat_type as an mtx one does;
  - the class default `feature_id_type` is `"symbol"`, the value it accepts.
  - `load_expression()` on a `NNNum_outputs.tar` that is not extracted yet
    extracts it; it errored unless the spatial loaders had run first.
  - `micron = TRUE` works with the detected paths; it required
    `scalefactors_path` to be a file, so it errored unless one was given.
- `get10Xmatrix_h5(gene_ids = "symbols", split_by_type = FALSE)` returns gene
  symbols; it returned Ensembl IDs.
- `runDWLSDeconv()`: a cluster with a single candidate cell type in the spot
  round now assigns that type proportion 1; it was left at 0 (an `==` where an
  assignment was meant). On a simulation with single-type niches and
  `n_cell = 5` this lowers the RMSE against the true proportions from 0.167 to
  0.045. With the default `n_cell = 50` it rarely triggers.
- `runDWLSDeconv()`: small negative values from the constrained solver are
  clipped for every cell type, not only the last one.
- `runDWLSDeconv()` no longer leaves the session's random number generator in
  a fixed state.
- `cellProximityEnrichmentSpots()` selects the cell type columns by name. It
  dropped the first column assuming it was `cell_ID`, which the stored result
  keeps last, and failed with "non-numeric argument to binary operator".
- `test-spatial-deconv.R`: the pinned DWLS values predated f8fa23b5 (cluster
  keyed to the expression columns) and failed on `gsource`; they are re-pinned.

# Giotto 4.3.1

Version-only bump. The multicellular motif layer -- `cellProximityMotifs()`,
`motifParam` and its subclasses, and `analyzeData()` handing a backed network
to the method registered for its class -- is listed under 4.3.0 below but
landed on `gsource` after it had moved to 4.3.0, so a 4.3.0 install may predate
it. Downstream packages that import the motif param classes, or provide an
`analyzeData()` method for a backed network carrier, should require
`Giotto (>= 4.3.1)`.

## bug fixes
- **`runUMAP()` searched again instead of reusing the stored kNN.** Its
  default `n_neighbors = 40` needs 39 neighbours per cell, but
  `createNearestNetwork()` stores a `k = 30` kNN by default, so at defaults the
  stored graph was always too narrow and a second graph was built. The default
  is now `n_neighbors = NULL`: under `nn_engine = "giotto"` it reuses the
  stored kNN at its full width (`k + 1`). With nothing to reuse, or another
  `nn_engine`, it falls back to 31 -- the default `k = 30` plus the cell
  itself. **Results-changing** for calls that left `n_neighbors` at its
  default; calls that pass it explicitly are unchanged.

# Giotto 4.3.0

`gsource` moves to its own minor line. It was previously 4.2.4 against
`suite_dev`'s 4.2.3, so the two shared a minor version and a downstream package
could only tell them apart by patch. The accumulated changes below — new
readers, the param families, and several results-changing fixes — are more than
a patch's worth, and a distinct minor makes `gsource` the visibly leading line.

Downstream packages pinning a class or generic added here should require
`Giotto (>= 4.3.0)`.

Deprecation markers were retargeted only where the deprecation is unique to
this line: `calculateHVF()`'s `var_number` and the `runUMAP()` engine note now
say 4.3.0. The `findGiniMarkers()` / `findMarkers()` gini-threshold renames
keep `when = "4.2.4"` — they are on `suite_dev` too, and will ship from there
under that version.



## bug fixes
- **`runUMAP()` was not reproducible**, despite carrying `set_seed = TRUE` and
  `seed_number = 1234`. uwot ran its own approximate neighbour search, and its
  HNSW index build races on insertion order — a C++ thread interleaving the R
  RNG cannot reach, so the seed could never have covered it. Two runs on a
  169,528-cell Atera section gave embeddings differing by a Procrustes RMSE of
  7.3%, with kNN preservation 0.76–0.80. The new `nn_engine` argument defaults
  to `"giotto"`: the neighbour graph comes from Giotto rather than from uwot's
  own search, and is handed over as `nn_method` so uwot runs no search at all.
  Where `createNearestNetwork()` has already run, that is the **stored** kNN
  (see the GiottoClass note on `keep_knn`), so the embedding and the partition
  are built from one search rather than from two that happen to agree;
  otherwise one is built with `GiottoClass::hnswKNN()`, whose index build is
  single-threaded. Neither depends on a seed. `"annoy"` instead pins uwot to a
  backend whose trees are built from the R RNG and whose threading covers only
  the search, also reproducible in-process and across processes; `"uwot"`
  restores the old behaviour.

  On that section, reusing the stored graph costs **5.9s against the old
  behaviour's 6.8s** — reproducible and slightly faster, because recovering
  the kNN takes 0.9s where repeating the search takes 13.8s. Without a stored
  graph to reuse the same call is 19.6s, and `"annoy"` is 16.6s. **Results
  change**: UMAP coordinates differ from previous versions. Nothing downstream
  consumed the embedding — clustering runs on the sNN graph — so this moves
  figures, not analyses. Threading is not given up: `n_threads` still drives
  the smooth-kNN root find and, under `batch = TRUE`, the SGD, both
  reproducible at any thread count.
- **`runIntegratedUMAP()` built its embedding on the wrong graph.** It passed
  `dbscan::kNN()` output to uwot as `nn_method` unchanged, but `dbscan::kNN()`
  removes self-matches while uwot requires each cell to be its own first
  neighbour and drops column 1 when fitting the local connectivity offset. The
  integrated UMAP was therefore built from `k - 1` neighbours with the nearest
  one discarded, against a `log2(k)` target that assumed otherwise. uwot
  validates neither the self column nor the ordering, so it ran without error.
  It now goes through `GiottoClass::nnToUwot()`. **Results change.**
- `getDendrogramSplits()` returned a wrong set of splits whenever two merges of
  the cluster dendrogram shared a height. The internal node walk located each
  node by matching its height against a list it never removed split nodes from,
  so a tie made it re-select a node it had already split: that split was
  emitted twice and its true sibling never at all. The result still had
  `k - 1` rows, so nothing errored. It now walks `hclust$merge` directly, which
  also fixes two latent problems on the same code path — heights were assumed
  to increase with merge order, which `"centroid"` and `"median"` linkage
  violate, and the candidate-list index advanced past entries the list had
  compacted away. **Results change** on any dataset with tied merge heights,
  which near-duplicate clusters readily produce.
- `getDendrogramSplits()` no longer prints one line per merge by default.

## changes
- A `giottoTree` records the features it was built from as `params$feats`
  (`NULL` when every feature was used), so a consumer recomputing over the
  same features can default to them.
- **`calculateClusterTree()` returns a `giottoTree`**, class
  `c("giottoTree", "hclust")`: still an `hclust` to `cutree()`,
  `as.dendrogram()`, `plot()` and the rest, now recording the
  `cluster_column`, `spat_unit`, `feat_type`, `expression_values` and `view`
  it was built from. Functions that analyse along a tree take those as their
  defaults; an explicit argument always wins, with a warning when it differs
  from the tree's, since the results then describe different data than the
  splits. A plain `hclust` works with the arguments passed explicitly. A tree
  whose leaves do not match the clusters in the data is an error rather than
  silently empty or skipped groups.
  `as.data.frame()` / `data.table::as.data.table()` on a `giottoTree` give one
  row per split (`nodeID`, `node_h`, `left`, `right`).
- `findNodeMarkers()` is renamed **`findClusterTreeMarkers()`**. It requires a
  tree and no longer builds one (`cor`, `distance` and `splits` are removed),
  and gains `view =`. `writeClusterTreeQuery()` likewise drops `splits` and
  gains `view =`. In both, and in `annotateClusterTree()`, `tree` is now the
  second argument and `cluster_column` defaults to the tree's.
- `getDendrogramSplits()` is deprecated in favour of
  `data.table::as.data.table(tree)`; it still returns its old table.
- `calculateClusterTree()` gains `view =`. The tree is built from the cells
  that survive the view: per-cluster means are taken over those cells only,
  and a cluster with none left is not a leaf. The view is recorded in the
  tree's `params` attribute.
- `allMatrix`, `featStatsParam`, `cellStatsParam` and the `analyzeData()`
  methods for the two stats params now live in GiottoClass (>= 0.7.4), which
  Giotto requires. `analyzeParam("feat_stats")` / `analyzeParam("cell_stats")`
  build them as before, and results are unchanged. Packages that imported
  these classes from Giotto should import them from GiottoClass.
- `runUMAP()` gains `nn_engine`, defaulting to `"giotto"`: where the neighbour
  graph comes from. It reuses the kNN `createNearestNetwork()` stored when one
  is available, and builds one otherwise. `"uwot"` restores uwot's own choice,
  and any of uwot's backend names — `"fnn"`, `"annoy"`, `"hnsw"`,
  `"nndescent"` — selects that backend directly, so all of them are reachable
  through one argument rather than through `nn_method` in `...`. They are not
  equally reproducible: `"annoy"` builds its trees from the R RNG and threads
  only the search, so repeated calls agree bit for bit, while `"hnsw"` threads
  the index build and does not.
- `runUMAP()` gains `nn_network_to_use` and `network_name`, spelled as
  `doLeidenCluster()` spells them, naming the stored network to reuse.
  `network_name = NULL` derives `<nn_network_to_use>.<dim_reduction_to_use>`.
  An object can hold several kNN networks — one per reduction, or at different
  `k` — so the graph is looked up by name and never guessed at: a derived name
  that is absent falls back to building one and says so, while a name given
  explicitly and not found is an error rather than a quiet substitution.
- `getDendrogramSplits()` returns `node_h` as a numeric column rather than a
  list column, and `nodeID` as the `hclust$merge` row index rather than a row
  counter, so per-node results can be joined back to the tree.

## new
- `importVisiumHD()`, `createGiottoVisiumHDObjectBin()` and
  `createGiottoVisiumHDObjectCell()` gain `backend =`, routing to
  `GiottoDisk::importVisiumHDDisk()` as the Stereo-seq readers do. Without it,
  nothing changes.
- `writeClusterTreeQuery()` builds the annotation query for a cluster tree: the
  tree as an indented outline, the markers separating each branch, and the
  per-cluster markers with a specificity flag. `context` is a free-form named
  list (`tissue`, `disease`, `assay`, ...) rendered into the header. Evidence
  the caller does not supply is computed for them. It runs no LLM, like
  `writeChatGPTqueryDEG()`, and returns the text invisibly rather than only
  writing a file.

  The query asks for a label at **every internal node**, naming the clade
  beneath it rather than describing the split. That is what makes the answer
  cuttable afterwards without asking the model again.

- `annotateClusterTree()` writes that answer onto the object at one or more
  granularities. `k` / `h` mirror `doHclust()` and each value produces its own
  annotation column, so a coarse and a fine labelling of the same cells can be
  compared directly. It delegates the metadata write to
  `GiottoClass::annotateGiotto()`.

  A real answer names only some nodes, so each group takes the first label that
  resolves: its own node; the leaf itself when the group is a single cluster;
  the nearest labelled ancestor; the majority leaf label. The middle two are in
  that order deliberately -- no internal node spans a single leaf, so at the
  finest cut an ancestor-first search returns labels coarser than the leaves it
  started from.

- `findScranMarkers_one_vs_all()` (and so `findMarkers_one_vs_all(method =
  "scran")`) reports a `pi` column -- `logFC * -log10(p.value)`, effect size
  times significance -- and returns each cluster's block ordered by it. The
  p-value is floored at `.Machine$double.xmin` first: the strongest markers
  underflow to exactly 0, and a table sorted on the resulting `Inf` is ordered
  by whichever gene underflowed first. `ranking` is unchanged; it gates the
  `min_feats` rescue and is not presentational. **Row order changes** for
  callers that relied on the previous, undocumented order.

- `findNodeMarkers()` runs differential expression at every branch point of a
  cluster tree, rather than only between the leaf clusters. Each internal node
  compares the clusters on one side of the merge against those on the other, so
  the markers it returns are **conditional**: a gene that says nothing at the
  root can be decisive deeper in the tree. Takes a tree from
  `calculateClusterTree()` and the splits from `getDendrogramSplits()`, and
  returns `$markers` keyed by `nodeID` and `side` plus a `$nodes` summary
  carrying each node's height, cluster membership and count of separating
  genes.

  Any `findMarkers()` method works, because a node comparison is a
  `(group_1, group_2)` relabelling and nothing about that is method-specific.
  Where the statistic is a function of **additive** per-group accumulators the
  work is shared instead: `"scran"` (`sum`, `sumsq`, `n`) and `"gini"` (`sum`,
  `nnz`, `n`) take one grouped pass over the values and combine it per node by
  arithmetic, while `"mast"` -- and anything else needing the per-cell values --
  falls back to one pass per node. On 169,528 cells and 36 clusters the pooled
  route runs the 35 nodes in 5.2 s against ~35 s delegated for `"scran"`, and
  15.4 s against ~70 s for `"gini"`; it is sub-linear in node count, since only
  the pooling grows.

- `calculateClusterTree()` builds the cluster tree as a plain `hclust`, with
  the correlation matrix and the settings used attached as attributes, so
  `cutree()`, `as.dendrogram()`, `ggdendro` and `ape` all work on it unchanged.
  `getDendrogramSplits()` and `findNodeMarkers()` take it as `tree`, and
  `GiottoVisuals::showClusterDendrogram()` plots it — one tree behind all
  three, instead of three rebuilds free to disagree.

  The pseudobulk comes from `analyzeData(featStatsParam, groups = )`, one pass
  on any backend including a disk-backed store, where `calculateMetaTable()`
  loops one `rowMeans` per cluster: 2.3 s against 18.0 s for 36 clusters on
  169,528 cells, agreeing to 2.7e-15. Cluster labels are ordered naturally
  before the correlation is taken, because ward linkage breaks near-ties by
  index and a lexically-ordered column gave 3 differing splits out of 35 on
  that dataset.
- `findGiniMarkers()` and `findGiniMarkers_one_vs_all()` gain a
  `detection_margin` column: per (feature, cluster), how many percentage points
  more of that cluster's cells detect the feature than of the next-highest
  **single** cluster's. Unlike the gini coefficients it contrasts against one
  other cluster rather than the pooled remainder, so it does not inherit the
  `N - n_k` pooling term that makes those coefficients track cluster size; and
  unlike `comb_score` it is not rescaled within cluster, so `max()` per cluster
  is a meaningful "does this cluster have a feature of its own". Intended for
  spotting overclustered fragments.

## Enhancements
* `importXenium()` / `importAtera()` path detection now recognizes zarr
  output (`.zarr.zip` archives and unzipped `.zarr` trees): `filetype` accepts
  `"zarr"` for transcripts / boundaries / cell_meta / expression, and detection
  falls back to zarr automatically when a slot's requested filetype matches
  nothing but a zarr archive is present (zarr-only exports, e.g. Atera).
  Existing datasets detect exactly as before — parquet/csv/h5/mtx still win
  when present. Reading zarr requires the disk pathway
  (`GiottoDisk::importXeniumDisk()` / `importAteraDisk()`); the in-memory
  loaders now point there instead of a bare "not yet supported" stop.

## Bug fixes
* `cellProximityHeatmap()` no longer adds `first_type` and `second_type` columns to the caller's own `CPscore$enrichm_res`. `data.table`'s `:=` modifies in place, so the input object was being mutated as a side effect of plotting it.
* `cellProximityHeatmap()` defaults to a diverging palette centred on zero. Enrichment is a diverging quantity whose neutral point is 0; ComplexHeatmap's default is a sequential ramp fitted to the data range, which put the neutral colour wherever the data happened to sit and made depletion hard to distinguish from weak enrichment. `color_breaks`/`color_names` are unchanged.
* `cellProximityNetwork()` draws node points before node labels. Reversed, every label was rendered underneath its own node.
* `cellProximityBarplot()` encodes significance as bar outline weight, so a pair that just cleared the threshold no longer looks identical to one that cleared it by orders of magnitude, and uses an explicit palette rather than ggplot2 defaults.
* `@param name` no longer starts mid-sentence in the enrichment functions. It read "to give to spatial enrichment results", so `?runRankEnrich` rendered *"name: to give to spatial enrichment results"* -- the word the reader needs was the one missing.
* `runSpatialEnrich()` no longer documents `name`'s default as `PAGE`. It passes `NULL` and each method picks its own, so the documented value was wrong for two of the three.
* `makeSignMatrixRank()`'s `@seealso` pointed at `rankEnrich`, which does not exist; it is `runRankEnrich()`. That was the package's last missing Rd cross-reference, and clearing it takes `R CMD check`'s cross-reference result from WARNING to NOTE.
* `runRankEnrich()`'s `reverse_log_scale` and `logbase` are deprecated: they are ignored, and could not work if they were not. The method ranks genes across cells and then ranks those ranks within each cell, and ranking is invariant to any monotonic per-gene transform, so no value of either argument can move a single rank. The old code computed `log(rowMeans(logbase^expr - 1) + 1)` and never read it -- dead, and expensive, since `logbase^expr` on a `dgCMatrix` returns dense (~460 MB allocated and discarded on a 377 x 151,782 store). Passing either now warns; relying on the defaults is silent, and results are unchanged.
* `expression_values` is now resolved as `match.arg(expression_values[[1L]], ...)` in the three enrichment wrappers. `match.arg(x, choices)` returns the first choice only when `x` is *identical* to `choices`, order included, so the previous idiom depended on each caller's default vector matching the hardcoded list exactly. `runSpatialEnrich()`, whose own default is shorter, did not -- routing to rank with default arguments errored.
* `runRankEnrich()` can be called with its default `expression_values`. The formal default `c("normalized", "raw", "scaled", "custom")` was matched against the same four values in a different order, and `match.arg()` refuses a length-4 argument that is not identical to its choices, so the function errored with *'arg' must be of length 1* unless a value was named explicitly.
* `runPAGEEnrich()` honours `output_enrichment`. The wrapper passed the literal `c("original", "zscore")` down instead of the user's value, so `"zscore"` was silently ignored and PAGE always returned unscaled scores -- while recording the requested setting in `@misc`.
* `runRankEnrich(p_value = TRUE)` returns p-values. The permutation branch recursed without `return_gobject = FALSE`, so it fitted a gamma distribution to a `giotto` object. Score columns are now also selected by name rather than by position, which is what swept a character `cell_ID` into the fit under any column ordering but the assumed one.
* `runSpatialEnrich()` forwards `min_overlap_genes`, `max_block` and `verbose` to the PAGE method. All three were in its signature and documented, and none of them reached the method.
* `runPAGEEnrich()` works on a disk-backed object, via a streaming method contributed by GiottoDisk. Previously it densified the store and failed.
* `exportGiottoViewer()`'s documentation linked to `createSpatialEnrich()`, removed as deprecated.
* `createGiottoXeniumObject()` no longer errors on Xenium-format directories that ship no panel json; feature metadata is generated from the expression matrix when the panel is absent.
* `adjustGiottoMatrix()`, `runGiottoHarmony()` and `runDWLSDeconv()` key the cell metadata to the expression cell axis before using it. All three pulled a metadata column and handed it to a routine that pairs it with the expression columns **by position** -- `limma::removeBatchEffect()`, `harmony::RunHarmony()` and the deconvolution solvers respectively -- while expression and metadata are fetched through independent accessors with no shared-order guarantee. Where the two orders differed, every cell was corrected, integrated or deconvolved against another cell's label, and the result looked entirely normal. **Results will change** on any object whose metadata is not already on the expression axis; the shipped mini visium object is one, where it agrees at zero of 624 positions. A metadata table that does not cover the expression columns is now an error rather than a silent recycle.

## Breaking changes
* `cellProximityEnrichment()` now permutes cell type labels over the **nodes** of the spatial network, so every cell carries one label across all of its edges. Previously it pooled the two endpoint cell-type columns into one vector and reshuffled that, which draws labels degree-weighted and lets a cell take different labels on different edges — never the node permutation the documentation described. The expected counts that produced deviate from the exact node-permutation expectation by up to 13% on the mini Visium leiden labels, and by 50% when cell type tracks node degree. **Enrichment scores and p-values will differ from previous releases**, and there is no option to restore the old null. Observed counts are unchanged. Empirical p-values now use the unbiased `(1 + n) / (1 + number_of_simulations)` estimator and can no longer be exactly zero, which the `PI_value` formula previously had to work around. The simulation no longer materializes a `number_of_simulations x n_edges` table: at 50,000 cells this is ~13x faster and ~4x lower peak memory, and the function now runs at 170,000 cells where it previously exhausted memory. `enrichm_res` gains `sd_sim` and `z`; every existing column keeps its name, class and position, so `cellProximityBarplot()`, `cellProximityHeatmap()` and `cellProximityNetwork()` are unaffected. `cellProximityEnrichmentSpots()` is unchanged and still uses the old helper.
* `findScranMarkers_one_vs_all()` returns `cluster` as **character**. All `findMarkers_one_vs_all()` methods now agree on the type, so their results can be joined or stacked on `cluster` regardless of `method`; previously scran disagreed with gini. Code comparing against a numeric literal needs `"3"` rather than `3`. Note that `method = "mast"` labels the comparison (`"3_vs_others"`) rather than the bare cluster id, so joins across mast and the others still need a translation step.
* `calculateHVF(method = "var_p_resid")` now computes analytic Pearson residuals itself, from **raw counts**, instead of taking the plain variance of whatever matrix it was handed. **Selected features will differ from previous releases.** Previously the residual criterion required running `normalizeGiotto(norm_methods = "pearson_resid")` first *and* passing `expression_values = "scaled"` (the slot that normalization writes to, not the `"normalized"` default) — a three-way agreement nothing verified, and which silently returned the variance of library-normalized values whenever it was not met. `expression_values` is now ignored for this method, with a warning if it was set explicitly. `normalizeGiotto(norm_methods = "pearson_resid")` is unaffected and remains available for producing residuals as a stored matrix.
* `analyzeData(x, varParam)` correspondingly returns the residual variance, and gained a `mean_expr` column. It gains a `theta` parameter (default `100`, following Lause/Kobak and matching `normalizeGiotto()`); `calculateHVF()` exposes the same argument. `IterableMatrix` (BPCells) input now errors rather than silently returning a different statistic.
* `calculateHVF()` gains `n_top_feats` (default `2000`), a top-N cut that applies to **all three** methods, combined with each method's own threshold so the more restrictive one decides. `var_number` is deprecated in favour of it — the old name implied variance and the cut is now method-agnostic. Each method ranks on its own score: residual variance, within-bin COV z-score, or COV above the LOESS fit. For `cov_groups` the z-score is standardised within expression bins, so a global ranking stays balanced across expression levels (a top-2000 cut on a Stereo-seq transcriptome drew 9.6-12.4% from each of 19 of 20 bins; the highest-expression bin is under-represented because COV is compressed there by construction). In practice only `cov_loess` changes at the default — 6,043 features selected before, 2,000 now — since `cov_groups`'s `zscore_threshold` is already stricter than the count.
* `calculateHVF(method = "var_p_resid")` selection defaults change to `n_top_feats = 2000` (was no count) and `var_threshold = 1` (was `1.5`), and the two are now applied **together** rather than the count overriding the threshold. The more restrictive constraint decides; passing `NULL` to either falls back to the other. The old defaults selected on variance alone at a cut that sits essentially at the median of the corrected distribution — measured 1.496 on a Stereo-seq cellbin sample, where `1.5` took 9,696 of 19,558 features. `var_threshold = 1` is now a noise floor (under Pearson residuals variance 1 is the no-signal expectation) rather than a selector, and `var_number` sets the size. On a targeted panel, where `var_number` cannot bind — Xenium's 528 features — the floor is what applies, keeping the 433 above noise.
* `findScranMarkers_one_vs_all()`'s `logFC` threshold now takes effect. The filter read `logFC >= logFC`, where both sides resolved to the result column rather than the argument, so the comparison was always `TRUE` and the threshold was silently ignored — features were kept on `pval` and `min_feats` alone. **Fewer features will be returned than in previous releases**; pass `logFC = -Inf` to restore the old behaviour exactly (`logFC = 0` is *not* equivalent — it still drops down-regulated features, which the broken comparison kept).
* All Leiden entry points now default to `n_iterations = 20`: `doLeidenCluster()`, `doLeidenClusterIgraph()`, `doLeidenClusterPython()`, `subClusterCells()` (was `1000`) and `doLeidenSubCluster()` (was `500`). Measured ARI 0.97 against the 1000-iteration partition on a 159k-cell Xenium dataset, at ~50x the speed. **Cluster IDs will differ from previous releases**; pass `n_iterations = 1000` to restore the old behaviour.
* `runUMAP()` gained size-adaptive `n_epochs` and `init`, both now defaulting to `NULL`. Above 50,000 observations they resolve to `200` and `"pca"`; below it to uwot's own `n_epochs` default and `"spectral"`. A PCA init benchmarked both tighter and faster than a random or spectral init at that scale. Passing either explicitly overrides the adaptation. `n_epochs` was previously a fixed `400`. **Embeddings above 50,000 observations will differ from previous releases.** `runUMAPprojection()` and `runIntegratedUMAP()` are unchanged and still use `spread = 5, min_dist = 0.01`.
* `runUMAP()` now uses `uwot::umap2()` instead of `uwot::umap()`. `umap2()` is the same algorithm with a faster approximate nearest-neighbor backend selected automatically, and it threads the optimizer when `batch = TRUE`. Pass `method = "umap"` to restore the previous engine.
* `runUMAP()` defaults retuned to match the benchmarked streaming pipeline: `min_dist` `0.01` -> `0.05`, `spread` `5` -> `1`, and a new `batch = TRUE` argument (was `FALSE`). `min_dist` and `spread` are changed together because uwot fits the embedding's `a`/`b` curve from the pair. `batch = TRUE` is also what lets `umap2()` thread the optimizer. **Embeddings will differ from previous releases**; `min_dist = 0.01, spread = 5, init = "spectral", n_epochs = 400, batch = FALSE` restores the old shape. `n_neighbors` is unchanged at `40`.

## Changes
* The signature-based analysis functions are documented as **two families** rather than one undifferentiated set. `@family feature set enrichment` covers PAGE, rank, hypergeometric, their router and their sign-matrix builders; `@family spatial deconvolution` covers DWLS, its router and its builders. They are separate because they answer different questions and return different things -- scores versus proportions -- and because `sign_matrix` is not the same object in both: `makeSignMatrixPAGE()` builds a binary membership matrix, `makeSignMatrixDWLS()` builds mean expression per cell type.
* Shared parameters are described once, in `R/dd.R`, following the existing `data_access_params` pattern. `signature_analysis_params` holds the six that genuinely mean the same thing in both families; `enrichment_params` and `deconvolution_params` hold what is specific to each.
* All nine topics in these families gained a real title; they previously repeated the function name.
* `doFeatureSetEnrichment()` states plainly that it drives the external GSEA command-line application over ranked files and is not one of Giotto's spatial enrichment methods -- it takes no `giotto` object -- and gained an example.
* Markdown is enabled across these topics. Only `runSpatialEnrich()` had `@md`, so backticks and `[fn()]` links rendered literally elsewhere.
* `createGiottoXeniumObject()` reads `ome.tif` morphology images directly and no longer converts them through python, so no `tif_exports/` directory is written next to the data. A converted tif left by an earlier run is ignored in favour of the tiled, pyramidal `ome.tif`. JPEG-2000 images, which is what 10x actually ships, are read through a GDAL VRT rather than decoded up front.
* The three remaining metadata writes that relied on row position now key on `cell_ID` instead. `addPolygonCells()` hands over the polygon column with its ids rather than re-sorting a whole metadata table and dropping the key; the HMRF writer names the class vector it has already aligned; and `exprCellCellcom()`'s permutation loop, whose labels are a deliberate shuffle and therefore belong to no cell, writes onto the `cellMetaObj` directly rather than through a setter that aligns on ids. Results are unchanged in all three -- verified identical against the previous implementation for `exprCellCellcom()` (same seed, 5 iterations) and `addPolygonCells()` -- and the positional-cbind warning they emitted is gone.
* gini `min_expr_gini_score` and `min_det_gini_score` renamed `min_expression` and `min_detection` — they gate mean expression and detection fraction, not the gini coefficients. Old names deprecated. [#1238](https://github.com/drieslab/Giotto/pull/1238) by eryuluts

## New
* `cellProximityMotifs()` works on disk-backed projects. As of GiottoClass 0.6.0 a `spatialNetworkObj`'s network slot may hold a backed store instead of an `igraph`, and both are handled. The router hands the engine the network as it is held, with labels named by node ID: the package that owns a backed network class supplies the `analyzeData()` methods that read it, so the same engine runs on the store in place, honouring any pending subset. `method = "auto"` resolves the engine without regard to the network type and dispatches again on it. The earlier fast path that opened the store's parquet files by path -- and so had to decline a subsetted store or one written across several files -- is removed.
* `plotMotifEnrichment()`, `plotMotifGlyphs()` and `spatMotifPlot()` visualize motif results. The triage plot deliberately defaults to effect size against occurrence count rather than a volcano: permutation p-values are floored at `1 / (n_perm + 1)`, so on a real run most significant classes sit exactly on that floor and a volcano's y-axis collapses to a single uninformative line. `style = "volcano"` keeps the conventional view. `plotMotifGlyphs()` draws each motif as the little graph it is, nodes coloured by cell type in canonical slot order, which makes an id like `size4_paw_A-B-B-C` readable at a glance. `spatMotifPlot()` shows where a motif's occurrences sit in the tissue, switching to a density surface above `density_threshold` cells so it stays legible on a large section.
* `cellProximityMotifs()` extends cell-cell interaction analysis from pairs to **multicellular motifs** -- recurrent arrangements of 3 or 4 neighbouring cells, distinguished by shape as well as composition, so a triangle of three cell types is a different motif from a chain of the same three. Alongside the usual label-permutation null it offers a **conditional** null that holds the observed pairwise composition fixed: under the ordinary null any motif built from an attracting pair looks enriched, and the conditional null is what separates a real higher-order niche from an echo of the pairwise signal. Results carry both tails (`p_enrich`, `p_deplete`), an effect size, and `topology` plus a `color_tuple` list column whose positions are structural roles rather than a sort, so `A-B-B` and `B-A-A` stay distinct.
* The motif engine is a pluggable backend rather than a fixed dependency. `motifParam` is a VIRTUAL `analyzeParam` subclass defining the contract and `smotifParam` is one implementation, the same arrangement `pcaParam` has where GiottoDisk contributes `gramEigenPcaParam` from outside the package. A second engine is a new concrete subclass plus its own `analyzeData` method, contributable from another package with no change to Giotto; a test attaches one to prove it. Requires \pkg{smotif} (`Suggests`), whose Rust backend is what makes size 4 tractable at scale.
* `enrichParam()` and the `pageEnrichParam` / `rankEnrichParam` / `hyperEnrichParam` classes put sign-matrix enrichment on the `analyzeData()` verb, following `markersParam`. The arithmetic runs on a bare matrix -- `analyzeData(expr, enrichParam("rank"), sign_matrix = sm)` -- with no `giotto` object involved, and dispatches on the expression object, so a backend can register a streaming implementation against the same generic from another package. `runPAGEEnrich()`, `runRankEnrich()`, `runHyperGeometricEnrich()` and `runSpatialEnrich()` keep their names, signatures and results, and become thin wrappers over it. `runSpatialEnrich()` also gained `include_depletion` and `ties_method`, which were reachable from neither it nor its documentation.
* `importAtera()` and `createGiottoAteraObject()` read Atera output. `AteraReader` subclasses `XeniumReader` — the layouts are identical today, so it overrides only the platform label and inherits the rest, including `backend =`.
* `importStereoSeq()`, `createGiottoStereoSeqObjectBin()` and `createGiottoStereoSeqObjectCell()` gained a `backend =` argument. When set to a `gsource` project backend it routes to `GiottoDisk::importStereoSeqDisk()`, so a Stereo-seq object can be created as a managed on-disk project with expression held in a `parquetExprStore` instead of memory — mirroring what `createGiottoXeniumObject()` already did. `backend = NULL` (the default) is a no-op and leaves the in-memory path byte-identical. Requires a GiottoDisk carrying the matching GEF reader fixes.
* `.stereoseq_build_polygons_from_border()` now populates `giottoPolygon@unique_ID_cache`, as every other polygon constructor does. This is the one change visible on the in-memory path; the cached value equals `unique(poly_ID)` and `spatIDs()` is unaffected. Left unset, adding cellBorder polygons to a backend-managed `giotto` failed, because `setGiotto()` has by then swapped the `SpatVector` for a `parquetGeomStore` and the ID recompute calls `unique()` on it.
* The `method = "var_p_resid"` diagnostic plot is now decision-support rather than a bare scatter: a reference line at `var = 1` (the no-signal expectation for Pearson residuals, so the value the threshold is relative to), a line at the active `var_threshold`, a log10 y-axis so the elbow in a heavy-tailed distribution is visible, and a second panel of mean expression against residual variance. That panel is the check that selection is not tracking expression level, which is what Pearson residuals exist to avoid. The second panel needs \pkg{patchwork}; without it the rank view is returned alone.
* `RcppHNSW` and `rnndescent` added to `Suggests`. Either one accelerates the `runUMAP()` neighbor search; without them uwot falls back to Annoy. `RcppHNSW` is preferred for dense input with a euclidean, cosine or correlation metric (the usual `runUMAP()` case), while `rnndescent` covers sparse input and metrics HNSW does not support. Installing `rnndescent` is **required** to run `runUMAP(dim_reduction_to_use = NULL)` on a sparse expression matrix.
* gini `min_expression_gini` and `min_detection_gini` gate the gini coefficients themselves, defaulting to `-Inf`. [#1238](https://github.com/drieslab/Giotto/pull/1238) by eryuluts
* gini `min_length` pads the per-cluster vector so coefficients compare across runs with different cluster counts. Defaults to `0`, no padding. Replaces the unused `extended_gini_fun()`.
* `analyzeData(x, featStatsParam)` gained `groups` and `stats`, giving per-(feature, group) statistics from one pass. Group means are a pseudobulk matrix and mean plus percent-detected is dot plot input. `groups` may be named or factored by `cell_ID`, which is the only form that cannot be misaligned; an unnamed vector is still positional, with a warning.
* gini coefficients are taken over all features in one vectorized pass instead of one call per feature — 32x faster at 4000 features x 20 groups, cutting the scoring step 0.31s -> 0.18s. Results are bit-identical. Gini marker detection now errors on fewer than 2 groups, where it previously failed inside `mygini_fun()`.
* `markersParam(method = "gini")` and `analyzeData(x, giniMarkersParam)` expose gini marker detection as a verb, and now hold the machinery — `findGiniMarkers()` and `findGiniMarkers_one_vs_all()` are thin wrappers that fetch expression and a grouping. Dispatches on `ANY` because it is derived entirely from `featStatsParam`, so any backend implementing that statistic supplies gini markers with no code of its own.
* gini markers and ligand-receptor scoring now run on that verb, so both work on disk-backed expression. `findGiniMarkers_one_vs_all()` takes one grouped pass instead of one per cluster (8.9s -> 4.2s at 4000 features x 12000 cells x 20 clusters).

## Bug fixes
* gini markers, `findScranMarkers()`, `findScranMarkers_one_vs_all()` and ligand-receptor scoring now match cluster labels to expression columns by `cell_ID`. Expression and cell metadata are fetched independently and are not guaranteed to share a cell order, so statistics were taken over mislabelled cells — none of the 624 cells of `GiottoData::loadGiottoMini("visium")` are in matching position, and only 1 of 70 top-10 scran markers agreed with the correctly labelled run. **Results will change for affected objects**; they were wrong before.
* gini `rank_score` now takes effect. It compared against a rescaled rank capped at 1, and `findMarkers_one_vs_all()` never forwarded it. Default `1` -> `Inf` keeps results unchanged.
* gini `expression_rank` and `detection_rank` now hold ranks, not the `[1, 0.1]` weight behind `comb_score`. Row counts and `comb_score` unchanged.

# Giotto 4.2.3 (2026/05/14)

## Changes
* `createGiottoVisiumHDObject()` deprecated, split into:
  * `createGiottoVisiumHDObjectBin()` - binned outputs
  * `createGiottoVisiumHDObjectCell()` - segmented outputs - support optional transcript loading from the 2 micron bin
* breaking changes to `importVisiumHD()`
* `doLeidenCluster()` now uses the {igraph} method by default. Original python implementation still accessible as `doLeidenClusterPython()`
* Log normalization restricted to `log1p` for sparse-like matrices (`dgCMatrix`, `dbSparseMatrix`, `IterableMatrix`) to prevent OOM sparse->dense conversion

## New
* New StereoSeq reader functions:
  * `createGiottoStereoSeqObjectBin()` - binned outputs
  * `createGiottoStereoSeqObjectCell()` - segmented outputs
* StereoSeq importers: now uses `importStereoSeq()` and `StereoSeqReader` object
  * `gef_type` param for unified GEF type selection replacing the old auto-detection logic

## Bug fixes
* Update `giottoToAnndataZarr` to use basilisk environments required by basilisk v1.22. 
* Replace outdated ggplot aes_string with local aes_string2 function.
* Fix usage of outdated parameter in `giottoToSeuratV5`.
* `binarize()` via `processData()` now correctly preserves sparsity for `allMatrix` and `dgCMatrix` inputs

## Enhancements
* VisiumHD and StereoSeq memory efficiency improved
* `calculateHVF()` speedup via vectorized implementation
* `calculateHVF()` `calc_gini` now defaults to `FALSE` to avoid forced dense conversion for disk-backed workflows

# Giotto 4.2.2 (2025/06/17)

## Changes
* deprecate `doRandomWalkCluster()` and `doSNNCluster()`. These functions will be removed soon.
* switch to clustering framework based on {bluster} via `clusterData()` and `clusterParam()`

## Bug fixes
* fix fov shift detection logic in CosMx imports [#1168](https://github.com/drieslab/Giotto/pull/1168) by jral3s
* fix fov shift inference logic in CosMx imports [#1169](https://github.com/drieslab/Giotto/pull/1169) by jral3s


# Giotto 4.2.1 (2025/05/06)

## Changes
* GiottoUtils req raised to 0.2.4
* terra req raised to 1.8-21

## Bug fixes
* fix `identifyTMAcores()` when no overlap relations are found and an `rbind` error is thrown
* fix `createGiottoCosMxObject()` not passing `load_expression`, `load_cellmeta`, `load_transcripts` params to `importCosMx()`
* fix convenience functions for {terra} `v1.8-21`
* fix `Giotto::` scoped calls for functions that call `update_giotto_params()`

## Enhancements
* `poly_pref` param for `createGiottoCosMxObject()` and `importCosMx()` to select between loading the mask images or the `polygons.csv` as polygon info. 
* `image_negative_y` param for `createGiottoCosMxObject()` for toggling how images and polygons from mask images should be spatially mapped
* `slide` param made more prominent in `createGiottoCosMxObject()`
* `importCosMx()` now supports vectors of filepaths when provided to `$load_images()` and `$load_polys()`
* `importCosMx()` Selected FOVs are now selected in `plot()`.
* performance improvements for default normalization workflow

## New
* `processExpression()` for `giotto` implemented via the `processData()` framework in {GiottoClass} v0.4.7 (see `?processData` and `?process_param`)
* `arcsinh`, `L2`, and `TF-IDF` normalization methods accessible via the `processData()` framework
* `runIterativeLSI()` based on {ArchR} implementation


# Giotto 4.2.0 (2025/01/17)

## Breaking Changes
* Large changes to `createGiottoCosMxObject()` that better reflect NanoString provided outputs. 
* Param naming changes for segmentation wrapper functions `doMesmerSegmentation()`, `doCellposeSegmentation()` `doStardistSegmentation()`

## Bug fixes
* fix `importCosMx()` fov shifts file detection
* fix micron scaling for `importCosMx()`
* `callSpdep()` should also automatically convert *Matrix* classes to `listw`

## Enhancements
* new `stats` param in `addStatistics()` to control which statistics are calculated.
* `"area"` calculation added as an `addStatistics()` `stats` selection
* `adjustGiottoMatrix()` now outputs a `Matrix` structure instead of a base `matrix`

## Changes
* GiottoUtils req raised to 0.2.3
* `adjustGiottoMatrix()` `update_slot` param deprecated in favor of `name`.


# Giotto 4.1.6 (2024/12/09)

## Bug fixes
* `doScrubletDetect()` seed setting

## Enhancements
* `labelTransfer()` now has `integration_method = "harmony"` for label transferring with an integration pipeline. See ?labelTransfer and the `integration_method` section.
* `importXenium()` `load_transcripts()` can now return a `data.table` rather than the `giottoPoints` representation

## New
* `doMesmerSegmentation()` and `doStardistSegmentation()` segmentation wrappers
* `.varexp()` internal for calculating SVD variance determined with support for partial SVDs
* `.cumvar()` internal for calculating cumulative variance explained
* re-export of `dotPlot()` from GiottoVisuals

## Changes
* GiottoUtils req raised to 0.2.2
* GiottoClass req raised to 0.4.5
* GiottoVisuals req raised to 0.2.10


# Giotto 4.1.5 (2024/11/08)

## Enhancements
* `createGiottoXeniumObject()` auto loading for morphology focus images, image directory loading, auto centroid calculation, allow skipping transcript loading

## Website changes
* New Analysis mini tutorials for showing common processing functions independently of the spatial technology.
* New Slide-seq and OpenST examples.
* New Contributing tab with guidelines for contributing to the package and the website.
* New Visualizations tutorials.
* New Giotto workflow and Core Functions tutorials under Get Started tab.
* New Create and change Giotto instructions tutorial.
* New Spatial Patterns tutorials section.
* New tutorials under Interactivity for regions selection with vitessceR.
* New Multi-samples tutorials section.
* Updated technologies examples.
* Updated tutorials for using Docker and Singularity Giotto containers.
* Homogenized variable names across examples and tutorials.

# Giotto 4.1.4 (2024/10/30)

## Changes
* `createGiottoVisiumObject()` apply a modifier of 0.8461538 to visium spot diameter to reflect actual spot size
* `doLeidenClusterIgraph()` deprecate param `resolution_parameter` in favor of `resolution`

## Enhancements
* `createGiottoVisiumObject()` append multiplicative scalefactor to get micron 
  values from the current coordinate units during Visium object creation. 
  Accessible through `instructions(gobject, "micron_scale")`

# Giotto 4.1.3 (2024/10/27)

## New
* Add `giottoToAnndataZarr()` to create a local anndata zarr folder and interact with the vitessceR package.
* `reduceDims()` API function for dimension reductions
* `runNMF()` implementation that works via RcppML

## Changes
* `runWNN()` and `runIntegratedUMAP()` arguments were updated to make the function flexible to handle any number of modalities.
* update `jackstrawPlot()` to make more flexible and efficient. Changed default params for `scaling`, `centering`, and `feats_to_use` to match `runPCA()`
* change warning when reduction "feats" is selected in `runtSNE()` to error to avoid accidentally wiping the `giotto` object.


# Giotto 4.1.2

## Breaking changes
* remove deprecated `PAGEEnrich()`. Use `runPAGEEnrich()` instead
* remove deprecated `rankEnrich()`. Use `runRankEnrich()` instead
* remove deprecated `hyperGeometricEnrich()`. Use `runHyperGeometricEnrich()` instead
* remove deprecated `createSpatialEnrich()`. Use `runSpatialEnrich()` instead
* remove deprecated `heatmSpatialCorGenes()`. Use `heatmSpatialCorFeats()` instead
* remove deprecated `runPAGEEnrich_OLD()`. Use `runPAGEEnrich()` instead
* remove `do_pca`, `expression_values`, `feats_to_use` args from `runGiottoHarmony()`. Running PCA during the `harmony::RunHarmony()` call is deprecated.

## Enhancements
* add `'quantile'` normalization method to `normalizeGiotto()`

## Changes
* `limma`, `plotly`, and `Rtsne` moved to Suggests
* move `progressr` and `jsonlite` dependencies to GiottoUtils v0.1.12
* remove `reshape2` dependency.

## Bug fixes
* `processGiotto()` can now skip adjust step by default

## New
* `identifyTMAcores()` for assigning IDs to tissue microarray spatial data.
* `labelTransfer()` for transferring labels between giotto objects or subsets thereof. Supercedes `doClusterProjection()`

# Giotto 4.1.1

## Bug fixes
* Allow `giottoInstructions` passing for Xenium convenience functions

## Changes
* Deprecate `screePlot()` `name` in favor of `dim_reduction_name` param


# Giotto 4.1.0 (2024/07/31)

## Breaking changes
* Deprecated `detectSpatialCorGenes()` removed. Use `detectSpatialCorFeats()` instead
* Deprecated `findInteractionChangedGenes()` removed. Use `findInteractionChangedFeats()` instead
* Deprecated `findCellProximityGenes()` removed. Use `findInteractionChangedFeats()` instead
* `createGiottoXeniumObject()` has been overhauled and parameters have changed.

## Bug fixes
* Fix error in `plotInteractivePolygons()` when providing a spatial plot with a continuous scale [#964](https://github.com/drieslab/Giotto/issues/964) by jweis3
* Fix error in DWLS `find_dampening_constant()` when `S[subset, ]` produces only 1 gene.
* Fix error in `interpolateFeatures()` where feature names with `-` or starting with numbers did not work
* Add catch in `runPCAprojectionBatch()` for when ncp requested exceeds number of feats used
* Make `spatCellCellcom()` respect `verbose` flag [#949](https://github.com/drieslab/Giotto/issues/949) by rbutleriii

## New
* Dataset affine registration via interactive shiny app and automated SIFT detection
* Cell segmentation via Cellpose
* `read10xAffineImage()` for reading 10x affine transformed images
* Several modular importer and convenience functions
* ONTraC implementation

## Enhancements
* `print()` methods for `icfObject` and `combIcfObject`

## Changes
* require GiottoUtils (>= 0.1.10)
* require GiottoClass (>= 0.3.3)

# Giotto 4.0.8 (2024/05/22)

## Breaking changes
* `crossSectionGenePlot()` removed. Use `crossSectionFeatPlot()` instead
* `crossSectionGenePlot3D()` removed. Use `crossSectionFeatPlot3D()` instead
* `insertCrossSectionGenePlot3D()` removed Use `insertCrossSectionFeatPlot3D()` instead

## Bug fixes
* `binSpect()` param passing error introduced in _v4.0.6_
* updated `viewHMRFresults3D()` and `viewHMRFresults2D()`
* updated `createCrossSections()`, `insertCrossSectionSpatPlot3D()`, `crossSectionPlot()`, `crossSectionFeatPlot3D()`, `insertCrossSectionFeatPlot3D()`, `crossSectionPlot3D()`, `crossSectionFeatPlot()`

## Changes
* GiottoVisuals (>= 0.2.2), GiottoClass (>= 0.3.1), GiottoUtils (>= 0.1.8) are now required.

# Giotto 4.0.6 (2024/05/13)

## Enhancements
* New `interpolateFeature()` for kriging interpolation of values

## Changes
* GiottoVisuals (>= 0.2.0) and GiottoClass (>= 0.3.0) are now required.



# Giotto 4.0.5 (2024/03/12)

## Bug fixes
* Fix Error "cannot coerce class ‘structure("spatLocsObj", package = "Giotto")’ to a data.frame" in `spatialDE()`

## Enhancements
* `readPolygonVizgenParquet()` now has `calc_centroids = TRUE` by default

# Giotto 4.0.4 (2024/02/28)

## Breaking changes
* Remove `do_manual_adj` and image adjustment params from `createGiottoVisiumObject()`
* `createGiottoVisiumObject()` now creates `giottoLargeImage` for spatial images.
* `exprCellCellcom()` deprecated `gene_set_*` params removed

## Bug fixes
* Fix metadata appending/sorting issues introduced by *GiottoClass v0.1.3* (2024/01/12). Affected functions: `addHMRF()`, `addFeatsPerc()`, `doScrubletDetect()`
* `findNetworkNeighbors()` now has default `spatial_network_name` value of `NULL`
* `get10Xmatrix()` now obeys `split_by_type = FALSE`

## Changes
* Deprecate `set.seed` in favor of `seed` param for `binSpect()`
* `binSpect()` now sets a seed by default for reproducibility
* pkgdown files moved to separate [repo](https://github.com/drieslab/Giotto_website)

## Enhancements
* Use `mixedsort()` for unique clusters metadata info
* Remove unnecessary matrix densification and expose `seed` param in `doScrubletDetect()`
* Remove unnecessary matrix densification in `makeSignMatrixRank()`


# Giotto 4.0.3 (2024/02/20)


## Bug fixes
* Remove old argument `type_default = list(pal = c('blue', 'yellow', 'red'))` in plotRankSpatvsExpr()


# Giotto 4.0.2 (2023/12/21)

## Bug Fixes
* fix bug in `doHclust()`

## Changes
* Move *GiottoClass* back to depends to fix access to some generics


# Giotto 4.0.1 (2023/12/16)

## Breaking changes
* Remove `cell_ids` param for `calculateHVF()` in favor of simpler `random_subset`
* Move *GiottoUtils*, *GiottoClass*, and *GiottoVisuals* to imports

## Added
* Add `parse_affine()` for interpreting affine transform matrices
* Add seed setting to `runGiottoHarmony()`
* Add parallelized calculation for `calculateHVF()` when a *future* plan is set

## Changes
* Fix `createGiottoXeniumObject()` feature metadata reading for `.json` file
* Update `runGiottoHarmony()` to call `harmony::RunHarmony()` 
* Update *Matrix* requirement to >= 1.6.2 (a re-install of *irlba* may resolve issues with Matrix incompatibility.)




# Giotto 4.0.0 (2023/11/29)

## Breaking changes
* Update to modular package organization with the main packages being `GiottoUtils`, `GiottoClass`, `GiottoVisuals`, and `Giotto` as the analytical umbrella package.

## Added

* New File `spatial_enrichment_visuals.R`
* New function `findCellTypesFromEnrichment()` within `spatial_enrichment_visuals.R` to show most probable cell types based on a provided enrichment
* New function `plotCellTypesFromEnrichment()` within `spatial_enrichment_visuals.R` that generates a bar plot of cell types vs frequency based on a provided enrichment
* New function `pieCellTypesFromEnrichment()` within `spatial_enrichment_visuals.R` that generates a pie chart of cell types based on a provided enrichment
* New function `addVisiumPolygons()` within `convenience.R` (along with its requisite internal functions) that adds  circular polygons centered at the spatial locations of a Giotto Object made with Visium data. Takes a Giotto Object and a path to the Visium output file `scalefactors_json.json` as input arguments.
* Added `addVisiumPolygons()` to `createGiottoVisiumObject()` workflow.
* Add `cell_ids` param to `calculateHVF()` to allow calculation of HVFs on a subset of cells
* Add seed setting to `runGiottoHarmony()`
* Update `runGiottoHarmony()` to call `harmony::RunHarmony()`


## Changes
* Update *Matrix* requirement to >= 1.6.3



# Giotto 3.3.1 (2023/08/02)

## Breaking changes

* Change `checkGiottoEnvironment()`. Downgrade from error to message and return FALSE when a provided directory does not exist

## Added

* New file `poly_influence.R`
* New function `showPolygonSizeInfluence()` within `poly_influence.R` to show if cells switch clusters when across resized polygon annotations 
* New function `showCellProportionSwitchedPie()` within `poly_influence.R` to visualize results from `showPolygonSizeInfluence()` in a pie chart
* New function `showCellProportionSwitchedSankey()` within `poly_influence.R` to visualize results from `showPolygonSizeInfluence()` in a Sankey diagram
* New function `makePseudoVisium()` within `giotto_structure.R` to generate a pseudo visium grid of circular spots 
* New function `tessellate()` within `giotto_structure.R` to generate a grid of hexagons or squares for spatial binning
* New file `feature_set_enrichment.R`
* New function `doFeatureSetEnrichment()` within `feature_set_enrichment.R` for GSEA analysis
* New function `doGiottoClustree()` within `clustering.R` for visualizations of leiden clusters at varying resolutions
* New `createArchRProj()` and `CreateGiottoObjectFromArchR()` functions to create a `giotto` object with ATAC or epigenetic features using the *ArchR* pipeline.
* New `giottoMasterToSuite()` function to convert a `giotto` object created with the master version to a Giotto suite object.
* New `readPolygonVizgenParquet()` for updated parquet outputs
* Add *checkmate* to Imports for assertions checking
* Add exported `create` function for `exprObj` creation
* New file `spatial_manipulation.R`
* Add `ext()` methods for `giottoPolygon`, `giottoPoints`, `spatialNetworkObj`, `spatLocsObj`, `giottoLargeImage`
* Add `flip()` methods for `giottoPolygon`, `giottoPoints`, `spatialNetworkObj`, `spatLocsObj`, `SpatExtent`, `giottoLargeImage`
* Add access to terra plotting params for `giottoLargeImage` `plot()` method.

## Changes

* Fix bug in `combine_matrices()`
* Fix bug in `createGiottoObject()` that will not allow object creation without supplied expression information
* Updated `polyStamp()` to replace an apply function with a crossjoin for better performance.
* Updated `spatInSituPlotPoints()` with `plot_last` parameter. Default output now plots polygons above points for better visibility.
* Add check for spatLocsObj for spatlocs in polyStamp()
* Removed various print() and cat() statements throughout. 
* Changed default verbose argument to FALSE for createGiottoObject
* Changed default verbose argument to FALSE for joinGiottoObjects
* Changed default verbose argument to FALSE for createGiottoObjectSubcellular
* Default verbose = FALSE argument added to cellProximityEnrichmentSpots
* Default verbose = FALSE argument added to .specific_CCCScores_spots
* Default verbose = FALSE argument added to runWNN
* Default verbose = FALSE argument added to subset_giotto_points_object 
* Default verbose = FALSE argument added to subset_feature_info_data 
* Default verbose = FALSE argument added to subsetGiotto
* Default verbose = FALSE argument added to subsetGiottoLocsSubcellular 
* Default verbose = FALSE argument added to .createGiottoXeniumObject_subcellular
* Update `readPolygonFilesVizgenHDF5()` add option to return as `data.table` and skip `giottoPolygon` creation. Downstream `giottoPolygon` creation refactored as new internal function
* Update cell segmentation workflow to check for *deepcell* and *PIL* python packages
* Update cell segmentation workflow to return grayscale mask images instead of RGB
* Update `createGiottoVisiumObject()` image h5 scalefactors reading to use partial matching for whether hi or lowres image is supplied
* Update `giottoLargeImage` `plot()` method to use `terra::plot()` instead of `terra::plotRGB()` for grayscale images
* Remove unnecessary prints from `subsetGiotto()`
* Fix bug in `readCellMetadata()` and `readFeatMetadata()`


# Giotto 3.3.0 (2023/04/18)

## Breaking changes

* Set Suite as default branch
* Removed all deprecated accessors from `accessors.R`
* `set_default_feat_type()` error downgraded to warning when no `feat_type`s exist for given `spat_unit`
* update `loadGiotto()` and `saveGiotto()` to allow using long strings as column names in the spatVector objects
* `'active_spat_unit'` and `'active_feat_type'` params that can be set through `instructions()` are now used instead of 'giotto.spat_unit' and 'giotto.feat_type' global options
* removed duplicate `create_dimObject()` internal function. Keeping `create_dim_obj()`



## Added

* New implementations of `anndataToGiotto()` and `giottoToAnnData()` for Nearest Neighbor and Spatial Networks
* New `check_py_for_scanpy()` function, shifting code around in `anndataToGiotto()`
* Add `initialize()` method for `giotto`
* Add exported `create` constructor functions for Giotto S4 subobjects
* Add `activeSpatUnit()` and `activeFeatType()` for getting and setting active defaults on gobject
* New `get_*_list()` internal functions for retrieving list of all objects of a particular class for a spat_unit and feat_type
* Add `instructions()` generic for `giotto` to access and edit `giottoInstructions`
* Add `centroids()` method for `giottoPolygon` to get centroid info
* Add `overlaps()` generic for accessing `overlaps` slot of `giottoPolygon`
* Add `[` and `[<*` (empty) access generics to get the data from main slots of `giottoPolygon` and `giottoPoints`
* Add cores detection to run on package attach. (`getOption('giotto.cores')`)
* Add option to return as `giottoPoints` from `getFeatureInfo` (default is still `SpatVector`)
* Add `spatVector_to_dt2` internal as a barebones alternative to `spatVector_to_dt()`
* Add `getRainbowColors()` color palette
* New `assign_objnames_2_list()` and `assign_listnames_2_obj()` internals for passing list names to object `@name` slots and vice versa
* New test_that `test_createObject.R` script for `read` functions/S4 subobject creation
* New test_that `test_accessors.R` script for `accessor` functions
* New test_that `test_gobject.R` script for gobject consistency checks



## Changes

* Update `installGiottoEnvironment()` and downstream internal functions to allow custom python installation with a new argument, `mini_install_path`.
* Update `checkGiottoEnvironment()` to account for custom python installations with a new argument, `mini_install_path`.
* Update `removeGiottoEnvironment()` to account for custom python installations with a new argument, `mini_path`.
* Update `createGiottoObject()` with new data ingestion pipeline
* Modify `cell_ID`, `feat_ID`, `cell_metadata`, `feat_metadata` slot initialization
* Update `read_expression_data()` and `evaluate_expr_matrix()` to be compatible with `exprObj`
* Change `changeGiottoInstructions()` to allow addition of new params and enforce logical class of known params
* Update and fix bugs in `createGiottoCosMxObject()` associated with polygon placement and generation
* Update `plot()` for `giottoPoints` with faster rasterized plotting option. (Now used by default)
* Fix bug in `doLouvainCluster()` (sub)functions and made them compatible with new Giotto Suite framework.
* Fix bug in `gefToGiotto()` bin_size arguments.
* Update `loadGiotto()` and `saveGiotto()` with path.expand to expand provided file/directory paths
* Organize new and refactored slot `check` functions in `giotto.R` for checking gobject consistency during `initialize()`
* Organize new and refactored `evaluate` functions in `data_evaluation.R` for data wrangling of external data
* Organize new and refactored `read` functions in `data_input.R` for ingesting data and converting to list of Giotto native S4 subobjects
* Organize dummy documentation in `dd.R` for inheriting commonly used documentation
* Moved `create_featureNetwork_object()`, `create_giotto_points_object()`, `create_giotto_polygon_object()` to classes.R
* Moved `depth()` from giotto.R to utilities.R


# Giotto 3.2.0 (2023/02/02)

## Breaking changes

* Removed support for deprecated nesting in `@nn_network` slot
* `createSpatialNetwork()` will now output a `spatialNetworkObj` by default when `return_gobject = FALSE`. It is possible to change this back to the data.table output by setting `output = 'data.table'`
* Set incomplete classes in classes.R as virtual to prevent their instantiation
* Removed `createGiottoCosMxObject()` `aggregate` and `all` workflows until they are updated

## Added

* New `gefToGiotto()` interoperability function to convert gef object from Stereo*seq to giotto
* New `giottoToAnnData()` interoperability function to convert giotto object to squidpy flavor anndata .h5ad file(s)
* New `giottoToSpatialExperiment()` and `spatialExperimentToGiotto()` to convert between Giotto and SpatialExperiment
* New `spatialAutoCorLocal()` and `spatialAutoCorGlobal()` functions to find spatial autocorrelations from expression and cell metadata information
* New `createSpatialWeightMatrix()` function to generate spatial weight matrix from spatial networks for autocorrelation
* Add spatial_interaction_spot.R with functions adapted from master branch for working with the Giotto suite object.
* New exported accessors for slots (experimental)
* New `multiomics` slot in `giotto`
* Add `coord_fix_ratio` param to `spatFeatPlot2D()` and `spatFeatPlot2D_single()`
* Add `order` parameter to `dimFeatPlot2D` and `spatDimFeatPlot2d` to plot and order cells according to the levels of the selected feature ([#477](https://github.com/drieslab/Giotto/issues/477))
* Add `plot()` method for `spatialNetworkObj`
* New `set_row_order_dt()` internal for setting `data.table` to a specific row order by reference
* New `fread_colmatch()` internal for fread loading a subset of rows based on matches in a specified column
* Add missing `create_nn_net_obj()` internal constructor function for S4 `nnNetObj`
* Add `id_col`, `x_col`, `y_col` params to `polyStamp()` to make stamp location input more flexible
* Add `optional` and `custom_msg` params to `package_check()`
* New `wrap()` and `vect()` generics for `giotto`, `giottoPoints`, and `giottoPolygons`
* New `rotate()`, `t()`, and `spatShift` generics for giotto subobject spatial manipulation
* New `spatIDs()` and `featIDs()` generics
* New `objName()` and `objName` generics for setting the names of relevant S4 subobjects
* New `rbind()` generic to append `giottoPolygon` objects
* Add packages `exactextractr` and `sf` to "suggests" packages
* Add package `progressr` to "imports" packages

## Changes

* Move giotto object method*specific creation functions from `giotto.R` to `convenience.R`
* Update `addFeatMetadata()` to handle replacement of existing columns
* Update `show()` method for `giotto`
* Update `show()` method for `spatEnrObj`
* Deprecate older snake_case accessors
* Deprecate `polygon_feat_names` param in favor of `z_indices` in `readPolygonFilesVizgenHDF5()`
* Deprecate `xy_translate_spatial_locations()` in favor of `shift_spatial_locations()`
* Optimize `readPolygonFilesVizgen()`
* Fix bug in `replaceGiottoInstructions()` where instructions with more slots than previous are not allowed
* Fix bug in `loadGiotto()` that prevents proper parsing of filenames when spat_unit or feat_type contains '_' characters
* Fix `loadGiotto()` loss of over*allocation for data.tables*based objects after loading from disk


# Giotto 3.1.0 (2022/12/01)  
  

## Added
* New `initialize()` generic that calls `setalloccol()` for data.table*based S4 subobjects to allow setting by reference
* New `spatUnit`, `spatUnit<*`, `featType`, and `featType<*` feat type generics for S4 subobjects for setting the relevant slots
* Add `hexVertices()` to polygon shape array generation functionality

## Changes  

* Update `createGiottoCosMxObject()` for 3.0 and modularization of functions. 'subcellular' workflow has been tested to work along with an updated tutorial.
* Update grid plotting behavior to set a default number columns to use based on number of elements to plot. Can be overridden by explicitly providing input to `cow_n_col` param
* Fix bug in `annotateGiotto()` after 3.0 update ([#433](https://github.com/drieslab/Giotto/issues/433#issuecomment*1324211224))
* Fix bug in `joinGiottoObjects()` metadata processing
* Update seed setting behavior in [dimension_reduction.R](https://github.com/drieslab/Giotto/blob/suite/R/dimension_reduction.R) and [clustering.R](https://github.com/drieslab/Giotto/blob/suite/R/clustering.R)





# Giotto 3.0.1 (2022/11/20)

## Added

* New system color support detection (based on crayon package logic)
* Add ability to turn off colored text in `show` functions with `options("giotto.color_show" = FALSE)`

## Changes

* Fix bug in `extract_polygon_list()` ([#433](https://github.com/drieslab/Giotto/issues/433#issuecomment*1321221382))
* Update Unicode character printing with `show` functions for Latin1 systems





# Giotto 3.0.0 (2022/11/18)

## Breaking changes

* S4 subobjects framework will require giotto objects to be remade

## Added

* New `createGiottoXeniumObject()` for loading 10x Xenium data
* New S4 subobjects. Details can be found in [classes.R](https://github.com/drieslab/Giotto/blob/suite/R/classes.R)
* New basic generics for S4 subobjects. Mainly the use of `[]` and `[]<*` to get or set information into the main data slot
* New `@provenance` slot in S4 subobjects to track provenance of aggregated information (z_layers used for example)
* New `calculateOverlapPolygonImages()` for calculating overlapped intensities from image*based information (e.g. IMC, IF, MIBI, ...) and polygon data (e.g. cell)
* New `overlapImagesToMatrix()` converts intensity*polygon overlap info into an expression matrix (e.g. cell by protein)
* New `aggregateStacks()` set of functions work with multiple subcellular layers when generating aggregated expression matrices

## Changes

* Update `setter` functions to read the `@spat_unit` and `@feat_type` slots of subobjects to determine nesting
* Update of `show` functions to display color coded nesting names and tree structure





# Giotto 2.1.0 (2022/11/09)

## Breaking changes

* Update of python version to **3.10.2** [details](https://giottosuite.readthedocs.io/en/latest/additionalinformation.html#giotto*suite*2*1*0*2202*11*09)

## Added

* New `anndataToGiotto()` to convert scanpy anndata to Giotto






# Giotto 2.0.0.998

## Added

* New `GiottoData` package to work with spatial datasets associated with Giotto
	* Stores the minidatasets: preprocessed giotto objects that are ready to be used in any function
	* Moved: `getSpatialDataset()` and `loadGiottoMini()` functions to this package
* New `saveGiotto()` and `loadGiotto()` for preserving memory*pointer based objects. In [general_help.R](https://github.com/drieslab/Giotto/blob/suite/R/general_help.R)
  * It saves a Giotto object into a folder using a specific structure. Essentially a wrapper around `saveRDS()` that also works with spatVector and spatRaster pointers.
* New `plotInteractivePolygon()` for plot*interactive polygonal selection of points.
* New polygon shape array creation through `polyStamp()`, `circleVertices`, `rectVertices`. In [giotto_structures.R](https://github.com/drieslab/Giotto/blob/suite/R/giotto_structures.R)
* Add accessor functions `get_CellMetadata` (alias of `pDataDT()`), `set_CellMetadata`, `get_FeatMetadata` (alias of `fDataDT()`), `set_FeatMetadata`. See [accessors.R](https://github.com/drieslab/Giotto/blob/suite/R/accessors.R)
* New `filterDistributions()` to generate histogram plots from expression statistics

## Changes

* Deprecate `plotInteractionChangedGenes()` ,`plotICG()`, `plotCPG()` in favor of `plotInteractionChangedFeatures()` and `plotICF()` and `plotCPF()`
* Deprecate `plotCellProximityGenes()`, in favor of `plotCellProximityFeatures()`
* Deprecate `plotCombineInteractionChangedGenes()`, `plotCombineICG()`, `plotCombineCPG()` in favor of `plotCombineInteractionChangedFeatures()` and `plotCombineICF()`
* Deprecate `findInteractionChangedGenes()`, `findICG()`, `findCPG()` in favor of `findInteractionChangedFeats()` and `findICF`
* Deprecate `filterInteractionChangedGenes()`, `filterICG()`, `filterCPG()` in favor of `filterInteractionChangedFeats()` and `filterICF()`
* Deprecate `combineInteractionChangedGenes()`, `combineICG()`, `combineCPG()` in favor of `combineInteractionChangedFeats()` and `combineICF()`
* Deprecate `combineCellProximityGenes_per_interaction()` in favor of `combineCellProximityFeatures_per_interaction()`

## Breaking changes

* ICF output internal object structure names have changed to use feats instead of genes












