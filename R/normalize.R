# Data Processing and Pipelining ------------------------------------------ #
# ADDING NEW METHODS
# - 1. Define the operation as a function. 
#      (See # internals / implementations section below)
#   ## if adding a new operation type ##
#   - 1.1  Define an extending param class
#   - 1.2 Create an internal function to generate the class with default params 
#         (See # internals / params setup)
#   - 1.3 Update the relevant factory function (normParam, scaleParam, 
#         adjustParam). Add method to to the `match.arg` and register it in the
#         switch statement, pointing at the new default params internal 
#         function.
# - 2. Add the S4 method for the matrix/param combination desired
# - 3. Update the method documentation (if a method was added). Both the
#      operation-specific documentation and under `process_param`, linking
#      to it.

# Documentation ####

#' @name processExpression
#' @title Expression Data Processing
#' @description
#' `r lifecycle::badge("deprecated")`
#'
#' Use [processData()] on the object instead, which names its input with
#' `key =`: `processExpression(g, param, expression_values = "raw")` is
#' `processData(g, param, key = gkey(slot = "expression", name = "raw"))`.
#' @param gobject `giotto` object
#' @inheritParams processData
#' @param expression_values character. Name of matrix to use
#' @param spat_unit character (optional). spatial unit to use
#' @param feat_type character (optional). feature type to use
#' @param return_gobject logical (optional). Whether to return the `gobject`.
#' When FALSE, the `exprObj` is returned instead.
#' @returns A `giotto` object when `return_gobject = TRUE`. Otherwise, an
#' `exprObj`
#' @seealso [processData()]
#' @keywords internal
#' @md
NULL

#' @name processData
#' @title Composable Data Processing
#' @description
#' Perform data transformations, or set up chains of transformations and
#' operations to be applied to matrix type data or to a `giotto` object.
#' `processData()` is a generic for which methods can be defined off both `x`
#' (the data to transform), and `param` (the transform operation). On an
#' object, `key =` names the input, which is processed and set back.
#' @param x data to transform
#' @param param S4 parameter class defining the transform operation and
#' params affecting it. Can also be a list of several of these objects, acting
#' as a pipeline.
#' @param name character (optional). [Object name][GiottoClass::giotto_schema]
#' to assign to the output. Default `name` changes based on `param` input:
#' * when `param` is `list` or `scaleParam`: `name = "scaled"`
#' * when `param` is `normParam`: `name = "normalized"`
#' * when `param` is `adjustParam`: `name = "custom"`
#' * when `param` is `osmFISHNormParam`: `name = "custom"`
#' * when `param` is `pearsonResidNormParam`: `name = "scaled"`
#' @param \dots additional params to pass
#' @examples
#' m <- matrix(c(0, 0, 3, 2, 0, 5, 4, 0, 0, 1, 12, 0), nrow = 3)
#' 
#' # single operation
#' lib_norm <- normParam("library")
#' lib_norm$scalefactor <- 5000 # alter a default param of library norm
#' processData(m, lib_norm)
#' 
#' # chained operations
#' log_norm <- normParam("log")
#' zscore_rows <- scaleParam("zscore", MARGIN = 1)
#' zscore_cols <- scaleParam("zscore")
#' # this is essentially the same as the default giotto normalization
#' # only difference is the library norm scalefactor change.
#' processData(m, list(lib_norm, log_norm, zscore_rows, zscore_cols))
#'
#' # on a giotto object: the raw expression by default, set back
#' g <- GiottoData::loadGiottoMini("visium")
#' g <- processData(g, normParam("library"), name = "library")
#' # another input, named by its key
#' processData(g, normParam("log"),
#'     key = gkey(slot = "expression", name = "library"),
#'     return_gobject = FALSE)
#' @seealso [process_param] for processing operations that can be performed
#' through `processData()`
#' @returns The same class as `x`; on an object, the object with the result
#' set, or with `return_gobject = FALSE` the processed subobject
#' @md
NULL

#' @name process_param
#' @title Data Processing Parameter Classes
#' @description Data processing operations in Giotto Suite can be divided into
#' normalization, scaling, and adjustments. These operations can be selected
#' via the factory functions `normParam()`, `scaleParam()`, and `adjustParam()`, 
#' respectively.
#' 
#' Requested operations are generated as method-specific param classes that
#' contain all the parameters needed to perform them, editable through `$<-`.
#' @param method character. Name of method to use. See details.
#' @param \dots (optional) Additional named parameters relevant to the param 
#' class.
#' @section normParam methods: 
#' 
#' * [`"default"`][norm_default] - default Giotto normalizations steps 
#' (library + log norms)
#' * [`"library"`][norm_library] - library normalization
#' * [`"log"`][norm_log] - log normalization
#' * [`"osmfish"`][norm_osmfish] - osmfish normalization method
#' * [`"pearson"`][norm_pearson] - Lause/Kobak 2020 pearson residuals
#' normalization
#' * [`"quantile"`][norm_quantile] - quantile normalization
#' * [`"tf-idf"`][norm_tfidf] - Term Frequency-Inverse Document Frequency
#' * [`"l2"`][norm_l2] - L2 normalization (also known as Euclidean
#' normalization)
#' * [`"arcsinh"`][norm_arcsinh] - arcsinh transformation
#' * [`"clr"`][norm_clr] - centred log-ratio across the features of each cell
#' * [`"gamma_pearson"`][norm_gamma_pearson] - Pearson residuals of a
#' per-feature Gamma GLM
#'
#' @section scaleParam methods: 
#' 
#' * [`"default"`][scale_default] - default Giotto scaling steps (scale along
#' features then cells)
#' * [`"zscore"`][scale_zscore] - essentially the same as `base::scale()`, but
#' with a `MARGIN` param allowing scaling long either cols or rows
#' 
#' @section adjustParam methods:
#' 
#' * [`"limma"`][adjust_limma] - limma batch correction
#' 
#' @section thresholdParam methods:
#' 
#' * [`"binarize"`][threshold_binarize] - data binarization (matrices and 
#' rasters)
#' * [`"minmax"`][threshold_minmax] - value restriction/clamping (matrices 
#' and rasters)
#' @details
#' Generated params are S4 objects inheriting from `processParam` and one of 
#' `normParam`, `scaleParam`, and `adjustParam`.
#' @seealso [processData()] for the generic used to apply these params
#' @seealso [processExpression()] for the way to use this framework with the 
#' `giotto` object
#' @md
NULL

#' @name norm_default
#' @title Default Giotto Normalization
#' @description
#' Expression matrix normalization method.
#' 
#' Steps:
#' 
#' 1. [Total library size][norm_library] normalization and scaling by 
#' a custom scale-factor.
#' 2. [Log][norm_log] transformation of data.
#' 
#' @section params: 
#' 
#' \tabular{ll}{
#'   `library_size_norm` \tab logical (default = `TRUE`). whether to perform
#'   library size normalization \cr
#'   `scalefactor` \tab numeric (default = 6000), or `"median"` for the
#'   median library size of the cells. Scalefactor to use after
#'   library size normalization. (skipped if `library_size_norm = FALSE`) \cr
#'   `log_norm` \tab logical (default = `TRUE`). Whether to transform values to
#'   log-scale. \cr
#'   `log_offset` \tab numeric (default = 1). If `log_norm = TRUE`, offset
#'   value to add to expression values to avoid `log(0)`. Note: for sparse-like
#'   matrices (e.g. `dgCMatrix`, 'dbSparseMatrix'), only `log_offset = 1` is
#'   supported (log1p) \cr
#'   `logbase` \tab numeric (default = 2). If `log_norm = TRUE`, log base to
#'   use to log normalize expression values
#' }
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
#' @md
NULL

#' @name norm_library
#' @title Library Size Normalization
#' @description
#' Normalize expression matrix for total library size and then scale by
#' a custom scalefactor.
#' 
#' This method does not work well when any cells/samples
#' have a library size of 0, so filtering prior to this is recommended.
#' 
#' \deqn{\LARGE
#' x'_{i,j} = \frac{x_{i,j}}{\sum_{i} x_{i,j}} \times k
#' }
#' Where:
#' 
#' * (\eqn{x_{i,j}}) is the raw count for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{x'_{i,j}}) is the library normalized and scaled expression value for
#' feature \eqn{i} in sample \eqn{j}
#' * (k) is a scalefactor applied after normalization
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `scalefactor` \tab numeric (default = 6000). Scalefactor to use after 
#'   library size normalization. Expressed as ***k*** in the above equation.
#'   `"median"` uses the median library size of the cells (cells with a
#'   library size of 0 left out), so values stay on the scale of the counts.
#' }
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
NULL

#' @name norm_log
#' @title Log Normalization
#' @description
#' Apply a log normalization
#' 
#' \deqn{\LARGE
#' x'_{i,j} = \frac{\log(x_{i,j} + b)}{\log(a)}
#' }
#' Where:
#' 
#' * (\eqn{x_{i,j}}) is the raw count for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{x'_{i,j}}) is the log normalized expression value for feature 
#' \eqn{i} in sample \eqn{j}
#' * (\eqn{a}) is the log base
#' * (\eqn{b}) is an offset value
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `base` \tab numeric (default = 2) log base to use. Expressed as \eqn{a} in
#'   the above equation. \cr
#'   `offset` \tab numeric (default = 1). Offset to add to expression values to
#'   avoid \eqn{\log(0)}. Expressed as \eqn{b} in the above equation.
#'   For sparse-like matrices and `dbMatrix`, only `offset = 1` is supported;
#'   other values would change implicit zeros and require densification.
#' }
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
NULL

#' @name norm_osmfish
#' @title osmFISH Normalization
#' @description
#' Normalization method as provided by the osmFISH paper
#' 
#' Steps:
#' 
#' 1. First normalize genes, for each gene divide the counts by the total gene 
#' count and multiply by the total number of genes.
#' 2. Next normalize cells, for each cell divide the normalized gene counts by
#' the total counts per cell and multiply by the total number of cells.
#' 
#' \deqn{\LARGE
#' x'_{i,j} = \frac{x_{i,j}}{\sum_j x_{i,j}} \times n_{\text{features}}
#' }
#'
#' \deqn{\LARGE
#' x''_{i,j} = \frac{x'_{i,j}}{\sum_i x'_{i,j}} \times n_{\text{samples}}
#' }
#' 
#' Where:
#' 
#' * (\eqn{x_{i,j}}) is the raw count for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{x'_{i,j}}) is the feature normalized expression value
#' * (\eqn{x''_{i,j}}) is the final normalized expression value after both
#' feature and cell normalization
#' * (\eqn{n_{\text{samples}}}) is the total number of cells
#' (columns in matrix)
#' * (\eqn{n_{\text{features}}}) is the total number of cells
#' (rows in matrix)
#' 
#' @section params:
#' None
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
NULL

#' @name norm_pearson
#' @title Lause/Kobak Pearson Residuals Normalization
#' @description
#' Calculate Pearson residuals with a dispersion adjustment, to identify cells
#' that deviate significantly from what would be expected under independence. 
#' The normalization divides by the standard deviation of the difference, which
#' is adjusted by the dispersion parameter θ.
#' 
#' This normalization is designed for detection of highly variable features and
#' dimension reduction and clustering.
#' 
#' \deqn{\LARGE
#' z_{i,j} = \frac{x_{i,j} - \mu_{i,j}}{\sqrt{\mu_{i,j} + \mu_{i,j}^2 / \theta}}
#' }
#'
#' \deqn{\LARGE
#' \mu_{i,j} = \frac{r_i \cdot c_j}{N}
#' }
#' 
#' Where:
#' * (\eqn{x_{i,j}}) is the raw count for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{\mu_{i,j}}) is the expected value under the model
#' * (\eqn{r_i}) is \eqn{\sum_j x_{i,j}}
#' * (\eqn{c_j}) is \eqn{\sum_i x_{i,j}}
#' * (\eqn{N}) is \eqn{\sum_{i,j} x_{i,j}}
#' * (\eqn{\theta}) is a dispersion parameter
#' * (\eqn{z_{i,j}}) is the Pearson residual clipped to the range 
#' \eqn{[-\sqrt{n}, \sqrt{n}]} where \eqn{n} is the number of columns. This is 
#' done to prevent extreme values from dominating the analysis.
#' 
#' # Note
#' Scaling is not recommended after this normalization since it is already
#' transforming the data to z-score-like values with a dispersion adjustment.
#' It is also not recommended to use this with DGE analysis.
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `theta` \tab dispersion parameter expressed as \eqn{\theta} in the above
#'   formula
#' }
#' 
#' @references Lause, J., Berens, P. & Kobak, D. Analytic Pearson residuals for
#' normalization of single-cell RNA-seq UMI data. Genome Biol 22, 258 (2021).
#' https://doi.org/10.1186/s13059-021-02451-7
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
NULL

#' @name norm_quantile
#' @title Quantile Normalization
#' @description
#' Quantile normalization makes the statistical distribution of values in each
#' column identical by replacing the original values with the mean of the
#' values at the same rank across all columns. This removes technical variation
#' while preserving relative differences between features.
#'
#' Steps:
#' 1. Rank the values within each column (average taken in case of ties)
#' 2. Calculate the mean of values at the same rank across all columns
#' 3. Replace each value with the mean value corresponding to its rank
#'
#' \deqn{\LARGE
#' q_{i,j} = \bar{x}_{rank(i,j)}
#' }
#'
#' Where:
#' * (\eqn{rank(i,j)}) is the rank of feature \eqn{i} within column \eqn{j}
#' * (\eqn{\bar{x}_{r}}) where \eqn{r = rank(i,j)} is the mean of values with
#' rank \eqn{r} across all columns
#' * (\eqn{q_{i,j}}) is the quantile-normalized value
#' 
#' # Note
#' Library normalization and log normalization is recommended prior to this
#' normalization.
#' 
#' @section params:
#' None
#'
#' @references Bolstad, B.M., Irizarry, R.A., Astrand, M. et al. A comparison of
#' normalization methods for high density oligonucleotide array data based on
#' variance and bias. Bioinformatics 19, 185–193 (2003).
#' https://doi.org/10.1093/bioinformatics/19.2.185
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
NULL

#' @name norm_tfidf
#' @title TF-IDF Normalization
#' @description
#' TF-IDF (Term Frequency-Inverse Document Frequency) normalization is borrowed 
#' from natural language processing to identify features that are highly
#' expressed in specific samples but not widely expressed across the entire 
#' dataset.
#' 
#' There are several different implementations that apply log or binarization
#' to different terms. `sub_method = c(1:3)` and `dgCMatrix` optimizations are
#' based on the ArchR implementations.
#' 
#' \deqn{\LARGE
#' TF_{i,j} = \frac{x_{i,j}}{\sum_{i} x_{i,j}}
#' }
#' 
#' \deqn{\LARGE
#' IDF_{i} = \frac{n_{samples}}{\sum_{j} x_{i,j}}
#' }
#' 
#' \deqn{\LARGE
#' IBDF_{i} = \frac{n_{samples}}{1 + n_{samples \: where \: feature \: i > 0}}
#' }
#' 
#' **Implementations** (`sub_method`):
#' 
#' \deqn{\large
#' (default) \quad TFIDF_{i,j} = TF_{i,j} \times \log(IBDF_{i} + 1)
#' }
#' 
#' \deqn{\large
#' (1) \quad TFIDF_{i,j} = TF_{i,j} \times \log(IDF_{i} + 1)
#' }
#' 
#' \deqn{\large
#' (2) \quad TFIDF_{i,j} = \log(TF_{i,j} \times IDF_{i} \times S + 1) \quad 
#' }
#' 
#' \deqn{\large
#' (3) \quad TFIDF_{i,j} = \log(TF_{i,j} + 1) \times \log(IDF_{i} + 1)
#' }
#' 
#' Where:
#' * (\eqn{x_{i,j}}) is the raw count for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{TF_{i,j}}) is the term frequency of feature \eqn{i} in sample \eqn{j}
#' * (\eqn{IDF_{i}}) is the inverse document frequency of feature \eqn{i}
#' * (\eqn{IBDF_{i}}) is the inverse binarized document frequency of feature \eqn{i}
#' * (\eqn{TFIDF_{i,j}}) is the final TF-IDF normalized value
#' * (\eqn{S}) is a scalefactor (default = 10000)
#' 
#' # Note
#' [L2][norm_l2] normalization is commonly performed after TF-IDF normalization
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `sub_method` \tab Either numeric 1, 2, or 3 or "default". Determines which
#'   set of defaults to use during the TF-IDF calculation. Methods 1-3 map to
#'   the same `LSIMethod` settings in {ArchR}. See sub_method section below.\cr
#'   `log_tf` \tab logical (overrides `sub_method` defaults). Whether to log
#'   transform TF values (includes a +1 offset).\cr
#'   `log_idf` \tab logical (overrides `sub_method` defaults). Whether to log
#'   transform IDF values (includes a +1 offset).\cr
#'   `log_tf_idf` \tab logical (overrides `sub_method` defaults). Whether to log
#'   transform the TF-IDF value (also applies a scalefactor (\eqn{s}) and +1
#'   offset before the log operation).\cr
#'   `binarized_rowsums` \tab logical (overrides `sub_method` defaults).
#'   Whether to calculate IBDF instead of IDF, where the calculation is based
#'   on the presence of a feature as opposed to its count.\cr
#'   `scalefactor` \tab numeric (default = 10000). A scalefactor used when
#'   `log_tf_idf = TRUE`.
#' }
#' 
#' @section `sub_method`:
#' `sub_method` can be one of `"default"` or any of the other implementations
#' from 1 to 3. These apply some defaults to the way that TF-IDF is calculated.
#' The individual `log_` params will override these defaults.
#' 
#' * `"default"` - default Giotto implementation:
#'   * `log_idf = TRUE`
#'   * `binarized_rowsums = TRUE`
#' * `1` - Method introduced in Cusanovich et al. 2018.
#'   * `log_idf = TRUE`
#' * `2` - Method introduced in Stuart et al. 2021.
#'   * `log_tf_idf = TRUE`
#' * `3` - Method 3 in {ArchR} `iterativeLSI()`
#'   * `log_tf = TRUE`
#'   * `log_idf = TRUE`
#' 
#' @md
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
#' @references
#' Cusanovich, D., Reddington, J., Garfield, D. et al. The cis-regulatory 
#' dynamics of embryonic development at single-cell resolution.
#' Nature 555, 538–542 (2018). https://doi.org/10.1038/nature25981
#' 
#' Stuart T, Srivastava A, Madad S, Lareau CA, Satija R. Single-cell chromatin
#' state analysis with Signac. Nat Methods. 2021 Nov;18(11):1333-1341.
#' doi: 10.1038/s41592-021-01282-5.
#' 
#' Granja JM, Corces MR, Pierce SE, Bagdatli ST, Choudhry H, Chang HY,
#' Greenleaf WJ. ArchR is a scalable software package for integrative
#' single-cell chromatin accessibility analysis.
#' Nat Genet. 2021 Mar;53(3):403-411. doi: 10.1038/s41588-021-00790-6.
#' @examples
#' e <- GiottoData::loadSubObjectMini("exprObj")
#' processData(e, normParam("tf-idf"))
#' processData(e, normParam("tf-idf", sub_method = 1))
#' processData(e, normParam("tf-idf", sub_method = 2))
#' processData(e, normParam("tf-idf", sub_method = 3))
NULL

#' @name norm_l2
#' @title L2 Normalization
#' @description
#' L2 normalization (also known as Euclidean normalization) scales each column
#' (sample) in the expression matrix to have unit Euclidean length. This
#' process makes samples with different sequencing depths more comparable and
#' improves the performance of distance-based analyses.
#' 
#' \deqn{\LARGE
#' x'_{i,j} = \frac{x_{i,j}}{\sqrt{\sum_{i} x_{i,j}^2}}
#' }
#' 
#' Where:
#' * (\eqn{x_{i,j}}) is the expression value for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{x'_{i,j}}) is the L2-normalized expression value
#' 
#' # Note
#' L2 normalization can be applied to raw data, but is most commonly used after 
#' other normalization methods such as TF-IDF or log normalization to standardize
#' sample-to-sample comparisons.
#' 
#' @section params:
#' None
#' 
#' @family normalization parameters
#' @seealso [process_param]
#' @returns normalized object
#' @md
NULL

#' @name norm_arcsinh
#' @title Arcsinh Normalization
#' @description
#' A normalization commonly used with intensity-based data (CODEX, CyCIF, IMC).
#' It effectively handles a wide dynamic range and zero/near-zero values while
#' preserving the relative differences between signals of different intensities.
#' 
#' \deqn{\LARGE
#' x'_{i,j} = \operatorname{arcsinh}\left({\frac{x_{i,j}}{c}}\right)
#' }
#' 
#' Where:
#' * (\eqn{x_{i,j}}) is the raw intensity for feature \eqn{i} in sample \eqn{j}
#' * (\eqn{x'_{i,j}}) is the normalized intensity for feature \eqn{i} in
#' sample \eqn{j}
#' * (\eqn{c}) is a cofactor that determines the degree of transformation
#' 
#' # Note
#' The cofactor \eqn{c} prevents over-amplification of small values and allows
#' better differentiation of signals at different intensities.
#' 
#' Common values to use are:
#' * `c = 5` for fluorescence imaging-based proteomics (CODEX, CyCIF) 
#' * `c = 1` or `5` for mass-cytometry-based imaging (IMC).
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `c` \tab numeric (default = 5). Expressed as \eqn{c} in the above
#'   formula: one value, or a value per feature as a named vector, e.g.
#'   `c(5, CD45 = 150)`, where the unnamed value applies to the features not
#'   named.
#' }
#'
#' @references
#' Bendall, S.C., Simonds, E.F., Qiu, P. et al. Single-cell mass cytometry of
#' differential immune and drug responses across a human hematopoietic
#' continuum. Science 332, 687-696 (2011).
#' https://doi.org/10.1126/science.1198704
#'
#' Nowicka, M., Krieg, C., Crowell, H.L. et al. CyTOF workflow: differential
#' discovery in high-throughput high-dimensional cytometry datasets.
#' F1000Research 6, 748 (2017). https://doi.org/10.12688/f1000research.11622.3
#' @family normalization parameters
#' @seealso [process_param()]
#' @returns normalized object
#' @md
NULL

#' @name norm_clr
#' @title Centred Log-Ratio Normalization
#' @description
#' Centred log-ratio across the features of each cell, introduced for
#' antibody-derived tags in CITE-seq (Stoeckius et al. 2017) and used for
#' protein intensities. It removes each cell's overall brightness.
#'
#' \deqn{\LARGE
#' x'_{i,j} = \log\left(1 + \frac{x_{i,j}}{g_j}\right)
#' }
#'
#' Where:
#' * (\eqn{x_{i,j}}) is the raw intensity for feature \eqn{i} in cell \eqn{j}
#' * (\eqn{g_j}) is the geometric mean of \eqn{x_{i,j} + 1} over the features
#' of cell \eqn{j}
#'
#' # Note
#' Stoeckius et al. define the centred log-ratio as
#' \eqn{\log((x_{i,j} + 1) / g_j)}. This is the form of established packages:
#' \eqn{g_j} is added before the log instead of 1, so values are never
#' negative, 0 stays 0, features below the cell's geometric mean (mostly
#' background) are compressed toward 0, and features well above it get nearly
#' the published values.
#'
#' @references
#' Stoeckius, M., Hafemeister, C., Stephenson, W. et al. Simultaneous epitope
#' and transcriptome measurement in single cells. Nat Methods 14, 865-868
#' (2017). https://doi.org/10.1038/nmeth.4380
#' @family normalization parameters
#' @seealso [process_param()]
#' @returns normalized object
#' @md
NULL

#' @name norm_gamma_pearson
#' @title Gamma GLM Pearson Residual Normalization
#' @description
#' Pearson residuals of a per-feature Gamma GLM with log link and each cell's
#' total intensity as offset, after clipping each feature at quantiles, as in
#' Bruker's reference code for CosMx protein (`pearson_normalize_gamma_glm()`
#' in the CosMx Analysis Scratch Space). The intercept-only model has a
#' closed form:
#'
#' \deqn{\LARGE
#' x'_{i,j} = \frac{x_{i,j}}{s_j \mu_i} - 1
#' }
#'
#' Where:
#' * (\eqn{x_{i,j}}) is the clipped intensity for feature \eqn{i} in cell
#' \eqn{j}
#' * (\eqn{s_j}) is \eqn{\exp(\max(\log t_j, 0))}, with \eqn{t_j} the cell's
#' total intensity before clipping
#' * (\eqn{\mu_i}) is the mean of \eqn{x_{i,j} / s_j} over cells
#'
#' A feature that is 0 in every cell is set to 0, with a warning.
#'
#' @section params:
#'
#' \tabular{ll}{
#'   `clip_quantile` \tab numeric (default = `c(0.01, 0.99)`). Per-feature
#'   lower and upper quantiles at which intensities are clipped; one value is
#'   the upper quantile, `c(0, 1)` switches clipping off.
#' }
#'
#' @references
#' Bruker Spatial Biology. CosMx Analysis Scratch Space, scPearsonPCA:
#' `pearson_normalize_gamma_glm()`.
#' https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space
#' @family normalization parameters
#' @seealso [process_param()]
#' @returns normalized object
#' @md
NULL

#' @name scale_default
#' @title Default Giotto Scaling
#' @description
#' 2 step [z-scoring][scale_zscore] along features and samples
#' @section params: 
#' 
#' \tabular{ll}{
#'   `scale_feats` \tab logical (default = `TRUE`) Whether to scale across
#'   features \cr
#'   `scale_cells` \tab logical (default = `TRUE`) Whether to scale across
#'   cells/samples \cr
#'   `scale_order` \tab character. One of either `"first_feats"` or 
#'   `"first_cells"`. When both `scale_feats` and `scale_cells` are `TRUE`,
#'   determines the order in which the 2 scaling operations are performed. \cr
#'   `verbose` \tab logical (default = `TRUE`) Whether to be verbose
#' }
#' 
#' @md
#' @family scaling parameters
#' @seealso [process_param]
#' @returns scaled object
NULL

#' @name scale_zscore
#' @title Z Score Scaling
#' @description
#' Wrapper around `base::scale()` to make it compatible with the
#' [processData()] framework. Additionally provides a `MARGIN` param.
#' 
#' \deqn{\LARGE
#' z_{i,j} = \frac{x_{i,j} - \mu_i}{\sigma_i}
#' }
#'
#' Where:
#' * \eqn{x_{i,j}} is the original value for feature \eqn{i} in sample \eqn{j}
#' * \eqn{\mu_i} is the mean of feature \eqn{i} across all samples
#' * \eqn{\sigma_i} is the standard deviation of feature \eqn{i} across all 
#' samples
#' * \eqn{z_{i,j}} is the resulting scaled value
#' 
#' @section params: 
#' 
#' \tabular{ll}{
#'   `scale` \tab logical (default = `TRUE`) Whether to scale values \cr
#'   `center` \tab logical (default = `TRUE`) Whether to center values\cr
#'   `MARGIN` \tab numeric. Either 1 (rows) or 2 (cols). Direction along which
#'   to perform the operation.
#' }
#' @md
#' @family scaling parameters
#' @returns scaled object
#' @seealso [process_param]
NULL

#' @name adjust_limma
#' @title Limma Batch Correction
#' @description
#' Batch effect removal via [limma::removeBatchEffect()]
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `batch_columns` \tab [svkey][GiottoClass::svkey()] (optional) Up to two
#'   columns of information from a Giotto object with information indicating
#'   batches to remove the effects of. \cr
#'   `covariate_columns` \tab [svkey][GiottoClass::svkey()] (optional) Columns
#'   of information from a Giotto object with information indicating covariates
#'   to regress out.
#' }
#' @returns limmaAdjustParam
#' @examples
#' limma <- adjustParam("limma")
#' limma$covariate_columns <- svkey(feats = c("nr_feats", "total_expr"))
#' 
#' g <- GiottoData::loadGiottoMini("visium")
#' processExpression(g, limma, name = "limma")
#' @family adjustment parameters
#' @seealso [process_param]
#' @md
NULL

#' @name threshold_binarize
#' @title Data Binarization
#' @description
#' Binarize values to 0 and 1 based on a minimal value. For matrices, the
#' default threshold is 0. For rasters, the default is a value determined
#' through sampled (5e5 pixels) otsu.
#'
#' For matrices the threshold can also differ per feature (row): give one
#' value per row, or a rule that picks each row's threshold from its values.
#' Rules see a feature's zeros, stored or not:
#' * `"kmeans"` — the split minimising the within-group sum of squares (exact
#'   1-D 2-means, the Otsu split), see [histThreshold()].
#' * `"rank"` — the top `percentage_rank` percent of cells by value, ties at
#'   their average rank.
#' * `"peak"` — the background peak plus `sigma` times its standard
#'   deviation: marker positivity for multiplex immunofluorescence and other
#'   protein data, where negative cells form one peak.
#' * `"gmm"` — the posterior crossing of a two-component Gaussian mixture.
#'
#' The thresholds used are returned as attribute `"thresholds"` of the
#' binarized matrix (named by feature; with `by`, features x groups), so they
#' can be inspected, pooled, and passed back through `fixed`.
#'
#' @section params:
#'
#' \tabular{ll}{
#'   `threshold` \tab numeric or character (optional) Values above the
#'   threshold will be set to 1 (rasters: above or equal). Below will be set
#'   to 0. One value, one value per row, or a rule (below). If not
#'   provided, defaults to 0 for matrices and a value determined by otsu for
#'   rasters (which is also what `"kmeans"` means for a raster). One value
#'   per row may be named by feature. Rules: `"kmeans"`, `"rank"`,
#'   `"peak"`, `"gmm"` (see [histThreshold()]). \cr
#'   `percentage_rank` \tab numeric (default = 30) percentage of cells called
#'   on per feature by `threshold = "rank"` \cr
#'   `sigma` \tab numeric (default = 6) `threshold = "peak"`: one value, or
#'   named by feature (an unnamed value is the default for the others) \cr
#'   `fixed` \tab named numeric (optional) thresholds of single features,
#'   used as they are instead of the rule \cr
#'   `by` \tab [svkey()] (optional, matrices in a giotto object through
#'   [processExpression()]) a per-cell grouping, e.g. the core or sample:
#'   thresholds are found within each group \cr
#'   `n_bins` \tab integer (default = 1024) histogram bins per feature for
#'   backends that stream values instead of holding them \cr
#'   `drop0` \tab logical (only for `dgCMatrix`, default = FALSE) Whether to
#'   run [Matrix::drop0] after binarization
#' }
#' @returns binarizeThreshParam
#' @examples
#' e <- GiottoData::loadSubObjectMini("exprObj")
#' # also works with matrix classes
#' bin_e <- processData(e, thresholdParam("binarize"))
#' force(bin_e)
#' 
#' gimg <- GiottoData::loadSubObjectMini("giottoLargeImage")
#' # also works with SpatRasters
#' bin_img <- processData(gimg, thresholdParam("binarize"))
#' plot(bin_img)
#' @family threshold parameters
#' @seealso [process_param]
#' @md
NULL

#' @name threshold_minmax
#' @title Value MinMax Restriction/Clamping
#' @description
#' Set an `upper` and `lower` bound for the data. Values above `upper` will be
#' set to the `upper` value. Values below `lower` will be set to the `lower`
#' value.
#' 
#' @section params:
#' 
#' \tabular{ll}{
#'   `upper` \tab numeric (default = Inf) highest acceptable value. Values
#'   above this will be set to the same as `upper`. \cr
#'   `lower` \tab numeric (default = -Inf) lowest acceptable value. Values
#'   below this will be set to the same as `lower`.\cr
#'   `quantile` \tab numeric(2) (matrices, optional) lower and upper
#'   probabilities: each feature (row) is clamped between its own quantiles
#'   (type 7), e.g. `c(NA, 0.9999)` to winsorise each marker at its 99.99th
#'   percentile. `NA` leaves that side open. Replaces `lower` / `upper`.\cr
#'   `values` \tab logical (`SpatRaster` only) If `FALSE` values outside the
#'   clamping range become `NA`, if `TRUE`, they get the extreme values
#' }
#' @returns minmaxThreshParam
#' @examples
#' e <- GiottoData::loadSubObjectMini("exprObj")
#' # also works with matrix classes
#' max_e <- processData(e, thresholdParam("minmax", upper = 6))
#' force(max_e)
#' 
#' gimg <- GiottoData::loadSubObjectMini("giottoLargeImage")
#' # also works with SpatRasters
#' mm_img <- processData(gimg,
#'     thresholdParam("minmax", lower = 30, upper = 100)
#' )
#' plot(mm_img)
#' @family threshold parameters
#' @seealso [process_param]
#' @md
NULL


# VIRTUAL classes ####
setClass("normParam", contains = c("VIRTUAL", "processParam"))
setClass("scaleParam", contains = c("VIRTUAL", "processParam"))
setClass("adjustParam", contains = c("VIRTUAL", "processParam"))
setClass("threshParam", contains = c("VIRTUAL", "processParam"))

# access ####
#' @export
.DollarNames.scaleParam <- function(x, pattern) {
    names(x@param)
}
#' @export
.DollarNames.normParam <- function(x, pattern) {
    names(x@param)
}
#' @export
.DollarNames.adjustParam <- function(x, pattern) {
    names(x@param)
}
#' @export
.DollarNames.thresholdParam <- function(x, pattern) {
    names(x@param)
}

# extending method classes ####

#' @rdname process_param
#' @exportClass defaultNormParam
setClass("defaultNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass libraryNormParam
setClass("libraryNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass logNormParam
setClass("logNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass osmFISHNormParam
setClass("osmFISHNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass pearsonResidNormParam
setClass("pearsonResidNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass quantileNormParam
setClass("quantileNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass tfidfNormParam
setClass("tfidfNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass l2NormParam
setClass("l2NormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass arcsinhNormParam
setClass("arcsinhNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass clrNormParam
setClass("clrNormParam", contains = "normParam")
#' @rdname process_param
#' @exportClass gammaPearsonNormParam
setClass("gammaPearsonNormParam", contains = "normParam")

#' @rdname process_param
#' @exportClass defaultScaleParam
setClass("defaultScaleParam", contains = "scaleParam")
#' @rdname process_param
#' @exportClass zscoreScaleParam
setClass("zscoreScaleParam", contains = "scaleParam")

#' @rdname process_param
#' @exportClass limmaAdjustParam
setClass("limmaAdjustParam", contains = "adjustParam")

#' @rdname process_param
#' @exportClass binarizeThreshParam
setClass("binarizeThreshParam", contains = "threshParam")
#' @rdname process_param
#' @exportClass minmaxThreshParam
setClass("minmaxThreshParam", contains = "threshParam")

# `allMatrix` is defined in GiottoClass, with the load hook that adds
# DelayedArray and BPCells' IterableMatrix to it.




# param factories ####

#' @rdname process_param
#' @export
normParam <- function(method = "default", ...) {
    method <- match.arg(tolower(method),
        c("default", "library", "log", "osmfish", "pearson", "quantile", 
        "tf-idf", "l2", "arcsinh", "clr", "gamma_pearson")
    )
    switch(method,
        "default" = .norm_param_default(...),
        "library" = .norm_param_lib(...),
        "log" = .norm_param_log(...),
        "osmfish" = .norm_param_osmfish(...),
        "pearson" = .norm_param_pears_resid(...),
        "quantile" = .norm_param_quantile(...),
        "tf-idf" = .norm_param_tfidf(...),
        "l2" = .norm_param_l2(...),
        "arcsinh" = .norm_param_arcsinh(...),
        "clr" = .norm_param_clr(...),
        "gamma_pearson" = .norm_param_gamma_pearson(...)
    )
}

#' @rdname process_param
#' @export
scaleParam <- function(method = "default", ...) {
    method <- match.arg(tolower(method),
        c("default", "zscore")
    )
    switch(method,
        "default" = .scale_param_default(...),
        "zscore" = .scale_param_zscore(...)
    )
}

#' @rdname process_param
#' @export
adjustParam <- function(method = "limma", ...) {
    method <- match.arg(tolower(method),
        c("limma")
    )
    switch(method,
        "limma" = .adjust_param_limma(...)
    )
}

#' @rdname process_param
#' @export
thresholdParam <- function(method = "binarize", ...) {
    method <- match.arg(tolower(method),
        c("binarize", "minmax")
    )
    switch(method,
        "binarize" = .thresh_param_binarize(...),
        "minmax" = .thresh_param_minmax(...)
    )
}



# methods ####

# * ANY ####

setMethod("processData",
signature(x = "ANY", param = "ANY"), function(x, param, ...) {
    stop(wrap_txtf(
        "param of class '%s' is not recognized for use with '%s'", 
        class(param), class(x)),
        call. = FALSE)
})

# A list of params is applied in order, for any data that has methods for
# each param. Classes with their own list method (giottoLargeImage, exprObj)
# keep it.
#' @rdname processData
setMethod("processData",
    signature(x = "ANY", param = "list"),
    function(x, param, ...) {
        for (p in param) {
            x <- processData(x, p, ...)
        }
        return(x)
    }
)

# * gAny ####

#' @rdname processData
#' @param key [GiottoClass::gkey()], or its string form, naming the input on
#'   a `giotto` object. `NULL` (default) is the `raw` expression.
#'   `spat_unit` and `feat_type`, when given, take precedence over the key's
#' @param spat_unit,feat_type character (optional). On an object, the spatial
#'   unit and feature type of the input
#' @param return_gobject logical. On an object, whether to return it with
#'   the result set (default), or the processed subobject
setMethod("processData",
    signature(x = "gAny", param = "processParam"),
    function(x, param, key = NULL, name = NULL, spat_unit = NULL,
        feat_type = NULL, return_gobject = TRUE, ...) {
        .process_gobject(x, param, key = key, name = name,
            spat_unit = spat_unit, feat_type = feat_type,
            return_gobject = return_gobject, ...)
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "gAny", param = "list"),
    function(x, param, key = NULL, name = NULL, spat_unit = NULL,
        feat_type = NULL, return_gobject = TRUE, ...) {
        .process_gobject(x, param, key = key, name = name,
            spat_unit = spat_unit, feat_type = feat_type,
            return_gobject = return_gobject, ...)
    }
)

# * giottoLargeImage ####
# processData() on images streams through tilework: see
# image-process-param.R

# * exprObj ####

#' @rdname processData
setMethod("processData",
    signature(x = "exprObj", param = "list"),
    function(x, param, name = "scaled", ...) {
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "exprObj", param = "normParam"), 
    function(x, param, name = "normalized", ...) {
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "exprObj", param = "scaleParam"),
    function(x, param, name = "scaled", ...) {
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "exprObj", param = "adjustParam"),
    function(x, param, name = "custom", ...) {
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

setMethod("processData",
    signature(x = "exprObj", param = "processParam"),
    function(x, param, name = "custom", ...) {
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

# specialized handling for osmfish
setMethod("processData",
    signature(x = "exprObj", param = "osmFISHNormParam"), 
    function(x, param, name = "custom", ...) {
        if (!featType(x) %in% c("rna", "RNA")) {
            warning("Caution: osmFISH normalization was developed for RNA 
                    in situ data",
                    call. = FALSE)
        }
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)

# specialized handling for pearson residual
setMethod("processData",
    signature(x = "exprObj", param = "pearsonResidNormParam"), 
    function(x, param, name = "scaled", ...) {
        if (!featType(x) %in% c("rna", "RNA")) {
            warning("Caution: pearson residual normalization was developed 
                    for RNA count normalization",
                    call. = FALSE)
        }
        x[] <- processData(x[], param, ...)
        objName(x) <- name
        return(x)
    }
)


# * matrix ####

# ** param list ####

#' @rdname processData
setMethod("processData",
    signature(x = "SpatRaster", param = "list"),
    function(x, param, ...) {
        for (p in param) {
            x <- processData(x, p, ...)
        }
        return(x)
    }
)

#' @rdname processData
setMethod("processData",
    signature(x = "allMatrix", param = "list"),
    function(x, param, ...) {
        for (p in param) {
            x <- processData(x, p, ...)
        }
        return(x)
    }
)

# ** norm ------------------ ####
# *** library norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "libraryNormParam"),
    function(x, param, ...) {
        libsizes <- colSums_flex(x)
        .libzero_warn(libsizes = libsizes)
        t_flex(t_flex(x) / libsizes) *
            .lib_scalefactor(param$scalefactor, libsizes)
    }
)
setMethod("processData",
    signature(x = "dgCMatrix", param = "libraryNormParam"),
    function(x, param, ...) {
        libsizes <- colSums_flex(x)
        .libzero_warn(libsizes = libsizes)
        # x / colSums(x) equivalent for dgc
        x@x <- .dgc_div_csum_sparse_vector(x, colsums = libsizes) *
            .lib_scalefactor(param$scalefactor, libsizes)
        x
    }
)
# *** log norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "logNormParam"),
    function(x, param, ...) {
        # offset != 1 is invalid for sparse: log(0 + offset) != 0
        if (.is_sparse_like(x) && !isTRUE(param$offset == 1)) {
            stop("`offset != 1` is not supported for sparse matrices. ",
                 "Use offset = 1 (log1p) to preserve sparsity.")
        }
        if (.is_sparse_like(x)) {
            return(log1p(x) / log(param$base)) # sparsity preserved
        }
        return(log(x + param$offset) / log(param$base))
    }
)
# *** osmFISH norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "osmFISHNormParam"),
    function(x, param, ...) {
        # 1. normalize raw expr per gene with scale-factor equal to number of genes
        norm_feats <- (x / rowSums_flex(x)) * nrow(x)
        # 2. normalize per cells with scale-factor equal to number of cells
        t_flex((t_flex(norm_feats) / colSums_flex(norm_feats)) * ncol(x))
    }
)
# *** pearson norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "pearsonResidNormParam"),
    function(x, param, ...) {
        .pears_resid_citation(verbose = param$verbose)
        if (methods::is(x, "HDF5Matrix")) { # avoid importing this class
            .csums <- .csum_nodrop.HDF5Matrix
            .rsums <- .rsum_nodrop.HDF5Matrix
        } else {
            .csums <- .csum_nodrop.Matrix
            .rsums <- .rsum_nodrop.Matrix
        }
        .prnorm(
            x = x, 
            theta = param$theta, 
            .csums = .csums,
            .rsums = .rsums
        )
    }
)
# *** quantile norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "quantileNormParam"),
    function(x, param, ...) {
        .qnorm(x)
    }
)
# *** tf-idf norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "tfidfNormParam"),
    function(x, param, ...) {
        p <- param
        p <- .norm_param_tfidf_method_defaults(p)
        # rely on defaults in .tf_idf_norm() for tf_fun and log_scale_fun
        
        # finalize args list
        p$x <- x
        
        do.call(.tf_idf_norm, args = p@param)
    }
)
setMethod("processData",
    signature(x = "dgCMatrix", param = "tfidfNormParam"),
    function(x, param, ...) {
        p <- param
        p <- .norm_param_tfidf_method_defaults(p)
        # optimizations for dgCMatrix
        tf_fun <- function(mat) {
            # x / colSums(x) equivalent
            mat@x <- .dgc_div_csum_sparse_vector(mat)
            mat
        }
        log_scale_fun <- function(mat, scalef) {
            mat@x <- log(mat@x * scalef + 1)
            mat
        }
        mat_log_fun <- function(mat) {
            mat@x <- log(mat@x + 1)
            mat
        }
        
        # finalize args list
        p$x <- x
        p$tf_fun <- tf_fun
        p$mat_log_fun <- mat_log_fun
        p$log_scale_fun <- log_scale_fun
        p$sub_method <- NULL # cleanup

        do.call(.tf_idf_norm, args = p@param)
    }
)
# *** default norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "defaultNormParam"),
    function(x, param, ...) {
        plist <- list()
        # 1. library size normalization
        if (isTRUE(param$library_size_norm)) {
            plist <- c(plist, normParam("library", 
                scalefactor = param$scalefactor))
        }
        # 2. log normalize
        if (isTRUE(param$log_norm)) {
            plist <- c(plist, normParam("log", 
                logbase = param$logbase, 
                log_offset = param$log_offset)
            )
        }
        processData(x, plist, ...)
    }
)
# *** L2 norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "l2NormParam"),
    function(x, param, ...) {
        .l2_norm(x)
    }
)
# *** arcsinh norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "arcsinhNormParam"),
    function(x, param, ...) {
        .arcsinh_norm(x, c = .norm_cofactor(param$c, rownames(x)))
    }
)
setMethod("processData",
    signature(x = "SpatRaster", param = "arcsinhNormParam"),
    function(x, param, ...) {
        .arcsinh_norm(x, c = param$c)
    }
)
# *** clr norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "clrNormParam"),
    function(x, param, ...) {
        .clr_norm(x)
    }
)
# *** gamma pearson norm ####
setMethod("processData",
    signature(x = "allMatrix", param = "gammaPearsonNormParam"),
    function(x, param, ...) {
        .gamma_pearson_norm(x, clip_quantile = param$clip_quantile)
    }
)


# ** threshold ------------ #### 

# *** binarization thresh ####
setMethod("processData",
    signature(x = "allMatrix", param = "binarizeThreshParam"),
    function(x, param, context = NULL, ...) {
        if (!is.null(param$by)) return(.binarize_by(x, param, context))
        threshold <- .binarize_threshold(x, param)
        # a per-row vector recycles down the columns, i.e. row-wise
        out <- (x > threshold) * 1L # coerce to integer
        attr(out, "thresholds") <- threshold
        out
    }
)
setMethod("processData",
    signature(x = "dgCMatrix", param = "binarizeThreshParam"),
    function(x, param, context = NULL, ...) {
        if (!is.null(param$by)) return(.binarize_by(x, param, context))
        threshold <- .binarize_threshold(x, param)
        thr_out <- threshold
        if (length(threshold) > 1L) threshold <- threshold[x@i + 1L]
        # direct @x manipulation is ~2x faster than callNextMethod (allMatrix path)
        bool <- x@x > threshold
        drop0 <- param$drop0 %null% FALSE
        x@x <- rep.int(0, length(x@x))
        x@x[bool] <- 1
        if (drop0) x <- Matrix::drop0(x)
        attr(x, "thresholds") <- thr_out
        x
    }
)
setMethod("processData",
    signature(x = "SpatRaster", param = "binarizeThreshParam"),
    function(x, param, ...) {
        lyrnames <- names(x)
        if (is.null(param$threshold) || identical(param$threshold, "kmeans")) {
            threshold <- .otsu(x)
        } else if (is.character(param$threshold)) {
            stop("[binarize] a raster takes a number or \"kmeans\" (otsu) ",
                "as `threshold`.", call. = FALSE)
        } else {
            threshold <- param$threshold
        }
        x <- terra::app(x, function(val) {
            ifelse(val >= threshold, 1, 0)
        })
        names(x) <- lyrnames
        x
    }
)

# *** minmax thresh ####
setMethod("processData",
    signature(x = "allMatrix", param = "minmaxThreshParam"),
    function(x, param, ...) {
        if (!is.null(param$quantile)) return(.minmax_quantile(x, param))
        upper <- param$upper
        lower <- param$lower
        if (!is.infinite(upper)) {
            x[x > upper] <- upper
        }
        if (!is.infinite(lower)) {
            x[x < lower] <- lower
        }
        x
    }
)
setMethod("processData",
    signature(x = "SpatRaster", param = "minmaxThreshParam"),
    function(x, param, ...) {
        p <- param@param # pull param list
        p$values <- p$values %null% TRUE
        p$x <- x
        x <- do.call(terra::clamp, args = p)
        x
    }
)

# ** scale ----------------- ####
# *** zscore scale ####
setMethod("processData",
    signature("allMatrix", param = "zscoreScaleParam"), 
    function(x, param, ...) {
        if (!param$MARGIN %in% c(1, 2)) {
            stop(
            "processData zscore: 'MARGIN' must be either 1 (rows) or 2 (cols)", 
            call. = FALSE)
        }
        if (param$MARGIN == 1) x <- t_flex(x)
        x <- standardise_flex(x, center = param$center, scale = param$scale)
        if (param$MARGIN == 1) x <- t_flex(x)
        return(x)
    })
# *** default scale ####
setMethod("processData",
    signature(x = "allMatrix", param = "defaultScaleParam"),
    function(x, param, ...) {
        plist <- list()
        s1 <-scaleParam("zscore", center = TRUE, scale = TRUE, MARGIN = 1)
        s2 <-scaleParam("zscore", center = TRUE, scale = TRUE, MARGIN = 2)
        if (isTRUE(param$scale_feats) && isTRUE(param$scale_cells)) {
            scale_order <- match.arg(
                param$scale_order,
                choices = c("first_feats", "first_cells")
            )
            if (scale_order == "first_feats") {
                vmsg(.v = param$verbose, "first scale feats and then cells")
                plist <- c(plist, s1, s2)
            } else if (scale_order == "first_cells") {
                vmsg(.v = param$verbose, "first scale cells and then feats")
                plist <- c(plist, s2, s1)
            } else {
                stop("processData defaultNormParam: scale order must be given", 
                    call. = FALSE)
            }
        } else if (isTRUE(param$scale_feats)) {
            plist <- c(plist, s1)
        } else if (isTRUE(param$scale_cells)) {
            plist <- c(plist, s2)
        }
        processData(x, plist)
    }
)


# ** adjust ####

# *** limma ####

setMethod("processData",
    signature(x = "allMatrix", param = "limmaAdjustParam"),
    function(x, param, context = NULL, ...) {
        package_check("limma")
        if (is.null(context)) {
            c(
                "limma adjustment: `context` arg should be a gobject",
                "containing the columns to use for batches and/or covariates",
                "information."
            ) %>%
                wrap_txt(errWidth = TRUE) %>%
                stop(call. = FALSE)
        }
        batches <- param$batch_columns
        covariates <- param$covariate_columns
        if (is.null(batches) && is.null(covariates)) {
            "limma adjustment: At least one of `batch_columns` or 
            `covariate_columns` must be provided." %>%
                wrap_txt() %>%
                stop(call. = FALSE)
        }

        sample_order <- colnames(x)
        limma_args <- list(x = x, ...)
        # batches
        if (!is.null(batches)) {
            b_dt <- .get_svkey(batches, context, sample_order = sample_order)
            if (ncol(b_dt > 2)) {
                "max of 2 columns are allowed for 'batch_columns'" %>%
                    stop(call. = FALSE)
            } else {
                limma_args$batch <- b_dt[[1]]
                if (ncol(b_dt == 2)) {
                    limma_args$batch2 <- b_dt[[2]]
                }
            }
        }
        # covariates
        if (!is.null(covariates)) {
            c_dt <- .get_svkey(
                covariates, context, sample_order = sample_order)
            limma_args$covariates <- as.matrix(c_dt)
        }
        do.call(limma::removeBatchEffect, args = limma_args) %>%
            as("Matrix")
    })


#' @rdname processExpression
#' @export
processExpression <- function(gobject, param,
    name = NULL,
    expression_values = "raw",
    spat_unit = NULL, 
    feat_type = NULL, 
    return_gobject = TRUE,
    ...) {
    deprecate_soft("4.3.10", "processExpression()", "processData()")
    processData(gobject, param,
        key = gkey(slot = "expression", name = expression_values),
        name = name, spat_unit = spat_unit, feat_type = feat_type,
        return_gobject = return_gobject, ...)
}

# processData() on an object: the input named by `key`, processed, and set
# back (adr/0013). The default input is the `raw` expression.
.process_gobject <- function(x, param, key = NULL, name = NULL,
    spat_unit = NULL, feat_type = NULL, return_gobject = TRUE, ...) {
    input <- getGiotto(x,
        key = key %||% gkey(slot = "expression", name = "raw"),
        spat_unit = spat_unit, feat_type = feat_type)
    process_args <- list(x = input, param = param, ...)
    if (!is.null(name)) process_args$name <- name

    # svkeys in a param read values from the object
    params <- if (is.list(param)) param else list(param)
    has_svk <- .check_svkey(unlist(lapply(params, function(p) p@param)),
        type = "any")
    if (has_svk) process_args$context <- x

    res <- do.call(processData, args = process_args)
    if (!isTRUE(return_gobject)) return(res)
    setGiotto(x, res)
}





#' @title normalizeGiotto
#' @name normalizeGiotto
#' @description fast normalize and/or scale expression values of Giotto object
#' @param gobject `giotto` object
#' @param spat_unit spatial unit
#' @param feat_type feature type
#' @param expression_values expression values to use
#' @param norm_methods normalization method to use
#' @param library_size_norm normalize cells by library size
#' @param scalefactor scale factor to use after library size normalization:
#' a number, or `"median"` for the median library size of the cells
#' @param log_norm transform values to log-scale
#' @param log_offset offset value to add to expression matrix, default = 1
#' @param logbase log base to use to log normalize expression values
#' @param scale_feats z-score genes over all cells
#' @param scale_cells z-score cells over all genes
#' @param scale_order order to scale feats and cells
#' @param theta theta parameter for the pearson residual normalization step
#' @param cofactor cofactor of the `"arcsinh"` method: one value, or a value
#'   per feature, e.g. `c(5, CD45 = 150)`. See [norm_arcsinh].
#' @param clip_quantile per-feature quantiles at which intensities are clipped
#'   by the `"gamma_pearson"` method. See [norm_gamma_pearson].
#' @param name character. name to use for normalization results. The
#'   `"clr"`, `"gamma_pearson"` and `"arcsinh"` methods write `"normalized"`
#'   unless `name` is given.
#' @param verbose be verbose
#' @param scale_genes deprecated, use scale_feats
#' @param update_slot deprecated. Use `name` param instead
#' @md
#' @returns `giotto` object
#' @details Currently there are two 'methods' to normalize your raw counts data.
#'
#' A. The standard method follows the standard protocol which can be adjusted
#' using the provided parameters and follows the following order: \cr
#' \itemize{
#'   \item{1. Data normalization for total library size and scaling by a custom
#'   scale-factor.}
#'   \item{2. Log transformation of data.}
#'   \item{3. Z-scoring of data by genes and/or cells.}
#' }
#' B. The normalization method as provided by the osmFISH paper is also
#' implemented: \cr
#' \itemize{
#'   \item{1. First normalize genes, for each gene divide the counts by the
#'   total gene count and multiply by the total number of genes.}
#'   \item{2. Next normalize cells, for each cell divide the normalized gene
#'   counts by the total counts per cell and multiply by the total number of
#'   cells.}
#' }
#' C. The normalization method as provided by Lause/Kobak et al is also
#' implemented: \cr
#' \itemize{
#'   \item{1. First calculate expected values based on Pearson correlations.}
#'   \item{2. Next calculate z-scores based on observed and expected values.}
#' }
#' D. Quantile normalization across features
#' \itemize{
#'   \item{1. Rank feature expression}
#'   \item{2. Define a common distribution by sorting expression values per
#'   feature then finding the mean across all features per index}
#'   \item{3. Apply common distribution to expression information by using
#'   the ranks from step 1 as indices}
#' }
#' By default the latter two results will be saved in the Giotto slot for
#' scaled expression, this can be changed by changing the update_slot parameters
#'
#' E. Intensity data such as protein mean intensities (e.g. `feat_type =
#' "protein"`) are normalized per cell with [`"clr"`][norm_clr], per feature
#' with [`"gamma_pearson"`][norm_gamma_pearson], or with
#' [`"arcsinh"`][norm_arcsinh]. They expect raw (non-negative) intensities.
#' A GiottoDisk-backed matrix is read into memory for these methods, so they
#' suit panels of tens of features.
#' @examples
#' g <- GiottoData::loadGiottoMini("visium")
#'
#' normalizeGiotto(g) # default is method A
#'
#' x <- getExpression(g, values = "raw", output = "matrix")[1:10, ]
#' g <- setExpression(g, createExprObj(x, name = "raw", feat_type = "protein"))
#' g <- normalizeGiotto(g, feat_type = "protein", norm_methods = "clr")
#' @export
normalizeGiotto <- function(gobject,
    spat_unit = NULL,
    feat_type = NULL,
    expression_values = "raw",
    norm_methods = c("standard", "pearson_resid", "osmFISH", "quantile",
        "clr", "gamma_pearson", "arcsinh"),
    library_size_norm = TRUE,
    scalefactor = 6e3,
    log_norm = TRUE,
    log_offset = 1,
    logbase = 2,
    scale_feats = TRUE,
    scale_genes = deprecated(),
    scale_cells = TRUE,
    scale_order = c("first_feats", "first_cells"),
    theta = 100,
    cofactor = 5,
    clip_quantile = c(0.01, 0.99),
    name = "scaled",
    update_slot = deprecated(),
    verbose = TRUE) {
    name_given <- !missing(name) || !missing(update_slot)
    ## deprecated arguments
    scale_feats <- deprecate_param(
        scale_genes, scale_feats,
        fun = "normalizeGiotto",
        when = "3.0.0"
    )
    name <- deprecate_param(
        update_slot, name,
        fun = "normalizeGiotto",
        when = "4.1.3"
    )

    # Set feat_type and spat_unit
    spat_unit <- set_default_spat_unit(
        gobject = gobject,
        spat_unit = spat_unit
    )
    feat_type <- set_default_feat_type(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type
    )

    ## default is to start from raw data
    values <- match.arg(expression_values, unique(c("raw", expression_values)))
    raw_expr <- getExpression(
        gobject = gobject,
        spat_unit = spat_unit,
        feat_type = feat_type,
        values = values,
        output = "exprObj"
    )

    norm_methods <- match.arg(
        arg = norm_methods, choices = c(
            "standard", "pearson_resid", "osmFISH", "quantile",
            "clr", "gamma_pearson", "arcsinh"
        )
    )
    if (norm_methods %in% c("clr", "gamma_pearson", "arcsinh") &&
        !name_given) {
        name <- "normalized"
    }

    # normalization according to standard methods
    gobject <- switch(norm_methods,
        "standard" = .rna_standard_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            feat_type = feat_type,
            spat_unit = spat_unit,
            library_size_norm = library_size_norm,
            scalefactor = scalefactor,
            log_norm = log_norm,
            log_offset = log_offset,
            logbase = logbase,
            scale_feats = scale_feats,
            scale_cells = scale_cells,
            scale_order = scale_order,
            verbose = verbose
        ),
        "osmFISH" = .rna_osmfish_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            feat_type = feat_type,
            spat_unit = spat_unit,
            name = name,
            verbose = verbose
        ),
        "pearson_resid" = .rna_pears_resid_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            feat_type = feat_type,
            spat_unit = spat_unit,
            theta = theta,
            name = name,
            verbose = verbose
        ),
        "quantile" = .quantile_norm(
            gobject = gobject,
            raw_expr = raw_expr,
            feat_type = feat_type,
            spat_unit = spat_unit,
            name = name,
            verbose = verbose
        ),
        "clr" = .intensity_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            param = normParam("clr"),
            feat_type = feat_type,
            spat_unit = spat_unit,
            name = name,
            verbose = verbose
        ),
        "gamma_pearson" = .intensity_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            param = normParam("gamma_pearson", clip_quantile = clip_quantile),
            feat_type = feat_type,
            spat_unit = spat_unit,
            name = name,
            verbose = verbose
        ),
        "arcsinh" = .intensity_normalization(
            gobject = gobject,
            raw_expr = raw_expr,
            param = normParam("arcsinh", c = cofactor),
            feat_type = feat_type,
            spat_unit = spat_unit,
            name = name,
            verbose = verbose
        )
    )

    ## update parameters used ##

    # Do not update downstream of processGiotto
    # Parameters will be updated within processGiotto
    try(
        {
            upstream_func <- sys.call(-2)
            fname <- as.character(upstream_func[[1]])
            if (fname == "processGiotto") {
                return(gobject)
            }
        },
        silent = TRUE
    )


    # If this function call is not downstream of processGiotto, update normally
    gobject <- update_giotto_params(gobject, description = "_normalize")

    return(gobject)
}















# internals ####

# * params setup ####
.norm_param_arcsinh <- function(...) {
    p <- new("arcsinhNormParam", param = list(...))
    p$c <- p$c %null% 5
    p
}
.norm_param_clr <- function(...) {
    new("clrNormParam", param = list(...))
}
.norm_param_gamma_pearson <- function(...) {
    p <- new("gammaPearsonNormParam", param = list(...))
    p$clip_quantile <- p$clip_quantile %null% c(0.01, 0.99)
    p
}

.norm_param_lib <- function(...) {
    p <- new("libraryNormParam", param = list(...))
    p$scalefactor <- p$scalefactor %null% 6e3
    p
}
.norm_param_log <- function(...) {
    p <- new("logNormParam", param = list(...))
    p$base <- p$base %null% 2
    p$offset <- p$offset %null% 1
    p
}
.norm_param_osmfish <- function(...) {
    new("osmFISHNormParam", param  = list(...))
}
.norm_param_pears_resid <- function(...) {
    p <- new("pearsonResidNormParam", param = list(...))
    p$theta <- p$theta %null% 100
    p
}
.norm_param_quantile <- function(...) {
    new("quantileNormParam", param = list(...))
}
.norm_param_default <- function(...) {
    p <- new("defaultNormParam", param = list(...))
    p$library_size_norm <- p$library_size_norm %null% TRUE
    p$scalefactor <- p$scalefactor %null% 6e3
    p$log_norm <- p$log_norm %null% TRUE
    p$log_offset <- p$log_offset %null% 1
    p$logbase <- p$logbase %null% 2
    p
}
.norm_param_l2 <- function(...) {
    new("l2NormParam", param = list(...))
}
.norm_param_tfidf <- function(...) {
    p <- new("tfidfNormParam", param = list(...))
    p$scalefactor <- p$scalefactor %null% 1e4
    # `sub_method` defaults happen at time of `processData()` call
    # allows opportunity for the user to alter `sub_method` setting via `$<-`
    
    # `tf_fun`, `log_scale_fun`, `mat_log_fun` params are assigned in specific
    # S4 method calls
    p
}
.norm_param_tfidf_method_defaults <- function(p) {
    checkmate::assert_class(p, "tfidfNormParam")
    p$sub_method <- p$sub_method %null% "default"
    if (!identical(p$sub_method, "default") && !p$sub_method %in% seq_len(3)) {
        stop("[tfidfNormParam] `$sub_method` must be either \"default\" or one of 1, 2, or 3 ",
             call. = FALSE)
    } 
    switch(p$sub_method,
        "1" = {
            # Casanovich et al.
            p$log_tf <- p$log_tf %null% FALSE
            p$log_idf <- p$log_idf %null% TRUE
            p$log_tf_idf <- p$log_tf_idf %null% FALSE
            p$binarized_rowsums <- p$binarized_rowsums %null% FALSE
        },
        "2" = {
            # Stuart et al.
            p$log_tf <- p$log_tf %null% FALSE
            p$log_idf <- p$log_idf %null% FALSE
            p$log_tf_idf <- p$log_tf_idf %null% TRUE
            p$binarized_rowsums <- p$binarized_rowsums %null% FALSE
        },
        "3" = {
            # ArchR method 3
            p$log_tf <- p$log_tf %null% TRUE
            p$log_idf <- p$log_idf %null% TRUE
            p$log_tf_idf <- p$log_tf_idf %null% FALSE
            p$binarized_rowsums <- p$binarized_rowsums %null% FALSE
        },
        {
            # Giotto default
            p$log_tf <- p$log_tf %null% FALSE
            p$log_idf <- p$log_idf %null% TRUE
            p$log_tf_idf <- p$log_tf_idf %null% FALSE
            p$binarized_rowsums <- p$binarized_rowsums %null% TRUE
        }
    )
    p
}

.thresh_param_binarize <- function(...) {
    p <- new("binarizeThreshParam", param = list(...))
    p$threshold <- p$threshold %null% NULL
    thr <- p$threshold
    if (is.character(thr)) {
        p$threshold <- match.arg(thr, c("kmeans", "rank", "peak", "gmm"))
        p$percentage_rank <- p$percentage_rank %null% 30
        checkmate::assert_number(p$percentage_rank, lower = 0, upper = 100)
        p$sigma <- p$sigma %null% 6
        checkmate::assert_numeric(p$sigma, lower = 0, any.missing = FALSE,
            min.len = 1L)
    } else {
        checkmate::assert_numeric(thr, any.missing = FALSE, null.ok = TRUE)
    }
    checkmate::assert_numeric(p$fixed, any.missing = FALSE, null.ok = TRUE)
    if (!is.null(p$fixed) && is.null(names(p$fixed))) {
        stop("[binarize] `fixed` must be named by feature.", call. = FALSE)
    }
    if (!is.null(p$by) && !inherits(p$by, "svkey")) {
        stop("[binarize] `by` must be an svkey.", call. = FALSE)
    }
    p$n_bins <- p$n_bins %null% 1024L
    p
}
.thresh_param_minmax <- function(...) {
    p <- new("minmaxThreshParam", param = list(...))
    p$lower <- p$lower %null% -Inf
    p$upper <- p$upper %null% Inf
    if (!is.null(p$quantile)) {
        checkmate::assert_numeric(p$quantile, len = 2L, lower = 0, upper = 1)
        if (all(is.na(p$quantile))) {
            stop("[minmax] `quantile` needs a lower and/or upper ",
                "probability.", call. = FALSE)
        }
    }
    p
}

# Clamp each row (feature) between its own quantiles (type 7), e.g.
# winsorising each marker at its 99.99th percentile. A sparse matrix stays
# sparse when zero lies inside every row's range.
.minmax_quantile <- function(x, param) {
    q <- param$quantile
    probs <- q[!is.na(q)]
    qs <- vapply(seq_len(nrow(x)), function(i) {
        stats::quantile(as.numeric(x[i, ]), probs, names = FALSE)
    }, numeric(length(probs)))
    qs <- matrix(qs, nrow = length(probs))
    lo <- if (is.na(q[[1L]])) rep(-Inf, nrow(x)) else qs[1L, ]
    up <- if (is.na(q[[2L]])) rep(Inf, nrow(x)) else qs[nrow(qs), ]
    if (methods::is(x, "dgCMatrix") && all(lo <= 0) && all(up >= 0)) {
        r <- x@i + 1L
        x@x <- pmax(pmin(x@x, up[r]), lo[r])
        return(x)
    }
    # a per-row vector recycles down the columns, i.e. row-wise
    m <- pmax(pmin(as.matrix(x), up), lo)
    if (is.matrix(x)) m else Matrix::Matrix(m)
}

.scale_param_zscore <- function(...) {
    p <- new("zscoreScaleParam", param = list(...))
    p$scale <- p$scale %null% TRUE
    p$center <- p$center %null% TRUE
    p$MARGIN <- p$MARGIN %null% 2
    p
}
.scale_param_default <- function(...) {
    p <- new("defaultScaleParam", param = list(...))
    p$scale_feats <- p$scale_feats %null% TRUE
    p$scale_cells <- p$scale_cells %null% TRUE
    p$scale_order <- p$scale_order %null% c("first_feats", "first_cells")
    p$verbose <- p$verbose %null% TRUE
    p
}


.adjust_param_limma <- function(...) {
    p <- new("limmaAdjustParam", param = list(...))
    p@param <- if (is.null(p@param$batch_columns)) {
        c(p@param, list(batch_columns = NULL))
    }
    p@param <- if (is.null(p@param$covariate_columns)) {
        c(p@param, list(covariate_columns = NULL))
    }
    p
}


# * implementations ####

.check_svkey <- function(x, type = c("all", "any")) {
    type <- match.arg(type, choices = c("all", "any"))
    if (!inherits(x, "list")) x <- list(x)
    res <- vapply(x, FUN = inherits, FUN.VALUE = logical(1L), "svkey")
    switch (type,
        "any" = any(res),
        "all" = all(res)
    )
}

# get from gobject and ensure order is correct.
# return without cell_IDs col
.get_svkey <- function(x, gobject, sample_order = NULL) {
    if (!inherits(x, "list")) x <- list(x)
    reslist <- lapply(x, function(key) {
        data <- key@get(gobject)
        if (!is.null(sample_order)) {
            data <- data[match(cell_ID, sample_order)]
        }
        return(data[, -"cell_ID"])
    })
    Reduce(cbind, reslist)
}

.arcsinh_norm <- function(x, c) {
    asinh(x / c)
}

.norm_cofactor <- function(cofactor, feats) {
    checkmate::assert_numeric(cofactor, finite = TRUE, any.missing = FALSE,
        min.len = 1L)
    if (any(cofactor <= 0)) {
        stop("[arcsinh] the cofactor must be > 0.", call. = FALSE)
    }
    nm <- names(cofactor) %null% rep("", length(cofactor))
    default <- cofactor[!nzchar(nm)]
    named <- cofactor[nzchar(nm)]
    if (!length(named)) {
        if (length(default) > 1L) {
            stop("[arcsinh] give one cofactor, or name them by feature.",
                call. = FALSE)
        }
        return(unname(default))
    }
    if (length(default) > 1L) {
        stop("[arcsinh] the cofactor has more than one unnamed value.",
            call. = FALSE)
    }
    unknown <- setdiff(names(named), feats)
    if (length(unknown)) {
        stop(wrap_txt("[arcsinh] cofactor names that are not features:",
            paste(unknown, collapse = ", ")), call. = FALSE)
    }
    missing_feats <- setdiff(feats, names(named))
    if (!length(default) && length(missing_feats)) {
        stop(wrap_txt("[arcsinh] the cofactor has no value for",
            length(missing_feats), "features: add an unnamed default, e.g.",
            "c(5, CD45 = 150)."), call. = FALSE)
    }
    out <- stats::setNames(rep(if (length(default)) default else NA_real_,
        length(feats)), feats)
    out[names(named)] <- named
    unname(out)
}

.clr_norm <- function(x) {
    gm <- exp(colSums_flex(log1p(x)) / nrow(x))
    log1p(t_flex(t_flex(x) / gm))
}

.gamma_pearson_norm <- function(x, clip_quantile = c(0.01, 0.99)) {
    checkmate::assert_numeric(clip_quantile, lower = 0, upper = 1,
        min.len = 1L, max.len = 2L, any.missing = FALSE)
    q <- if (length(clip_quantile) == 1L) c(0, clip_quantile) else
        clip_quantile
    if (q[1L] >= q[2L]) {
        stop("[gamma_pearson] `clip_quantile` must be (lower, upper).",
            call. = FALSE)
    }
    x <- as.matrix(x)
    s <- exp(pmax(log(colSums(x)), 0))
    if (q[1L] > 0 || q[2L] < 1) {
        lo <- apply(x, 1L, stats::quantile, probs = q[1L], names = FALSE)
        hi <- apply(x, 1L, stats::quantile, probs = q[2L], names = FALSE)
        x <- pmin(pmax(x, lo), hi)
    }
    rel <- t(t(x) / s)
    mu <- rowMeans(rel)
    zero <- mu <= 0
    if (any(zero)) {
        warning(wrap_txt("[gamma_pearson] features that are 0 in every cell",
            "are set to 0:", paste(rownames(x)[zero], collapse = ", ")),
            call. = FALSE)
        mu[zero] <- 1
    }
    out <- rel / mu - 1
    out[zero, ] <- 0
    out
}

.l2_norm <- function(x) {
    # Calculate column norms (Euclidean length of each column)
    col_norms <- sqrt(colSums_flex(x^2))
    # Avoid division by zero
    col_norms[col_norms == 0] <- 1
    # Normalize each column
    t_flex(t_flex(x) / col_norms)
}

.pears_resid_citation <- function(verbose = NULL) {
    vmsg(.v = verbose, "using 'Lause/Kobak' method to normalize count matrix.
    If used in published research, please cite:
    Jan Lause, Philipp Berens, Dmitry Kobak (2020).
    'Analytic Pearson residuals for normalization of single-cell RNA-seq UMI data'")
}

.libzero_warn <- function(libsizes) {
    if (any(0 == libsizes)) {
        warning(wrap_txt("Total library size or counts for individual spat
            units are 0.
            These units will remain all-zero after library normalization.
            filter (filterGiotto) or impute (imputeGiotto) spatial
            units.")
        )
    }
}

# equivalent to calculating x / colSums(x) for dgCMatrix
# returns just the sparse vector of values that need to be assigned to `@x`
.dgc_div_csum_sparse_vector <- function(x, colsums = NULL) {
    if (is.null(colsums)) colsums <- colSums_flex(x)
    x@x / rep.int(colsums, Matrix::diff(x@p))
}

#' @title Normalize expression matrix for library size
#' @param mymatrix matrix object
#' @param scalefactor scalefactor
#' @returns matrix
#' Test whether a matrix-like backend is streaming (cannot densify)
#' @keywords internal
#' @noRd
.is_streaming_backend <- function(x) {
    # Currently only parquetExprStore (GiottoDisk) qualifies. Other
    # backends (dgCMatrix, IterableMatrix, DelayedArray, dbMatrix) all
    # support densification or in-place scale operations.
    inherits(x, "parquetExprStore")
}

# scalefactor of a library normalization: a number, or "median" for the
# median library size of the cells with any counts
#' @keywords internal
#' @noRd
.lib_scalefactor <- function(scalefactor, libsizes) {
    if (identical(scalefactor, "median")) {
        return(stats::median(libsizes[libsizes > 0]))
    }
    checkmate::assert_number(scalefactor, lower = 0, finite = TRUE)
    scalefactor
}

#' @keywords internal
#' @noRd
.lib_norm_giotto <- function(mymatrix, scalefactor) {
    libsizes <- colSums_flex(mymatrix)
    .libzero_warn(libsizes = libsizes)
    scalefactor <- .lib_scalefactor(scalefactor, libsizes)

    libsizes[libsizes == 0] <- 1 # Prevent matrix densification via div by 0

    if (inherits(mymatrix, "dgCMatrix")) {
        norm_expr <- mymatrix
        norm_expr@x <- .dgc_div_csum_sparse_vector(norm_expr, 
            colsums = libsizes) *
            scalefactor
    } else {
        norm_expr <- t_flex(t_flex(mymatrix) / libsizes) * scalefactor
    }
    
    return(norm_expr)
}

#' @title Check if matrix is sparse-like
#' @param x matrix object
#' @returns logical
#' @keywords internal
#' @noRd
# Cannot create class union because DelayedArray does not have sparse class
.is_sparse_like <- function(x) {
    inherits(x, c("sparseMatrix", "dbSparseMatrix", "IterableMatrix")) ||
        (inherits(x, "DelayedArray") && DelayedArray::is_sparse(x))
}

#' @title Log normalize expression matrix
#' @returns matrix
#' @keywords internal
#' @noRd
.log_norm_giotto <- function(mymatrix, base, offset) {
    if (.is_sparse_like(mymatrix) && !isTRUE(offset == 1)) {
        stop("`offset != 1` is not supported for sparse matrices ")
    }

    if (.is_sparse_like(mymatrix)) {
        mymatrix <- log1p(mymatrix) / log(base) # sparsity preserved
    } else {
        mymatrix <- log(as.matrix(mymatrix) + offset) / log(base)
    }
    return(mymatrix)
}


#' @title compute_dbMatrix
#' @description saves dbMatrix to db if global option is set
#' @details
#' Set \code{options(giotto.dbmatrix_compute = FALSE)} if saving dbMatrix
#' after each step of normalization workflow is not desired.
#' @keywords internal
#' @noRd
.compute_dbMatrix <- function(dbMatrix, name, verbose = TRUE) {
    # input validation
    if (!inherits(dbMatrix, "dbMatrix")) {
        stop("dbMatrix must be of class dbMatrix")
    }

    if (!is.character(name)) {
        stop("name must be a character")
    }

    # TODO: update with dbData generic
    con <- dbMatrix:::get_con(dbMatrix)

    # Use unique table name to avoid collisions when multiple gobjects
    tbl_base <- gsub("[^A-Za-z0-9_]", "_", name)
    tbl_base <- gsub("_+", "_", tbl_base)
    tbl_base <- gsub("^_+|_+$", "", tbl_base)
    if (!nzchar(tbl_base)) tbl_base <- "tbl"
    tbl_name <- basename(tempfile(pattern = paste0(tbl_base, "_")))
    while (DBI::dbExistsTable(con, tbl_name)) {
        tbl_name <- basename(tempfile(pattern = paste0(tbl_base, "_")))
    }

    # overwrite table by default
    if (tbl_name %in% DBI::dbListTables(con)) {
        DBI::dbRemoveTable(con, tbl_name)
    }

    if (verbose) {
        msg <- glue::glue("Computing {name} expression matrix on disk...")
        cat(msg)
    }

    dbMatrix[] |>
        dplyr::compute(temporary = FALSE, name = tbl_name)

    # TODO: update below with proper setters from dbMatrix
    dbMatrix[] <- dplyr::tbl(con, tbl_name) # reassign to computed mat
    dbMatrix@name <- tbl_name

    if (verbose) cat("done \n")

    return(dbMatrix)
}

#' @title RNA standard normalization
#' @name .rna_standard_normalization
#' @description standard function for RNA normalization
#' @returns giotto object
#' @keywords internal
#' @noRd
.rna_standard_normalization <- function(gobject,
    raw_expr,
    feat_type,
    spat_unit,
    library_size_norm = TRUE,
    scalefactor = 6e3,
    log_norm = TRUE,
    log_offset = 1,
    logbase = 2,
    scale_feats = TRUE,
    scale_cells = TRUE,
    scale_order = c("first_feats", "first_cells"),
    verbose = TRUE) {
    # check feature type compatibility
    if (!feat_type %in% c("rna", "RNA")) {
        warning("Caution: Standard normalization was developed for RNA data \n")
    }

    # evaluate provenance before modifying raw_expr in case h5_file exists
    if (isS4(raw_expr)) {
        provenance <- raw_expr@provenance
    } else {
        provenance <- NULL
    }


    feat_names <- rownames(raw_expr[])
    col_names <- colnames(raw_expr[])

    ## Streaming-friendly backend (e.g. parquetExprStore) cannot be scaled
    ## without densifying — surface that early with a clear message.
    if (.is_streaming_backend(raw_expr[]) &&
        (isTRUE(scale_feats) || isTRUE(scale_cells))) {
        stop("[normalizeGiotto] expression backend `",
             class(raw_expr[])[1L], "` does not support per-cell or ",
             "per-gene z-score scaling because it densifies the matrix ",
             "and breaks the streaming O(N*k) memory profile. Call ",
             "normalizeGiotto(..., scale_feats = FALSE, scale_cells = FALSE) ",
             "or convert to dgCMatrix first.", call. = FALSE)
    }

    ## 1. library size normalize  — routed through processData dispatch
    ##    so streaming backends store JIT scale factors instead of
    ##    rewriting data.
    if (isTRUE(library_size_norm)) {
        norm_expr <- processData(
            raw_expr[],
            normParam(method = "library", scalefactor = scalefactor)
        )
    } else {
        norm_expr <- raw_expr[]
    }

    ## 2. log normalize  — same dispatch
    if (isTRUE(log_norm)) {
        norm_expr <- processData(
            norm_expr,
            normParam(method = "log", base = logbase, offset = log_offset)
        )
    }

    ## 3. scale
    if (isTRUE(scale_feats) && isTRUE(scale_cells)) {
        scale_order <- match.arg(
            arg = scale_order, choices = c("first_feats", "first_cells")
        )

        if (scale_order == "first_feats") {
            if (isTRUE(verbose)) {
                vmsg(.v = verbose, "first scale feats and then cells")
            }

            norm_scaled_expr <- t_flex(standardise_flex(
                x = t_flex(norm_expr), center = TRUE, scale = TRUE
            ))
            norm_scaled_expr <- standardise_flex(
                x = norm_scaled_expr, center = TRUE, scale = TRUE
            )
        } else if (scale_order == "first_cells") {
            if (isTRUE(verbose)) {
                vmsg(.v = verbose, "first scale cells and then feats")
            }

            norm_scaled_expr <- standardise_flex(
                x = norm_expr, center = TRUE, scale = TRUE
            )
            norm_scaled_expr <- t_flex(standardise_flex(
                x = t_flex(norm_scaled_expr), center = TRUE, scale = TRUE
            ))
        } else {
            stop("\n scale order must be given \n")
        }
    } else if (isTRUE(scale_feats)) {
        norm_scaled_expr <- t_flex(standardise_flex(
            x = t_flex(norm_expr), center = TRUE, scale = TRUE
        ))
    } else if (isTRUE(scale_cells)) {
        norm_scaled_expr <- standardise_flex(
            x = norm_expr, center = TRUE, scale = TRUE
        )
    } else {
        norm_scaled_expr <- NULL
    }


    ## 4. add cell and gene names back
    if (!is.null(norm_expr)) {
        rownames(norm_expr) <- feat_names
        colnames(norm_expr) <- col_names
    }
    if (!is.null(norm_scaled_expr)) {
        rownames(norm_scaled_expr) <- feat_names
        colnames(norm_scaled_expr) <- col_names
    }

    ## 5. create and set exprObj
    # Save dbMatrix to db
    compute_mat <- getOption("giotto.dbmatrix_compute", default = FALSE)
    if (compute_mat && !is.null(norm_expr) && inherits(norm_expr, "dbMatrix")) {
        norm_expr <- .compute_dbMatrix(
            dbMatrix = norm_expr,
            name = "normalized",
            verbose = verbose
        )
    }

    norm_expr <- createExprObj(
        expression_data = norm_expr,
        name = "normalized",
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = provenance,
        misc = NULL
    )

    # Save dbMatrix to db
    if (compute_mat && !is.null(norm_scaled_expr) && 
            inherits(norm_scaled_expr, "dbMatrix")) {
        norm_scaled_expr <- .compute_dbMatrix(
            dbMatrix = norm_scaled_expr,
            name = "scaled",
            verbose = verbose
        )
    }

    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
    gobject <- setGiotto(
        gobject, norm_expr, verbose = verbose, initialize = FALSE)

    # no scaling requested -- no scaled slot
    if (!is.null(norm_scaled_expr)) {
        norm_scaled_expr <- createExprObj(
            expression_data = norm_scaled_expr,
            name = "scaled",
            spat_unit = spat_unit,
            feat_type = feat_type,
            provenance = provenance,
            misc = NULL
        )
        gobject <- setGiotto(
            gobject, norm_scaled_expr, verbose = verbose, initialize = FALSE)
    }
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

    ## 6. return Giotto object
    return(initialize(gobject))
}



#' @title RNA osmfish normalization
#' @name .rna_osmfish_normalization
#' @description function for RNA normalization according to osmFISH paper
#' @returns giotto object
#' @keywords internal
#' @noRd
.rna_osmfish_normalization <- function(gobject,
    raw_expr,
    feat_type,
    spat_unit,
    name = "custom",
    verbose = TRUE) {
    # check feature type compatibility
    if (!feat_type %in% c("rna", "RNA")) {
        warning("Caution: osmFISH normalization was developed for RNA in situ
                data \n")
    }

    # 1. normalize per gene with scale-factor equal to number of genes
    norm_feats <- (raw_expr[] / rowSums_flex(raw_expr[])) * nrow(raw_expr[])
    # 2. normalize per cells with scale-factor equal to number of cells
    norm_feats_cells <- t_flex((t_flex(norm_feats) /
        colSums_flex(norm_feats)) * ncol(raw_expr[]))

    norm_feats_cells <- createExprObj(
        expression_data = norm_feats_cells,
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = raw_expr@provenance
    )

    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
    gobject <- setGiotto(gobject, norm_feats_cells, verbose = verbose)
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

    return(gobject)
}


#' @title RNA pearson residuals normalization
#' @name rna_pears_resid_normalization
#' @description function for RNA normalization according to Lause/Kobak et al
#' paper
#' Adapted from https://gist.github.com/hypercompetent/51a3c428745e1c06d826d76c3671797c#file-pearson_residuals-r
#' @returns giotto object
#' @keywords internal
#' @noRd
.rna_pears_resid_normalization <- function(gobject,
    raw_expr,
    feat_type,
    spat_unit,
    theta = 100,
    name = "scaled",
    verbose = TRUE) {
    # print message with information #
    if (verbose) {
        message("using 'Lause/Kobak' method to normalize count matrix If used in
        published research, please cite:
        Jan Lause, Philipp Berens, Dmitry Kobak (2020).
        'Analytic Pearson residuals for normalization of single-cell RNA-seq UMI
        data' ")
    }

    # check feature type compatibility
    if (!feat_type %in% c("rna", "RNA")) {
        warning("Caution: pearson residual normalization was developed for RNA
                count normalization \n")
    }

    if (methods::is(raw_expr[], "HDF5Matrix")) {
        .csums <- .csum_nodrop.HDF5Matrix
        .rsums <- .rsum_nodrop.HDF5Matrix
    } else {
        .csums <- .csum_nodrop.Matrix
        .rsums <- .rsum_nodrop.Matrix
    }

    z <- .prnorm(x = raw_expr[], theta, .csums = .csums, .rsums = .rsums)
    z <- createExprObj(
        expression_data = z,
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = prov(raw_expr)
    )

    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
    gobject <- setGiotto(gobject, z, verbose = verbose)
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

    return(gobject)
}

.quantile_norm <- function(gobject,
    raw_expr,
    feat_type,
    spat_unit,
    name = "quantile",
    verbose = TRUE) {
    z <- .qnorm(x = raw_expr[])
    z <- createExprObj(
        expression_data = z,
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = prov(raw_expr)
    )

    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
    gobject <- setGiotto(gobject, z, verbose = verbose)
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

    return(gobject)
}

.intensity_normalization <- function(gobject,
    raw_expr,
    param,
    feat_type,
    spat_unit,
    name = "normalized",
    verbose = TRUE) {
    if (identical(name, objName(raw_expr))) {
        stop(wrap_txt("[normalizeGiotto] `name` equals the input values",
            sQuote(name), ": they would be overwritten."), call. = FALSE)
    }
    x <- .read_expr_matrix(raw_expr[])
    vals <- if (inherits(x, "sparseMatrix")) x@x else x
    if (!all(is.finite(vals)) || any(vals < 0)) {
        stop(wrap_txt("[normalizeGiotto] clr, gamma_pearson and arcsinh",
            "expect raw intensities (finite, >= 0); the expression values",
            "contain non-finite or negative values."), call. = FALSE)
    }
    z <- createExprObj(
        expression_data = processData(x, param),
        name = name,
        spat_unit = spat_unit,
        feat_type = feat_type,
        provenance = prov(raw_expr)
    )
    setGiotto(gobject, z, verbose = verbose)
}

# pearson residuals normalization
# x      : raw expression matrix
# .csums : function for colSums that does not drop to vector
# .rsums : function for rowSums that does not drop to vector
.prnorm <- function(x,
    theta = 100,
    .csums = .csum_nodrop.Matrix,
    .rsums = .rsum_nodrop.Matrix) {
    # find 1. colsums, 2. rowsums, 3. matrix sum
    counts_sum0 <- .csums(x)
    counts_sum1 <- .rsums(x)
    counts_sum <- sum(x)

    # get residuals
    mu <- (counts_sum1 %*% counts_sum0) / counts_sum
    z <- (x - mu) / sqrt(mu + mu^2 / theta)

    # clip to be within the range [-sqrt(n), sqrt(n)]
    # This is done to prevent extreme values from dominating the analysis.
    n <- ncol(x)
    z[z > sqrt(n)] <- sqrt(n)
    z[z < -sqrt(n)] <- -sqrt(n)
    return(z)
}



# quantile normalization
.qnorm <- function(x) {
    # apply on features by default
    x <- t_flex(x)
    # Rank the values within each column
    ranked_data <- t_flex(MatrixGenerics::colRanks(x, ties.method = "average"))

    # Calculate the mean of sorted values across all columns
    rank_means <- rowMeans(apply(x, 2, sort))

    # Replace the original values with the rank means
    # TODO revisit for large matrices
    normalized_data <- apply(ranked_data, 2, function(idx) {
        .qnorm_vector(idx, rank_means)
    }) |>
        methods::as("Matrix")

    # Retain the original column names
    colnames(normalized_data) <- colnames(x)
    normalized_data <- t_flex(normalized_data)
    return(normalized_data)
}

# create lookup value vector for quantile norm.
# .5 indices should pull the mean of the adjacent values
# indices: index values with some values being .5, designating ranking ties
# values: values to pull from with the indices
.qnorm_vector <- function(indices, values) {
    sorted_values <- sort(values)
    lower_indices <- floor(indices)
    upper_indices <- ceiling(indices)
    lower_values <- sorted_values[lower_indices]
    upper_values <- sorted_values[upper_indices]
    weights <- indices - lower_indices
    result <- (1 - weights) * lower_values + weights * upper_values
    return(result)
}
# based on ArchR implementations
.tf_idf_norm <- function(x,
    log_tf = FALSE,
    log_idf = TRUE,
    log_tf_idf = FALSE, 
    binarized_rowsums = TRUE,
    scalefactor = 1e4,
    tf_fun = function(mat) {
        mat / colSums_flex(mat)
    },
    mat_log_fun = NULL, # default. uses .logvals() below
    log_scale_fun = function(mat, scalef) {
        log(mat * scalef + 1)
    },
    ...
) {
    # for optimizations on TF calc.
    checkmate::assert_function(tf_fun)
    # for optimizations on logging scaled values
    checkmate::assert_function(log_scale_fun)
    # for optimizations on logging of TF values
    checkmate::assert_function(mat_log_fun, null.ok = TRUE)
    .logvals <- function(vals) {
        log(1 + vals)
    }
    if (is.null(mat_log_fun)) mat_log_fun <- .logvals
    
    # rowsums calc
    if (isTRUE(binarized_rowsums)) {
        # +1 since this will be the denominator
        rsums <- 1 + rowSums_flex(x > 0)
    } else {
        rsums <- rowSums_flex(x)
    }

    # tf calc
    tf <- tf_fun(x)
    if (isTRUE(log_tf)) tf <- mat_log_fun(tf)

    # idf calc
    idf <- ncol(x) / rsums
    if (isTRUE(log_idf)) idf <- .logvals(idf)

    tf_idf <- tf * idf
    if (isTRUE(log_tf_idf)) {
        tf_idf <- log_scale_fun(tf_idf, scalef = scalefactor)
    }
    tf_idf
}

# find optimal otsu threshold
# x should be a SpatRaster
# nbins should usuall be the bitdepth
.otsu <- function(x, nbins = NULL) {
    checkmate::assert_numeric(nbins, null.ok = TRUE)
    vals <- terra::spatSample(x, 
        method = "regular", size = 5e5, na.rm = TRUE, as.df = TRUE
    )[[1]]
    if (is.null(nbins)) {
        nbins <- .bitdepth(vals = vals, return_max = TRUE)
    }
    nbins <- as.integer(nbins)
    
    # create histogram
    h <- hist(vals, breaks = seq(min(vals), max(vals), length.out = nbins + 1),
              plot = FALSE)
    histThreshold(h$mids, h$counts, upper = h$breaks[-1], method = "kmeans")
}

#' @title Threshold from a value histogram
#' @name histThreshold
#' @description
#' The on/off threshold of one feature from the histogram of its values:
#' values above the returned threshold are on. Works on exact values (each
#' distinct value its own bin) and on binned values alike, so a backend that
#' holds the values and one that streams a binned histogram make the same
#' call.
#' @param value numeric. Representative value of each bin (its midpoint, or
#'   the value itself for an exact histogram), ascending. Zeros, stored or
#'   not, belong in a bin of their own with value 0.
#' @param count numeric. Number of values in each bin.
#' @param upper numeric. Upper edge of each bin; the threshold is always one
#'   of these. Defaults to `value`, which is right for an exact histogram.
#' @param method `"kmeans"`: the split that maximises the between-group sum
#'   of squares (exact 1-D 2-means; Otsu's method). `"rank"`: the top
#'   `percentage_rank` percent of values, ties at their average rank.
#'   `"peak"`: the background peak plus `sigma` times its standard
#'   deviation, for markers whose negative cells form one peak (multiplex
#'   immunofluorescence): a histogram over \[min, max / 5\] in 1000 bins,
#'   Gaussian-smoothed (5 bins); the leftmost peak with a prominence of at
#'   least 50, else 20, else 5 counts; threshold = peak + `sigma` x
#'   FWHM / 2.355. Without a peak: median + `sigma` x IQR / 1.349. A port of
#'   the mifr / supervised-annotation rule. `"gmm"`: a two-component
#'   Gaussian mixture (unequal variances, fitted by EM on the histogram,
#'   started from the `"kmeans"` split); the threshold is where the
#'   lower component's posterior falls below 0.5.
#' @param percentage_rank numeric. Percentage of values called on by
#'   `method = "rank"`.
#' @param sigma numeric. `method = "peak"`: multiples of the background's
#'   standard deviation above its peak (default 6).
#' @returns numeric(1). `Inf` when nothing can be on (fewer than two
#'   non-empty bins, or no value inside the rank cut); `-Inf` when everything
#'   is. `"kmeans"` and `"rank"` return a bin edge, `"peak"` and `"gmm"` a
#'   value between them.
#' @examples
#' histThreshold(c(0, 1, 2, 8, 9), c(10, 3, 2, 4, 1), method = "kmeans")
#' # a background peak and a positive tail
#' set.seed(1)
#' v <- round(c(rnorm(5000, 1, 0.2), rnorm(500, 4, 0.5)), 3)
#' h <- table(v)
#' histThreshold(as.numeric(names(h)), as.vector(h), method = "peak",
#'     sigma = 4)
#' histThreshold(as.numeric(names(h)), as.vector(h), method = "gmm")
#' @export
histThreshold <- function(value, count, upper = value,
    method = c("kmeans", "rank", "peak", "gmm"), percentage_rank = 30,
    sigma = 6) {
    method <- match.arg(method)
    # doubles: products of counts overflow integers past ~46k values
    count <- as.numeric(count)
    keep <- count > 0
    value <- value[keep]
    count <- count[keep]
    upper <- upper[keep]
    if (length(value) < 2L) return(Inf)
    switch(method,
        kmeans = .hist_2means(value, count, upper),
        rank = .hist_rank(count, upper, percentage_rank),
        peak = .hist_peak(value, count, sigma),
        gmm = .hist_gmm(value, count)
    )
}

# type-7 quantile of the values a histogram holds (exact for an exact
# histogram)
.hist_quantile <- function(value, count, p) {
    n <- sum(count)
    cs <- cumsum(count)
    vapply(p, function(pp) {
        h <- (n - 1) * pp + 1
        lo <- floor(h)
        at <- function(k) value[findInterval(k - 1, cs) + 1L]
        x_lo <- at(lo)
        x_lo + (h - lo) * (at(min(lo + 1, n)) - x_lo)
    }, numeric(1L))
}

# The background peak plus sigma times its standard deviation (from the
# peak's FWHM); a 1:1 port of mifr's find_threshold() (itself a port of the
# lab's Python supervised annotation), on the histogram of the values.
.hist_peak <- function(value, count, sigma) {
    fallback <- function() {
        q <- .hist_quantile(value, count, c(0.25, 0.5, 0.75))
        q[[2L]] + sigma * (q[[3L]] - q[[1L]]) / 1.349
    }
    range_min <- value[[1L]]
    range_max <- value[[length(value)]] / 5
    if (!(range_max > range_min)) return(fallback())
    edges <- seq(range_min, range_max, length.out = 1001L)
    centers <- (edges[-1L] + edges[-1001L]) / 2
    # np.histogram: half-open bins, the last closed, outside values dropped
    inside <- value >= edges[[1L]] & value <= edges[[1001L]]
    b <- findInterval(value[inside], edges, rightmost.closed = TRUE)
    counts <- numeric(1000L)
    agg <- rowsum(count[inside], b)
    counts[as.integer(rownames(agg))] <- agg[, 1L]
    smoothed <- .gaussian_filter1d(counts, sigma = 5)
    peaks <- integer(0L)
    for (prom in c(50, 20, 5)) {
        peaks <- .find_peaks(smoothed, prominence = prom)
        if (length(peaks) > 0L) break
    }
    if (length(peaks) == 0L) return(fallback())
    pk <- peaks[[1L]]
    fwhm <- .peak_width(smoothed, pk, rel_height = 0.5) * mean(diff(centers))
    centers[[pk]] + sigma * (fwhm / 2.355)
}

# scipy.ndimage.gaussian_filter1d(x, sigma, mode = "reflect", truncate = 4)
.gaussian_filter1d <- function(x, sigma) {
    r <- as.integer(4 * sigma + 0.5)
    k <- stats::dnorm(seq(-r, r), sd = sigma)
    k <- k / sum(k)
    n <- length(x)
    padded <- c(rev(x[seq_len(r)]), x, rev(x[seq(n - r + 1L, n)]))
    as.numeric(stats::filter(padded, k, sides = 2L))[seq(r + 1L, r + n)]
}

# scipy.signal.find_peaks with a prominence: local maxima whose height above
# the higher of their two bases (the minima up to the nearest higher point
# on each side) is at least `prominence`
.find_peaks <- function(x, prominence) {
    n <- length(x)
    cand <- which(x > c(-Inf, x[-n]) & x >= c(x[-1L], -Inf) &
        seq_len(n) > 1L & seq_len(n) < n)
    keep <- vapply(cand, function(i) {
        h <- x[[i]]
        left <- x[seq_len(i - 1L)]
        higher_l <- which(left > h)
        lo_l <- min(left[seq(if (length(higher_l)) max(higher_l) + 1L else 1L,
            i - 1L)])
        right <- x[seq(i + 1L, n)]
        higher_r <- which(right > h)
        lo_r <- min(right[seq_len(if (length(higher_r)) min(higher_r) - 1L
            else length(right))])
        (h - max(lo_l, lo_r)) >= prominence
    }, logical(1L))
    cand[keep]
}

# scipy.signal.peak_widths at rel_height: the distance between the
# interpolated crossings of h - prominence * rel_height around the peak
.peak_width <- function(x, pk, rel_height = 0.5) {
    n <- length(x)
    h <- x[[pk]]
    left <- x[seq_len(pk - 1L)]
    higher_l <- which(left > h)
    li <- if (length(higher_l)) max(higher_l) + 1L else 1L
    lo_l <- min(left[seq(li, pk - 1L)])
    right <- x[seq(pk + 1L, n)]
    higher_r <- which(right > h)
    ri_end <- if (length(higher_r)) min(higher_r) - 1L else length(right)
    lo_r <- min(right[seq_len(ri_end)])
    eval_h <- h - (h - max(lo_l, lo_r)) * rel_height
    i <- pk
    while (i > li && x[[i - 1L]] > eval_h) i <- i - 1L
    left_ip <- if (i == 1L || x[[i - 1L]] > eval_h) {
        i
    } else {
        (i - 1L) + (eval_h - x[[i - 1L]]) / (x[[i]] - x[[i - 1L]])
    }
    j <- pk
    r_bound <- pk + ri_end
    while (j < r_bound && x[[j + 1L]] > eval_h) j <- j + 1L
    right_ip <- if (j == n || x[[j + 1L]] > eval_h) {
        j
    } else {
        j + (x[[j]] - eval_h) / (x[[j]] - x[[j + 1L]])
    }
    right_ip - left_ip
}

# Two-component Gaussian mixture with unequal variances by EM on a weighted
# histogram, started from the Otsu split; the threshold is where the lower
# component's posterior falls below 0.5, between the two means.
.hist_gmm <- function(value, count, max_iter = 500L, tol = 1e-8) {
    split <- .hist_2means(value, count, value)
    lo <- value <= split
    w <- count / sum(count)
    init <- function(i) {
        ww <- w[i]
        m <- sum(ww * value[i]) / sum(ww)
        list(p = sum(ww), m = m,
            s = sqrt(max(sum(ww * (value[i] - m)^2) / sum(ww), 1e-12)))
    }
    c1 <- init(lo)
    c2 <- init(!lo)
    ll_old <- -Inf
    for (it in seq_len(max_iter)) {
        d1 <- c1$p * stats::dnorm(value, c1$m, c1$s)
        d2 <- c2$p * stats::dnorm(value, c2$m, c2$s)
        tot <- pmax(d1 + d2, .Machine$double.xmin)
        ll <- sum(w * log(tot))
        r1 <- w * d1 / tot
        r2 <- w * d2 / tot
        upd <- function(r) {
            m <- sum(r * value) / sum(r)
            list(p = sum(r), m = m,
                s = sqrt(max(sum(r * (value - m)^2) / sum(r), 1e-12)))
        }
        c1 <- upd(r1)
        c2 <- upd(r2)
        if (abs(ll - ll_old) < tol) break
        ll_old <- ll
    }
    if (c1$m > c2$m) {
        tmp <- c1
        c1 <- c2
        c2 <- tmp
    }
    f <- function(x) {
        stats::dnorm(x, c1$m, c1$s, log = TRUE) + log(c1$p) -
            stats::dnorm(x, c2$m, c2$s, log = TRUE) - log(c2$p)
    }
    if (f(c2$m) > 0) return(c2$m) # the background dominates up to the top
    if (f(c1$m) < 0) return(c1$m)
    stats::uniroot(f, c(c1$m, c2$m), tol = 1e-10)$root
}

# Otsu: maximise the between-class sum of squares w0 w1 (m0 - m1)^2 over the
# split points. The first maximum wins, so a run of empty bins resolves to the
# lowest edge.
.hist_2means <- function(value, count, upper) {
    w0 <- cumsum(count)
    s0 <- cumsum(count * value)
    n <- length(value)
    W <- w0[n]
    S <- s0[n]
    w0 <- w0[-n]
    s0 <- s0[-n]
    w1 <- W - w0
    between <- w0 * w1 * (s0 / w0 - (S - s0) / w1)^2
    upper[which.max(between)]
}

# Values ranked from the top, ties at their average rank; on while the average
# rank is within `percentage_rank` percent. Returns the upper edge of the
# highest bin left off.
.hist_rank <- function(count, upper, percentage_rank) {
    n <- length(count)
    max_rank <- sum(count) / 100 * percentage_rank
    rc <- rev(count)
    avg_rank <- rev(c(0, cumsum(rc)[-n]) + (rc + 1) / 2)
    on <- which(avg_rank <= max_rank)
    if (!length(on)) return(Inf)
    first_on <- min(on)
    if (first_on == 1L) return(-Inf)
    upper[first_on - 1L]
}

# A binarizeThreshParam's threshold for a matrix: one value, one per row (by
# position, or by name), or a rule solved per row on the row's exact
# histogram, zeros included. `fixed` (named) overrides single rows.
.binarize_threshold <- function(x, param) {
    thr <- param$threshold %null% 0
    out <- if (is.character(thr)) {
        .binarize_rule(x, param)
    } else if (!is.null(names(thr)) && length(thr) > 1L) {
        miss <- setdiff(rownames(x), names(thr))
        if (length(miss)) {
            stop("[binarize] no threshold for: ", paste(miss, collapse = ", "),
                call. = FALSE)
        }
        as.numeric(thr[rownames(x)])
    } else {
        if (!length(thr) %in% c(1L, nrow(x))) {
            stop("[binarize] `threshold` must be one value or one per row (",
                nrow(x), ").", call. = FALSE)
        }
        rep_len(as.numeric(thr), nrow(x))
    }
    fixed <- param$fixed
    if (!is.null(fixed)) {
        unknown <- setdiff(names(fixed), rownames(x))
        if (length(unknown)) {
            stop("[binarize] `fixed` names features not in the data: ",
                paste(unknown, collapse = ", "), call. = FALSE)
        }
        out[match(names(fixed), rownames(x))] <- as.numeric(fixed)
    }
    names(out) <- rownames(x)
    out
}

# per-row value of a setting given as one value or named by row (an unnamed
# entry is the default for the rest)
.per_row_value <- function(v, rows, default) {
    nm <- names(v) %null% rep("", length(v))
    base <- if (any(!nzchar(nm))) v[!nzchar(nm)][[1L]] else default
    out <- rep(base, length(rows))
    hit <- match(rows, nm)
    out[!is.na(hit)] <- v[hit[!is.na(hit)]]
    out
}

# thresholds computed within each group of columns (`by`, an svkey of a
# per-cell grouping); returns the binarized matrix in the input's column
# order with a features x groups "thresholds" attribute
.binarize_by <- function(x, param, context) {
    if (is.null(context)) {
        stop("[binarize] `by` needs the giotto object as `context` ",
            "(processExpression() passes it).", call. = FALSE)
    }
    dt <- param$by@get(context)
    grp <- dt[[2L]][match(colnames(x), dt$cell_ID)]
    if (anyNA(grp)) {
        stop("[binarize] `by` has no group for some cells.", call. = FALSE)
    }
    p <- param
    p$by <- NULL
    groups <- unique(grp)
    parts <- lapply(groups, function(g) {
        processData(x[, grp == g, drop = FALSE], p)
    })
    thr <- do.call(cbind, lapply(parts, attr, "thresholds"))
    colnames(thr) <- as.character(groups)
    out <- do.call(cbind, parts)[, colnames(x), drop = FALSE]
    attr(out, "thresholds") <- thr
    out
}

.binarize_rule <- function(x, param) {
    thr <- param$threshold
    v <- n <- NULL  # NSE
    pr <- param$percentage_rank %null% 30
    N <- ncol(x)
    G <- nrow(x)
    # exact histogram of every row in one grouped pass: distinct nonzero
    # values with their counts, plus each row's zeros (stored or not)
    tx <- Matrix::t(methods::as(x, "CsparseMatrix"))
    h <- data.table::data.table(
        g = rep.int(seq_len(G), diff(tx@p)), v = tx@x
    )[v != 0, list(n = as.numeric(.N)), keyby = c("g", "v")]
    zeros <- rep(as.numeric(N), G)
    nnz <- h[, list(s = sum(n)), keyby = "g"]
    zeros[nnz$g] <- N - nnz$s
    h <- data.table::rbindlist(list(h,
        data.table::data.table(g = seq_len(G), v = 0, n = zeros)))
    data.table::setorderv(h, c("g", "v"))
    rule <- thr
    sig <- .per_row_value(param$sigma %null% 6, rownames(x) %null%
        character(G), default = 6)
    res <- h[, list(t = histThreshold(v, n, method = rule,
        percentage_rank = pr, sigma = sig[.BY$g])), by = "g"]
    out <- rep(Inf, G)
    out[res$g] <- res$t
    out
}

# detect image bitdepth
# x should be a SpatRaster if vals are still needed
.bitdepth <- function(x, vals = NULL, return_max = FALSE) {
    checkmate::assert_numeric(vals, null.ok = TRUE)
    if (is.null(vals)) {
        vals <- terra::spatSample(x, 
            method = "regular", size = 5e5, na.rm = TRUE, as.df = TRUE
        )[[1]]
    }
    res <- ceiling(log(max(vals), base = 2L)) # power of 2 needed to represent
    # value(s)
    res <- 2^ceiling(log(res, base = 2L)) # actual bitdepth
    
    if (isTRUE(return_max)) {
        res <- 2^res - 1
    }
    res
}

.csum_nodrop.Matrix <- function(x) {
    x |>
        Matrix::colSums() |>
        matrix(nrow = 1L) |>
        methods::as("Matrix")
}
.rsum_nodrop.Matrix <- function(x) {
    x |>
        Matrix::rowSums() |>
        matrix(ncol = 1L) |>
        methods::as("Matrix")
}
.csum_nodrop.HDF5Matrix <- function(x) {
    x |>
        MatrixGenerics::colSums2() |>
        matrix(nrow = 1L) |>
        methods::as("HDF5Matrix")
}
.rsum_nodrop.HDF5Matrix <- function(x) {
    x |>
        MatrixGenerics::rowSums2() |>
        matrix(ncol = 1L) |>
        methods::as("HDF5Matrix")
}
