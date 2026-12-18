test_that("TCGATargetDataPrefiltering", {
  YTrg_mRNA <- TCGATargetDataPrefiltering(
    view = "mRNA",
    brcds_SS = Trg$brcds_SS,
    SS = 1,
    YTrg_list,
    Lrn_Fctrzn
  )
  expect_equal(class(YTrg_mRNA),
               class(SummarizedExperiment::SummarizedExperiment()))
  expect_equal(dim(YTrg_mRNA), dim(YTrg_list$mRNA))
  expect_equal(colnames(YTrg_mRNA), colnames(YTrg_list$mRNA))
  expect_in(rownames(YTrg_mRNA), rownames(YTrg_list$mRNA))
  YTrg_miRNA <- TCGATargetDataPrefiltering(
    view = "miRNA",
    brcds_SS = Trg$brcds_SS,
    SS = 1,
    YTrg_list,
    Lrn_Fctrzn
  )
  expect_equal(class(YTrg_miRNA),
               class(SummarizedExperiment::SummarizedExperiment()))
  expect_equal(dim(YTrg_miRNA)[[1]], sum(matrixStats::rowVars(SummarizedExperiment::assay(YTrg_list$miRNA)) >
                                           0))
  expect_equal(colnames(YTrg_miRNA), colnames(YTrg_list$miRNA))
  expect_in(rownames(YTrg_miRNA), rownames(YTrg_list$miRNA))
  YTrg_DNAme <- TCGATargetDataPrefiltering(
    view = "DNAme",
    brcds_SS = Trg$brcds_SS,
    SS = 1,
    YTrg_list,
    Lrn_Fctrzn
  )
  expect_equal(class(YTrg_DNAme),
               class(SummarizedExperiment::SummarizedExperiment()))
  expect_equal(dim(YTrg_DNAme), dim(YTrg_list$DNAme))
  expect_equal(colnames(YTrg_DNAme), colnames(YTrg_list$DNAme))
  expect_in(rownames(YTrg_DNAme), rownames(YTrg_list$DNAme))
  YTrg_SNV <- TCGATargetDataPrefiltering(
    view = "SNV",
    brcds_SS = Trg$brcds_SS,
    SS = 1,
    YTrg_list,
    Lrn_Fctrzn
  )
  expect_equal(class(YTrg_SNV), class(matrix()))
  expect_equal(dim(YTrg_SNV)[[1]], sum(matrixStats::rowVars(YTrg_list$SNV) > 0))
  expect_equal(colnames(YTrg_SNV), colnames(YTrg_list$SNV))
  expect_in(rownames(YTrg_SNV), rownames(YTrg_list$SNV))
  expect_equal(colnames(YTrg_mRNA), colnames(YTrg_miRNA))
  expect_equal(colnames(YTrg_mRNA), colnames(YTrg_DNAme))
  expect_equal(colnames(YTrg_mRNA), colnames(YTrg_SNV))
})

test_that("TCGATargetDataPreparation", {
  Trg_exp <- TCGATargetDataPreparation(
    views,
    YTrg_list,
    Trg$brcds_SS,
    SS = 1,
    Lrn_Fctrzn,
    smpls,
    normalization = FALSE,
    transformation = FALSE,
    Lrn_meta
  )
  expect_equal(names(Trg_exp), names(views))
  expect_equal(Trg_exp, YTrg_prep)
})

test_that("mRNA_addVersion", {
  expdat_mRNA_wov_up <- mRNA_addVersion(expdat = df, Lrndat)
  expect_in(rownames(expdat_mRNA_wov_up), rownames(Lrndat))
})

test_that("GeoMeanFun", {
  x <- SummarizedExperiment::assay(YTrg_list$mRNA)[41, ]
  GeoMean <- GeoMeanFun(x)
  expect_equal(length(GeoMean), 1)
  expect_equal(GeoMean, exp(sum(log(x[x > 0])) / length(x)))
})

test_that("GeoMeans_Lrn_init", {
  GeoMeans <- GeoMeans_Lrn_init("mRNA", Lrn_meta, rownames(YTrg_prep$mRNA))
  expect_equal(length(GeoMeans), length(rownames(YTrg_prep$mRNA)))
  expect_in(GeoMeans, Lrn_meta$GeoMeans_mRNA)
  GeoMeans <- GeoMeans_Lrn_init("miRNA", Lrn_meta, rownames(YTrg_prep$miRNA))
  expect_equal(length(GeoMeans), length(rownames(YTrg_prep$miRNA)))
  expect_in(GeoMeans, Lrn_meta$GeoMeans_miRNA)
  GeoMeans <- GeoMeans_Lrn_init("DNAme", Lrn_meta, rownames(YTrg_prep$DNAme))
  expect_equal(GeoMeans, numeric())
  GeoMeans <- GeoMeans_Lrn_init("SNV", Lrn_meta, rownames(YTrg_prep$SNV))
  expect_equal(GeoMeans, numeric())
})


test_that("countsTransformation", {
  mat <- SummarizedExperiment::assay(YTrg_list$mRNA)
  expdat_trans <- countsTransformation(mat, 50)
  expect_equal(nrow(expdat_trans), 50)
  expect_equal(names(expdat_trans), names(mat))
  expect_in(rownames(expdat_trans), rownames(mat))
})

test_that("countsNormalization_newGeoMeans", {
  expdat <- apply(YTrg_prep$mRNA, MARGIN = 2, round)
  expdat <- SummarizedExperiment::SummarizedExperiment(assays = expdat)
  expdat_norm <- countsNormalization(expdat, GeoMeans = "newGeoMeans")
  expect_equal(length(expdat_norm), 2)
  expect_equal(dim(expdat_norm$counts), dim(expdat))
  expect_equal(rownames(expdat_norm$counts), rownames(expdat))
  expect_equal(colnames(expdat_norm$counts), colnames(expdat))
})

test_that("countsNormalization_num", {
  expdat <- apply(YTrg_prep$mRNA, MARGIN = 2, round)
  expdat <- SummarizedExperiment::SummarizedExperiment(assays = expdat)
  GeoMeans <- GeoMeans_Lrn_init("mRNA", Lrn_meta, rownames(expdat))
  expdat_norm <- countsNormalization(expdat, GeoMeans = GeoMeans)
  expect_equal(length(expdat_norm), 1)
  expect_equal(dim(expdat_norm$counts), dim(expdat))
  expect_equal(rownames(expdat_norm$counts), rownames(expdat))
  expect_equal(colnames(expdat_norm$counts), colnames(expdat))
})

test_that("TargetDataPrefiltering", {
  ## SE object into matrix
  YTrg_list$mRNA <- SummarizedExperiment::assay(YTrg_list$mRNA)
  YTrg_list$miRNA <- SummarizedExperiment::assay(YTrg_list$miRNA)
  YTrg_list$DNAme <- SummarizedExperiment::assay(YTrg_list$DNAme)
  ## Change names of some rows - expected removed
  rownames(YTrg_list$mRNA)[c(2, 10)] <- "newNames"
  rownames(YTrg_list$DNAme)[c(2, 28, 30)] <- "newNames"
  ##
  YTrg <- lapply(views, TargetDataPrefiltering, YTrg_list, Lrn_Fctrzn, smpls)
  expect_equal(names(YTrg), names(YTrg_list))
  expect_equal(nrow(YTrg$mRNA), nrow(YTrg_list$mRNA) - 2)
  expect_equal(nrow(YTrg$miRNA), sum(matrixStats::rowVars(YTrg_list$miRNA) > 0))
  expect_equal(nrow(YTrg$DNAme), nrow(YTrg_list$DNAme) - 3)
  expect_equal(nrow(YTrg$SNV), sum(matrixStats::rowVars(YTrg_list$SNV) > 0))
  expect_equal(colnames(YTrg$mRNA), smpls)
  expect_equal(colnames(YTrg$miRNA), smpls)
  expect_equal(colnames(YTrg$DNAme), smpls)
  expect_equal(colnames(YTrg$SNV), smpls)
  expect_in(rownames(YTrg$mRNA), Lrn_Fctrzn@features_metadata[Lrn_Fctrzn@features_metadata$view == "mRNA", 1])
  expect_in(rownames(YTrg$miRNA), Lrn_Fctrzn@features_metadata[Lrn_Fctrzn@features_metadata$view == "miRNA", 1])
  expect_in(rownames(YTrg$DNAme), Lrn_Fctrzn@features_metadata[Lrn_Fctrzn@features_metadata$view == "DNAme", 1])
  expect_in(rownames(YTrg$SNV), Lrn_Fctrzn@features_metadata[Lrn_Fctrzn@features_metadata$view == "SNV", 1])
})

test_that("preprocessCountsData_SIMPLE", {
  ## NO TRANSFORMATION NO NORMALIZATION
  YTrg <- lapply(
    views,
    preprocessCountsData,
    YTrg_prep,
    normalization = FALSE,
    Lrn_meta,
    transformation = FALSE
  )
  expect_equal(names(YTrg), names(YTrg_prep))
  expect_equal(YTrg$mRNA, YTrg_prep$mRNA)
  expect_equal(YTrg$miRNA, YTrg_prep$miRNA)
  expect_equal(YTrg$DNAme, YTrg_prep$DNAme)
  expect_equal(YTrg$SNV, YTrg_prep$SNV)
})

test_that("preprocessCountsData_TRANS", {
  ## TRANSFORMATION NO NORMALIZATION
  YTrg <- lapply(
    views,
    preprocessCountsData,
    YTrg_prep,
    normalization = FALSE,
    Lrn_meta,
    transformation = TRUE
  )
  expect_equal(names(YTrg), names(YTrg_prep))
  expect_equal(names(YTrg$mRNA), names(YTrg_prep$mRNA))
  expect_equal(rownames(YTrg$mRNA), rownames(YTrg_prep$mRNA))
  expect_equal(names(YTrg$miRNA), names(YTrg_prep$miRNA))
  expect_equal(rownames(YTrg$miRNA), rownames(YTrg_prep$miRNA))
  expect_equal(names(YTrg$DNAme), names(YTrg_prep$DNAme))
  expect_equal(rownames(YTrg$DNAme), rownames(YTrg_prep$DNAme))
  expect_equal(YTrg$DNAme, YTrg_prep$DNAme)
  expect_equal(names(YTrg$SNV), names(YTrg_prep$SNV))
  expect_equal(rownames(YTrg$SNV), rownames(YTrg_prep$SNV))
  expect_equal(YTrg$SNV, YTrg_prep$SNV)
})

test_that("preprocessCountsData_NORM_LRN", {
  ## NO TRANSFORMATION NORMALIZATION WITH LRN DATASET
  YTrg <- YTrg_prep
  YTrg$mRNA <- apply(YTrg$mRNA, MARGIN = 2, round)
  YTrg$DNA <- apply(YTrg$DNA, MARGIN = 2, round)
  expdat_norm <- preprocessCountsData(
    view = "mRNA",
    YTrg,
    normalization = "LrnGeoMeans",
    Lrn_meta,
    transformation = FALSE
  )
  expect_equal(dim(expdat_norm), dim(YTrg$mRNA))
  expect_equal(rownames(expdat_norm), rownames(YTrg$mRNA))
  expect_equal(colnames(expdat_norm), colnames(YTrg$mRNA))
  expdat_norm <- preprocessCountsData(
    view = "DNAme",
    YTrg,
    normalization = "LrnGeoMeans",
    Lrn_meta,
    transformation = FALSE
  )
  expect_equal(expdat_norm, YTrg$DNAme)
})

test_that("preprocessCountsData_NORM_TRG", {
  ## NO TRANSFORMATION NORMALIZATION WITH TRG DATASET
  YTrg <- YTrg_prep
  YTrg$mRNA <- apply(YTrg$mRNA, MARGIN = 2, round)
  YTrg$DNA <- apply(YTrg$DNA, MARGIN = 2, round)
  expdat_norm <- preprocessCountsData(
    view = "mRNA",
    YTrg,
    normalization = "newGeoMeans",
    Lrn_meta,
    transformation = FALSE
  )
  expect_equal(dim(expdat_norm), dim(YTrg$mRNA))
  expect_equal(rownames(expdat_norm), rownames(YTrg$mRNA))
  expect_equal(colnames(expdat_norm), colnames(YTrg$mRNA))
  expdat_norm <- preprocessCountsData(
    view = "DNAme",
    YTrg,
    normalization = "newGeoMeans",
    Lrn_meta,
    transformation = FALSE
  )
  expect_equal(expdat_norm, YTrg$DNAme)
})

test_that("TargetDataPreparation", {
  expdat_prep <- TargetDataPreparation(
    views,
    YTrg_prep,
    Lrn_Fctrzn,
    smpls,
    Lrn_meta,
    normalization = FALSE,
    transformation = FALSE
  )
  expect_equal(names(expdat_prep), names(views))
  expect_equal(expdat_prep, YTrg_prep)
})


test_that("initTransferLearningParamaters", {
  ## Inputs
  likelihoods <- c("mRNA" = "gaussian", "miRNA" = "gaussian",
                   "DNAme" = "poisson", "SNV" = "bernoulli")

  ## Run function
  TL_param_actual <- initTransferLearningParamaters(YTrg = YTrg_prep,
                                                    views = views,
                                                    Lrn_init = Lrn_init,
                                                    likelihoods = likelihoods)

  ## Check names of the list
  expected_names <- c("YTrg",
                      "views",
                      "likelihoods",
                      "Fctrzn_Lrn_W0",
                      "Fctrzn_Lrn_W",
                      "Fctrzn_Lrn_WSq",
                      "Fctrzn_Lrn_Z",
                      "Tau",
                      "TauLn" )
  expect_equal(names(TL_param_actual), expected_names)

  ## Check each object of the list
  expect_equal(TL_param_actual$YTrg, YTrg)
  expect_equal(TL_param_actual$views, views)
  expect_equal(TL_param_actual$likelihoods, likelihoods)
  expect_equal(TL_param_actual$Fctrzn_Lrn_W0, Fctrzn_Lrn_W0)
  expect_equal(TL_param_actual$Fctrzn_Lrn_W, Fctrzn_Lrn_W)
  expect_equal(TL_param_actual$Fctrzn_Lrn_WSq, Fctrzn_Lrn_WSq)
  expect_equal(TL_param_actual$Tau, TL_param$Tau)
  expect_equal(TL_param_actual$TauLn$mRNA, TL_param$TauLn$mRNA)
  expect_equal(TL_param_actual$TauLn$miRNA, TL_param$TauLn$miRNA)
  expect_equal(TL_param_actual$TauLn$DNAme, t(numeric()))
  expect_equal(TL_param_actual$TauLn$SNV, t(numeric()))

})

test_that("Tau_init", {
  ## Run function
  Tau <- Tau_init(views, Lrn_Fctrzn, Expectations)

  ## Check dimensions of matrices
  dim_exp <- MOFA2::get_dimensions(Lrn_Fctrzn)$D
  expect_equal(nrow(Tau$mRNA$group0), dim_exp["mRNA"][[1]])
  expect_equal(nrow(Tau$miRNA$group0), dim_exp["miRNA"][[1]])
  expect_equal(nrow(Tau$DNAme$group0), dim_exp["DNAme"][[1]])
  expect_equal(nrow(Tau$SNV$group0), dim_exp["SNV"][[1]])

  ## Check values
  Tau_exp <- Expectations$Tau
  expect_equal(as.vector(Tau$mRNA$group0), as.vector(Tau_exp$mRNA$group0))
  expect_equal(as.vector(Tau$miRNA$group0), as.vector(Tau_exp$miRNA$group0))
  expect_equal(as.vector(Tau$DNAme$group0), as.vector(Tau_exp$DNAme$group0))
  expect_equal(as.vector(Tau$SNV$group0), as.vector(Tau_exp$SNV$group0))

  ## Check features names
  features_exp <- MOFA2::features_names(Lrn_Fctrzn)
  expect_equal(rownames(Tau$mRNA$group0), features_exp$mRNA)
  expect_equal(rownames(Tau$miRNA$group0), features_exp$miRNA)
  expect_equal(rownames(Tau$DNAme$group0), features_exp$DNAme)
  expect_equal(rownames(Tau$SNV$group0), features_exp$SNV)
})


test_that("TauLn_calculation_TRUE", {
  ## LrnSimple = TRUE / DON'T USE calculated expectations
  ## Inputs
  Tau <- Tau_init(views, Lrn_Fctrzn, Expectations)

  ## Run function
  TauLn <- lapply(views, TauLn_calculation, likelihoods, Lrn_Fctrzn, Tau, Expectations, LrnSimple = TRUE)

  ## Check dimensions
  dim_exp <- MOFA2::get_dimensions(Lrn_Fctrzn)$D
  expect_equal(length(TauLn$mRNA), dim_exp["mRNA"][[1]])
  expect_equal(length(TauLn$miRNA), dim_exp["miRNA"][[1]])

  ## Check values
  TauLn_exp <- Lrn_init$TauLn
  expect_equal(TauLn$mRNA, TauLn_exp$mRNA)
  expect_equal(TauLn$miRNA, TauLn_exp$miRNA)
  expect_equal(TauLn$DNAme, numeric())
  expect_equal(TauLn$SNV, numeric())
})

test_that("TauLn_calculation_FALSE", {
  ## LrnSimple = FALSE / USE calculated expectations
  ## Inputs
  Tau <- Tau_init(views, Lrn_Fctrzn, Expectations)

  ## Run function
  TauLn <- lapply(views, TauLn_calculation, likelihoods, Lrn_Fctrzn, Tau, Expectations, LrnSimple = FALSE)

  ## Check dimensions
  expect_equal(length(TauLn$mRNA), length(Expectations$TauLn$mRNA))
  expect_equal(length(TauLn$miRNA), length(Expectations$TauLn$miRNA))
  expect_equal(length(TauLn$DNAme), length(Expectations$TauLn$DNAme))

  ## Check values
  TauLn_exp <- Expectations$TauLn
  expect_equal(as.vector(TauLn$mRNA), as.vector(TauLn_exp$mRNA))
  expect_equal(as.vector(TauLn$miRNA), as.vector(TauLn_exp$miRNA))
  expect_equal(TauLn$DNAme, numeric())
  expect_equal(TauLn$SNV, numeric())

  ## Check features names
  features_exp <- MOFA2::features_names(Lrn_Fctrzn)
  expect_equal(names(TauLn$mRNA), features_exp$mRNA)
  expect_equal(names(TauLn$miRNA), features_exp$miRNA)
})


test_that("WSq_calculation_TRUE", {
  ## LrnSimple = TRUE / DON'T USE calculated expectations
  ## Run function
  WSq <- lapply(views, WSq_calculation, Lrn_Fctrzn, LrnSimple = TRUE)

  ## Check dimensions
  W_exp <- MOFA2::get_expectations(Lrn_Fctrzn, "W")
  expect_equal(dim(WSq$mRNA), dim(W_exp$mRNA))
  expect_equal(dim(WSq$miRNA), dim(W_exp$miRNA))
  expect_equal(dim(WSq$DNAme), dim(W_exp$DNAme))
  expect_equal(dim(WSq$SNV), dim(W_exp$SNV))

  ## Check values
  expect_equal(WSq$mRNA, W_exp[["mRNA"]]^2)
  expect_equal(WSq$miRNA, W_exp[["miRNA"]]^2)
  expect_equal(WSq$DNAme, W_exp[["DNAme"]]^2)
  expect_equal(WSq$SNV, W_exp[["SNV"]]^2)
})


test_that("WSq_calculation_FALSE", {
  ## LrnSimple = FALSE / USE calculated expectations
  ## Run function
  WSq <- lapply(views, WSq_calculation, Lrn_Fctrzn, Expectations, LrnSimple = FALSE)

  ## Check dimensions
  WSq_exp <- Expectations$WSq
  expect_equal(dim(WSq$mRNA), dim(WSq_exp$mRNA))
  expect_equal(dim(WSq$miRNA), dim(WSq_exp$miRNA))
  expect_equal(dim(WSq$DNAme), dim(WSq_exp$DNAme))
  expect_equal(dim(WSq$SNV), dim(WSq_exp$SNV))

  ## Check values
  expect_equal(as.vector(WSq$mRNA), unlist(WSq_exp$mRNA, use.names = FALSE))
  expect_equal(as.vector(WSq$miRNA), unlist(WSq_exp$miRNA, use.names = FALSE))
  expect_equal(as.vector(WSq$DNAme), unlist(WSq_exp$DNAme, use.names = FALSE))
  expect_equal(as.vector(WSq$SNV), unlist(WSq_exp$SNV, use.names = FALSE))
})


test_that("W0_calculation_TRUE", {
  ## CenterTrg = TRUE / Calculated from W matrices
  ## Run function
  W0 <- lapply(views, W0_calculation, CenterTrg = TRUE, Lrn_Fctrzn, EstInts = NULL)

  ## Check dimensions
  dim_exp <- MOFA2::get_dimensions(Lrn_Fctrzn)$D
  expect_equal(length(W0$mRNA), dim_exp[["mRNA"]])
  expect_equal(length(W0$miRNA), dim_exp[["miRNA"]])
  expect_equal(length(W0$DNAme), dim_exp[["DNAme"]])
  expect_equal(length(W0$SNV), dim_exp[["SNV"]])

  ## Check values
  expect_equal(sum(W0$mRNA), 0)
  expect_equal(sum(W0$miRNA), 0)
  expect_equal(sum(W0$DNAme), 0)
  expect_equal(sum(W0$SNV), 0)
})


test_that("W0_calculation_FALSE", {
  ## CenterTrg = FALSE / Calculated from Estimated intercepts
  ## Run function
  W0 <- lapply(views, W0_calculation, CenterTrg = FALSE, Lrn_Fctrzn, EstInts = EstInts)

  ## Check values
  W0_exp <- EstInts$Intercepts
  expect_equal(W0$mRNA, W0_exp$mRNA)
  expect_equal(W0$miRNA, W0_exp$miRNA)
  expect_equal(W0$DNAme, W0_exp$DNAme)
  expect_equal(W0$SNV, W0_exp$SNV)
})


test_that("intercepts_calculation", {
  ## Inputs
  tmp <- withr::local_tempdir()
  expdat_meta <- Lrn$Lrn_meta
  seed <- expdat_meta$Seed
  D <- MOFA2::get_dimensions(Lrn$Fctrzn)$D

  ## Create input files in tempdir()
  n_smpls <- MOFA2::get_dimensions(Lrn$Fctrzn)$N[[1]]

  n_ftrs_mRNA <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["mRNA"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs_mRNA, mean = 5)), nrow = n_ftrs_mRNA, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "mRNA.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs_miRNA <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["miRNA"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs_miRNA, mean = 5)), nrow = n_ftrs_miRNA, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "miRNA.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs_DNAme <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["DNAme"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs_DNAme, mean = 5)), nrow = n_ftrs_DNAme, ncol = n_smpls)
  data <- round(2^data + 10)
  write.table(data, file = file.path(tmp, "DNAme.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs_SNV <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["SNV"][[1]]
  data <- matrix(rbinom(n_ftrs_SNV * n_smpls, size = 1, prob = 0.2), nrow = n_ftrs_SNV, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "SNV.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  ## Run function
  EstInts <- intercepts_calculation(expdat_meta = expdat_meta,
                                    Fctrzn = Lrn$Fctrzn,
                                    ExpDataDir = tmp,
                                    Seed = seed,
                                    verbose = FALSE)

  ## Check if it's a list
  expect_type(EstInts, "list")

  ## Expected slots
  names_exp <- c("Seed", "InterceptsNaive", "Intercepts",
                 "InterceptsMethod", "fit_start_time", "fit_end_time")
  expect_named(EstInts, names_exp, ignore.order = TRUE)

  ## Seed is stored correctly
  expect_equal(EstInts$Seed, seed)

  ## Gaussian distribution
  ## Intercepts = InterceptsNaive
  expect_equal(EstInts$Intercepts$mRNA, EstInts$InterceptsNaive$mRNA)
  expect_equal(EstInts$Intercepts$miRNA, EstInts$InterceptsNaive$miRNA)
  ## All methods are "Naive"
  expect_true(all(EstInts$InterceptsMethod$mRNA == "Naive"))
  expect_true(all(EstInts$InterceptsMethod$miRNA == "Naive"))
  ## one value per feature
  expect_length(EstInts$Intercepts$mRNA, n_ftrs_mRNA)
  expect_length(EstInts$Intercepts$miRNA, n_ftrs_miRNA)
  expect_length(EstInts$InterceptsMethod$mRNA, n_ftrs_mRNA)
  expect_length(EstInts$InterceptsMethod$miRNA, n_ftrs_miRNA)
  ## Check feature names
  expect_equal(names(EstInts$Intercepts$mRNA), Lrn$Lrn_meta$ftrs_mRNA)
  expect_equal(names(EstInts$Intercepts$miRNA), Lrn$Lrn_meta$ftrs_miRNA)

  ## Poisson distribution
  expect_true(all(EstInts$InterceptsMethod$DNAme %in% c("Naive", "MLE")))
  ## one value per feature
  expect_length(EstInts$Intercepts$DNAme, n_ftrs_DNAme)
  expect_length(EstInts$InterceptsMethod$DNAme, n_ftrs_DNAme)
  expect_length(EstInts$InterceptsNaive$DNAme, n_ftrs_DNAme)
  ## Check feature names
  expect_equal(names(EstInts$Intercepts$DNAme), Lrn$Lrn_meta$ftrs_DNAme)


  ## Bernoulli distribution
  ## Methods are "Naive" or "MLE"
  expect_true(all(EstInts$InterceptsMethod$SNV %in% c("Naive", "MLE")))
  ## one value per feature
  expect_length(EstInts$Intercepts$SNV, n_ftrs_SNV)
  expect_length(EstInts$InterceptsMethod$SNV, n_ftrs_SNV)
  expect_length(EstInts$InterceptsNaive$SNV, n_ftrs_SNV)
  ## Check feature names
  expect_equal(names(EstInts$Intercepts$SNV), Lrn$Lrn_meta$ftrs_SNV)

  ## Numeric values
  expect_true(is.numeric(EstInts$Intercepts$mRNA))
  expect_true(is.numeric(EstInts$Intercepts$miRNA))
  expect_true(is.numeric(EstInts$Intercepts$DNAme))
  expect_true(is.numeric(EstInts$Intercepts$SNV))

  ## No file written when FctrznDir = NULL
  expect_false(file.exists(file.path(tmp, "EstimatedIntercepts.rds")))
})


test_that("intercepts_calculation_output", {
  ## Inputs
  tmp <- withr::local_tempdir()
  expdat_meta <- Lrn$Lrn_meta
  seed <- expdat_meta$Seed

  ## Create input files in tempdir()
  n_smpls <- MOFA2::get_dimensions(Lrn$Fctrzn)$N[[1]]

  n_ftrs <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["mRNA"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs, mean = 5)), nrow = n_ftrs, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "mRNA.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["miRNA"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs, mean = 5)), nrow = n_ftrs, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "miRNA.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["DNAme"][[1]]
  data <- matrix(abs(rnorm(n_smpls * n_ftrs, mean = 5)), nrow = n_ftrs, ncol = n_smpls)
  data <- round(2^data + 10)
  write.table(data, file = file.path(tmp, "DNAme.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  n_ftrs <- MOFA2::get_dimensions(Lrn$Fctrzn)$D["SNV"][[1]]
  data <- matrix(rbinom(n_ftrs * n_smpls, size = 1, prob = 0.2), nrow = n_ftrs, ncol = n_smpls)
  write.table(data, file = file.path(tmp, "SNV.csv"),
              sep = ",", row.names = FALSE, col.names = FALSE)

  ## Run function
  EstInts_exp <- intercepts_calculation(expdat_meta = expdat_meta,
                                    Fctrzn = Lrn$Fctrzn,
                                    FctrznDir = tmp,
                                    ExpDataDir = tmp,
                                    Seed = seed,
                                    verbose = FALSE)

  ## File must exist
  EstInts_path <- file.path(tmp, "EstimatedIntercepts.rds")
  expect_true(file.exists(EstInts_path))

  ## File content must match the returned object
  EstInts_actual <- readRDS(EstInts_path)
  expect_equal(EstInts_actual$Intercepts, EstInts_exp$Intercepts)

})

test_that("readExpectationFiles_LrnSimpleTRUE", {
  ## Inputs
  tmp <- withr::local_tempdir()
  n_smpls <- MOFA2::get_dimensions(Lrn$Fctrzn)$N[[1]]
  n_ftrs <- lapply(views, function(view){MOFA2::get_dimensions(Lrn$Fctrzn)$D[view][[1]]})
  n_factors <- MOFA2::get_dimensions(Lrn$Fctrzn)$K[[1]]

  ## Create Model.hdf5 temporary file
  hdf5_path <- file.path(tmp, "Model.hdf5")
  rhdf5::h5createFile(hdf5_path)
  rhdf5::h5createGroup(hdf5_path, "expectations")
  Tau_mat <- lapply(views, function(view){
    tau_mat <- list()
    tau_mat$group0 <- matrix(abs(rnorm(n_ftrs[[view]] * n_smpls, mean = 1)), nrow = n_ftrs[[view]], ncol = n_smpls)
    return(tau_mat)
  })
  rhdf5::h5write(obj  = Tau_mat, file = hdf5_path, name = "expectations/Tau/")

  ## Run function
  Fctrzn_expectations <- readExpectationFiles(Fctrzn = Lrn$Fctrzn,
                                              Lrn_dir = tmp,
                                              InputModel = hdf5_path,
                                              LrnSimple = TRUE)

  ## Check structure of the list
  expect_type(Fctrzn_expectations, "list")
  expect_named(Fctrzn_expectations, c("Tau"), ignore.order = FALSE)

  ## Check Tau list + dimensions
  expect_type(Fctrzn_expectations$Tau, "list")
  expect_setequal(names(Fctrzn_expectations$Tau), views)
  invisible(lapply(views, function(view){
    expect_equal(nrow(Fctrzn_expectations$Tau[[view]]$group0), n_ftrs[[view]])
    expect_equal(ncol(Fctrzn_expectations$Tau[[view]]$group0), n_smpls)
  }))

  ##
  rhdf5::h5closeAll()
})


test_that("readExpectationFiles_LrnSimpleFALSE", {
  ## Inputs
  tmp <- withr::local_tempdir()
  n_smpls <- MOFA2::get_dimensions(Lrn$Fctrzn)$N[[1]]
  n_ftrs <- lapply(views, function(view){MOFA2::get_dimensions(Lrn$Fctrzn)$D[view][[1]]})
  n_factors <- MOFA2::get_dimensions(Lrn$Fctrzn)$K[[1]]

  ## Create Model.hdf5 temporary file
  hdf5_path <- file.path(tmp, "Model.hdf5")
  rhdf5::h5createFile(hdf5_path)
  rhdf5::h5createGroup(hdf5_path, "expectations")
  Tau_mat <- lapply(views, function(view){
    tau_mat <- list()
    tau_mat$group0 <- matrix(abs(rnorm(n_ftrs[[view]] * n_smpls, mean = 1)), nrow = n_ftrs[[view]], ncol = n_smpls)
    return(tau_mat)
  })
  rhdf5::h5write(obj  = Tau_mat, file = hdf5_path, name = "expectations/Tau/")

  ## Create CSV file for TauLn and WSq for each view
  invisible(lapply(views, function(view){
    ## TauLn - vector with only one value per features
    tauln_vec <- rnorm(n_ftrs[[view]])
    write.table(data.frame(tauln_vec), file = file.path(tmp, paste0("TauLn_", view, ".csv")), row.names = FALSE, quote = FALSE, sep = ",", col.names = FALSE)
    ## WSq - matrix features x factors
    wsq_mat <- matrix(abs(rnorm(n_ftrs[[view]] * n_factors)), nrow = n_ftrs[[view]], ncol = n_factors)
    write.table(as.data.frame(wsq_mat), file = file.path(tmp, paste0("WSq_", view, ".csv")), row.names = FALSE, quote = FALSE, sep = ",", col.names = FALSE)
  }))

  ## Run function
  Fctrzn_expectations <- readExpectationFiles(Fctrzn = Lrn$Fctrzn,
                                              Lrn_dir = tmp,
                                              InputModel = hdf5_path,
                                              LrnSimple = FALSE)

  ## Check structure of the list
  expect_type(Fctrzn_expectations, "list")
  expect_named(Fctrzn_expectations, c("Tau", "TauLn", "WSq"), ignore.order = FALSE)

  ## Check Tau list + dimensions
  expect_type(Fctrzn_expectations$Tau, "list")
  expect_setequal(names(Fctrzn_expectations$Tau), views)
  invisible(lapply(views, function(view){
    expect_equal(nrow(Fctrzn_expectations$Tau[[view]]$group0), n_ftrs[[view]])
    expect_equal(ncol(Fctrzn_expectations$Tau[[view]]$group0), n_smpls)
  }))

  ## Check TauLn list + dimensions
  expect_type(Fctrzn_expectations$TauLn, "list")
  expect_setequal(names(Fctrzn_expectations$TauLn), views)
  expect_equal(length(Fctrzn_expectations$TauLn$mRNA), n_ftrs$mRNA)
  expect_equal(length(Fctrzn_expectations$TauLn$miRNA), n_ftrs$miRNA)
  expect_equal(length(Fctrzn_expectations$TauLn$SNV), n_ftrs$SNV)
  expect_equal(Fctrzn_expectations$TauLn$DNAme, numeric())

  ## Check WSq list + dimensions
  expect_type(Fctrzn_expectations$WSq, "list")
  expect_setequal(names(Fctrzn_expectations$WSq), views)
  invisible(lapply(views, function(view){
    expect_equal(nrow(Fctrzn_expectations$WSq[[view]]), n_ftrs[[view]])
    expect_equal(ncol(Fctrzn_expectations$WSq[[view]]), n_factors)
  }))

  ##
  rhdf5::h5closeAll()
})

