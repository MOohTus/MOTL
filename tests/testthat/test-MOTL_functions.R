test_that("Zeta_calculation", {
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "bernoulli")
  E_ZE_W <- list(
    "mRNA" = E_ZE_W_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_Z_SqE_W_Sq <- list(
    "mRNA" = E_Z_SqE_W_Sq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_ZSqE_WSq <- list(
    "mRNA" = E_ZSqE_WSq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMuSq,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_WSq
    )
  )
  E_ZWSq <- list("mRNA" = E_ZWSq_update(view = "mRNA",
                                        E_ZE_W,
                                        TL_param$ZMuSq,
                                        E_Z_SqE_W_Sq,
                                        E_ZSqE_WSq))
  E_ZWSq$miRNA <- E_ZWSq$mRNA
  E_ZE_W$miRNA <- E_ZE_W$mRNA
  zeta <- Zeta_calculation(view = "mRNA", likelihoods, E_ZWSq, E_ZE_W)
  expect_equal(zeta, E_ZE_W$mRNA)
  zeta <- Zeta_calculation(view = "miRNA", likelihoods, E_ZWSq, E_ZE_W)
  expect_equal(zeta, sqrt(E_ZWSq$miRNA))
})

test_that("Tau_calculation", {
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "bernoulli")
  E_ZE_W <- list(
    "mRNA" = E_ZE_W_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_Z_SqE_W_Sq <- list(
    "mRNA" = E_Z_SqE_W_Sq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_ZSqE_WSq <- list(
    "mRNA" = E_ZSqE_WSq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMuSq,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_WSq
    )
  )
  E_ZWSq <- list("mRNA" = E_ZWSq_update(view = "mRNA",
                                        E_ZE_W,
                                        TL_param$ZMuSq,
                                        E_Z_SqE_W_Sq,
                                        E_ZSqE_WSq))
  E_ZWSq$miRNA <- E_ZWSq$mRNA
  E_ZE_W$miRNA <- E_ZE_W$mRNA
  Zeta <- list("mRNA" = Zeta_calculation(view = "mRNA",
                                         likelihoods,
                                         E_ZWSq,
                                         E_ZE_W))
  Zeta$miRNA <- Zeta$mRNA
  Tau_m <- Tau_calculation(view = "mRNA", likelihoods, Zeta, TL_param$Tau)
  expect_equal(Tau_m, TL_param$Tau$mRNA)
  Tau_m <- Tau_calculation(view = "miRNA", likelihoods, Zeta, TL_param$Tau)
  expect_equal(Tau_m, (1 / 2) * (1 / Zeta$miRNA) * tanh(Zeta$miRNA / 2))
})


test_that("YGauss_calculation", {
  ## Inputs
  PoisRateCstnt = 0.0001
  views = c("mRNA" = "mRNA", "miRNA" = "miRNA", "DNAme" = "DNAme")
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "bernoulli", "DNAme" = "poisson")
  E_ZE_W <- lapply(views, E_ZE_W_update, TL_param$ZMu_0, TL_param$ZMu, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_W)
  E_Z_SqE_W_Sq <- lapply(views, E_Z_SqE_W_Sq_update, TL_param$ZMu_0, TL_param$ZMu, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_W)
  E_ZSqE_WSq <- lapply(views, E_ZSqE_WSq_update, TL_param$ZMu_0, TL_param$ZMuSq, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_WSq)
  E_ZWSq <- lapply(views, E_ZWSq_update, E_ZE_W, TL_param$ZMuSq, E_Z_SqE_W_Sq, E_ZSqE_WSq)
  Zeta <- lapply(views, Zeta_calculation, likelihoods, E_ZWSq, E_ZE_W)
  Tau_m <- lapply(views, Tau_calculation, likelihoods, Zeta, TL_param$Tau)

  ## Run function - CenterTrg = FALSE and gaussian
  YGauss_exp <- TL_param$YTrg$mRNA
  YGauss <- YGauss_calculation("mRNA", likelihoods, TL_param$YTrg, Zeta, Tau_m, CenterTrg = FALSE, PoisRateCstnt)
  expect_equal(YGauss, YGauss_exp)

  ## Run function - CenterTrg = TRUE and gaussian
  YGauss_exp <- sweep(YGauss_exp, 2, as.vector(colMeans(YGauss_exp, na.rm = TRUE)), "-")
  YGauss <- YGauss_calculation("mRNA", likelihoods, TL_param$YTrg, Zeta, Tau_m, CenterTrg = TRUE, PoisRateCstnt)
  expect_equal(YGauss, YGauss_exp)

  ## Run function - CenterTrg = FALSE and bernouilli
  YGauss_exp <- (2 * TL_param$YTrg$miRNA - 1) / (2 * Tau_m$miRNA)
  YGauss <- YGauss_calculation("miRNA", likelihoods, TL_param$YTrg, Zeta, Tau_m, CenterTrg = FALSE, PoisRateCstnt)
  expect_equal(YGauss, YGauss_exp)

  ## Run function - CenterTrg = FALSE and poisson
  YGauss_exp <- Zeta$DNAme - stats::plogis(Zeta$DNAme) * (1 - TL_param$YTrg$DNAme / (log(1 + exp(Zeta$DNAme)) + PoisRateCstnt)) / Tau_m$DNAme
  YGauss <- YGauss_calculation("DNAme", likelihoods, TL_param$YTrg, Zeta, Tau_m, CenterTrg = FALSE, PoisRateCstnt)
  expect_equal(YGauss, YGauss_exp)
})


test_that("ZVar_calculation", {
  # ASK_DAVID - matrix looks strange - number inside are same
  ZVar <- ZVar_calculation(
    view = "mRNA",
    Tau = TL_param$Tau,
    Fctrzn_Lrn_WSq = TL_param$Fctrzn_Lrn_WSq
  )
  expect_equal(nrow(ZVar), nrow(TL_param$Tau$mRNA))
  expect_equal(ncol(ZVar), ncol(TL_param$Fctrzn_Lrn_WSq$mRNA))
  expect_equal(ZVar, TL_param$Tau$mRNA %*% TL_param$Fctrzn_Lrn_WSq$mRNA)
})

test_that("ZMu_calculation", {
  E_ZE_W <- list(
    "mRNA" = E_ZE_W_update(
      view = c("mRNA"),
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_Z_SqE_W_Sq <- list(
    "mRNA" = E_Z_SqE_W_Sq_update(
      view = c("mRNA"),
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_ZSqE_WSq <- list(
    "mRNA" = E_ZSqE_WSq_update(
      view = c("mRNA"),
      TL_param$ZMu_0,
      TL_param$ZMuSq,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_WSq
    )
  )
  E_ZWSq <- list("mRNA" = E_ZWSq_update(
    view = c("mRNA"),
    E_ZE_W,
    TL_param$ZMuSq,
    E_Z_SqE_W_Sq,
    E_ZSqE_WSq
  ))
  Zeta <- Zeta_calculation("mRNA", likelihoods, E_ZWSq, E_ZE_W)
  Tau_m <- Tau_calculation("mRNA", likelihoods, Zeta, TL_param$Tau)
  YGauss <- list("mRNA" = YGauss_calculation(
    "mRNA",
    likelihoods,
    TL_param$YTrg,
    Zeta,
    Tau_m,
    CenterTrg,
    PoisRateCstnt
  ))
  ZMu_m <- ZMu_calculation(
    view = "mRNA",
    k = 1,
    TL_param$Fctrzn_Lrn_W,
    TL_param$Fctrzn_Lrn_W0,
    TL_param$Tau,
    TL_param$ZMu_0,
    TL_param$ZMu,
    YGauss
  )
  expect_equal(length(ZMu_m), nrow(TL_param$Tau$mRNA))
  expect_equal(length(ZMu_m), length(TL_param$ZMu_0))
})


test_that("ELBO_calculation", {
  ## Inputs
  PoisRateCstnt <- 0.0001
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "gaussian", "DNAme" = "poisson", "SNV" = "bernoulli")
  E_ZE_W <- lapply(views, E_ZE_W_update, TL_param$ZMu_0, TL_param$ZMu, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_W)
  E_Z_SqE_W_Sq <- lapply(views, E_Z_SqE_W_Sq_update, TL_param$ZMu_0, TL_param$ZMu, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_W)
  E_ZSqE_WSq <- lapply(views, E_ZSqE_WSq_update, TL_param$ZMu_0, TL_param$ZMuSq, TL_param$Fctrzn_Lrn_W0, TL_param$Fctrzn_Lrn_WSq)
  E_ZWSq <- lapply(views, E_ZWSq_update, E_ZE_W, TL_param$ZMuSq, E_Z_SqE_W_Sq, E_ZSqE_WSq)
  Zeta <- lapply(views, Zeta_calculation, likelihoods, E_ZWSq, E_ZE_W)
  Tau_m <- lapply(views, Tau_calculation, likelihoods, Zeta, TL_param$Tau)
  YGauss <- lapply(views, YGauss_calculation, likelihoods, TL_param$YTrg, Zeta, Tau_m, CenterTrg, PoisRateCstnt)
  ## Run function - mRNA
  ELBO_L <- ELBO_calculation(view = "mRNA", likelihoods, TL_param$Tau, TL_param$TauLn, E_ZWSq, E_ZE_W, Zeta, TL_param$YTrg, YGauss, PoisRateCstnt)
  expect_contains(ELBO_L, numeric())
  ## Run function - miRNA
  ELBO_L <- ELBO_calculation(view = "miRNA", likelihoods, TL_param$Tau, TL_param$TauLn, E_ZWSq, E_ZE_W, Zeta, TL_param$YTrg, YGauss, PoisRateCstnt)
  expect_contains(ELBO_L, numeric())
  ## Run function - DNAme
  ELBO_L <- ELBO_calculation(view = "DNAme", likelihoods, TL_param$Tau, TL_param$TauLn, E_ZWSq, E_ZE_W, Zeta, TL_param$YTrg, YGauss, PoisRateCstnt)
  expect_contains(ELBO_L, numeric())
})


test_that("E_ZE_W_update", {
  E_ZE_W <- E_ZE_W_update(
    view = "mRNA",
    TL_param$ZMu_0,
    TL_param$ZMu,
    TL_param$Fctrzn_Lrn_W0,
    TL_param$Fctrzn_Lrn_W
  )
  expect_equal(rownames(E_ZE_W), rownames(TL_param$ZMu))
  expect_equal(colnames(E_ZE_W), names(TL_param$Fctrzn_Lrn_W0$mRNA))
})

test_that("E_Z_SqE_W_Sq_update", {
  E_Z_SqE_W_Sq <- E_Z_SqE_W_Sq_update(
    view = "mRNA",
    TL_param$ZMu_0,
    TL_param$ZMu,
    TL_param$Fctrzn_Lrn_W0,
    TL_param$Fctrzn_Lrn_W
  )
  expect_equal(rownames(E_Z_SqE_W_Sq), rownames(TL_param$ZMu))
  expect_equal(
    colnames(E_Z_SqE_W_Sq),
    names(TL_param$Fctrzn_Lrn_W0$mRNA)
  )
})

test_that("E_ZSqE_WSq_update", {
  E_ZSqE_WSq <- E_ZSqE_WSq_update(
    view = "mRNA",
    TL_param$ZMu_0,
    TL_param$ZMuSq,
    TL_param$Fctrzn_Lrn_W0,
    TL_param$Fctrzn_Lrn_WSq
  )
  expect_equal(rownames(E_ZSqE_WSq), rownames(TL_param$ZMu_0))
  expect_equal(colnames(E_ZSqE_WSq), names(TL_param$Fctrzn_Lrn_W0$mRNA))
})

test_that("E_ZWSq_update", {
  E_ZE_W <- list(
    "mRNA" = E_ZE_W_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_Z_SqE_W_Sq <- list(
    "mRNA" = E_Z_SqE_W_Sq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMu,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_W
    )
  )
  E_ZSqE_WSq <- list(
    "mRNA" = E_ZSqE_WSq_update(
      view = "mRNA",
      TL_param$ZMu_0,
      TL_param$ZMuSq,
      TL_param$Fctrzn_Lrn_W0,
      TL_param$Fctrzn_Lrn_WSq
    )
  )
  E_ZWSq <- E_ZWSq_update(view = "mRNA",
                          E_ZE_W,
                          TL_param$ZMuSq,
                          E_Z_SqE_W_Sq,
                          E_ZSqE_WSq)
  expect_equal(dim(E_ZWSq), dim(E_Z_SqE_W_Sq$mRNA))
  expect_equal(dim(E_ZWSq), dim(E_ZSqE_WSq$mRNA))
})

test_that("VarExplFun", {
  likelihoods <- list("mRNA" = "gaussian",
                      "miRNA" = "gaussian",
                      "DNAme" = "poisson",
                      "SNV" = "bernoulli")
  YGauss <- YGauss_calculation(view = "mRNA",
                               likelihoods = likelihoods,
                               YTrg = YTrg,
                               Zeta = Zeta,
                               Tau = Tau,
                               CenterTrg = FALSE,
                               PoisRateCstnt = 0.0001)
  expect_equal(YGauss, YTrg$mRNA)
  YGauss <- YGauss_calculation(view = "DNAme",
                               likelihoods = likelihoods,
                               YTrg = YTrg,
                               Zeta = Zeta,
                               Tau = Tau,
                               CenterTrg = FALSE,
                               PoisRateCstnt = 0)
  expect_equal(dim(YGauss), dim(YTrg$DNAme))
  YGauss <- YGauss_calculation(view = "SNV",
                               likelihoods = likelihoods,
                               YTrg = YTrg,
                               Zeta = Zeta,
                               Tau = Tau,
                               CenterTrg = FALSE,
                               PoisRateCstnt = 0.0001)
  expect_equal(dim(YGauss), dim(YTrg$SNV))
})


test_that("get_default_TL_opts", {
  # Run function
  TL_opts <- get_default_TL_opts()

  ## Check if it's a list
  expect_type(TL_opts, "list")

  ## Check names
  names_exp <- c("minFactors", "CenterTrg", "MinIterations", "MaxIterations", "ConvergenceIts", "ConvergenceTH", "StartDropFactor",
                 "FreqDropFactor", "StartELBO", "FreqELBO", "DropFactorTH", "PoisRateCstnt",
                 "ss_start_time", "verbose", "outputDir")
  expect_named(TL_opts, names_exp)

  ## Check some values
  expect_equal(TL_opts$MinIterations, 2)
  expect_equal(TL_opts$FreqELBO, 5)
  expect_equal(TL_opts$verbose, FALSE)
  expect_equal(TL_opts$outputDir, NULL)
})


test_that("transferLearning_function", {
  ## Inputs
  YTrg <- Trg$YTrg_prep
  views <- c("mRNA" = "mRNA", "miRNA" = "miRNA", "DNAme" = "DNAme", "SNV" = "SNV")
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "gaussian", "DNAme" = "poisson", "SNV" = "bernoulli")

  ## TL param
  TL_param <- initTransferLearningParamaters(YTrg = YTrg, views = views,
                                             likelihoods = likelihoods,
                                             Lrn_init = Lrn_init)

  ## TL opts
  TL_opts <- get_default_TL_opts()
  TL_opts$CenterTrg <- Lrn_init$CenterTrg

  ## Run function
  TL_data <- transferLearning_function(TL_param = TL_param,
                                       TL_opts = TL_opts,
                                       views = views,
                                       likelihoods = likelihoods)

  ## Check names
  names_exp <- c("YTrgSS", "YGauss", "ZMu_0", "ZMu", "Fctrzn_Lrn_W0",
                 "Fctrzn_Lrn_W", "ELBO", "VarExpl", "ss_start_time",
                 "ss_fit_start_time", "ss_end_time")
  expect_equal(names(TL_data), names_exp)

  ## Check sample names
  smpls_exp <- rownames(TL_param$YTrg$mRNA)
  expect_equal(rownames(TL_data$ZMu), smpls_exp)

  ## Check feature names
  ftrs_exp <- lapply(TL_param$YTrg, colnames)
  ftrs_actual <- lapply(TL_param$Fctrzn_Lrn_W, rownames)
  expect_equal(ftrs_actual, ftrs_exp)
})

test_that("as_mofa2", {
  ## Inputs
  YTrg <- Trg$YTrg_prep
  views <- c("mRNA" = "mRNA", "miRNA" = "miRNA", "DNAme" = "DNAme", "SNV" = "SNV")
  likelihoods <- list("mRNA" = "gaussian", "miRNA" = "gaussian", "DNAme" = "poisson", "SNV" = "bernoulli")

  ## TL param
  TL_param <- initTransferLearningParamaters(YTrg = YTrg, views = views,
                                             likelihoods = likelihoods,
                                             Lrn_init = Lrn_init)
  ## TL opts
  TL_opts <- get_default_TL_opts()
  TL_opts$CenterTrg <- Lrn_init$CenterTrg

  ## Run function
  TL_data <- transferLearning_function(TL_param = TL_param,
                                       TL_opts = TL_opts,
                                       views = views,
                                       likelihoods = likelihoods)
  ## Run function
  TL_mofa2 <- as_mofa2(TL_data, TL_param, Lrn_init)
})

