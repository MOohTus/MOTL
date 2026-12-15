## MT - 16/09/2025
##

## DIRECTORIES FOR TEST FILES
##Lrn_ModelDir <- test_path("fixtures")


##-----------------------------------------------------------------------------
##------------------------------------------------------- LEARNING DATASET ----
## LEARNING DATASET METADATA
## LEARNING DATASET FACTORIZATION MODEL
## LEARNING DATASET FACTORIZATION INITIALIZED BEFORE TRANSFER LEARNING
load(system.file("data/Lrn.rda", package = "MOTL"))
Lrn_meta <- Lrn$Lrn_meta
Lrn_Fctrzn <- Lrn$Fctrzn
##Lrn_Fctrzn_init <- Lrn$Fctrzn_init

load(system.file("data/Lrn_init.rda", package = "MOTL"))
EstInts <- Lrn$EstInts
Expectations <- Lrn$Expectations
##-----------------------------------------------------------------------------


##-----------------------------------------------------------------------------
##--------------------------------------------------------- TARGET DATASET ----
## TARGET DATASET METADATA
## TARGET DATASET LIST
## TARGET DATASET LIST PREPARED FOR TRANSFER LEARNING
load(system.file("data/Trg.rda", package = "MOTL"))
Trg_meta <- Trg$Trg_meta
YTrg_list <- Trg$YTrg_list
YTrg_prep <- Trg$YTrg_prep
##-----------------------------------------------------------------------------


##-----------------------------------------------------------------------------
##------------------------------------------------------- INPUT PARAMETERS ----
## PARAMETERS FOR TRANSFER LEARNING
CenterTrg <- TRUE
views <- Lrn_init$viewsLrn
names(views) <- views
smpls <- colnames(YTrg_list$mRNA)
likelihoods <- Lrn_init$likelihoodsLrn

## TRANSFER LEARNING
load(system.file("data/TL_param.rda", package = "MOTL"))
YTrg <- TL_param$YTrg
Fctrzn_Lrn_W0 <- TL_param$Fctrzn_Lrn_W0
Fctrzn_Lrn_W <- TL_param$Fctrzn_Lrn_W
Fctrzn_Lrn_WSq <- TL_param$Fctrzn_Lrn_WSq
ZMu_0 <- TL_param$ZMu_0
ZMu <- TL_param$ZMu
ZMuSq <- TL_param$ZMuSq
Tau <- TL_param$Tau
TauLn <- TL_param$TauLn

## EXPECTATION CALCULATION FOR EACH OMICS
E_ZE_W <- sapply(views, MOTL:::E_ZE_W_update, ZMu_0, ZMu, Fctrzn_Lrn_W0, Fctrzn_Lrn_W)
E_Z_SqE_W_Sq <- sapply(views, MOTL:::E_Z_SqE_W_Sq_update, ZMu_0, ZMu, Fctrzn_Lrn_W0, Fctrzn_Lrn_W)
E_ZSqE_WSq <- sapply(views, MOTL:::E_ZSqE_WSq_update, ZMu_0, ZMuSq, Fctrzn_Lrn_W0, Fctrzn_Lrn_WSq)
E_ZWSq <- sapply(views, MOTL:::E_ZWSq_update, E_ZE_W, ZMuSq, E_Z_SqE_W_Sq, E_ZSqE_WSq)

## ZETA CALCULATION FOR EACH OMICS
Zeta <- sapply(views, MOTL:::Zeta_calculation, likelihoods, E_ZWSq, E_ZE_W)

## TAU CALCULATION FOR EACH OMICS
Tau <- sapply(views, MOTL:::Tau_calculation, likelihoods, Zeta, Tau)

## SELECT RANDOM FEATURE NAMES
## REMOVE FEATURE NAMES VERSION
## FOR mRNA_addVersion TESTING
ftrs <- sample(x = Lrn_meta$ftrs_mRNA, size = 100)
ftrs_wov <- unlist(lapply(strsplit(ftrs, "[.]"), function(x) {
    return(x[[1]])
}))
df <- data.frame(row.names = ftrs_wov, "sample1" = seq(1:100))
Lrndat <- data.frame(row.names = Lrn_meta$ftrs_mRNA, "view" = rep("mRNA", length(Lrn_meta$ftrs_mRNA)))
##-----------------------------------------------------------------------------






