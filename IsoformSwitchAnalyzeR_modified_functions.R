
#Modified functions of IsoformSwitchAnalyzeR for repeated measures designs and with multiple co-variates

options(repos = c(CRAN = "https://cloud.r-project.org"))

install_if_missing_cran <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "http://cran.rstudio.com/")
  }
}

install_if_missing_bioc <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) {
      install.packages("BiocManager")
    }
    BiocManager::install(pkg, ask = FALSE)
  }
}

cran_packages <- c("data.table", "dplyr", "openxlsx", "reader")

bioc_packages <- c("tximport", "IsoformSwitchAnalyzeR", "BSgenome.Hsapiens.UCSC.hg38")

lapply(cran_packages, install_if_missing_cran)

lapply(bioc_packages, install_if_missing_bioc)

library(data.table)
library(dplyr)
library(openxlsx)
library(tximport)
library(IsoformSwitchAnalyzeR)

#just like the normal IsoformSwitchAnalyzeR function, you will need to create a sampledata frame like below and then also one with participant ID
myDesign <- sampledata %>%
  dplyr::select(sample, time, Sex) %>%
  as.data.frame() %>%
  na.omit()

colnames(myDesign) <- c("sampleID", "condition", "batch1")

myDesign$batch1 <- factor(myDesign$batch1)

myDesignwithIDs <- sampledata %>%
  dplyr::select(sample, time, Sex, SAMPLE.ID) %>%
  as.data.frame() %>%
  na.omit()

colnames(myDesignwithIDs) <- c("sampleID", "condition", "batch1", "ParticipantID")

myDesignwithIDs$batch1 <- factor(myDesignwithIDs$batch1)
myDesignwithIDs$ParticipantID <- factor(myDesignwithIDs$ParticipantID)

#if you want to make specific contrasts
contrasts_to_make <- data.frame(condition_1 = c("group1"),
                                condition_2 = c("group2"))


allPairwiseFeatures <- IsoformSwitchAnalyzeR:::allPairwiseFeatures
testFullRank <- IsoformSwitchAnalyzeR:::testFullRank
makeProperNames <- IsoformSwitchAnalyzeR:::makeProperNames
fixNames <- IsoformSwitchAnalyzeR:::fixNames
jaccardSimilarity <- IsoformSwitchAnalyzeR:::jaccardSimilarity
createSwitchAnalyzeRlist <- IsoformSwitchAnalyzeR:::createSwitchAnalyzeRlist

#Estimation of number of isoformswitchs for use in importR function below (note, this isn't the actual differential analysis)

estimateDifferentialRangeREPEATED <- function (switchAnalyzeRlist, designMatrixWITHIDs) {
  alpha <- 0.05
  dIFcutoff <- 0.1
  subsampleFraction <- 1
  subsampleMin <- 100
  subsampleMax <- 1000
  maxComparisons <- Inf
  maxSamples <- 40
  analyzeExpression <- FALSE
  if (TRUE) {
    if (class(switchAnalyzeRlist) != "switchAnalyzeRlist") {
      stop(paste("The object supplied to 'switchAnalyzeRlist'", 
                 "must be a 'switchAnalyzeRlist'"))
    }
    if (dIFcutoff < 0 | dIFcutoff > 1) {
      stop("The dIFcutoff must be in the interval [0,1].")
    }
    if (sum(switchAnalyzeRlist$conditions$nrReplicates >= 
            2) < 2) {
      return("    None as there are no comparisons with replicates")
    }
  }
  if (TRUE) {
    comaprisonsToMake <- unique(switchAnalyzeRlist$isoformFeatures[, 
                                                                   c("condition_1", "condition_2")])
    if (nrow(comaprisonsToMake) > maxComparisons) {
      comaprisonsToMake <- comaprisonsToMake[sample(1:nrow(comaprisonsToMake), 
                                                    maxComparisons), ]
      switchAnalyzeRlist <- subsetSwitchAnalyzeRlist(switchAnalyzeRlist, 
                                                     switchAnalyzeRlist$isoformFeatures$condition_1 %in% 
                                                       comaprisonsToMake$condition_1 & switchAnalyzeRlist$isoformFeatures$condition_2 %in% 
                                                       comaprisonsToMake$condition_2)
    }
  }
  switchAnalyzeRlist <- preFilter(switchAnalyzeRlist, quiet = TRUE)
  if (TRUE) {
    nGenes <- length(unique(switchAnalyzeRlist$isoformFeatures$gene_id))
    subsampleNumber <- nGenes * subsampleFraction
    if (subsampleNumber < subsampleMin) {
      subsampleNumber <- min(nGenes, subsampleMin)
    }
    if (subsampleNumber > subsampleMax) {
      subsampleNumber <- min(nGenes, subsampleMax)
    }
    actualSubsampleFraction <- subsampleNumber/nGenes
    selectedGenes <- sample(unique(switchAnalyzeRlist$isoformFeatures$gene_id), 
                            subsampleNumber)
    switchAnalyzeRlist <- subsetSwitchAnalyzeRlist(switchAnalyzeRlist, 
                                                   switchAnalyzeRlist$isoformFeatures$gene_id %in% selectedGenes)
  }
  if (TRUE) {
    if (analyzeExpression) {
      em <- switchAnalyzeRlist$isoformRepExpression
      if (is.null(em)) {
        stop("No expression matrix found in the switchAnalyzeRlist")
      }
    }
    else {
      em <- switchAnalyzeRlist$isoformCountMatrix
      if (is.null(em)) {
        stop("No count matrix found in the switchAnalyzeRlist")
      }
    }
    rownames(em) <- em$isoform_id
    em$isoform_id <- NULL
  }
  if (TRUE) {
    localDesign <- switchAnalyzeRlist$designMatrix
    localDesignWITHIDs <- designMatrixWITHIDs
    sampleCounts <- table(localDesign$condition)
    if (any(sampleCounts > maxSamples)) {
      samplesToKeep <- unlist(lapply(names(sampleCounts), 
                                     function(aCond) {
                                       correspondingSamples <- switchAnalyzeRlist$designMatrix$sampleID[which(switchAnalyzeRlist$designMatrix$condition == 
                                                                                                                aCond)]
                                       toKeep <- sample(correspondingSamples, size = min(c(length(correspondingSamples), 
                                                                                           maxSamples)))
                                       return(toKeep)
                                     }))
      localDesign <- localDesign[which(localDesign$sampleID %in% 
                                         samplesToKeep), ]
      em <- em[, localDesign$sampleID]
    }
  }
  if (TRUE) {
    if (TRUE) {
      
      designMatrixWITHIDs$condition <- factor(designMatrixWITHIDs$condition, 
                                      levels = unique(designMatrixWITHIDs$condition))
      localModel <- model.matrix(~0 + condition + batch1, designMatrixWITHIDs)
      colnames(localModel) <- gsub("condition", "", colnames(localModel))
    }
    
    contrastCoefs <- paste(comaprisonsToMake$condition_2, 
                           "-", comaprisonsToMake$condition_1, sep = " ")
    localContrast <- limma::makeContrasts(contrasts = contrastCoefs, 
                                          levels = colnames(localModel))
    contrastNames <- paste(comaprisonsToMake$condition_1, 
                           "vs", comaprisonsToMake$condition_2, sep = " ")
    
    if (!analyzeExpression) {
      localDGE <- edgeR::DGEList(counts = em)
      localDGE <- edgeR::calcNormFactors(localDGE, method = "TMM")
      localVoom <- voom(counts = localDGE, design = localModel, 
                        normalize.method = "none", plot = FALSE)

      corfit <- duplicateCorrelation(localVoom, localModel, block = localDesignWITHIDs$ParticipantID)
      
      suppressWarnings(ifFit <- lmFit(localVoom, design = localModel, block = localDesignWITHIDs$ParticipantID, correlation = corfit$consensus,
                                      method = "ls"))
    }
    if (analyzeExpression) {
      suppressWarnings(ifFit <- limma::lmFit(object = log2(em + 
                                                             1), design = localModel, block = localDesignWITHIDs$ParticipantID, correlation = corfit$consensus, method = "ls"))
    }
    suppressWarnings(ifFitContrast <- limma::contrasts.fit(ifFit, 
                                                           localContrast))
    correspondingGene <- switchAnalyzeRlist$isoformFeatures$gene_id[match(rownames(ifFitContrast$coefficients), 
                                                                          switchAnalyzeRlist$isoformFeatures$isoform_id)]
    tmp <- capture.output(suppressWarnings(ifTest <- limma::diffSplice(fit = ifFitContrast, 
                                                                       exonid = rownames(ifFitContrast$coefficients), geneid = correspondingGene, 
                                                                       robust = FALSE)))
  }
  if (TRUE) {
    contrastList <- split(contrastCoefs, contrastNames)
    sigIfList <- plyr::llply(.data = contrastList, .fun = function(aContrast) {
      localDtuRes <- topSplice(ifTest, coef = aContrast, 
                               test = "t", number = Inf, FDR = alpha)
      if (nrow(localDtuRes) == 0) {
        return(NULL)
      }
      colnames(localDtuRes)[1:2] <- c("isoform_id", "gene_id")
      localCond <- unlist(strsplit(aContrast, " - "))
      localDtuRes$condition_1 <- localCond[2]
      localDtuRes$condition_2 <- localCond[1]
      localDtuRes$dIF <- switchAnalyzeRlist$isoformFeatures$dIF[match(str_c(localDtuRes$isoform_id, 
                                                                            localDtuRes$condition_1, localDtuRes$condition_2), 
                                                                      str_c(switchAnalyzeRlist$isoformFeatures$isoform_id, 
                                                                            switchAnalyzeRlist$isoformFeatures$condition_1, 
                                                                            switchAnalyzeRlist$isoformFeatures$condition_2))]
      localDtuRes <- localDtuRes[which(abs(localDtuRes$dIF) > 
                                         dIFcutoff), ]
      return(localDtuRes)
    })
  }
  if (TRUE) {
    sigDf <- data.frame(comparison = names(sigIfList), estimated_genes_with_dtu = sapply(sigIfList, 
                                                                                         function(x) {
                                                                                           length(unique(x$gene_id))
                                                                                         }), stringsAsFactors = FALSE, row.names = NULL)
    deseqVsLimmaFactor <- 0.85
    estimateRatio <- 0.25
    sigDf$estimated_genes_with_dtu <- paste(round(sigDf$estimated_genes_with_dtu * 
                                                    (1/actualSubsampleFraction) * deseqVsLimmaFactor * 
                                                    (1 - estimateRatio)), "-", round(sigDf$estimated_genes_with_dtu * 
                                                                                       (1/actualSubsampleFraction) * deseqVsLimmaFactor * 
                                                                                       (1 + estimateRatio)))
  }
  return(sigDf)
}


#importRdata function modified to allow repeated measures

importRdataRM <- function(isoformCountMatrix, isoformRepExpression = NULL, designMatrix, designMatrixWITHIDs, 
                          isoformExonAnnoation, isoformNtFasta = NULL, comparisonsToMake = NULL, 
                          detectUnwantedEffects = TRUE, addAnnotatedORFs = TRUE, onlyConsiderFullORF = FALSE, 
                          removeNonConvensionalChr = FALSE, ignoreAfterBar = TRUE, 
                          ignoreAfterSpace = TRUE, ignoreAfterPeriod = FALSE, removeTECgenes = TRUE, 
                          PTCDistance = 50, foldChangePseudoCount = 0.01, fixStringTieAnnotationProblem = TRUE, 
                          fixStringTieViaOverlapInMultiGenes = TRUE, fixStringTieMinOverlapSize = 50, 
                          fixStringTieMinOverlapFrac = 0.2, fixStringTieMinOverlapLog2RatioToContender = 0.65, 
                          estimateDifferentialGeneRange = TRUE, showProgress = TRUE, 
                          quiet = FALSE) 
{
  if (TRUE) {
    if (!is.null(isoformNtFasta)) {
      if (!is(isoformNtFasta, "character")) {
        stop("The 'isoformNtFasta' argument must be a string (or vector of strings) pointing to the fasta file on the disk.")
      }
      if (any(isoformNtFasta == "")) {
        stop(paste("The 'isoformNtFasta' argument does not lead anywhere (acutally you just suppled \"\" to the argument).", 
                   "\nDid you try to use the system.file(\"your/quant/dir/\", package=\"IsoformSwitchAnalyzeR\")", 
                   "to import your own data? The system.file() should only be used", 
                   "to access the example data stored in the IsoformSwitchAnalyzeR package.", 
                   "To access your own data simply provide the string to the directory with the data as:", 
                   "\"path/to/quantification/\".", sep = " "))
      }
      if (any(!sapply(isoformNtFasta, file.exists))) {
        stop("At least one of the file(s) pointed to with 'isoformNtFasta' seems not to exist.")
      }
      if (any(!grepl("\\.fa|\\.fasta|\\.fa.gz|\\.fasta.gz", 
                     isoformNtFasta))) {
        stop("At least one of the file(s) pointed to with 'isoformNtFasta' seems not to be a fasta file...")
      }
    }
    if (class(isoformExonAnnoation) == "character") {
      if (isoformExonAnnoation == "") {
        stop(paste("The 'isoformExonAnnoation' argument does not lead anywhere (acutally you just suppled \"\" to the argument).", 
                   "\nDid you try to use the system.file(\"your/quant/dir/\", package=\"IsoformSwitchAnalyzeR\")", 
                   "to import your own data? The system.file() should only be used", 
                   "to access the example data stored in the IsoformSwitchAnalyzeR package.", 
                   "To access your own data simply provide the string to the directory with the data as:", 
                   "\"path/to/quantification/\".", sep = " "))
      }
      if (!(file.exists(isoformExonAnnoation) | RCurl::url.exists(isoformExonAnnoation))) {
        stop(paste("The file pointed to with the 'isoformExonAnnoation' argument does not exists.", 
                   "\nDid you accidentially make a spelling mistake or added a unwanted \"/\" infront of the text string?", 
                   sep = " "))
      }
    }
  }
  if (!quiet) {
    message("Step 1 of 10: Checking data...")
  }
  if (TRUE) {
    if (showProgress & !quiet) {
      progressBar <- "text"
      progressBarLogic <- TRUE
    }
    else {
      progressBar <- "none"
      progressBarLogic <- FALSE
    }
    if (TRUE) {
      countsSuppled <- !is.null(isoformCountMatrix)
      abundSuppled <- !is.null(isoformRepExpression)
      if (!countsSuppled) {
        stop("You must supply a count matrix to 'isoformCountMatrix'.")
      }
      if (!class(isoformCountMatrix)[1] %in% c("data.frame", 
                                               "matrix", "tbl_df")) {
        stop("The input given as isoformCountMatrix must be a data.frame or matrix.")
      }
      if (abundSuppled) {
        isoformRepExpression <- as.data.frame(isoformRepExpression)
        if (any(apply(isoformRepExpression[, which(colnames(isoformRepExpression) != 
                                                   "isoform_id")], 2, class) %in% c("character", 
                                                                                    "factor"))) {
          stop("The isoformCountMatrix contains character/factor column(s) (other than the isoform_id column)")
        }
        extremeValues <- range(isoformRepExpression[, 
                                                    which(colnames(isoformRepExpression) != "isoform_id")], 
                               na.rm = TRUE)
        if (max(extremeValues) < 30) {
          warning("The expression data supplied to 'isoformRepExpression' seems very small - please double-check that it is NOT log-transformed")
        }
        if (min(extremeValues) < 0) {
          stop("The expression data supplied to 'isoformRepExpression' contains negative values - please double-check that it is NOT log-transformed")
        }
      }
      if (countsSuppled) {
        isoformCountMatrix <- as.data.frame(isoformCountMatrix)
        if (any(apply(isoformCountMatrix[, which(colnames(isoformCountMatrix) != 
                                                 "isoform_id")], 2, class) %in% c("character", 
                                                                                  "factor"))) {
          stop("The isoformCountMatrix contains character/factor column(s) (other than the isoform_id column)")
        }
        extremeValues <- range(isoformCountMatrix[, which(colnames(isoformCountMatrix) != 
                                                            "isoform_id")], na.rm = TRUE)
        if (max(extremeValues) < 30) {
          warning("The count data supplied to 'isoformCountMatrix' seems very small - please double-check that it is NOT log-transformed")
        }
        if (min(extremeValues) < 0) {
          stop("The count data supplied to 'isoformCountMatrix' contains negative values - please double-check that it is NOT log-transformed")
        }
      }
    }
    if (TRUE) {
      if (countsSuppled) {
        if (!any(colnames(isoformCountMatrix) == "isoform_id")) {
          warning(paste("    Using row.names as 'isoform_id' for 'isoformCountMatrix'.", 
                        "If not suitable you must add them manually.", 
                        sep = " "))
          isoformCountMatrix$isoform_id <- rownames(isoformCountMatrix)
        }
        if (any(duplicated(isoformCountMatrix$isoform_id))) {
          stop("The 'isoform_id' of the count matrix must have unique ids.")
        }
      }
      if (abundSuppled) {
        if (!any(colnames(isoformRepExpression) == "isoform_id")) {
          message(paste("    Using row.names as 'isoform_id' for 'isoformRepExpression'. If not suitable you must add them manually."))
          isoformRepExpression$isoform_id <- rownames(isoformRepExpression)
        }
        if (any(duplicated(isoformRepExpression$isoform_id))) {
          stop("The 'isoform_id' of the expression matrix must have unique ids.")
        }
      }
      if (class(designMatrix)[1] == "tbl_df") {
        designMatrix <- as.data.frame(designMatrix)
      }
      if (!all(c("sampleID", "condition") %in% colnames(designMatrix))) {
        stop(paste("The data.frame passed to the 'designMatrix'", 
                   "argument must contain both a 'sampleID' and a", 
                   "'condition' column"))
      }
      if (length(unique(designMatrix$condition)) < 2) {
        stop("The supplied 'designMatrix' only contains 1 condition")
      }
      if (ncol(designMatrix) > 2) {
        otherDesign <- designMatrix[, which(!colnames(designMatrix) %in% 
                                              c("sampleID", "condition")), drop = FALSE]
        nonInformaticColms <- which(apply(otherDesign, 
                                          2, function(x) {
                                            length(unique(x)) == 1
                                          }))
        if (length(nonInformaticColms)) {
          stop(paste("In the designMatrix the following column(s): ", 
                     paste(names(nonInformaticColms), collapse = ", "), 
                     "\n Contain constant information. Columns apart from 'sampleID' and 'condition'\n", 
                     "must describe cofounding effects not if interest. See ?importRdata and\n", 
                     "vignette (\"How to handle cofounding effects (including batches)\" section) for more information.", 
                     sep = " "))
        }
      }
      if (!is.null(comparisonsToMake)) {
        if (!all(c("condition_1", "condition_2") %in% 
                 colnames(comparisonsToMake))) {
          stop(paste("The data.frame passed to the 'comparisonsToMake'", 
                     "argument must contain both a 'condition_1' and a", 
                     "'condition_2' column indicating", "the comparisons to make"))
        }
      }
    }
    if (TRUE) {
      orgCond <- designMatrix$condition
      designMatrix$sampleID <- as.character(designMatrix$sampleID)
      designMatrix$condition <- as.character(designMatrix$condition)
      if (!is.null(comparisonsToMake)) {
        comparisonsToMake$condition_1 <- as.character(comparisonsToMake$condition_1)
        comparisonsToMake$condition_2 <- as.character(comparisonsToMake$condition_2)
      }
      if (!is.null(isoformRepExpression)) {
        isoformRepExpression$isoform_id <- as.character(isoformRepExpression$isoform_id)
      }
      if (!is.null(isoformCountMatrix)) {
        isoformCountMatrix$isoform_id <- as.character(isoformCountMatrix$isoform_id)
      }
    }
    if (TRUE) {
      if (countsSuppled) {
        if (!all(designMatrix$sampleID %in% colnames(isoformCountMatrix))) {
          stop(paste("Each sample stored in 'designMatrix$sampleID' must have", 
                     "a corresponding expression column in 'isoformCountMatrix'"))
        }
      }
      if (abundSuppled) {
        if (!all(designMatrix$sampleID %in% colnames(isoformRepExpression))) {
          stop(paste("Each sample stored in 'designMatrix$sampleID' must", 
                     "have a corresponding expression column", 
                     "in 'isoformRepExpression'"))
        }
      }
      if (abundSuppled & countsSuppled) {
        if (!identical(colnames(isoformCountMatrix), 
                       colnames(isoformRepExpression))) {
          stop("The column name and order of 'isoformCountMatrix' and 'isoformRepExpression' must be identical")
        }
        if (!identical(isoformCountMatrix$isoform_id, 
                       isoformCountMatrix$isoform_id)) {
          stop("The ids and order of the 'isoform_id' column in 'isoformCountMatrix' and 'isoformRepExpression' must be identical")
        }
      }
      if (!is.null(comparisonsToMake)) {
        if (!all(c(comparisonsToMake$condition_1, comparisonsToMake$condition_2) %in% 
                 designMatrix$condition)) {
          stop(paste("The conditions supplied in comparisonsToMake and", 
                     "designMatrix does not match"))
        }
      }
      else {
        comparisonsToMake <- allPairwiseFeatures(orgCond)
        colnames(comparisonsToMake) <- c("condition_1", 
                                         "condition_2")
      }
    }
    if (TRUE) {
      nCond <- length(unique(designMatrix$condition))
      n <- nrow(designMatrix)
      if (nCond/n > 2/3) {
        warning(paste("The experimental design seems to be of very low complexity - very few samples per replicate.", 
                      "Please check the supplied design matrixt to make sure no mistakes were made."))
      }
      nComp <- nrow(comparisonsToMake)
      if (nComp > 6) {
        warning(paste0("The number of comparisons (n=", 
                       nComp, ") is unusually high.", "\n - If this intended please note that with a large number of comparisons IsoformSwitchAnalyzeR might use quite a lot of memmory (aka running on a small computer might be problematic).", 
                       "\n - If this was not intended please check the supplied design matrixt to make sure no mistakes were made."))
      }
      cndCnt <- table(designMatrix$condition)
      if (any(cndCnt == 1)) {
        warning(paste0("\n!!! NB !!! NB !!! NB !!!NB !!! NB !!!", 
                       "\nIsoformSwitchAnalyzeR is not made to work with conditions without indepdendet biological replicates and results will not be trustworthy!", 
                       "\nAt best data without replicates should be analyzed as a pilot study before investing in more replicates.", 
                       "\nPlase consult the \"Analysing experiments without replicates\" and \"What constitute an independent biological replicate?\" sections of the vignette.", 
                       "\n!!! NB !!! NB !!! NB !!!NB !!! NB !!!\n"))
      }
      isFullRank <- testFullRank(designMatrix)
      if (!isFullRank) {
        stop(paste("The supplied design matrix will result in a model matrix that is not full rank", 
                   "\nPlease make sure there are no co-linearities in the design"))
      }
    }
    if (TRUE) {
      if (!is.null(isoformNtFasta)) {
        if (!is.character(isoformNtFasta)) {
          stop("The 'isoformNtFasta' argument must be a charachter string.")
        }
        if (any(!sapply(isoformNtFasta, file.exists))) {
          stop("At least one of the file(s) pointed to with 'isoformNtFasta' seems not to exist.")
        }
        if (any(!grepl("\\.fa|\\.fasta|\\.fa.gz|\\.fasta.gz", 
                       isoformNtFasta))) {
          stop("The file pointed to via the 'isoformNtFasta' argument does not seem to be a fasta file...")
        }
      }
    }
  }
  if (TRUE) {
    designMatrix <- designMatrix[, c(match(c("sampleID", 
                                             "condition"), colnames(designMatrix)), which(!colnames(designMatrix) %in% 
                                                                                            c("sampleID", "condition")))]
    tmp <- designMatrix
    for (i in 2:ncol(designMatrix)) {
      if (class(designMatrix[, i]) %in% c("character", 
                                          "factor")) {
        designMatrix[, i] <- makeProperNames(designMatrix[, 
                                                          i])
      }
    }
    if (!identical(tmp, designMatrix)) {
      message("Please note that some condition names were changed due to names not suited for modeling in R.")
    }
    if (!is.null(comparisonsToMake)) {
      comparisonsToMake$condition_1 <- makeProperNames(comparisonsToMake$condition_1)
      comparisonsToMake$condition_2 <- makeProperNames(comparisonsToMake$condition_2)
    }
  }
  if (ignoreAfterBar | ignoreAfterSpace | ignoreAfterPeriod) {
    if (countsSuppled) {
      isoformCountMatrix$isoform_id <- fixNames(nameVec = isoformCountMatrix$isoform_id, 
                                                ignoreAfterBar = ignoreAfterBar, ignoreAfterSpace = ignoreAfterSpace, 
                                                ignoreAfterPeriod = ignoreAfterPeriod)
    }
    if (abundSuppled) {
      isoformRepExpression$isoform_id <- fixNames(nameVec = isoformRepExpression$isoform_id, 
                                                  ignoreAfterBar = ignoreAfterBar, ignoreAfterSpace = ignoreAfterSpace, 
                                                  ignoreAfterPeriod = ignoreAfterPeriod)
    }
  }
  if (!quiet) {
    message("Step 2 of 10: Obtaining annotation...")
  }
  if (TRUE) {
    if (TRUE) {
      if (class(isoformExonAnnoation) == "character") {
        gtfImported <- TRUE
        if (TRUE) {
          if (length(isoformExonAnnoation) != 1) {
            stop(paste("You can only supply 1 file to isoformExonAnnoation"))
          }
          if (!grepl("\\.gtf$|\\.gtf\\.gz$", isoformExonAnnoation, 
                     ignore.case = TRUE)) {
            warning("The file appearts not to be a GTF file as it does not end with '.gtf' or '.gtf.gz' - are you sure it is the rigth file?")
          }
          if (!quiet) {
            message("    importing GTF (this may take a while)...")
          }
        }
        suppressWarnings(gtfSwichList <- importGTF(pathToGTF = isoformExonAnnoation, 
                                                   addAnnotatedORFs = addAnnotatedORFs, onlyConsiderFullORF = onlyConsiderFullORF, 
                                                   removeNonConvensionalChr = FALSE, ignoreAfterBar = ignoreAfterBar, 
                                                   ignoreAfterSpace = ignoreAfterSpace, ignoreAfterPeriod = ignoreAfterPeriod, 
                                                   removeTECgenes = FALSE, PTCDistance = PTCDistance, 
                                                   removeFusionTranscripts = FALSE, removeUnstrandedTranscripts = FALSE, 
                                                   quiet = TRUE))
        if (TRUE) {
          if (countsSuppled) {
            genesToKeep <- gtfSwichList$isoformFeatures$gene_id[which(gtfSwichList$isoformFeatures$isoform_id %in% 
                                                                        isoformCountMatrix$isoform_id)]
            isoToKeep <- union(gtfSwichList$isoformFeatures$isoform_id[which(gtfSwichList$isoformFeatures$gene_id %in% 
                                                                               genesToKeep)], isoformCountMatrix$isoform_id)
          }
          else {
            genesToKeep <- gtfSwichList$isoformFeatures$gene_id[which(gtfSwichList$isoformFeatures$isoform_id %in% 
                                                                        isoformRepExpression$isoform_id)]
            isoToKeep <- union(gtfSwichList$isoformFeatures$isoform_id[which(gtfSwichList$isoformFeatures$gene_id %in% 
                                                                               genesToKeep)], isoformRepExpression$isoform_id)
          }
        }
        if (TRUE) {
          isoformsToRemove <- character()
          if (removeTECgenes & any(!is.na(gtfSwichList$isoformFeatures$gene_biotype))) {
            isoformsToRemove <- c(isoformsToRemove, unique(gtfSwichList$isoformFeatures$isoform_id[which(gtfSwichList$isoformFeatures$gene_biotype == 
                                                                                                           "TEC")]))
          }
          if (removeNonConvensionalChr) {
            nonChanonicalChrsIso <- unique(gtfSwichList$exons$isoform_id[which(grepl("_|\\.", 
                                                                                     as.character(gtfSwichList$exons@seqnames)))])
            isoformsToRemove <- unique(c(isoformsToRemove, 
                                         nonChanonicalChrsIso))
          }
          if (TRUE) {
            unstrandedIso <- unique(gtfSwichList$exons$isoform_id[which(grepl("\\*", 
                                                                              as.character(gtfSwichList$exons@strand)))])
            isoformsToRemove <- unique(c(isoformsToRemove, 
                                         unstrandedIso))
            if (length(unstrandedIso)) {
              warning(paste0("We found ", length(unstrandedIso), 
                             " (", round(length(unstrandedIso)/length(isoToKeep) * 
                                           100, digits = 2), "%) unstranded transcripts.", 
                             "\n  These were removed as unstranded transcripts cannot be analysed"))
            }
          }
          if (length(isoformsToRemove)) {
            isoToKeep <- setdiff(isoToKeep, isoformsToRemove)
          }
        }
        if (TRUE) {
          if (countsSuppled) {
            isoformCountMatrix <- isoformCountMatrix[which(isoformCountMatrix$isoform_id %in% 
                                                             isoToKeep), ]
          }
          if (abundSuppled) {
            isoformRepExpression <- isoformRepExpression[which(isoformRepExpression$isoform_id %in% 
                                                                 isoToKeep), ]
          }
          if (any(isoToKeep %in% gtfSwichList$isoformFeatures$isoform_id)) {
            gtfSwichList$isoformFeatures <- gtfSwichList$isoformFeatures[which(gtfSwichList$isoformFeatures$isoform_id %in% 
                                                                                 isoToKeep), ]
            gtfSwichList$exons <- gtfSwichList$exons[which(gtfSwichList$exons$isoform_id %in% 
                                                             isoToKeep), ]
            gtfSwichList$orfAnalysis <- gtfSwichList$orfAnalysis[which(gtfSwichList$orfAnalysis$isoform_id %in% 
                                                                         isoToKeep), ]
          }
        }
        if (TRUE) {
          isoformExonStructure <- gtfSwichList$exons[, 
                                                     c("isoform_id", "gene_id")]
          isoformExonStructure <- sort(isoformExonStructure)
          colsToExtract <- c("isoform_id", "gene_id", 
                             "gene_name", "ref_gene_id", "gene_biotype", 
                             "iso_biotype")
          isoformAnnotation <- unique(gtfSwichList$isoformFeatures[, 
                                                                   na.omit(match(colsToExtract, colnames(gtfSwichList$isoformFeatures)))])
        }
        if (addAnnotatedORFs & gtfImported) {
          isoORF <- gtfSwichList$orfAnalysis
          if (all(is.na(isoORF$PTC))) {
            warning(paste("   No CDS annotation was found in the GTF files meaning ORFs could not be annotated.\n", 
                          "    (But ORFs can still be predicted with the analyzeORF() function)"))
            addAnnotatedORFs <- FALSE
          }
        }
      }
      if (class(isoformExonAnnoation) != "character") {
        gtfImported <- FALSE
        if (TRUE) {
          if (!is(object = isoformExonAnnoation, "GRanges")) {
            stop("When not using a GTF file (by supplying a text string with the path to the file) the \"isoformExonAnnoation\" argument must be a GRange.")
          }
          if (length(isoformExonAnnoation) == 0) {
            stop("The GRange supplied to the \"isoformExonAnnoation\" argument have zero enteries (rows).")
          }
          if (!all(c("isoform_id", "gene_id") %in% colnames(isoformExonAnnoation@elementMetadata))) {
            stop("The supplied annotation must contain to meta data collumns: 'isoform_id' and 'gene_id'")
          }
          if (any(colnames(isoformExonAnnoation@elementMetadata) == 
                  "type")) {
            stop(paste("The 'type' column of the data supplied to 'isoformExonAnnoation'", 
                       "indicate there are multiple levels of data.", 
                       "Please fix this (providing only exon-level) or simply", 
                       "\nprovide a string with the path to the GTF file to the 'isoformExonAnnoation' - ", 
                       "then IsoformSwitchAnalyzeR will import and massage the GTF file for you."))
          }
          localExonList <- split(isoformExonAnnoation@ranges, 
                                 isoformExonAnnoation$isoform_id)
          localExonListReduced <- GenomicRanges::reduce(localExonList)
          if (any(sapply(width(localExonList), sum) != 
                  sapply(width(localExonListReduced), sum))) {
            stop(paste("The data supplied to 'isoformExonAnnoation' appears to be multi-leveled", 
                       "(Fx both containing exon and CDS information for transcripts - which a GTF file does).", 
                       "If your annotation data originate from a GTF file please supply a string", 
                       "indicating the path to the GTF file to the 'isoformExonAnnoation' argument", 
                       "instead - then IsoformSwitchAnalyzeR will handle the multi-levels."))
          }
        }
        if (ignoreAfterBar | ignoreAfterSpace | ignoreAfterPeriod) {
          isoformExonAnnoation$isoform_id <- fixNames(nameVec = isoformExonAnnoation$isoform_id, 
                                                      ignoreAfterBar = ignoreAfterBar, ignoreAfterSpace = ignoreAfterSpace, 
                                                      ignoreAfterPeriod = ignoreAfterPeriod)
        }
        if (TRUE) {
          tmp <- unlist(GenomicRanges::reduce(split(isoformExonAnnoation, 
                                                    isoformExonAnnoation$isoform_id)))
          tmp$isoform_id <- tmp@ranges@NAMES
          tmp@ranges@NAMES <- NULL
          tmp$gene_id <- isoformExonAnnoation$gene_id[match(tmp$isoform_id, 
                                                            isoformExonAnnoation$isoform_id)]
          if ("gene_name" %in% colnames(isoformExonAnnoation@elementMetadata)) {
            tmp$gene_name <- isoformExonAnnoation$gene_name[match(tmp$isoform_id, 
                                                                  isoformExonAnnoation$isoform_id)]
          }
          tmp <- tmp[sort.list(tmp$isoform_id), ]
          isoformExonAnnoation <- tmp
        }
        if (TRUE) {
          if (countsSuppled) {
            genesToKeep <- isoformExonAnnoation$gene_id[which(isoformExonAnnoation$isoform_id %in% 
                                                                isoformCountMatrix$isoform_id)]
            isoToKeep <- union(isoformExonAnnoation$isoform_id[which(isoformExonAnnoation$gene_id %in% 
                                                                       genesToKeep)], isoformCountMatrix$isoform_id)
          }
          else {
            genesToKeep <- isoformExonAnnoation$gene_id[which(isoformExonAnnoation$isoform_id %in% 
                                                                isoformRepExpression$isoform_id)]
            isoToKeep <- union(isoformExonAnnoation$isoform_id[which(isoformExonAnnoation$gene_id %in% 
                                                                       genesToKeep)], isoformCountMatrix$isoform_id)
          }
        }
        if (TRUE) {
          if (countsSuppled) {
            isoformCountMatrix <- isoformCountMatrix[which(isoformCountMatrix$isoform_id %in% 
                                                             isoToKeep), ]
          }
          if (abundSuppled) {
            isoformRepExpression <- isoformRepExpression[which(isoformRepExpression$isoform_id %in% 
                                                                 isoToKeep), ]
          }
          if (any(isoToKeep %in% isoformExonAnnoation$isoform_id)) {
            isoformExonAnnoation <- isoformExonAnnoation[which(isoformExonAnnoation$isoform_id %in% 
                                                                 isoToKeep), ]
          }
        }
        colsToUse <- c("isoform_id", "gene_id", "gene_name")
        isoformExonStructure <- isoformExonAnnoation[, 
                                                     na.omit(match(colsToUse, colnames(isoformExonAnnoation@elementMetadata)))]
        isoformAnnotation <- unique(as.data.frame(isoformExonAnnoation@elementMetadata))
        if (!"gene_name" %in% colnames(isoformAnnotation)) {
          isoformAnnotation$gene_name <- NA
        }
        isoformAnnotation <- isoformAnnotation[order(isoformAnnotation$gene_id, 
                                                     isoformAnnotation$gene_name, isoformAnnotation$isoform_id), 
        ]
      }
    }
    if (TRUE) {
      if (!all(c("isoform_id", "gene_id", "gene_name") %in% 
               colnames(isoformAnnotation))) {
        stop(paste("The data.frame passed to the 'isoformAnnotation' argument", 
                   "must contain the following columns 'isoform_id',", 
                   "'gene_id' and 'gene_name'"))
      }
      if (any(is.na(isoformAnnotation[, c("isoform_id", 
                                          "gene_id")]))) {
        stop(paste("The 'isoform_id' and 'gene_id' columns in the data.frame", 
                   "passed to the 'isoformAnnotation' argument are not allowed", 
                   "to contain NAs"))
      }
      if (!"isoform_id" %in% colnames(isoformExonStructure@elementMetadata)) {
        stop(paste("The GenomicRanges (GRanges) object passed to the", 
                   "'isoformExonStructure' argument must contain both a", 
                   "'isoform_id' and 'gene_id' metadata column"))
      }
    }
    if (TRUE) {
      if (countsSuppled) {
        j1 <- jaccardSimilarity(isoformCountMatrix$isoform_id, 
                                isoformAnnotation$isoform_id)
        expIso <- isoformCountMatrix$isoform_id
      }
      else {
        j1 <- jaccardSimilarity(isoformRepExpression$isoform_id, 
                                isoformAnnotation$isoform_id)
        expIso <- isoformRepExpression$isoform_id
      }
      jcCutoff <- 0.925
      onlyInExp <- setdiff(expIso, isoformAnnotation$isoform_id)
      if (j1 != 1) {
        if (j1 < jcCutoff | length(onlyInExp)) {
          options(warning.length = 2000L)
          stop(paste("The annotation and quantification (count/abundance matrix and isoform annotation)", 
                     "seems to be different (Jaccard similarity < 0.925).", 
                     "\nEither isforoms found in the annotation are", 
                     "not quantifed or vise versa.", "\nSpecifically:\n", 
                     length(unique(expIso)), "isoforms were quantified.\n", 
                     length(unique(isoformAnnotation$isoform_id)), 
                     "isoforms are annotated.\n", "Only", length(intersect(expIso, 
                                                                           isoformAnnotation$isoform_id)), "overlap.\n", 
                     length(setdiff(unique(expIso), isoformAnnotation$isoform_id)), 
                     "isoforms quantifed had no corresponding annoation\n", 
                     "\nThis combination cannot be analyzed since it will", 
                     "cause discrepencies between quantification and annotation thereby skewing all analysis.\n", 
                     "\nIf there is no overlap (as in zero or close) there are two options:\n", 
                     "1) The files do not fit together (e.g. different databases, versions, etc)", 
                     "(no fix except using propperly paired files).\n", 
                     "2) It is somthing to do with how the isoform ids are stored in the different files.", 
                     "This problem might be solvable using some of the", 
                     "'ignoreAfterBar', 'ignoreAfterSpace' or 'ignoreAfterPeriod' arguments.\n", 
                     "    Examples from expression matrix are :", 
                     paste0(sample(expIso, min(c(3, length(expIso)))), 
                            collapse = ", "), "\n", "    Examples of annoation are :", 
                     paste0(sample(isoformAnnotation$isoform_id, 
                                   min(c(3, length(isoformAnnotation$isoform_id)))), 
                            collapse = ", "), "\n", "    Examples of isoforms which were only found im the quantification are  :", 
                     paste0(sample(onlyInExp, min(c(3, length(onlyInExp)))), 
                            collapse = ", "), "\n", "\nIf there is a large overlap but still far from complete there are 3 possibilites:\n", 
                     "1) The files do not fit together (e.g different databases versions etc.)", 
                     "(no fix except using propperly paired files).\n", 
                     "2) If you are using Ensembl data you have supplied the GTF without phaplotyps. You need to supply the", 
                     "<Ensembl_version>.chr_patch_hapl_scaff.gtf file - NOT the <Ensembl_version>.chr.gtf\n", 
                     "3) One file could contain non-chanonical chromosomes while the other do not", 
                     "(might be solved using the 'removeNonConvensionalChr' argument.)\n", 
                     "4) It is somthing to do with how a subset of the isoform ids are stored in the different files.", 
                     "This problem might be solvable using some of the", 
                     "'ignoreAfterBar', 'ignoreAfterSpace' or 'ignoreAfterPeriod' arguments.\n\n", 
                     "\nFor more info see the FAQ in the vignette.\n", 
                     sep = " "))
        }
        if (j1 >= jcCutoff) {
          warning(paste("The annotation and quantification (count/abundance matrix and isoform annotation)", 
                        "Seem to be slightly different.", "\nSpecifically:\n", 
                        length(setdiff(isoformAnnotation$isoform_id, 
                                       unique(expIso))), "isoforms were only found in the annotation\n", 
                        "\nPlease make sure this is on purpouse since differences", 
                        "will cause inaccurate quantification and thereby skew all analysis.\n", 
                        "If you have quantified with Salmon this could be normal since it as default only keep one copy of identical sequnces (can be prevented using the --keepDuplicates option)\n", 
                        "We strongly encurage you to go back and figure out why this is the case.\n\n", 
                        sep = " "))
          if (countsSuppled) {
            isoformsUsed <- intersect(isoformCountMatrix$isoform_id, 
                                      isoformAnnotation$isoform_id)
          }
          else {
            isoformsUsed <- intersect(isoformRepExpression$isoform_id, 
                                      isoformAnnotation$isoform_id)
          }
          isoformExonStructure <- isoformExonStructure[which(isoformExonStructure$isoform_id %in% 
                                                               isoformsUsed), ]
          isoformAnnotation <- isoformAnnotation[which(isoformAnnotation$isoform_id %in% 
                                                         isoformsUsed), ]
          if (countsSuppled) {
            isoformCountMatrix <- isoformCountMatrix[which(isoformCountMatrix$isoform_id %in% 
                                                             isoformsUsed), ]
          }
          if (abundSuppled) {
            isoformRepExpression <- isoformRepExpression[which(isoformRepExpression$isoform_id %in% 
                                                                 isoformsUsed), ]
          }
        }
      }
    }
  }
  if (TRUE) {
    designMatrix <- designMatrix[which(designMatrix$condition %in% 
                                         c(comparisonsToMake$condition_1, comparisonsToMake$condition_2)), 
    ]
    if (countsSuppled) {
      isoformCountMatrix <- isoformCountMatrix[, which(colnames(isoformCountMatrix) %in% 
                                                         c("isoform_id", designMatrix$sampleID))]
      isoformCountMatrix <- isoformCountMatrix[, c(which(colnames(isoformCountMatrix) == 
                                                           "isoform_id"), which(colnames(isoformCountMatrix) != 
                                                                                  "isoform_id"))]
      rownames(isoformCountMatrix) <- NULL
    }
    if (abundSuppled) {
      isoformRepExpression <- isoformRepExpression[, which(colnames(isoformRepExpression) %in% 
                                                             c("isoform_id", designMatrix$sampleID))]
      isoformRepExpression <- isoformRepExpression[, c(which(colnames(isoformRepExpression) == 
                                                               "isoform_id"), which(colnames(isoformRepExpression) != 
                                                                                      "isoform_id"))]
      rownames(isoformRepExpression) <- NULL
    }
  }
  if (TRUE) {
    if (countsSuppled) {
      okIsoforms <- isoformCountMatrix$isoform_id[which(rowSums(isoformCountMatrix[, 
                                                                                   which(colnames(isoformCountMatrix) != "isoform_id")]) > 
                                                          0)]
      nTot <- nrow(isoformCountMatrix)
    }
    else {
      okIsoforms <- isoformRepExpression$isoform_id[which(rowSums(isoformRepExpression[, 
                                                                                       which(colnames(isoformRepExpression) != "isoform_id")]) > 
                                                            0)]
      nTot <- nrow(isoformRepExpression)
    }
    nOk <- length(okIsoforms)
    if (nOk != nTot) {
      if (!quiet) {
        message(paste("   ", nTot - nOk, paste0("( ", 
                                                round((nTot - nOk)/nTot * 100, digits = 2), 
                                                "%)"), "isoforms were removed since they were not expressed in any samples."))
      }
      if (abundSuppled) {
        isoformRepExpression <- isoformRepExpression[which(isoformRepExpression$isoform_id %in% 
                                                             okIsoforms), ]
      }
      if (countsSuppled) {
        isoformCountMatrix <- isoformCountMatrix[which(isoformCountMatrix$isoform_id %in% 
                                                         okIsoforms), ]
      }
      isoformExonStructure <- isoformExonStructure[which(isoformExonStructure$isoform_id %in% 
                                                           okIsoforms), ]
      isoformAnnotation <- isoformAnnotation[which(isoformAnnotation$isoform_id %in% 
                                                     okIsoforms), ]
      if (addAnnotatedORFs & gtfImported) {
        isoORF <- isoORF[which(isoORF$isoform_id %in% 
                                 okIsoforms), ]
      }
    }
  }
  if (TRUE) {
    addIsoformNt <- FALSE
    if (!is.null(isoformNtFasta)) {
      isoformNtSeq <- do.call(c, lapply(isoformNtFasta, 
                                        function(aFile) {
                                          Biostrings::readDNAStringSet(filepath = isoformNtFasta, 
                                                                       format = "fasta")
                                        }))
      if (!is(isoformNtSeq, "DNAStringSet")) {
        stop("The fasta file supplied to 'isoformNtFasta' does not contain the nucleotide (DNA) sequence...")
      }
      if (ignoreAfterBar | ignoreAfterSpace | ignoreAfterPeriod) {
        names(isoformNtSeq) <- fixNames(nameVec = names(isoformNtSeq), 
                                        ignoreAfterBar = ignoreAfterBar, ignoreAfterSpace = ignoreAfterSpace, 
                                        ignoreAfterPeriod = ignoreAfterPeriod)
      }
      isoSeqNames <- names(isoformNtSeq)
      isoformNtSeq <- isoformNtSeq[which(names(isoformNtSeq) %in% 
                                           isoformCountMatrix$isoform_id)]
      isoformNtSeq <- isoformNtSeq[which(!duplicated(names(isoformNtSeq)))]
      if (length(isoformNtSeq) == 0) {
        stop(paste("No sequences in the fasta files had IDs matching the expression data.", 
                   "This problem might be solvable using some of the", 
                   "'ignoreAfterBar', 'ignoreAfterSpace' or 'ignoreAfterPeriod' arguments.\n", 
                   "    3 Examples from expression matrix are :", 
                   paste0(sample(unique(isoformCountMatrix$isoform_id), 
                                 min(c(3, length(isoformCountMatrix$isoform_id)))), 
                          collapse = ", "), "\n", "    3 Examples of sequence annotation are :", 
                   paste0(sample(isoSeqNames, min(c(3, length(isoSeqNames)))), 
                          collapse = ", "), "\n", sep = " "))
      }
      if (!all(isoformCountMatrix$isoform_id %in% names(isoformNtSeq))) {
        options(warning.length = 2000L)
        warning(paste("The fasta file supplied to 'isoformNtFasta' does not contain the", 
                      "nucleotide (DNA) sequence for all isoforms quantified and will not be added!", 
                      "\nSpecifically:\n", length(unique(isoformCountMatrix$isoform_id)), 
                      "isoforms were quantified.\n", length(unique(names(isoformNtSeq))), 
                      "isoforms have a sequence.\n", "Only", length(intersect(names(isoformNtSeq), 
                                                                              isoformCountMatrix$isoform_id)), "overlap.\n", 
                      length(setdiff(unique(isoformCountMatrix$isoform_id), 
                                     names(isoformNtSeq))), "isoforms quantifed isoforms had no corresponding nucleotide sequence\n", 
                      "\nIf there is no overlap (as in zero or close) there are two options:\n", 
                      "1) The files do not fit together (different databases, versions etc)", 
                      "(no fix except using propperly paired files).\n", 
                      "2) It is somthing to do with how the isoform ids are stored in the different files.", 
                      "This problem might be solvable using some of the", 
                      "'ignoreAfterBar', 'ignoreAfterSpace' or 'ignoreAfterPeriod' arguments.\n", 
                      "    3 Examples from expression matrix are :", 
                      paste0(sample(unique(isoformCountMatrix$isoform_id), 
                                    min(c(3, length(isoformCountMatrix$isoform_id)))), 
                             collapse = ", "), "\n", "    3 Examples of sequence annotation are :", 
                      paste0(sample(names(isoformNtSeq), min(c(3, 
                                                               length(isoformNtSeq)))), collapse = ", "), 
                      "\n", "\nIf there is a large overlap but still far from complete there are 3 possibilites:\n", 
                      "1) The files do not fit together (different databases versions)", 
                      "(no fix except using propperly paired files).\n", 
                      "2) The isoforms quantified have their nucleotide sequence stored in multiple fasta files (common for Ensembl).", 
                      "Just supply a vector with the path to each of them to the 'isoformNtFasta' argument.\n", 
                      "3) One file could contain non-chanonical chromosomes while the other do not", 
                      "(might be solved using the 'removeNonConvensionalChr' argument.)\n", 
                      "4) It is somthing to do with how a subset of the isoform ids are stored in the different files.", 
                      "This problem might be solvable using some of the", 
                      "'ignoreAfterBar', 'ignoreAfterSpace' or 'ignoreAfterPeriod' arguments.\n\n", 
                      sep = " "))
      }
      else {
        addIsoformNt <- TRUE
      }
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 3 of 10: Fixing StringTie gene annoation problems...")
    }
    if (TRUE) {
      indexToModify <- which(is.na(isoformAnnotation$ref_gene_id) & 
                               !is.na(isoformAnnotation$gene_name))
      isoformAnnotation$ref_gene_id[indexToModify] <- isoformAnnotation$gene_id[indexToModify]
    }
    if (fixStringTieAnnotationProblem) {
      anyFixed1 <- FALSE
      anyFixed2 <- FALSE
      anyFixed3 <- FALSE
      anyFixed4 <- FALSE
      if (any(is.na(isoformAnnotation$ref_gene_id))) {
        if (TRUE) {
          geneNameList <- split(isoformAnnotation$ref_gene_id, 
                                isoformAnnotation$gene_id)
          geneNameList <- geneNameList[unique(isoformAnnotation$gene_id)]
          nIsoWihoutNames <- sum(is.na(isoformAnnotation$ref_gene_id))
          isoformAnnotation$ref_gene_id <- unlist(lapply(geneNameList, 
                                                         function(geneNameVec) {
                                                           localGeneNames <- unique(na.omit(geneNameVec))
                                                           if (length(localGeneNames) == 1) {
                                                             return(rep(localGeneNames, times = length(geneNameVec)))
                                                           }
                                                           else {
                                                             return(geneNameVec)
                                                           }
                                                         }))
          nIsoWihoutNames2 <- sum(is.na(isoformAnnotation$ref_gene_id))
          anyFixed1 <- nIsoWihoutNames - nIsoWihoutNames2 > 
            0
          if (anyFixed1) {
            if (!quiet) {
              message(paste("   ", nIsoWihoutNames - 
                              nIsoWihoutNames2, " isoforms were assigned the ref_gene_id and gene_name of their associated gene_id.", 
                            "\n        This was only done when the parent gene_id were associated with a single ref_gene_id/gene_name.", 
                            sep = ""))
            }
          }
        }
        if (TRUE) {
          if (TRUE) {
            multiGeneDf <- isoformAnnotation %>% dplyr::select(isoform_id, 
                                                               gene_id, ref_gene_id) %>% dplyr::distinct()
            geneNameSummary <- multiGeneDf %>% group_by(gene_id) %>% 
              dplyr::summarise(n_ref_gene_ids = n_distinct(na.omit(ref_gene_id)), 
                               n_iso_na = sum(is.na(ref_gene_id)), .groups = "drop")
            multiGenesWithNa <- geneNameSummary %>% dplyr::filter(n_ref_gene_ids >= 
                                                                    2 & n_iso_na > 0)
          }
          if (nrow(multiGenesWithNa) & fixStringTieViaOverlapInMultiGenes) {
            genesWithProblems <- multiGeneDf %>% dplyr::filter(gene_id %in% 
                                                                 multiGenesWithNa$gene_id)
            exonsOi <- isoformExonStructure[which(isoformExonStructure$isoform_id %in% 
                                                    genesWithProblems$isoform_id), ]
            exonsOi <- GRanges(seqnames = exonsOi$gene_id, 
                               ranges = IRanges(start = BiocGenerics::start(exonsOi), 
                                                end = BiocGenerics::end(exonsOi)), strand = exonsOi@strand, 
                               isoform_id = exonsOi$isoform_id, gene_id = exonsOi$gene_id)
            exonsOiList <- split(exonsOi, exonsOi$isoform_id)
            knownIsoforms <- genesWithProblems$isoform_id[which(!is.na(genesWithProblems$ref_gene_id))]
            novelIsoforms <- genesWithProblems$isoform_id[which(is.na(genesWithProblems$ref_gene_id))]
            knownList <- exonsOiList[knownIsoforms]
            novelList <- exonsOiList[novelIsoforms]
            novelLength <- sapply(width(novelList), sum)
            novelIsoOverlap <- findOverlaps(query = novelList, 
                                            subject = knownList)
            novelIsoOverlapDf <- as.data.frame(novelIsoOverlap)
            novelIsoOverlapDf$novel_iso <- names(novelList)[novelIsoOverlapDf$queryHits]
            novelIsoOverlapDf$known_iso <- names(knownList)[novelIsoOverlapDf$subjectHits]
            novelIsoOverlapDf <- novelIsoOverlapDf[, 
                                                   c("novel_iso", "known_iso")]
            novelIsoOverlapDf$known_ref_gene_id <- genesWithProblems$ref_gene_id[match(novelIsoOverlapDf$known_iso, 
                                                                                       genesWithProblems$isoform_id)]
            novelOverlap <- intersect(novelList[queryHits(novelIsoOverlap)], 
                                      knownList[subjectHits(novelIsoOverlap)])
            novelIsoOverlapDf$nt_overlap <- sapply(width(novelOverlap), 
                                                   sum)
            novelIsoOverlapDf$novel_length <- novelLength[match(novelIsoOverlapDf$novel_iso, 
                                                                names(novelLength))]
            novelIsoOverlapDf$frac_overlap <- novelIsoOverlapDf$nt_overlap/novelIsoOverlapDf$novel_length
            novelAssigned <- novelIsoOverlapDf %>% as_tibble() %>% 
              group_by(novel_iso, known_ref_gene_id) %>% 
              dplyr::arrange(dplyr::desc(nt_overlap), 
                             .by_group = TRUE) %>% dplyr::slice(1L) %>% 
              group_by(novel_iso) %>% dplyr::arrange(dplyr::desc(nt_overlap), 
                                                     .by_group = TRUE) %>% mutate(log2_overlap_ratio = c(log2(nt_overlap[-length(nt_overlap)]/nt_overlap[-1]), 
                                                                                                         Inf)) %>% dplyr::filter(nt_overlap >= fixStringTieMinOverlapSize, 
                                                                                                                                 frac_overlap >= fixStringTieMinOverlapFrac, 
                                                                                                                                 log2_overlap_ratio >= fixStringTieMinOverlapLog2RatioToContender) %>% 
              dplyr::slice(1L)
            toModify <- which(isoformAnnotation$isoform_id %in% 
                                novelAssigned$novel_iso)
            isoformAnnotation$ref_gene_id[toModify] <- novelAssigned$known_ref_gene_id[match(isoformAnnotation$isoform_id[toModify], 
                                                                                             novelAssigned$novel_iso)]
            nIsoWihoutNames3 <- sum(is.na(isoformAnnotation$ref_gene_id))
            anyFixed2 <- nIsoWihoutNames2 - nIsoWihoutNames3
            if (anyFixed2) {
              if (!quiet) {
                message(paste("   ", nIsoWihoutNames2 - 
                                nIsoWihoutNames3, " isoforms were assigned the ref_gene_id and gene_name of the most similar", 
                              "\n        annotated isoform (defined via overlap in genomic exon coordinates).", 
                              "\n        This was only done if the overlap met the requriements", 
                              "\n        indicated by the three fixStringTieViaOverlap* arguments.", 
                              sep = ""))
              }
            }
          }
        }
      }
      if (TRUE) {
        genesWithProblems <- isoformAnnotation %>% dplyr::select(gene_id, 
                                                                 ref_gene_id) %>% dplyr::distinct() %>% group_by(gene_id) %>% 
          dplyr::summarise(has_ref_gene_id = any(!is.na(ref_gene_id)), 
                           has_novel_iso = any(is.na(ref_gene_id)), 
                           .groups = "drop") %>% dplyr::filter(has_ref_gene_id, 
                                                               has_novel_iso)
        isoToRemove <- isoformAnnotation$isoform_id[which(isoformAnnotation$gene_id %in% 
                                                            genesWithProblems$gene_id & is.na(isoformAnnotation$ref_gene_id))]
        anyFixed3 <- length(isoToRemove) > 0
        if (length(isoToRemove)) {
          isoformAnnotation <- isoformAnnotation[which(!isoformAnnotation$isoform_id %in% 
                                                         isoToRemove), ]
          isoformExonStructure <- isoformExonStructure[which(!isoformExonStructure$isoform_id %in% 
                                                               isoToRemove), ]
          if (!is.null(isoformCountMatrix)) {
            isoformCountMatrix <- isoformCountMatrix[which(!isoformCountMatrix$isoform_id %in% 
                                                             isoToRemove), ]
          }
          if (!is.null(isoformRepExpression)) {
            isoformRepExpression <- isoformRepExpression[which(!isoformRepExpression$isoform_id %in% 
                                                                 isoToRemove), ]
          }
          if (!quiet) {
            message(paste("   We were unable to assign", 
                          length(isoToRemove), "isoforms (located within annotated genes) to a known ref_gene_id/gene_name.", 
                          "\n        These were removed to enable analysis of the rest of the isoform from within the merged genes."))
          }
        }
      }
      if (TRUE) {
        if (TRUE) {
          multiGeneDf <- isoformAnnotation %>% dplyr::select(isoform_id, 
                                                             gene_id, ref_gene_id) %>% dplyr::distinct()
          multiGenes <- multiGeneDf %>% group_by(gene_id) %>% 
            dplyr::summarise(n_ref_gene_ids = n_distinct(na.omit(ref_gene_id)), 
                             n_iso_na = sum(is.na(ref_gene_id)), .groups = "drop") %>% 
            dplyr::filter(n_ref_gene_ids >= 2 & n_iso_na == 
                            0)
          nProblems <- nrow(multiGenes)
        }
        if (nrow(multiGenes)) {
          multiGeneDf <- multiGeneDf %>% dplyr::filter(gene_id %in% 
                                                         multiGenes$gene_id)
          multiGeneDf$new_gene_id <- stringr::str_c(multiGeneDf$gene_id, 
                                                    ":", multiGeneDf$ref_gene_id)
          indexToModify <- which(isoformAnnotation$gene_id %in% 
                                   multiGeneDf$gene_id)
          isoformAnnotation$gene_id[indexToModify] <- multiGeneDf$new_gene_id[match(isoformAnnotation$isoform_id[indexToModify], 
                                                                                    multiGeneDf$isoform_id)]
          isoformExonStructure$gene_id <- isoformAnnotation$gene_id[match(isoformExonStructure$isoform_id, 
                                                                          isoformAnnotation$isoform_id)]
        }
        if (TRUE) {
          multiGenes <- isoformAnnotation %>% dplyr::select(gene_id, 
                                                            ref_gene_id) %>% dplyr::distinct() %>% group_by(gene_id) %>% 
            dplyr::summarise(n_ref_gene_ids = n_distinct(na.omit(ref_gene_id)), 
                             n_iso_na = sum(is.na(ref_gene_id)), .groups = "drop") %>% 
            dplyr::filter(n_ref_gene_ids >= 2 & n_iso_na == 
                            0)
          nProblems2 <- nrow(multiGenes)
          anyFixed4 <- nProblems - nProblems2 > 0
          if (anyFixed4) {
            if (!quiet) {
              message(paste("   ", nProblems - nProblems2, 
                            " gene_ids which were associated with multiple ref_gene_id/gene_names", 
                            "\n        were split into mutliple genes via their ref_gene_id/gene_names.", 
                            sep = ""))
            }
          }
        }
      }
      if (TRUE) {
        geneNameDf <- isoformAnnotation %>% dplyr::select(gene_name, 
                                                          ref_gene_id) %>% dplyr::filter(!is.na(gene_name)) %>% 
          dplyr::distinct()
        isoformAnnotation$gene_name <- geneNameDf$gene_name[match(isoformAnnotation$ref_gene_id, 
                                                                  geneNameDf$ref_gene_id)]
        isoformExonStructure$gene_name <- isoformAnnotation$gene_name[match(isoformExonStructure$isoform_id, 
                                                                            isoformAnnotation$isoform_id)]
      }
      if (!anyFixed1 & !anyFixed2 & !anyFixed3 & !anyFixed4) {
        message(paste("    There were no need to rescue any annotation", 
                      sep = " "))
      }
      if ("ref_gene_id" %in% colnames(isoformAnnotation)) {
        geneIdsWithRef <- isoformAnnotation$gene_id[which(!is.na(isoformAnnotation$ref_gene_id))]
        isoAnnotAlreadCorrect <- isoformAnnotation %>% 
          dplyr::filter(!gene_id %in% geneIdsWithRef)
        isoAnnotToCorrect <- isoformAnnotation %>% dplyr::filter(gene_id %in% 
                                                                   geneIdsWithRef)
        isoAnnotToCorrect <- isoAnnotToCorrect %>% dplyr::group_by(gene_id) %>% 
          dplyr::mutate(n_ref = n_distinct(na.omit(ref_gene_id))) %>% 
          dplyr::ungroup()
        isoAnnotCannotBeCorrected <- isoAnnotToCorrect %>% 
          dplyr::filter(n_ref != 1)
        isoAnnotCanBeCorrected <- isoAnnotToCorrect %>% 
          dplyr::filter(n_ref == 1)
        if (nrow(isoAnnotCanBeCorrected)) {
          message(paste("    ", length(unique(isoAnnotCanBeCorrected$gene_id)), 
                        " genes_id were assigned their original gene_id instead of the StringTie gene_id.", 
                        "\n        This was only done when it could be done unambiguous.", 
                        sep = ""))
        }
        isoAnnotCorrected <- isoAnnotCanBeCorrected %>% 
          dplyr::group_by(gene_id) %>% dplyr::mutate(gene_id = unique(na.omit(ref_gene_id))) %>% 
          dplyr::ungroup()
        isoAnnotCorrected$n_ref <- NULL
        isoAnnotCannotBeCorrected$n_ref <- NULL
        isoformAnnotationCorrected <- rbind(isoAnnotAlreadCorrect, 
                                            isoAnnotCorrected, isoAnnotCannotBeCorrected)
        isoformAnnotationCorrected <- isoformAnnotationCorrected[match(isoformAnnotation$isoform_id, 
                                                                       isoformAnnotationCorrected$isoform_id), ]
        isoformAnnotationCorrected$ref_gene_id <- NULL
        isoformAnnotation <- isoformAnnotationCorrected
        isoformExonStructure$gene_id <- isoformAnnotation$gene_id[match(isoformExonStructure$isoform_id, 
                                                                        isoformAnnotation$isoform_id)]
      }
    }
    if (!fixStringTieAnnotationProblem) {
      if (!quiet) {
        message("    Was skipped as instructed via the \"fixStringTieAnnotationProblem\" argument...")
      }
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 4 of 10: Calculating expression estimates from count data...")
    }
    if (!abundSuppled) {
      isoformLengths <- sapply(X = split(isoformExonStructure@ranges@width, 
                                         f = isoformExonStructure$isoform_id), FUN = sum)
      localCM <- isoformCountMatrix
      rownames(localCM) <- localCM$isoform_id
      localCM$isoform_id <- NULL
      localCM <- as.matrix(localCM)
      myCPM <- t(t(localCM)/colSums(localCM)) * 1e+06
      isoformLengths <- isoformLengths[match(rownames(myCPM), 
                                             names(isoformLengths))]
      isoformRepExpression <- as.data.frame(myCPM/(isoformLengths/1000))
      isoformRepExpression$isoform_id <- rownames(isoformRepExpression)
      isoformRepExpression <- isoformRepExpression[, c(which(colnames(isoformRepExpression) == 
                                                               "isoform_id"), which(colnames(isoformRepExpression) != 
                                                                                      "isoform_id"))]
      rownames(isoformRepExpression) <- NULL
    }
    if (abundSuppled) {
      if (!quiet) {
        message("    Skipped as user supplied expression via the \"isoformRepExpression\" argument...")
      }
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 5 of 10: Testing for unwanted effects...")
    }
    enougthSamples <- min(table(designMatrix$condition)) >= 
      2
    if (!enougthSamples) {
      if (!quiet) {
        message("    Data was not corrected for unwanted effects since there are to few samples")
      }
    }
    if (enougthSamples) {
      isoformRepExpressionLog <- isoformRepExpression
      rownames(isoformRepExpressionLog) <- isoformRepExpressionLog$isoform_id
      isoformRepExpressionLog$isoform_id <- NULL
      isoformRepExpressionLog <- log2(isoformRepExpressionLog + 
                                        1)
      smallestGroup <- min(table(designMatrix$condition))
      if (smallestGroup > 10) {
        smallestGroup <- smallestGroup * 0.7
      }
      minSamples <- max(c(2, smallestGroup))
      isoformRepExpressionLogFilt <- isoformRepExpressionLog[which(rowSums(isoformRepExpressionLog > 
                                                                             log2(1)) >= minSamples), ]
      if (TRUE) {
        localDesign <- designMatrix
        localDesign$condition <- factor(localDesign$condition, 
                                        levels = unique(localDesign$condition))
        localFormula <- "~ 0 + condition"
        if (ncol(localDesign) > 2) {
          for (i in 3:ncol(localDesign)) {
            if (class(localDesign[, i]) %in% c("numeric", 
                                               "integer")) {
              if (uniqueLength(localDesign[, i]) * 2 <= 
                  length(localDesign[, i])) {
                localDesign[, i] <- factor(localDesign[, 
                                                       i])
              }
            }
            else {
              localDesign[, i] <- factor(localDesign[, 
                                                     i])
            }
          }
          localFormula <- paste(localFormula, "+", paste(colnames(localDesign)[3:ncol(localDesign)], 
                                                         collapse = " + "), sep = " ")
        }
        localFormula <- as.formula(localFormula)
        localModel <- model.matrix(localFormula, data = localDesign)
        indexToModify <- 1:length(unique(localDesign$condition))
        colnames(localModel)[indexToModify] <- gsub(pattern = "^condition", 
                                                    replacement = "", x = colnames(localModel)[indexToModify])
        if (!limma::is.fullrank(localModel)) {
          stop("The design matrix suggested by the \"designMatrix\" is not full rank and hence cannot be analyzed.")
        }
      }
      nSv = sva::num.sv(dat = isoformRepExpressionLogFilt, 
                        mod = localModel, )
      svaAdded <- FALSE
      if (TRUE) {
        nSvaCutoff <- min(c(10, nrow(designMatrix) * 
                              0.5))
        skipSvas <- nSv > nSvaCutoff
        if (skipSvas) {
          nSv <- 0
        }
      }
      if (nSv > 0 & detectUnwantedEffects) {
        tmp <- capture.output(localSv <- tryCatch({
          sva::sva(dat = as.matrix(isoformRepExpressionLogFilt), 
                   mod = localModel, n.sv = nSv)$sv
        }, error = {
          function(x) {
            NULL
          }
        }))
        if (!is.null(localSv)) {
          notDiagonal <- which(apply(localSv, MARGIN = 2, 
                                     function(x) {
                                       sum(x != 1) > 1 & sum(x != 0) > 1
                                     }))
          notToHighCor <- which(apply(localSv, MARGIN = 2, 
                                      function(x) {
                                        abs(cor(x, as.integer(as.factor(designMatrix$condition)))) < 
                                          0.8
                                      }))
          okSvs <- intersect(notDiagonal, notToHighCor)
        }
        if (is.null(localSv)) {
          okSvs <- integer()
        }
        if (length(okSvs) > 0) {
          localSv <- localSv[, okSvs, drop = FALSE]
          colnames(localSv) <- paste0("sv", 1:ncol(localSv))
          designMatrix <- cbind(designMatrix, localSv)
          svaAdded <- TRUE
        }
      }
      if (nSv > 0 & !detectUnwantedEffects) {
        if (!quiet) {
          message("    Skipped due to \"detectUnwantedEffects=FALSE\". ")
        }
        warning(paste("    We detected", nSv, "batch/covariates in your data.", 
                      "\n    These will not be corrected in any downstream analysis due to \"detectUnwantedEffects=FALSE\". ", 
                      "\n    Unless you REALLY know what you are doing we recomend setting \"detectUnwantedEffects=TRUE\""))
      }
      if (!skipSvas) {
        if (svaAdded) {
          if (!quiet) {
            message(paste("    Added", length(okSvs), 
                          "batch/covariates to the design matrix"))
          }
        }
        if (!svaAdded) {
          if (exists("localSv")) {
            if (is.null(localSv)) {
              if (!quiet) {
                message(c("    \n    SVA analysis failed. No unwanted effects were added."))
              }
              warning(paste0("\n", "There were estimated unwanted effects in your dataset but the automatic sva run failed.", 
                             "\n    We highly reccomend you run sva yourself, add the nessesary surrogate variables", 
                             "\n    as extra columns in the \"designMatrix\" and re-run this function", 
                             "\n"))
            }
            else {
              if (!quiet) {
                message("    No unwanted effects added")
              }
            }
          }
          else {
            if (!quiet) {
              message("    No unwanted effects added")
            }
          }
        }
      }
      if (skipSvas) {
        if (!svaAdded) {
          if (!quiet) {
            message("    Data was not corrected for unwanted effects")
          }
        }
        warning(paste0("\n", "We found MANY unwanted effects in your dataset!", 
                       "\nTo many for IsoformSwitchAnalyzeR to be trusted with the correction.", 
                       "\nWe therefore highly reccomend you run sva yourself and add", 
                       "\nthe nessesary surrogate variables as extra columns in the \"designMatrix\"", 
                       "\n"))
      }
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 6 of 10: Batch correcting expression estimates...")
    }
    batchCorrectionNeeded <- ncol(designMatrix) >= 3 & enougthSamples
    if (batchCorrectionNeeded) {
      if (TRUE) {
        localDesign <- designMatrix
        localDesign$condition <- factor(localDesign$condition, 
                                        levels = unique(localDesign$condition))
        if (ncol(localDesign) > 2) {
          for (i in 3:ncol(localDesign)) {
            if (class(localDesign[, i]) %in% c("numeric", 
                                               "integer")) {
              if (uniqueLength(localDesign[, i]) * 2 <= 
                  length(localDesign[, i])) {
                localDesign[, i] <- factor(localDesign[, 
                                                       i])
              }
            }
            else {
              localDesign[, i] <- factor(localDesign[, 
                                                     i])
            }
          }
        }
        localFormula <- paste("~ 0 + condition", "+", 
                              paste(colnames(localDesign)[3:ncol(localDesign)], 
                                    collapse = " + "), sep = " ")
        localFormula <- as.formula(localFormula)
        localModel <- model.matrix(localFormula, data = localDesign)
        indexToModify <- 1:length(unique(localDesign$condition))
        colnames(localModel)[indexToModify] <- gsub(pattern = "^condition", 
                                                    replacement = "", x = colnames(localModel)[indexToModify])
      }
      suppressWarnings(isoRepBatch <- as.data.frame(limma::removeBatchEffect(x = isoformRepExpressionLog, 
                                                                             design = localModel[, which(colnames(localModel) %in% 
                                                                                                           localDesign$condition), drop = FALSE], covariates = localModel[, 
                                                                                                                                                                          which(!colnames(localModel) %in% localDesign$condition), 
                                                                                                                                                                          drop = FALSE], method = "robust")))
      isoformRepExpression <- 2^isoRepBatch - 1
      isoformRepExpression[which(isoformRepExpression < 
                                   0, arr.ind = TRUE)] <- 0
      isoformRepExpression$isoform_id <- rownames(isoformRepExpression)
      rownames(isoformRepExpression) <- NULL
      isoformRepExpression <- isoformRepExpression[, c(which(colnames(isoformRepExpression) == 
                                                               "isoform_id"), which(colnames(isoformRepExpression) != 
                                                                                      "isoform_id"))]
    }
    if (!batchCorrectionNeeded) {
      if (!quiet) {
        message("    Skipped as no batch effects were found or annoated...")
      }
    }
  }
  if (!quiet) {
    message("Step 7 of 10: Extracting data from each condition...")
  }
  if (TRUE) {
    if (TRUE) {
      isoformRepExpression$gene_id <- isoformAnnotation$gene_id[match(isoformRepExpression$isoform_id, 
                                                                      isoformAnnotation$isoform_id)]
      geneRepExpression <- isoformToGeneExp(isoformRepExpression = isoformRepExpression, 
                                            quiet = TRUE)
      isoformRepExpression$gene_id <- NULL
    }
    if (TRUE) {
      isoformRepIF <- isoformToIsoformFraction(isoformRepExpression = isoformRepExpression, 
                                               geneRepExpression = geneRepExpression, isoformGeneAnnotation = isoformAnnotation, 
                                               quiet = TRUE)
    }
  }
  if (TRUE) {
    conditionList <- split(designMatrix$sampleID, f = designMatrix$condition)
    conditionSummary <- plyr::llply(.data = conditionList, 
                                    .progress = progressBar, .fun = function(sampleVec) {
                                      isoIndex <- which(colnames(isoformRepExpression) %in% 
                                                          sampleVec)
                                      isoIndex2 <- which(colnames(isoformRepIF) %in% 
                                                           sampleVec)
                                      isoSummary <- data.frame(isoform_id = isoformRepExpression$isoform_id, 
                                                               iso_overall_mean = rowMeans(isoformRepExpression[, 
                                                                                                                designMatrix$sampleID, drop = FALSE]), iso_value = rowMeans(isoformRepExpression[, 
                                                                                                                                                                                                 isoIndex, drop = FALSE]), iso_std = apply(isoformRepExpression[, 
                                                                                                                                                                                                                                                                isoIndex, drop = FALSE], 1, sd), IF_overall = rowMeans(isoformRepIF[, 
                                                                                                                                                                                                                                                                                                                                    designMatrix$sampleID, drop = FALSE], na.rm = TRUE), 
                                                               IF = rowMeans(isoformRepIF[, isoIndex2, drop = FALSE], 
                                                                             na.rm = TRUE), stringsAsFactors = FALSE)
                                      isoSummary$iso_stderr <- isoSummary$iso_std/sqrt(length(sampleVec))
                                      isoSummary$iso_std <- NULL
                                      geneIndex <- which(colnames(geneRepExpression) %in% 
                                                           sampleVec)
                                      geneSummary <- data.frame(gene_id = geneRepExpression$gene_id, 
                                                                gene_overall_mean = rowMeans(geneRepExpression[, 
                                                                                                               designMatrix$sampleID, drop = FALSE]), gene_value = rowMeans(geneRepExpression[, 
                                                                                                                                                                                              geneIndex, drop = FALSE]), gene_std = apply(geneRepExpression[, 
                                                                                                                                                                                                                                                            geneIndex, drop = FALSE], 1, sd), stringsAsFactors = FALSE)
                                      geneSummary$gene_stderr <- geneSummary$gene_std/sqrt(length(sampleVec))
                                      geneSummary$gene_std <- NULL
                                      combinedData <- dplyr::inner_join(isoformAnnotation, 
                                                                        geneSummary, by = "gene_id")
                                      combinedData <- dplyr::inner_join(combinedData, 
                                                                        isoSummary, by = "isoform_id")
                                      return(combinedData)
                                    })
  }
  if (!quiet) {
    message("Step 8 of 10: Making comparisons...")
  }
  if (TRUE) {
    isoAnnot <- plyr::ddply(.data = comparisonsToMake, .variables = c("condition_1", 
                                                                      "condition_2"), .drop = TRUE, .progress = progressBar, 
                            .fun = function(aDF) {
                              cond1data <- conditionSummary[[aDF$condition_1]]
                              cond2data <- conditionSummary[[aDF$condition_2]]
                              matchIndex <- match(c("gene_value", "gene_stderr", 
                                                    "iso_value", "iso_stderr"), colnames(cond1data))
                              colnames(cond1data)[matchIndex] <- paste(colnames(cond1data)[matchIndex], 
                                                                       "_1", sep = "")
                              colnames(cond1data)[which(colnames(cond1data) == 
                                                          "IF")] <- "IF1"
                              matchIndex <- match(c("gene_value", "gene_stderr", 
                                                    "iso_value", "iso_stderr"), colnames(cond2data))
                              colnames(cond2data)[matchIndex] <- paste(colnames(cond2data)[matchIndex], 
                                                                       "_2", sep = "")
                              colnames(cond2data)[which(colnames(cond2data) == 
                                                          "IF")] <- "IF2"
                              combinedIso <- dplyr::inner_join(cond1data, cond2data[, 
                                                                                    c("isoform_id", "gene_value_2", "gene_stderr_2", 
                                                                                      "iso_value_2", "iso_stderr_2", "IF2")], by = "isoform_id")
                              combinedIso$condition_1 <- aDF$condition_1
                              combinedIso$condition_2 <- aDF$condition_2
                              return(combinedIso)
                            })
    ps <- foldChangePseudoCount
    isoAnnot$gene_log2_fold_change <- log2((isoAnnot$gene_value_2 + 
                                              ps)/(isoAnnot$gene_value_1 + ps))
    isoAnnot$iso_log2_fold_change <- log2((isoAnnot$iso_value_2 + 
                                             ps)/(isoAnnot$iso_value_1 + ps))
    isoAnnot$gene_q_value <- NA
    isoAnnot$iso_q_value <- NA
    isoAnnot$dIF <- isoAnnot$IF2 - isoAnnot$IF1
    isoAnnot$isoform_switch_q_value <- NA
    isoAnnot$gene_switch_q_value <- NA
    matchVector <- c("isoform_id", "gene_id", "condition_1", 
                     "condition_2", "gene_name", "class_code", "gene_biotype", 
                     "iso_biotype", "gene_overall_mean", "gene_value_1", 
                     "gene_value_2", "gene_stderr_1", "gene_stderr_2", 
                     "gene_log2_fold_change", "gene_q_value", "iso_overall_mean", 
                     "iso_value_1", "iso_value_2", "iso_stderr_1", "iso_stderr_2", 
                     "iso_log2_fold_change", "iso_q_value", "IF_overall", 
                     "IF1", "IF2", "dIF", "isoform_switch_q_value", "gene_switch_q_value")
    matchVector <- na.omit(match(matchVector, colnames(isoAnnot)))
    isoAnnot <- isoAnnot[, matchVector]
  }
  if (!quiet) {
    message("Step 9 of 10: Making switchAnalyzeRlist object...")
  }
  if (TRUE) {
    if (countsSuppled) {
      isoformCountMatrix <- isoformCountMatrix[colnames(isoformRepExpression)]
      dfSwichList <- createSwitchAnalyzeRlist(isoformFeatures = isoAnnot, 
                                              exons = isoformExonStructure, designMatrix = designMatrix, 
                                              isoformCountMatrix = isoformCountMatrix, isoformRepExpression = isoformRepExpression, 
                                              sourceId = "data.frames")
    }
    else {
      dfSwichList <- createSwitchAnalyzeRlist(isoformFeatures = isoAnnot, 
                                              exons = isoformExonStructure, designMatrix = designMatrix, 
                                              isoformRepExpression = isoformRepExpression, 
                                              sourceId = "data.frames")
    }
    if (addAnnotatedORFs & gtfImported) {
      dfSwichList$isoformFeatures$PTC <- isoORF$PTC[match(dfSwichList$isoformFeatures$isoform_id, 
                                                          isoORF$isoform_id)]
      isoORF <- isoORF[which(isoORF$isoform_id %in% isoformRepExpression$isoform_id), 
      ]
      dfSwichList$orfAnalysis <- isoORF
    }
    dfSwichList$isoformRepIF <- isoformRepIF[, c("isoform_id", 
                                                 designMatrix$sampleID)]
    if (addIsoformNt) {
      dfSwichList$ntSequence <- isoformNtSeq[which(names(isoformNtSeq) %in% 
                                                     dfSwichList$isoformFeatures$isoform_id)]
    }
  }
  if (!quiet) {
    message("Step 10 of 10: Guestimating differential usage...")
  }
  if (estimateDifferentialGeneRange & !quiet) {
    localEstimate <- estimateDifferentialRangeREPEATED(switchAnalyzeRlist = dfSwichList, designMatrixWITHIDs = designMatrixWITHIDs)
    if (!is.null(localEstimate)) {
      message("    The GUESSTIMATED number of genes with differential isoform usage are:")
      print(localEstimate)
    }
    else {
      message("    The estimation of DTU failed. Please proceed with the normal workflow.")
    }
  }
  else {
    if (!quiet) {
      message("    Skipping due to the \"estimateDifferentialGeneRange\" argument...")
    }
  }
  if (!quiet) {
    message("Done\n")
  }
  return(dfSwichList)
}

#Use of function. Ensure you use the same ensembl/encode version for exon annotations and nucleotide fasta 

SwitchList <- importRdataRM(
  isoformCountMatrix   = salmonCounts,
  designMatrix         = myDesign,
  designMatrixWITHIDs = myDesignwithIDs,
  isoformExonAnnoation = "Homo_sapiens.GRCh38.115.chr_patch_hapl_scaff.gtf.gz",
  isoformNtFasta       = "Homo_sapiens.GRCh38.cdna.all.fa.gz",
  fixStringTieAnnotationProblem = TRUE,
  comparisonsToMake = contrasts_to_make,
  ignoreAfterPeriod = TRUE,
  ignoreAfterSpace = TRUE,
  ignoreAfterBar = TRUE,
  showProgress = TRUE,
  removeNonConvensionalChr = TRUE
)

#function to run SatuRn with repeated measures

extractSwitchPairs <- IsoformSwitchAnalyzeR:::extractSwitchPairs

isoformSwitchTestSatuRnRM <- function(switchAnalyzeRlist, specialDesign, alpha = 0.05, dIFcutoff = 0.1, 
                                      reduceToSwitchingGenes = TRUE, reduceFurtherToGenesWithConsequencePotential = TRUE, 
                                      onlySigIsoforms = FALSE, keepIsoformInAllConditions = TRUE, 
                                      diagplots = TRUE, showProgress = TRUE, quiet = FALSE) 
{
  if (TRUE) {
    if (class(switchAnalyzeRlist) != "switchAnalyzeRlist") {
      stop(paste("The object supplied to 'switchAnalyzeRlist'", 
                 "must be a 'switchAnalyzeRlist'"))
    }
    if (switchAnalyzeRlist$sourceId == "preDefinedSwitches") {
      stop(paste("The switchAnalyzeRlist is made from pre-defined isoform switches", 
                 "which means it is made without defining conditions (as it should be).", 
                 "\nThis also means it cannot be used to test for new isoform switches -", 
                 "if that is your intention you need to create a new", 
                 "switchAnalyzeRlist with the importRdata() function and try again.", 
                 sep = " "))
    }
    if (!is.logical(reduceToSwitchingGenes)) {
      stop(paste("The argument supplied to 'reduceToSwitchingGenes'", 
                 "must be an a logic"))
    }
    if (dIFcutoff < 0 | dIFcutoff > 1) {
      stop("The dIFcutoff must be in the interval [0,1].")
    }
    if (reduceToSwitchingGenes) {
      if (alpha < 0 | alpha > 1) {
        stop("The alpha parameter must be between 0 and 1 ([0,1]).")
      }
      if (alpha > 0.05) {
        warning(paste("Most journals and scientists consider an alpha", 
                      "larger than 0.05 untrustworthy. We therefore recommend", 
                      "using alpha values smaller than or equal to 0.05"))
      }
    }
    if (is.null(switchAnalyzeRlist$isoformCountMatrix)) {
      stop(paste("An isoform replicate count matrix is nessecary for using", 
                 "the satuRn approach - please reinitalize the", 
                 "swithcAnalyzeRlist object with one of the import*()", 
                 "functions and try again."))
    }
    if (any(switchAnalyzeRlist$conditions$nrReplicates == 
            1)) {
      stop(paste("A statistical test cannot be performed without replicates.", 
                 "Please remove all conditions with only 1 replicate and try again.", 
                 "\nThis can either be done before creating the switchAnalyzeRlist", 
                 "in the first place or with the subsetSwitchAnalyzeRlist() function", 
                 sep = " "))
    }
    comparisonsToMake <- unique(switchAnalyzeRlist$isoformFeatures[, 
                                                                   c("condition_1", "condition_2")])
    nConditions <- length(unique(switchAnalyzeRlist$designMatrix$condition))
    oneWayData <- nConditions <= 2
    if (all(switchAnalyzeRlist$conditions$nrReplicates <= 
            5)) {
      warning(paste("You seem to have few replicates. We therfore recomend you use isoformSwitchTestDEXSeq() instead."))
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 1 of 4: Creating SummarizedExperiment data object...")
    }
    localDesign <- specialDesign
    localDesign$condition <- factor(localDesign$condition, 
                                    levels = unique(localDesign$condition))
    if (ncol(localDesign) > 2) {
      for (i in 3:ncol(localDesign)) {
        if (class(localDesign[, i]) %in% c("numeric", 
                                           "integer")) {
          if (uniqueLength(localDesign[, i]) * 2 <= length(localDesign[, 
                                                                       i])) {
            localDesign[, i] <- factor(localDesign[, 
                                                   i])
          }
        }
      }
    }
    localFormula <- "~ 0 + condition"
    if (ncol(localDesign) > 2) {
      localFormula <- paste(localFormula, "+", paste(colnames(localDesign)[3:ncol(localDesign)], 
                                                     collapse = " + "), sep = " ")
    }
    localFormula <- as.formula(localFormula)
    localModel <- model.matrix(localFormula, data = localDesign)
    indexToModify <- 1:nConditions
    colnames(localModel)[indexToModify] <- gsub(pattern = "^condition", 
                                                replacement = "", x = colnames(localModel)[indexToModify])
    localCount <- switchAnalyzeRlist$isoformCountMatrix[which(switchAnalyzeRlist$isoformCountMatrix$isoform_id %in% 
                                                                switchAnalyzeRlist$isoformFeatures$isoform_id), ]
    rownames(localCount) <- localCount$isoform_id
    localCount$gene_id <- switchAnalyzeRlist$isoformFeatures$gene_id[match(localCount$isoform_id, 
                                                                           switchAnalyzeRlist$isoformFeatures$isoform_id)]
    txInfo <- localCount[, c("isoform_id", "gene_id")]
    localCount <- localCount[, setdiff(colnames(localCount), 
                                       c("isoform_id", "gene_id"))]
    rownames(localDesign) <- localDesign$sampleID
    sumExp <- SummarizedExperiment::SummarizedExperiment(assays = list(counts = localCount), 
                                                         colData = localDesign, rowData = txInfo)
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 2 of 4: Fitting linear models...")
    }
    sumExp <- satuRn::fitDTU(object = sumExp, formula = localFormula, 
                             parallel = FALSE, BPPARAM = BiocParallel::bpparam(), 
                             verbose = showProgress)
  }
  if (TRUE) {
    if (!quiet) {
      message("Step 3 of 4: Testing pairwise comparison(s)...")
    }
    L <- matrix(0, ncol = nrow(comparisonsToMake), nrow = ncol(localModel))
    rownames(L) <- colnames(localModel)
    colnames(L) <- paste0("Contrast_", seq_len(ncol(L)))
    for (i in 1:ncol(L)) {
      L[match(comparisonsToMake[i, ], rownames(L)), i] <- c(-1, 
                                                            1)
    }
    sumExp <- satuRn::testDTU(object = sumExp, contrasts = L, 
                              diagplot1 = diagplots, diagplot2 = diagplots, sort = FALSE)
  }
  if (TRUE) {
    if (!quiet) {
      message("\nStep 4 of 4: Preparing output...")
    }
    resultOfPairwiseTest <- rowData(sumExp)[grep("fitDTUResult", 
                                                 names(rowData(sumExp)))]
    for (i in 1:ncol(resultOfPairwiseTest)) {
      resultOfPairwiseTest[[i]]$condition_1 <- comparisonsToMake$condition_1[i]
      resultOfPairwiseTest[[i]]$condition_2 <- comparisonsToMake$condition_2[i]
      resultOfPairwiseTest[[i]]$isoform_id <- rowData(sumExp)$isoform_id
    }
    empirical_succeed <- unlist(lapply(resultOfPairwiseTest, 
                                       function(i) {
                                         sum(!is.na(i$pval))
                                       }))
    if (any(empirical_succeed < 500)) {
      warning("Empirical adjustment of p-values failed, continuing analysis with raw p-values \n")
      for (i in 1:ncol(resultOfPairwiseTest)) {
        resultOfPairwiseTest[[i]]$padj <- resultOfPairwiseTest[[i]]$regular_FDR
      }
    }
    else {
      for (i in 1:ncol(resultOfPairwiseTest)) {
        resultOfPairwiseTest[[i]]$padj <- resultOfPairwiseTest[[i]]$empirical_FDR
      }
    }
    resultOfPairwiseTest <- S4Vectors::do.call(S4Vectors::rbind, 
                                               resultOfPairwiseTest)
    rownames(resultOfPairwiseTest) <- NULL
    resultOfPairwiseTest$iso_ref <- switchAnalyzeRlist$isoformFeatures$iso_ref[match(stringr::str_c(resultOfPairwiseTest$isoform_id, 
                                                                                                    resultOfPairwiseTest$condition_1, resultOfPairwiseTest$condition_2), 
                                                                                     stringr::str_c(switchAnalyzeRlist$isoformFeatures$isoform_id, 
                                                                                                    switchAnalyzeRlist$isoformFeatures$condition_1, 
                                                                                                    switchAnalyzeRlist$isoformFeatures$condition_2))]
    resultOfPairwiseTest <- resultOfPairwiseTest[which(!is.na(resultOfPairwiseTest$iso_ref)), 
    ]
    resultOfPairwiseTest$gene_ref <- switchAnalyzeRlist$isoformFeatures$gene_ref[match(resultOfPairwiseTest$iso_ref, 
                                                                                       switchAnalyzeRlist$isoformFeatures$iso_ref)]
    myDiff <- setdiff(colnames(resultOfPairwiseTest), c("iso_ref", 
                                                        "gene_ref", "isoform_id"))
    resultOfPairwiseTest <- resultOfPairwiseTest[, c("iso_ref", 
                                                     "gene_ref", "isoform_id", myDiff)]
    if (nrow(resultOfPairwiseTest) == 0) {
      stop("Something went wrong - please contact developers")
    }
  }
  if (TRUE) {
    if (!quiet) {
      message("Result added switchAnalyzeRlist")
    }
    switchAnalyzeRlist$isoformFeatures$gene_switch_q_value <- NA
    switchAnalyzeRlist$isoformFeatures$isoform_switch_q_value <- NA
    geneQlevel <- sapply(X = split(resultOfPairwiseTest$padj, 
                                   resultOfPairwiseTest$gene_ref), FUN = function(x) {
                                     min(c(1, x), na.rm = TRUE)
                                   })
    switchAnalyzeRlist$isoformFeatures$gene_switch_q_value <- geneQlevel[match(switchAnalyzeRlist$isoformFeatures$gene_ref, 
                                                                               names(geneQlevel))]
    switchAnalyzeRlist$isoformFeatures$isoform_switch_q_value <- resultOfPairwiseTest$padj[match(switchAnalyzeRlist$isoformFeatures$iso_ref, 
                                                                                                 resultOfPairwiseTest$iso_ref)]
    switchAnalyzeRlist$isoformSwitchAnalysis <- resultOfPairwiseTest
    if (reduceToSwitchingGenes) {
      if (reduceFurtherToGenesWithConsequencePotential) {
        tmp <- extractSwitchPairs(switchAnalyzeRlist, 
                                  alpha = alpha, dIFcutoff = dIFcutoff, onlySigIsoforms = onlySigIsoforms)
        combinedGeneIDsToKeep <- unique(tmp$gene_ref)
      }
      else {
        isoResTest <- any(!is.na(switchAnalyzeRlist$isoformFeatures$isoform_switch_q_value))
        if (isoResTest) {
          combinedGeneIDsToKeep <- switchAnalyzeRlist$isoformFeatures$gene_ref[which(switchAnalyzeRlist$isoformFeatures$isoform_switch_q_value < 
                                                                                       alpha & abs(switchAnalyzeRlist$isoformFeatures$dIF) > 
                                                                                       dIFcutoff)]
        }
        else {
          combinedGeneIDsToKeep <- switchAnalyzeRlist$isoformFeatures$gene_ref[which(switchAnalyzeRlist$isoformFeatures$gene_switch_q_value < 
                                                                                       alpha & abs(switchAnalyzeRlist$isoformFeatures$dIF) > 
                                                                                       dIFcutoff)]
        }
      }
      if (length(combinedGeneIDsToKeep) == 0) {
        stop(paste("No signifcant switches were found with the supplied cutoffs", 
                   "whereby we cannot reduce the switchAnalyzeRlist to only", 
                   "significant genes (with consequence potential)"))
      }
      if (keepIsoformInAllConditions) {
        combinedGeneIDsToKeep <- switchAnalyzeRlist$isoformFeatures$gene_id[which(switchAnalyzeRlist$isoformFeatures$gene_ref %in% 
                                                                                    combinedGeneIDsToKeep)]
        switchAnalyzeRlist <- subsetSwitchAnalyzeRlist(switchAnalyzeRlist, 
                                                       switchAnalyzeRlist$isoformFeatures$gene_id %in% 
                                                         combinedGeneIDsToKeep)
      }
      if (!keepIsoformInAllConditions) {
        switchAnalyzeRlist <- subsetSwitchAnalyzeRlist(switchAnalyzeRlist, 
                                                       switchAnalyzeRlist$isoformFeatures$gene_ref %in% 
                                                         combinedGeneIDsToKeep)
      }
    }
  }
  if (!quiet) {
    message("Done")
  }
  return(switchAnalyzeRlist)
}

#Modified version of the analysis part 1 function (that uses the modified SatuRn function) and performs the differential analysis

isoformSwitchAnalysisPart1RM <- function (switchAnalyzeRlist, specialDesign, genomeObject = NULL, pathToGTF = NULL, 
                                          prepareForWebServers, pathToOutput = getwd(), outputSequences = TRUE, 
                                          quiet = FALSE) 
{
  isConditional <- switchAnalyzeRlist$sourceId != "preDefinedSwitches"
  nrAnalysis <- 3
  if (class(switchAnalyzeRlist) != "switchAnalyzeRlist") {
    stop("The object supplied to 'switchAnalyzeRlist' must be a 'switchAnalyzeRlist'")
  }
  if (TRUE) {
    if (is.null(switchAnalyzeRlist$ntSequence)) {
      if (is.null(genomeObject)) {
        stop(paste("Since the switchAnalyzeRlist does not contain the", 
                   "transcript sequences the BSgenome argument must be used.", 
                   "\nIf you used importRdata() to generate the switchAnalyzeRlist", 
                   "consider using the isoformNtFasta argument instead (recomended).", 
                   sep = " "))
      }
      else if (class(genomeObject) != "BSgenome") {
        stop("The genomeObject argument must be a BSgenome")
      }
    }
    else {
      if (!is.null(genomeObject)) {
        warning(paste0("Since isoform sequences are already annotated in the switchAnalyzeRlist", 
                       "\n   these will be used (meaning the 'genomeObject' argument will be ignored."))
        genomeObject <- NULL
      }
    }
    if (is.null(switchAnalyzeRlist$orfAnalysis)) {
      if (is.null(pathToGTF)) {
        stop("When ORFs are not annotated you must supply the GTF with known annotation to the 'pathToGTF' argument.")
      }
    }
  }
  if (isConditional) {
    switchAnalyzeRlist <- preFilter(switchAnalyzeRlist = switchAnalyzeRlist, 
                                    removeSingleIsoformGenes = TRUE, quiet = TRUE)
  }
  if (TRUE) {
    if (isConditional) {
      if (!quiet) {
        message(paste("Step 1 of", nrAnalysis, ": Detecting isoform switches...", 
                      sep = " "))
      }
      if (any(switchAnalyzeRlist$conditions$nrReplicates > 
              5)) {
        
        specialDesign <- specialDesign
        switchAnalyzeRlist <- isoformSwitchTestSatuRnRM(switchAnalyzeRlist, specialDesign,
                                                        reduceToSwitchingGenes = FALSE, reduceFurtherToGenesWithConsequencePotential = FALSE, 
                                                        onlySigIsoforms = FALSE, keepIsoformInAllConditions = TRUE, 
                                                        diagplots = TRUE, showProgress = TRUE, quiet = FALSE)
      }
      else {
        switchAnalyzeRlist <- isoformSwitchTestDEXSeq(switchAnalyzeRlist, 
                                                      reduceToSwitchingGenes = FALSE, quiet = TRUE)
      }
      if (nrow(switchAnalyzeRlist$isoformSwitchAnalysis) == 
          0) {
        stop("No isoform switches were identified with the current cutoffs.")
      }
    }
    else {
      if (!quiet) {
        message(paste("Step 1 of", nrAnalysis, ": No isoform switch detection was performed (since isoform switches were pre-defined)...", 
                      sep = " "))
      }
    }
  }
  if (is.null(switchAnalyzeRlist$orfAnalysis)) {
    if (!quiet) {
      message(paste("Step 2 of", nrAnalysis, ": Adding and predicting open reading frames", 
                    sep = " "))
    }
    switchAnalyzeRlist <- addORFfromGTF(switchAnalyzeRlist = switchAnalyzeRlist, 
                                        pathToGTF = pathToGTF, quiet = TRUE)
    if (any(switchAnalyzeRlist$orfAnalysis$orf_origin == 
            "not_annotated_yet")) {
      switchAnalyzeRlist <- analyzeNovelIsoformORF(switchAnalyzeRlist = switchAnalyzeRlist, 
                                                   analysisAllIsoformsWithoutORF = TRUE, genomeObject = genomeObject)
    }
  }
  if (!quiet) {
    message(paste("Step 3 of", nrAnalysis, ": Extracting (and outputting) sequences", 
                  sep = " "))
  }
  switchAnalyzeRlist <- extractSequence(switchAnalyzeRlist = switchAnalyzeRlist, 
                                        genomeObject = genomeObject, onlySwitchingGenes = TRUE, 
                                        extractNTseq = TRUE, extractAAseq = TRUE, addToSwitchAnalyzeRlist = TRUE, 
                                        writeToFile = outputSequences, removeLongAAseq = prepareForWebServers, 
                                        alsoSplitFastaFile = prepareForWebServers, pathToOutput = pathToOutput, 
                                        quiet = TRUE)
  if (!quiet) {
    message("\nThe number of isoform switches found were:")
    print(extractSwitchSummary(switchAnalyzeRlist))
    if (outputSequences) {
      message(paste("The nucleotide and amino acid sequences of these isoforms", 
                    "have been outputted to the supplied directory.", 
                    "\nThese sequences enabling external analysis of", 
                    "protein domians (Pfam), coding potential (CPAT/CPC2) or", 
                    "signal peptides (SignalIP).", "\nSee ?analyzeCPAT, ?analyzeCPC2, ?analyzePFAM or?analyzeSignalIP", 
                    "(under details) for suggested ways of running these three tools.", 
                    sep = " "))
    }
  }
  return(switchAnalyzeRlist)
}

#Use of the function

SwitchList <- isoformSwitchAnalysisPart1RM(
  switchAnalyzeRlist   = SwitchList,
  specialDesign = myDesignwithIDs,
  pathToOutput = 'switchoutput/',
  outputSequences      = TRUE,
  prepareForWebServers = TRUE
)

#sequence (AA and nt) extraction for use of tools to identify consequences

extractSequence(
  SwitchList, 
  pathToOutput = 'switchoutput/',
  dIFcutoff = 0,
  alpha = 0.05,
  writeToFile = TRUE,
  removeShortAAseq = FALSE,
  removeLongAAseq = FALSE
)

#Addition of consequence information. Note: the part 2 function native to IsoformSwitchAnalyzeR does not currently support NetSurfp3, hence why I've done individually

SwitchList <- analyzeCPC2(
  switchAnalyzeRlist   = SwitchList,
  pathToCPC2resultFile = 'CPC2.txt',
  removeNoncodinORFs   = TRUE
)

SwitchList <- analyzePFAM(
  switchAnalyzeRlist   = SwitchList,
  pathToPFAMresultFile = 'pfam.txt'
)

SwitchList <- analyzeSignalP(
  switchAnalyzeRlist   = SwitchList,
  pathToSignalPresultFile = 'SignalP.txt'
)

SwitchList <- analyzeNetSurfP3(
  switchAnalyzeRlist   = SwitchList,
  pathToNetSurfP3resultFile = 'netsurfp.csv'
)

SwitchList <- analyzeDeepTMHMM(
  switchAnalyzeRlist   = SwitchList,
  pathToDeepTMHMMresultFile = 'DeepTMHMM.gff3'
)

SwitchList <- analyzeDeepLoc2(
  switchAnalyzeRlist   = SwitchList,
  pathToDeepLoc2resultFile = 'results.csv'
)

#analyse using the input data above

SwitchList <- analyzeSwitchConsequences(
  SwitchList,
  dIFcutoff = 0,
  alpha = 0.05,
  removeNonConseqSwitches = FALSE,
  consequencesToAnalyze = c("intracellular_region_length", "extracellular_region_length", "intracellular_region_count", "extracellular_region_count", "isoform_topology", "sub_cell_shift_to_Extracellular", "sub_cell_shift_to_nucleus", "sub_cell_shift_to_cytoplasm", "sub_cell_shift_to_cell_membrane", "sub_cell_location", "signal_peptide_identified", "ORF_seq_similarity", "IDR_type", "IDR_length", "IDR_identified", "genomic_domain_position", "domain_length", "domain_isotype", "domains_identified", "NMD_status", "tss", "tts", "last_exon", "isoform_seq_similarity", "isoform_length", "exon_number", "intron_structure", "coding_potential")
)

#saving of switchlist

saveRDS(SwitchList, file = "switchoutput/SwitchList.rds")
