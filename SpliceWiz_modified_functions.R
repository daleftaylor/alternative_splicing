
#Modified functions for SpliceWiz to allow for repeated measures and multiple co-variates

options(repos = c(CRAN = "https://cloud.r-project.org"))

library(SpliceWiz)
library(edgeR)
library(limma)
library(dplyr)
library(openxlsx)
library(data.table)
library(HDF5Array)
library(SingleCellExperiment) 
library(zellkonverter)        
library(Matrix)                
library(Biobase)           
library(tidyr)
library(scran)
library(devtools)

#Build SpliceWiz reference as normal (ensure same ensembl version as your alignment)

buildFullRef(
  reference_path = "~/SpliceWiz/Reference",
  fasta = "~/Homo_sapiens.GRCh38.dna.primary_assembly.fa",
  gtf = "~/Homo_sapiens.GRCh38.114.gtf",
  genome_type = "hg38",
  ontologySpecies = "Homo sapiens",
  use_STAR_mappability = TRUE,
  n_threads = 20
)

#process aligned to genome BAM files as normal

ref_path = "~/SpliceWiz/Reference"

bams <- findBAMS("~/BAM_files", level = 1)

bamfilespath <- bams$path
sample_dirs <- dirname(bams$path)
print(head(bams$path, 5))
samplenames <- sub(".*_(\\d+)$", "\\1", basename(sample_dirs))
print(head(samplenames,5))

processBAM(
  bamfiles = bamfilespath,
  sample_names = samplenames,
  reference_path = ref_path,
  output_path = "~/SpliceWiz/pb_output",
  n_threads = 20,
  useOpenMP = TRUE
)

#Collate data as normal

expr <- findSpliceWizOutput("~/SpliceWiz/pb_output")

collateData(
  Experiment = expr,
  reference_path = ref_path,
  output_path = "~/SpliceWiz/NxtSE_output",
  n_threads = 20
)

se <- makeSE("~/SpliceWiz/NxtSE_output")

saveHDF5SummarizedExperiment(
  se,
  dir = "SE",
  replace = TRUE
)

#filter SE object as normal

se.filtered <- se[applyFilters(se),]

saveHDF5SummarizedExperiment(
  se.filtered,
  dir = "SE_filtered",
  replace = TRUE
)

se_filt <- loadHDF5SummarizedExperiment("SE_filtered")

desired_order <- rownames(colData(se_filt))

#prepare sampledata object with your co-variates and sample IDs
sampledata <- read.xlsx("sampledata.xlsx")

#ensure order of samples and sampledata is the same (i.e., your alignment files might be ordered numerically)
sampledata <- sampledata[match(desired_order, sampledata$sample), ]

#add factors to your se object
colData(se_filt)$time <- sampledata$time
colData(se_filt)$Sex <- sampledata$Sex
colData(se_filt)$id <- sampledata$SAMPLE.ID

#Modified function to allow multiple co-variates and blocking by participant ID

.ASE_contrast_expr_fix <- function (se, test_factor, test_nom, test_denom, batch1, batch2) {
  countData <- as.matrix(rbind(assay(se, "Included"), assay(se, 
                                                            "Excluded")))
  rowData <- as.data.frame(rowData(se))
  colData <- colData(se)
  rownames(colData) <- colnames(se)
  colnames(countData) <- rownames(colData)
  rownames(countData) <- c(paste(rowData$EventName, "Included", 
                                 sep = "."), paste(rowData$EventName, "Excluded", sep = "."))
  condition_factor <- factor(colData[, test_factor])
  if (batch2 != "") {
    batch2_factor <- colData[, batch2]
    batch1_factor <- colData[, batch1]
    design1 <- model.matrix(~0 + batch1_factor + batch2_factor + 
                              condition_factor)
  }
  else if (batch1 != "") {
    batch1_factor <- colData[, batch1]
    design1 <- model.matrix(~0 + batch1_factor + condition_factor)
  }
  else {
    design1 <- model.matrix(~0 + condition_factor)
  }
  contrast <- rep(0, ncol(design1))
  contrast_a <- paste0("condition_factor", test_nom)
  contrast_b <- paste0("condition_factor", test_denom)
  contrast[which(colnames(design1) == contrast_b)] <- -1
  contrast[which(colnames(design1) == contrast_a)] <- 1
  return(list(design1 = design1, countData = countData, contrast = contrast))
}

#Modified function to allow multiple co-variates and blocking by participant ID

.ASE_limma_contrast_blocked <- function(se, test_factor, test_nom, test_denom, 
                                        batch1 = "", batch2 = "", blocking) {
  in_data <- .ASE_contrast_expr_fix(se, test_factor, test_nom, test_denom, batch1, batch2)
  
  countData_use <- limma::voom(in_data$countData, in_data$design1, lib.size = 1)
  
  blocking_fct <- factor(colData(se)[[blocking]])
  
  if (!is.null(blocking)) {
    corfit <- limma::duplicateCorrelation(in_data$countData, in_data$design1, block = blocking_fct)
    fit <- limma::lmFit(countData_use$E, design = in_data$design1, block = blocking_fct, correlation = corfit$consensus.correlation)
    
  } else {
    fit <- limma::lmFit(countData_use$E, design = in_data$design1)
  }
  
  # Fit contrasts
  fit <- limma::contrasts.fit(fit, in_data$contrast)
  fit <- limma::eBayes(fit)
  
  # Extract results
  res <- limma::topTable(fit, number = nrow(countData_use$E))
  res$EventName <- rownames(res)
  res$AveExpr <- res$AveExpr - min(res$AveExpr)
  res <- as.data.table(res)
  
  rm(fit, in_data, countData_use)
  gc()
  
  return(res)
}

#Modified function to allow multiple co-variates and blocking by participant ID

.ASE_limma_contrast_ASE_blocked <- function(se, test_factor, test_nom, test_denom, batch1, batch2, blocking) {
  
  in_data <- SpliceWiz:::.ASE_contrast_ASE(se, test_factor, test_nom, test_denom, batch1, batch2)
  
  print(colnames(in_data$countData))
  
  blocking_fct <- factor(colData(se)[[blocking]])
  
  countData_use <- limma::voom(in_data$countData, in_data$design1, lib.size = 1)
  
  expected_colnames <- colnames(countData_use$E)
  
  if (!all(expected_colnames == rownames(colData(se)))) {
    message("Realigning colData(se) to match sample layout of countData")
    se <- se[, gsub("\\.(Included|Excluded)$", "", expected_colnames)]
    rownames(colData(se)) <- expected_colnames
  }
  
  #Create blocking factor and check names
  blocking_fct <- factor(colData(se)[[blocking]])
  names(blocking_fct) <- rownames(colData(se))
  
  print(blocking_fct)
  
  #Sanity check: blocking factor names match expression matrix colnames
  stopifnot(identical(names(blocking_fct), colnames(countData_use$E)))
  
  if (!is.null(blocking)) {
    corfit <- limma::duplicateCorrelation(in_data$countData, in_data$design1, block = blocking_fct)
    fit <- limma::lmFit(countData_use$E, design = in_data$design1, block = blocking_fct, correlation = corfit$consensus.correlation)
  } else {
    fit <- limma::lmFit(countData_use$E, design = in_data$design1)
  }
  
  fit <- limma::contrasts.fit(fit, in_data$contrast)
  fit <- limma::eBayes(fit)
  
  res <- limma::topTable(fit, number = nrow(countData_use$E))
  res$EventName <- rownames(res)
  res$AveExpr <- res$AveExpr - min(res$AveExpr)
  res <- as.data.table(res)
  rm(fit, in_data, countData_use)
  gc()
  return(res)
}

#Modified function to allow multiple co-variates and blocking by participant ID

ASE_limma_blocked <- function(se, 
                              test_factor, 
                              test_nom, 
                              test_denom, 
                              batch1 = "", 
                              batch2 = "", 
                              blocking,
                              IRmode = c("all", "annotated", "annotated_binary"), 
                              filter_antiover = TRUE, 
                              filter_antinear = FALSE) {
  
  SpliceWiz:::.ASE_check_args(colData(se), test_factor, test_nom, test_denom, batch1, batch2)
  
  IRmode <- match.arg(IRmode)
  
  se_use <- SpliceWiz:::.ASE_filter(se, filter_antiover, filter_antinear, IRmode)
  
  if (nrow(se_use) == 0) 
    SpliceWiz:::.log("No events for ASE analysis after filtering")
  
  SpliceWiz:::.log("Performing limma contrast for included / excluded counts separately", "message")
  
  #Call modified .ASE_limma_contrast with blocking
  res.limma2 <- .ASE_limma_contrast_blocked(se_use, test_factor, test_nom, test_denom, batch1, batch2, blocking)
  
  res.inc <- res.limma2[grepl(".Included", get("EventName"))]
  res.inc[, `:=`(c("EventName"), sub(".Included", "", get("EventName"), fixed = TRUE))]
  res.inc <- res.inc[get("AveExpr") > 1]
  
  res.exc <- res.limma2[grepl(".Excluded", get("EventName"))]
  res.exc[, `:=`(c("EventName"), sub(".Excluded", "", get("EventName"), fixed = TRUE))]
  res.exc <- res.exc[get("AveExpr") > 1]
  
  SpliceWiz:::.log("Performing limma contrast for included / excluded counts together", "message")
  
  rowData <- as.data.frame(rowData(se_use))
  se_use <- se_use[rowData$EventName %in% res.inc$EventName & rowData$EventName %in% res.exc$EventName, ]
  
  #Call modified .ASE_limma_contrast_ASE with blocking
  res.ASE <- .ASE_limma_contrast_ASE_blocked(se_use, test_factor, test_nom, test_denom, batch1, batch2, blocking)
  
  res.ASE[res.inc, on = "EventName", `:=`(paste("Inc", colnames(res.inc)[seq_len(6)], sep = "."), 
                                          list(get("i.logFC"), get("i.AveExpr"), get("i.t"), get("i.P.Value"), get("i.adj.P.Val"), get("i.B")))]
  
  res.ASE[res.exc, on = "EventName", `:=`(paste("Exc", colnames(res.exc)[seq_len(6)], sep = "."), 
                                          list(get("i.logFC"), get("i.AveExpr"), get("i.t"), get("i.P.Value"), get("i.adj.P.Val"), get("i.B")))]
  
  setorderv(res.ASE, "B", order = -1)
  
  res.ASE <- SpliceWiz:::.ASE_add_diag(res.ASE, se_use, test_factor, test_nom, test_denom)
  
  return(res.ASE)
}

#Use of functions to call specific contrasts (e.g., timepoints relative to PRE in a time course experiment). NOTE: this is limma so adjustment is by BH and within each contrast. If you'd like to apply a global adjustment, unlist and unite the output excel/dataframe and apply a BH correction across the raw p-values.

result1 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "MID",
  test_denom = "PRE"
)

result2 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "POST",
  test_denom = "PRE"
)

result3 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "threeH",
  test_denom = "PRE"
)

result4 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "sixH",
  test_denom = "PRE"
)

result5 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "nineH",
  test_denom = "PRE"
)

result6 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "twelveH",
  test_denom = "PRE"
)

result7 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "twentyfourH",
  test_denom = "PRE"
)

result8 <- ASE_limma_blocked(
  se_filt,
  batch1 = "Sex",
  blocking = "id",
  test_factor = "time",
  test_nom = "fourtyeightH",
  test_denom = "PRE"
)

openxlsx::write.xlsx(list("MIDvsPRE" = result1,
                          "POSTvsPRE" = result2,
                          "H3sPRE" = result3,
                          "H6vsPRE" = result4,
                          "H9vsPRE" = result5,
                          "H12vsPRE" = result6,
                          "H24vsPRE" = result7,
                          "H48vsPRE" = result8),
                     file = "SpliceWiz_output.xlsx")
