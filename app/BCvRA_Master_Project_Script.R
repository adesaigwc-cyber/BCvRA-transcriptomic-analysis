# =====================================================================
# B.C.v.R.A. MASTER ANALYSIS SCRIPT
# Breast cancer (GSE5462; letrozole) and rheumatoid arthritis (GSE45867)
#
# Compiled from recovered RStudio command history and prior project context.

# ===================================================================

# ---- 0. Setup ---------------------------------------------------------
# Result Dir
#-- Update your project path here. use PWD from terminal.
setwd("/Users/ronakdesai/Documents/dev/Aanya/BCvRA-transcriptomic-analysis")
outdir <- "BCvRA_Results"
message("Updated working directory: ", getwd())
outdir <- file.path(getwd(), "results", "BCvRA_Results")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# Raise download timeout so large annotation packages do not time out mid-transfer.
options(timeout = max(1800, getOption("timeout")))
options(install.packages.check.source = "no")

# Install missing CRAN packages, if needed.
cran_packages <- c("ggplot2", "pheatmap", "dplyr", "gridExtra", "ggrepel")
missing_cran <- cran_packages[!vapply(cran_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_cran) > 0) {
  install.packages(missing_cran, type = "binary")
}

# Include GO.db explicitly since clusterProfiler depends on it.
bioc_packages <- c(
  "GEOquery", "limma", "hgu133a.db", "hgu133plus2.db",
  "AnnotationDbi", "org.Hs.eg.db", "GO.db", "clusterProfiler"
)
missing_bioc <- bioc_packages[!vapply(bioc_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_bioc) > 0) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", type = "binary")
  }
  
  # Annotation .db packages ship as source archives on Bioconductor (no compiler needed).
  annot_pkgs <- intersect(
    c("org.Hs.eg.db", "GO.db", "hgu133a.db", "hgu133plus2.db"),
    missing_bioc
  )
  other_bioc <- setdiff(missing_bioc, annot_pkgs)
  
  if (length(other_bioc) > 0) {
    BiocManager::install(other_bioc, type = "binary", ask = FALSE, update = FALSE)
  }
  
  for (pkg in annot_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      BiocManager::install(pkg, ask = FALSE, update = FALSE)
    }
  }
}

# Verify all required packages installed before loading libraries.
all_required <- c(cran_packages, bioc_packages)
still_missing <- all_required[!vapply(all_required, requireNamespace, logical(1), quietly = TRUE)]
if (length(still_missing) > 0) {
  stop(
    "Package installation incomplete. Missing: ",
    paste(still_missing, collapse = ", "),
    "\nRe-run the script to retry any timed-out annotation downloads."
  )
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(ggplot2)
  library(pheatmap)
  library(dplyr)
  library(gridExtra)
  library(ggrepel)
  library(hgu133a.db)
  library(hgu133plus2.db)
  library(AnnotationDbi)
})

# =====================================================================
# PART A. BREAST CANCER: GSE5462 (LETROZOLE)
# =====================================================================

# A1. Retrieve GEO matrix and metadata
bc_gset <- getGEO("GSE5462", GSEMatrix = TRUE)
bc_eset <- bc_gset[[1]]

if (inherits(bc_eset, "RangedSummarizedExperiment")) {
  pdata <- as.data.frame(SummarizedExperiment::colData(bc_eset))
  expr <- as.matrix(SummarizedExperiment::assay(bc_eset, 1))
} else {
  pdata <- Biobase::pData(bc_eset)
  expr <- Biobase::exprs(bc_eset)
}

# A2. Identify time point and patient from the sample metadata.
pdata$time <- ifelse(grepl("pretreatment", pdata$title, ignore.case = TRUE), "Before", "After")
pdata$time <- factor(pdata$time, levels = c("Before", "After"))
pdata$patient <- sub("^([0-9]+)[AB].*$", "\\1", as.character(pdata$characteristics_ch1))
pdata$patient <- factor(pdata$patient)
stopifnot(all(c("Before", "After") %in% levels(pdata$time)))
print(table(pdata$patient, pdata$time))

# Confirm one sample per time point for every patient.
bc_pair_table <- table(pdata$patient, pdata$time)
if (!all(bc_pair_table[, "Before"] == 1 & bc_pair_table[, "After"] == 1)) {
  stop("BC pairing check failed: verify patient/time metadata.")
}

# A3. Expression preprocessing.
# Checked: GSE5462 values are raw-scale intensities (median ~91, max ~108,791),
# so log2(expr + 1) followed by quantile normalization is appropriate.
expr_log <- log2(expr + 1)
expr_norm <- normalizeBetweenArrays(expr_log, method = "quantile")

# A4. PCA
bc_pca <- prcomp(t(expr_norm), scale. = FALSE)
bc_var <- 100 * bc_pca$sdev^2 / sum(bc_pca$sdev^2)
bc_pca_data <- data.frame(
  PC1 = bc_pca$x[, 1],
  PC2 = bc_pca$x[, 2],
  Time = pdata$time,
  Patient = pdata$patient
)
bc_pca_plot <- ggplot(bc_pca_data, aes(PC1, PC2, color = Time)) +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    title = "GSE5462: PCA of Expression",
    x = paste0("PC1 (", round(bc_var[1], 2), "%)"),
    y = paste0("PC2 (", round(bc_var[2], 2), "%)")
  )
print(bc_pca_plot)

if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  script_dir <- dirname(rstudioapi::getSourceEditorContext()$path)
  if (nzchar(script_dir)) {
    setwd(script_dir)
  }
}

ggsave(
  filename = file.path(outdir, "BC_GSE5462_PCA.png"),
  plot = bc_pca_plot,
  width = 8,
  height = 6,
  dpi = 300,
  create.dir = TRUE
)

# Helper to extract sample metadata and expression matrix from either
# RangedSummarizedExperiment or ExpressionSet objects returned by getGEO().
extract_geo_data <- function(geo_obj, assay_index = 1L) {
  if (inherits(geo_obj, "RangedSummarizedExperiment")) {
    list(
      pdata = as.data.frame(SummarizedExperiment::colData(geo_obj)),
      expr = as.matrix(SummarizedExperiment::assay(geo_obj, assay_index))
    )
  } else {
    list(
      pdata = Biobase::pData(geo_obj),
      expr = Biobase::exprs(geo_obj)
    )
  }
}

# A5. Paired probe-level differential expression
bc_design <- model.matrix(~time, data = pdata)
bc_corfit <- duplicateCorrelation(expr_norm, bc_design, block = pdata$patient)
bc_fit <- lmFit(expr_norm, bc_design,
                block = pdata$patient,
                correlation = bc_corfit$consensus)
bc_fit <- eBayes(bc_fit)
bc_probe_deg <- topTable(bc_fit, coef = "timeAfter", number = Inf,
                         adjust.method = "BH", sort.by = "P")
bc_probe_deg$ProbeID <- rownames(bc_probe_deg)
write.csv(bc_probe_deg, file.path(outdir, "BC_Probe_Level_Differential_Expression.csv"), row.names = FALSE)

# A6. Probe-to-gene annotation and averaging of multiple probes per symbol
bc_symbols <- as.character(mapIds(hgu133a.db, keys = rownames(expr_norm),
                                  column = "SYMBOL", keytype = "PROBEID", multiVals = "first"))
bc_valid <- !is.na(bc_symbols) & bc_symbols != ""
bc_gene_expr <- avereps(expr_norm[bc_valid, , drop = FALSE], ID = bc_symbols[bc_valid])

bc_gene_design <- model.matrix(~time, data = pdata)
bc_gene_corfit <- duplicateCorrelation(bc_gene_expr, bc_gene_design, block = pdata$patient)
bc_gene_fit <- lmFit(bc_gene_expr, bc_gene_design,
                     block = pdata$patient,
                     correlation = bc_gene_corfit$consensus)
bc_gene_fit <- eBayes(bc_gene_fit)
bc_gene_deg <- topTable(bc_gene_fit, coef = "timeAfter", number = Inf,
                        adjust.method = "BH", sort.by = "P")
bc_gene_deg$GeneSymbol <- rownames(bc_gene_deg)
write.csv(bc_gene_deg, file.path(outdir, "BC_Gene_Level_Differential_Expression.csv"), row.names = FALSE)
cat("BC FDR < .05 genes:", sum(bc_gene_deg$adj.P.Val < .05, na.rm = TRUE), "\n")
cat("BC FDR < .05 and |logFC| >= 1:", sum(bc_gene_deg$adj.P.Val < .05 & abs(bc_gene_deg$logFC) >= 1, na.rm = TRUE), "\n")

# =====================================================================
# PART B. RHEUMATOID ARTHRITIS: GSE45867
# =====================================================================

# B1. Retrieve dataset. RECONSTRUCTED from project context/history.
RA_gse <- getGEO("GSE45867", GSEMatrix = TRUE)
RA_eset <- RA_gse[[1]]
ra_parts <- extract_geo_data(RA_eset, assay_index = 1L)
RA_pdata <- ra_parts$pdata
RA_expr <- ra_parts$expr

# Identify treatment/time/patient from GEO titles. Verify parsing against titles.
RA_pdata$treatment <- ifelse(grepl("Tocilizumab",RA_pdata$title,ignore.case=TRUE),"Tocilizumab",
                             ifelse(grepl("Methotrexate",RA_pdata$title,ignore.case=TRUE),"Methotrexate",NA))
RA_pdata$time <- ifelse(grepl("prior to",RA_pdata$title,ignore.case=TRUE),"Before",
                        ifelse(grepl("after to",RA_pdata$title,ignore.case=TRUE),"After",NA))
RA_pdata$patient <- sub(".*repl ([0-9]+).*", "\\1", RA_pdata$title)
RA_pdata$patient_id <- paste(RA_pdata$treatment,RA_pdata$patient,sep="_")
RA_pdata$time <- factor(RA_pdata$time,levels=c("Before","After"))
print(table(RA_pdata$treatment,RA_pdata$time,useNA="ifany"))
print(table(RA_pdata$patient_id,RA_pdata$time,useNA="ifany"))

# B2. Normalization (checks scale first instead of always applying log2)
RA_vals <- as.vector(RA_expr)
print(summary(RA_vals))
cat("NA values:", sum(is.na(RA_vals)), "\n")
cat("Values below 0:", sum(RA_vals < 0, na.rm = TRUE), "\n")

# GEO2R-style rule: log-transform only if the data look like raw intensities
qx <- as.numeric(quantile(RA_vals, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
RA_needs_log <- ((qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)) && qx[1] >= 0
cat("Apply log2 transform:", RA_needs_log, "\n")

RA_expr_log <- if (RA_needs_log) log2(RA_expr + 1) else RA_expr

# Drop probes with any missing or infinite value, since prcomp() cannot use them
RA_keep <- rowSums(!is.finite(RA_expr_log)) == 0
cat("Probes removed for non-finite values:", sum(!RA_keep), "\n")
RA_expr_log <- RA_expr_log[RA_keep, , drop = FALSE]

RA_expr_norm <- normalizeBetweenArrays(RA_expr_log, method = "quantile")
stopifnot(all(is.finite(RA_expr_norm)))
range(RA_expr_norm)


# PCA and expression distribution plots
RA_pca <- prcomp(t(RA_expr_norm),scale.=FALSE)
RA_var <- 100 * RA_pca$sdev^2/sum(RA_pca$sdev^2)
RA_pca_data <- data.frame(Sample=colnames(RA_expr_norm),PC1=RA_pca$x[,1],PC2=RA_pca$x[,2],
                          Treatment=RA_pdata$treatment,Time=RA_pdata$time,Patient=RA_pdata$patient_id)
RA_pca_plot <- ggplot(RA_pca_data,aes(PC1,PC2,color=Time,shape=Treatment))+geom_point(size=3)+
  theme_classic()+labs(title="RA Synovial Tissue: PCA",x=paste0("PC1 (",round(RA_var[1],1),"%)"),
                       y=paste0("PC2 (",round(RA_var[2],1),"%)"))
print(RA_pca_plot)
ggsave(file.path(outdir,"RA_GSE45867_PCA.png"),RA_pca_plot,width=8,height=6,dpi=300)

RA_boxplot_data <- data.frame(Sample=rep(colnames(RA_expr_norm),each=nrow(RA_expr_norm)),
                              Expression=as.vector(RA_expr_norm),Treatment=rep(RA_pdata$treatment,each=nrow(RA_expr_norm)),
                              Time=rep(RA_pdata$time,each=nrow(RA_expr_norm)))
RA_boxplot <- ggplot(RA_boxplot_data,aes(Sample,Expression,fill=Time))+geom_boxplot(outlier.size=.1)+
  facet_grid(.~Treatment,scales="free_x",space="free_x")+theme_classic()+
  theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())+
  labs(title="RA Expression Distribution by Sample",x="Samples",y="Processed expression")
print(RA_boxplot)
ggsave(file.path(outdir,"RA_GSE45867_Expression_Boxplots.png"),RA_boxplot,width=12,height=5,dpi=300)

# B3. Paired limma analysis separately for each treatment.
RA_run_limma <- function(treatment_name) {
  meta <- droplevels(RA_pdata[RA_pdata$treatment==treatment_name &
                                RA_pdata$time %in% c("Before","After"),,drop=FALSE])
  meta <- meta[match(colnames(RA_expr_norm),meta$geo_accession,nomatch=0),,drop=FALSE]
  meta <- meta[meta$treatment==treatment_name,,drop=FALSE]
  if (nrow(meta)==0) stop("No samples found for treatment: ",treatment_name)
  mat <- RA_expr_norm[,meta$geo_accession,drop=FALSE]
  meta$time <- factor(meta$time,levels=c("Before","After"))
  design <- model.matrix(~time,data=meta)
  corfit <- duplicateCorrelation(mat,design,block=meta$patient_id)
  fit <- lmFit(mat,design,block=meta$patient_id,correlation=corfit$consensus)
  fit <- eBayes(fit)
  res <- topTable(fit,coef="timeAfter",number=Inf,adjust.method="BH",sort.by="P")
  res$ProbeID <- rownames(res)
  res$GeneSymbol <- as.character(mapIds(hgu133plus2.db,keys=res$ProbeID,
                                        column="SYMBOL",keytype="PROBEID",multiVals="first"))
  res$Treatment <- treatment_name
  res$Significant <- ifelse(!is.na(res$adj.P.Val)&res$adj.P.Val<.05&abs(res$logFC)>=1,
                            "Significant","Not significant")
  write.csv(res,file.path(outdir,paste0("RA_GSE45867_Differential_Expression_",gsub(" ","_",treatment_name),".csv")),row.names=FALSE)
  res
}
RA_deg_Tocilizumab <- RA_run_limma("Tocilizumab")
RA_deg_Methotrexate <- RA_run_limma("Methotrexate")

# B4. Probe-level RA volcano plots (classification threshold: FDR < .05 and |logFC| >= 1)
RA_make_volcano <- function(result,treatment_name) {
  result$MinusLog10FDR <- -log10(pmax(result$adj.P.Val,.Machine$double.xmin))
  p <- ggplot(result,aes(logFC,MinusLog10FDR,color=Significant))+geom_point(alpha=.65,size=1.5)+
    geom_vline(xintercept=c(-1,1),linetype="dashed")+geom_hline(yintercept=-log10(.05),linetype="dashed")+
    scale_color_manual(values=c("Significant"="red","Not significant"="grey"))+theme_classic()+
    labs(title=paste("RA Synovial Tissue:",treatment_name),subtitle="After versus Before treatment",
         x="log2 fold change",y="-log10 adjusted P-value",color="Expression change")
  print(p); ggsave(file.path(outdir,paste0("RA_Volcano_",gsub(" ","_",treatment_name),".png")),p,width=8,height=6,dpi=300)
  p
}
RA_volcano_Tocilizumab <- RA_make_volcano(RA_deg_Tocilizumab,"Tocilizumab")
RA_volcano_Methotrexate <- RA_make_volcano(RA_deg_Methotrexate,"Methotrexate")

# B5. Top-30 probe heatmaps by treatment
RA_make_heatmap <- function(result,treatment_name) {
  top30 <- head(result[!is.na(result$adj.P.Val),],30)
  samples <- RA_pdata$geo_accession[RA_pdata$treatment==treatment_name]
  probes <- top30$ProbeID[top30$ProbeID%in%rownames(RA_expr_norm)]
  top30 <- top30[match(probes,top30$ProbeID),]
  mat <- RA_expr_norm[probes,colnames(RA_expr_norm)%in%samples,drop=FALSE]
  labels <- top30$GeneSymbol; miss <- is.na(labels)|labels==""; labels[miss] <- top30$ProbeID[miss]
  rownames(mat) <- make.unique(labels)
  meta <- RA_pdata[match(colnames(mat),RA_pdata$geo_accession),,drop=FALSE]
  annotation <- data.frame(Time=meta$time); rownames(annotation) <- meta$geo_accession
  png(file.path(outdir,paste0("RA_Heatmap_",gsub(" ","_",treatment_name),".png")),width=1800,height=1400,res=180)
  pheatmap(mat,scale="row",annotation_col=annotation,show_colnames=FALSE,main=paste("Top 30 probes:",treatment_name))
  dev.off()
}
RA_make_heatmap(RA_deg_Tocilizumab,"Tocilizumab")
RA_make_heatmap(RA_deg_Methotrexate,"Methotrexate")

# B6. Gene-level expression and differential expression for RA Tocilizumab.
# RECONSTRUCTED: mapped probes are averaged by gene symbol, then paired limma is rerun.
RA_symbols <- as.character(mapIds(hgu133plus2.db,keys=rownames(RA_expr_norm),
                                  column="SYMBOL",keytype="PROBEID",multiVals="first"))
RA_valid <- !is.na(RA_symbols)&RA_symbols!=""
RA_gene_expr <- avereps(RA_expr_norm[RA_valid,,drop=FALSE],ID=RA_symbols[RA_valid])
RA_toci_meta <- droplevels(RA_pdata[RA_pdata$treatment=="Tocilizumab"&RA_pdata$time%in%c("Before","After"),,drop=FALSE])
RA_toci_meta <- RA_toci_meta[match(colnames(RA_gene_expr)[colnames(RA_gene_expr)%in%RA_toci_meta$geo_accession],RA_toci_meta$geo_accession),,drop=FALSE]
RA_toci_expr <- RA_gene_expr[,RA_toci_meta$geo_accession,drop=FALSE]
RA_toci_meta$time <- factor(RA_toci_meta$time,levels=c("Before","After"))
RA_toci_design <- model.matrix(~time,data=RA_toci_meta)
RA_toci_corfit <- duplicateCorrelation(RA_toci_expr,RA_toci_design,block=RA_toci_meta$patient_id)
RA_toci_fit <- lmFit(RA_toci_expr,RA_toci_design,block=RA_toci_meta$patient_id,correlation=RA_toci_corfit$consensus)
RA_toci_fit <- eBayes(RA_toci_fit)
toci_gene_deg <- topTable(RA_toci_fit,coef="timeAfter",number=Inf,adjust.method="BH",sort.by="P")
toci_gene_deg$GeneSymbol <- rownames(toci_gene_deg)
write.csv(toci_gene_deg,file.path(outdir,"RA_Tocilizumab_Gene_Level_Differential_Expression.csv"),row.names=FALSE)
toci_gene_expr <- RA_toci_expr
rownames(RA_toci_meta) <- RA_toci_meta$geo_accession

# CHANGED: print the Tocilizumab counts so the Figure 1 panel label can be
# checked (the earlier hard-coded label said 108; the computed value was 147).
cat("Tocilizumab consensus correlation:", RA_toci_corfit$consensus, "\n")
cat("Tocilizumab FDR < .05 genes:", sum(toci_gene_deg$adj.P.Val < .05, na.rm=TRUE), "\n")
cat("Tocilizumab FDR < .05 and |logFC| >= 1:",
    sum(toci_gene_deg$adj.P.Val < .05 & abs(toci_gene_deg$logFC) >= 1, na.rm=TRUE), "\n")

# Diagnostic
sum(RA_deg_Tocilizumab$adj.P.Val < .05, na.rm = TRUE)                              # probe level, FDR only
sum(RA_deg_Tocilizumab$adj.P.Val < .05 & abs(RA_deg_Tocilizumab$logFC) >= 1, na.rm = TRUE)  # probe level, with FC cutoff


# B7. CHANGED (NEW): Gene-level paired analysis for RA Methotrexate, run the
# same way as Tocilizumab (avereps gene averaging, then paired limma). This
# replaces the old "best probe per gene" display fallback in Figure 1.
RA_mtx_meta <- droplevels(RA_pdata[which(RA_pdata$treatment=="Methotrexate" &
                                           RA_pdata$time %in% c("Before","After")),,drop=FALSE])
RA_mtx_meta <- RA_mtx_meta[RA_mtx_meta$geo_accession %in% colnames(RA_gene_expr),,drop=FALSE]
RA_mtx_meta$time <- factor(RA_mtx_meta$time,levels=c("Before","After"))
print(table(RA_mtx_meta$patient_id,RA_mtx_meta$time))   # every patient needs 1 Before + 1 After
RA_mtx_pair <- table(RA_mtx_meta$patient_id,RA_mtx_meta$time)
if (!all(RA_mtx_pair[,"Before"]==1 & RA_mtx_pair[,"After"]==1)) {
  warning("Methotrexate pairing is not 1 Before + 1 After for every patient; check the table above.")
}

RA_mtx_expr <- RA_gene_expr[,RA_mtx_meta$geo_accession,drop=FALSE]
RA_mtx_design <- model.matrix(~time,data=RA_mtx_meta)
RA_mtx_corfit <- duplicateCorrelation(RA_mtx_expr,RA_mtx_design,block=RA_mtx_meta$patient_id)
RA_mtx_fit <- lmFit(RA_mtx_expr,RA_mtx_design,block=RA_mtx_meta$patient_id,
                    correlation=RA_mtx_corfit$consensus)
RA_mtx_fit <- eBayes(RA_mtx_fit)
mtx_gene_deg <- topTable(RA_mtx_fit,coef="timeAfter",number=Inf,adjust.method="BH",sort.by="P")
mtx_gene_deg$GeneSymbol <- rownames(mtx_gene_deg)
write.csv(mtx_gene_deg,file.path(outdir,"RA_Methotrexate_Gene_Level_Differential_Expression.csv"),row.names=FALSE)

cat("Methotrexate consensus correlation:", RA_mtx_corfit$consensus, "\n")
cat("Methotrexate smallest raw P:", min(mtx_gene_deg$P.Value,na.rm=TRUE), "\n")
cat("Methotrexate FDR < .05 genes:", sum(mtx_gene_deg$adj.P.Val < .05, na.rm=TRUE), "\n")

# =====================================================================
# PART C. SENSITIVITY ANALYSIS (ALTERNATIVE PROBE SELECTION)
# =====================================================================
# C1. Select most-variable probe per gene for BC
bc_probe_variance <- apply(expr_norm, 1, var, na.rm=TRUE)

bc_probe_map <- data.frame(
  ProbeID = rownames(expr_norm),
  GeneSymbol = bc_symbols,
  Variance = bc_probe_variance,
  stringsAsFactors=FALSE
)

bc_probe_map <- bc_probe_map[
  !is.na(bc_probe_map$GeneSymbol) & bc_probe_map$GeneSymbol != "",
  ,
  drop=FALSE
]

bc_selected_probes <- bc_probe_map[
  order(bc_probe_map$GeneSymbol, -bc_probe_map$Variance),
]

bc_selected_probes <- bc_selected_probes[
  !duplicated(bc_selected_probes$GeneSymbol),
]

bc_var_expr <- expr_norm[
  bc_selected_probes$ProbeID,
  ,
  drop=FALSE
]

rownames(bc_var_expr) <- bc_selected_probes$GeneSymbol

cat("BC genes retained using most-variable probe:",
    nrow(bc_var_expr), "\n")


# C2. Select most-variable probe per gene for RA
bc_var_design <- model.matrix(~time, data=pdata)

bc_var_corfit <- duplicateCorrelation(
  bc_var_expr,
  bc_var_design,
  block=pdata$patient
)

bc_var_fit <- lmFit(
  bc_var_expr,
  bc_var_design,
  block=pdata$patient,
  correlation=bc_var_corfit$consensus
)

bc_var_fit <- eBayes(bc_var_fit)

bc_var_gene_deg <- topTable(
  bc_var_fit,
  coef="timeAfter",
  number=Inf,
  adjust.method="BH",
  sort.by="P"
)

bc_var_gene_deg$GeneSymbol <- rownames(bc_var_gene_deg)

write.csv(
  bc_var_gene_deg,
  file.path(outdir,"BC_Sensitivity_MostVariableProbe.csv"),
  row.names=FALSE
)

cat("BC sensitivity FDR < .05 genes:",
    sum(bc_var_gene_deg$adj.P.Val < .05, na.rm=TRUE), "\n")


# C3. Rerun paired limma for BC
RA_toci_probe_meta <- RA_pdata[
  RA_pdata$treatment=="Tocilizumab" &
    RA_pdata$time %in% c("Before","After"),
  ,
  drop=FALSE
]

RA_toci_probe_meta <- RA_toci_probe_meta[
  match(
    colnames(RA_expr_norm)[colnames(RA_expr_norm) %in%
                             RA_toci_probe_meta$geo_accession],
    RA_toci_probe_meta$geo_accession
  ),
  ,
  drop=FALSE
]

RA_toci_probe_expr <- RA_expr_norm[
  ,
  RA_toci_probe_meta$geo_accession,
  drop=FALSE
]

RA_probe_variance <- apply(RA_toci_probe_expr, 1, var, na.rm=TRUE)

RA_probe_map <- data.frame(
  ProbeID = rownames(RA_toci_probe_expr),
  GeneSymbol = RA_symbols,
  Variance = RA_probe_variance,
  stringsAsFactors=FALSE
)

RA_probe_map <- RA_probe_map[
  !is.na(RA_probe_map$GeneSymbol) & RA_probe_map$GeneSymbol != "",
  ,
  drop=FALSE
]

RA_selected_probes <- RA_probe_map[
  order(RA_probe_map$GeneSymbol, -RA_probe_map$Variance),
]

RA_selected_probes <- RA_selected_probes[
  !duplicated(RA_selected_probes$GeneSymbol),
]

RA_var_expr <- RA_toci_probe_expr[
  RA_selected_probes$ProbeID,
  ,
  drop=FALSE
]

rownames(RA_var_expr) <- RA_selected_probes$GeneSymbol

cat("RA genes retained using most-variable probe:",
    nrow(RA_var_expr), "\n")

# C4. Rerun paired limma for RA Tocilizumab
RA_var_meta <- RA_toci_probe_meta
RA_var_meta$time <- factor(RA_var_meta$time, levels=c("Before","After"))

RA_var_design <- model.matrix(~time, data=RA_var_meta)

RA_var_corfit <- duplicateCorrelation(
  RA_var_expr,
  RA_var_design,
  block=RA_var_meta$patient_id
)

RA_var_fit <- lmFit(
  RA_var_expr,
  RA_var_design,
  block=RA_var_meta$patient_id,
  correlation=RA_var_corfit$consensus
)

RA_var_fit <- eBayes(RA_var_fit)

toci_var_gene_deg <- topTable(
  RA_var_fit,
  coef="timeAfter",
  number=Inf,
  adjust.method="BH",
  sort.by="P"
)

toci_var_gene_deg$GeneSymbol <- rownames(toci_var_gene_deg)

write.csv(
  toci_var_gene_deg,
  file.path(outdir,"RA_Tocilizumab_Sensitivity_MostVariableProbe.csv"),
  row.names=FALSE
)

cat("RA sensitivity FDR < .05 genes:",
    sum(toci_var_gene_deg$adj.P.Val < .05, na.rm=TRUE), "\n")

# C5. Identify genes significant across all four analyses
robust_genes <- Reduce(
  intersect,
  list(
    bc_gene_deg$GeneSymbol[bc_gene_deg$adj.P.Val < 0.05],
    toci_gene_deg$GeneSymbol[toci_gene_deg$adj.P.Val < 0.05],
    bc_var_gene_deg$GeneSymbol[bc_var_gene_deg$adj.P.Val < 0.05],
    toci_var_gene_deg$GeneSymbol[toci_var_gene_deg$adj.P.Val < 0.05]
  )
)

cat("Genes significant across all four analyses:",
    length(robust_genes), "\n")

print(robust_genes)

# C6. Export robust-gene table

robust_table <- data.frame(
  GeneSymbol = robust_genes,
  BC_Primary_logFC = bc_gene_deg$logFC[
    match(robust_genes, bc_gene_deg$GeneSymbol)],
  BC_Primary_adjP = bc_gene_deg$adj.P.Val[
    match(robust_genes, bc_gene_deg$GeneSymbol)],
  RA_Primary_logFC = toci_gene_deg$logFC[
    match(robust_genes, toci_gene_deg$GeneSymbol)],
  RA_Primary_adjP = toci_gene_deg$adj.P.Val[
    match(robust_genes, toci_gene_deg$GeneSymbol)],
  BC_Sensitivity_logFC = bc_var_gene_deg$logFC[
    match(robust_genes, bc_var_gene_deg$GeneSymbol)],
  BC_Sensitivity_adjP = bc_var_gene_deg$adj.P.Val[
    match(robust_genes, bc_var_gene_deg$GeneSymbol)],
  RA_Sensitivity_logFC = toci_var_gene_deg$logFC[
    match(robust_genes, toci_var_gene_deg$GeneSymbol)],
  RA_Sensitivity_adjP = toci_var_gene_deg$adj.P.Val[
    match(robust_genes, toci_var_gene_deg$GeneSymbol)]
)

write.csv(
  robust_table,
  file.path(outdir,"Robust_Genes_Sensitivity_Analysis.csv"),
  row.names=FALSE
)

print(robust_table)

# Create a formatted copy of the robust gene table
robust_table_formatted <- data.frame(
  GeneSymbol = robust_table$GeneSymbol,
  BC_Primary_logFC = round(robust_table$BC_Primary_logFC, 3),
  BC_Primary_adjP = ifelse(
    robust_table$BC_Primary_adjP < 0.001,
    "<0.001",
    sprintf("%.3f", robust_table$BC_Primary_adjP)
  ),
  RA_Primary_logFC = round(robust_table$RA_Primary_logFC, 3),
  RA_Primary_adjP = ifelse(
    robust_table$RA_Primary_adjP < 0.001,
    "<0.001",
    sprintf("%.3f", robust_table$RA_Primary_adjP)
  ),
  BC_Sensitivity_logFC = round(robust_table$BC_Sensitivity_logFC, 3),
  BC_Sensitivity_adjP = ifelse(
    robust_table$BC_Sensitivity_adjP < 0.001,
    "<0.001",
    sprintf("%.3f", robust_table$BC_Sensitivity_adjP)
  ),
  RA_Sensitivity_logFC = round(robust_table$RA_Sensitivity_logFC, 3),
  RA_Sensitivity_adjP = ifelse(
    robust_table$RA_Sensitivity_adjP < 0.001,
    "<0.001",
    sprintf("%.3f", robust_table$RA_Sensitivity_adjP)
  )
)

# Display
print(robust_table_formatted)

# Save
write.csv(
  robust_table_formatted,
  file.path(outdir, "Robust_Genes_Table_Formatted.csv"),
  row.names = FALSE
)
# =====================================================================
# END PART C. SENSITIVITY ANALYSIS
# =====================================================================
 
# =====================================================================
# PART D. CROSS-DATASET COMPARISON AND FIGURES
# =====================================================================

# D1. Top-500 genes by raw P value in each gene-level result.
# Use the gene-level RA tocilizumab result and the BC gene-level result here.
ra_top500 <- head(toci_gene_deg[order(toci_gene_deg$P.Value,na.last=NA),],500)
bc_top500 <- head(bc_gene_deg[order(bc_gene_deg$P.Value,na.last=NA),],500)
ra_top500 <- ra_top500[!is.na(ra_top500$GeneSymbol)&ra_top500$GeneSymbol!="",]
bc_top500 <- bc_top500[!is.na(bc_top500$GeneSymbol)&bc_top500$GeneSymbol!="",]
common_genes <- intersect(ra_top500$GeneSymbol,bc_top500$GeneSymbol)
ra_sub <- ra_top500[ra_top500$GeneSymbol%in%common_genes,c("GeneSymbol","logFC","P.Value")]
bc_sub <- bc_top500[bc_top500$GeneSymbol%in%common_genes,c("GeneSymbol","logFC","P.Value")]
ra_sub <- ra_sub[!duplicated(ra_sub$GeneSymbol),]; bc_sub <- bc_sub[!duplicated(bc_sub$GeneSymbol),]
merged_overlap <- merge(ra_sub,bc_sub,by="GeneSymbol",suffixes=c("_RA_Toci","_BreastCancer"))
write.csv(merged_overlap,file.path(outdir,"Top500_Shared_Genes.csv"),row.names=FALSE)
cat("Shared genes in top-500 lists:",nrow(merged_overlap),"\n")

# CHANGED: direction split and a chance-overlap test for the top-500 comparison.
same_dir <- sign(merged_overlap$logFC_RA_Toci) == sign(merged_overlap$logFC_BreastCancer)
cat("Same direction:",sum(same_dir),"| Opposite direction:",sum(!same_dir),"\n")
overlap_universe <- intersect(bc_gene_deg$GeneSymbol,toci_gene_deg$GeneSymbol)
n_ra <- length(intersect(ra_top500$GeneSymbol,overlap_universe))
n_bc <- length(intersect(bc_top500$GeneSymbol,overlap_universe))
cat("Genes in common universe:",length(overlap_universe),"\n")
cat("Expected overlap by chance:",round(n_ra*n_bc/length(overlap_universe),1),"\n")
cat("Hypergeometric P (overlap >= observed):",
    phyper(length(common_genes)-1,n_ra,length(overlap_universe)-n_ra,n_bc,lower.tail=FALSE),"\n")

# Select the top 500 genes by raw p-value in each analysis
ra_top500 <- head(
  toci_gene_deg[order(toci_gene_deg$P.Value, na.last = NA), ],
  500
)

bc_top500 <- head(
  bc_gene_deg[order(bc_gene_deg$P.Value, na.last = NA), ],
  500
)

# Remove rows without gene symbols
ra_top500 <- ra_top500[
  !is.na(ra_top500$GeneSymbol) & ra_top500$GeneSymbol != "", ]

bc_top500 <- bc_top500[
  !is.na(bc_top500$GeneSymbol) & bc_top500$GeneSymbol != "", ]

# Identify genes shared between the two top-500 lists
top500_overlap <- intersect(
  ra_top500$GeneSymbol,
  bc_top500$GeneSymbol
)

# Display results
length(top500_overlap)
top500_overlap

# =====================================================================
# D2. FIGURE 2: SHARED 11-GENE EXPRESSION HEATMAP
# =====================================================================
# Build the 11-gene set using the 3 noted genes (FCGR2A, FCGR2C, VSIG4) plus
# up to 8 genes from the top-500 overlap, filtered to symbols present in both
# gene-level expression matrices.
extra_genes_3 <- c("FCGR2A", "FCGR2C", "VSIG4")
overlap_pool <- unique(c(
  if (exists("top500_overlap")) top500_overlap else character(0),
  if (exists("merged_overlap")) merged_overlap$GeneSymbol else character(0)
))

genes_11 <- unique(c(head(setdiff(overlap_pool, extra_genes_3), 8), extra_genes_3))
genes_11 <- genes_11[
  genes_11 %in% rownames(bc_gene_expr) & genes_11 %in% rownames(toci_gene_expr)
]

if (length(genes_11) < 2L) {
  stop("Fewer than 2 Figure 2 genes found in both bc_gene_expr and toci_gene_expr.")
}

cat("Figure 2 genes (", length(genes_11), "):", paste(genes_11, collapse = ", "), "\n")
if (exists("top500_overlap")) {
  cat("In genes_11 but not top500_overlap:", paste(setdiff(genes_11, top500_overlap), collapse = ", "), "\n")
  cat("In top500_overlap but not genes_11:", paste(setdiff(top500_overlap, genes_11), collapse = ", "), "\n")
}

genes_11_results <- merge(
  bc_gene_deg[bc_gene_deg$GeneSymbol %in% genes_11, , drop = FALSE],
  toci_gene_deg[toci_gene_deg$GeneSymbol %in% genes_11, , drop = FALSE],
  by = "GeneSymbol",
  suffixes = c("_BC", "_RA")
)

genes_11_summary <- genes_11_results[, c(
  "GeneSymbol", "logFC_BC", "adj.P.Val_BC", "logFC_RA", "adj.P.Val_RA"
)]
print(genes_11_summary)

# Standardize metadata key column and subject ID so both BC (pdata) and
# RA (RA_pdata) work identically.
prepare_heatmap_meta <- function(metadata, expr_cols, subject_col = "patient") {
  meta <- metadata
  if (!"sample_id" %in% colnames(meta)) {
    if ("geo_accession" %in% colnames(meta)) {
      meta$sample_id <- as.character(meta$geo_accession)
    } else {
      meta$sample_id <- rownames(meta)
    }
  }
  if (!"subject_id" %in% colnames(meta)) {
    if (subject_col %in% colnames(meta)) {
      meta$subject_id <- as.character(meta[[subject_col]])
    } else if ("patient_id" %in% colnames(meta)) {
      meta$subject_id <- as.character(meta$patient_id)
    } else {
      stop("No patient/subject column found in metadata.")
    }
  }
  
  idx <- match(expr_cols, meta$sample_id)
  if (anyNA(idx)) {
    stop("Sample ID alignment failed between expression matrix and metadata.")
  }
  matched <- meta[idx, , drop = FALSE]
  rownames(matched) <- matched$sample_id
  matched$time <- factor(matched$time, levels = c("Before", "After"))
  matched
}

make_shared_heatmap <- function(expr, metadata, dataset_name, panel, subject_col = "patient") {
  sample_info <- prepare_heatmap_meta(metadata, colnames(expr), subject_col = subject_col)
  sample_info <- sample_info[order(sample_info$time, sample_info$subject_id), , drop = FALSE]
  
  present_genes <- genes_11[genes_11 %in% rownames(expr)]
  if (length(present_genes) < 2L) {
    stop("Insufficient genes present in ", dataset_name)
  }
  
  mat <- expr[present_genes, rownames(sample_info), drop = FALSE]
  mat_z <- t(scale(t(mat)))
  mat_z[!is.finite(mat_z)] <- 0
  
  n_genes <- nrow(mat_z)
  split_n <- min(7L, max(1L, n_genes - 1L))
  opp_n <- min(7L, n_genes)
  other_n <- max(0L, n_genes - opp_n)
  
  gene_group <- data.frame(
    Direction = factor(
      c(rep("Opposite direction", opp_n), rep("Other shared genes", other_n)),
      levels = c("Opposite direction", "Other shared genes")
    ),
    row.names = rownames(mat_z)
  )
  
  annotation_colors <- list(
    Direction = c(
      "Opposite direction" = "#D55E00",
      "Other shared genes" = "#999999"
    )
  )
  
  annotation_col <- data.frame(
    Treatment = sample_info$time,
    row.names = rownames(sample_info)
  )
  
  pheatmap(
    mat_z,
    scale = "none",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    annotation_col = annotation_col,
    annotation_row = gene_group,
    annotation_colors = annotation_colors,
    gaps_row = if (n_genes > split_n) split_n else NULL,
    gaps_col = sum(sample_info$time == "Before"),
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    breaks = seq(-2.5, 2.5, length.out = 101),
    border_color = NA,
    show_colnames = FALSE,
    fontsize_row = 10,
    main = paste(panel, dataset_name),
    silent = TRUE
  )
}

bc_heatmap <- make_shared_heatmap(
  bc_gene_expr,
  pdata,
  "Breast Cancer: Letrozole",
  "A.",
  subject_col = "patient"
)

ra_heatmap <- make_shared_heatmap(
  toci_gene_expr,
  RA_pdata,
  "Rheumatoid Arthritis: Tocilizumab",
  "B.",
  subject_col = "patient_id"
)

grid.arrange(
  bc_heatmap$gtable,
  ra_heatmap$gtable,
  ncol = 2,
  top = "Shared Gene Expression Before and After Treatment"
)

pdf_path <- file.path(outdir, "Figure_2_Shared_Gene_Expression_Heatmap.pdf")
pdf(pdf_path, width = 16, height = 8)
on.exit(dev.off(), add = TRUE)
grid.arrange(
  bc_heatmap$gtable,
  ra_heatmap$gtable,
  ncol = 2,
  top = "Shared Gene Expression Before and After Treatment"
)
on.exit(NULL)
dev.off()

# =====================================================================
# D3. FIGURE 1: COMBINED GENE-LEVEL VOLCANO PLOT
# =====================================================================
volcano_data <- bind_rows(
  bc_gene_deg   %>% transmute(Dataset = "Breast cancer (Letrozole)", logFC, adj.P.Val),
  toci_gene_deg %>% transmute(Dataset = "RA (Tocilizumab)", logFC, adj.P.Val),
  mtx_gene_deg  %>% transmute(Dataset = "RA (Methotrexate)", logFC, adj.P.Val)
) %>%
  filter(!is.na(adj.P.Val)) %>%
  mutate(
    neg_log10_padj = -log10(pmax(adj.P.Val, .Machine$double.xmin)),
    Significance = ifelse(adj.P.Val < 0.05, "Significant", "Not significant")
  )

counts <- volcano_data %>%
  group_by(Dataset) %>%
  summarise(n_sig = sum(adj.P.Val < 0.05, na.rm = TRUE), .groups = "drop")
print(counts)

panel_order <- c("Breast cancer (Letrozole)", "RA (Tocilizumab)", "RA (Methotrexate)")
panel_levels <- paste0(
  panel_order,
  "\n",
  counts$n_sig[match(panel_order, counts$Dataset)],
  " significant genes"
)

volcano_data <- volcano_data %>%
  left_join(counts, by = "Dataset") %>%
  mutate(
    Panel = factor(
      paste0(Dataset, "\n", n_sig, " significant genes"),
      levels = panel_levels
    )
  )

figure1 <- ggplot(volcano_data, aes(logFC, neg_log10_padj)) +
  geom_point(aes(color = Significance), alpha = 0.65, size = 0.8) +
  scale_color_manual(
    values = c("Significant" = "#C44E52", "Not significant" = "#BDBDBD"),
    labels = c("Significant" = "FDR < 0.05", "Not significant" = "FDR >= 0.05")
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "black", linewidth = 0.4) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", linewidth = 0.4) +
  facet_wrap(~Panel, nrow = 1) +
  theme_classic(base_size = 12) +
  labs(
    title = "Differential Gene Expression Following Treatment",
    x = expression(Log[2] ~ "Fold Change"),
    y = expression(-Log[10] ~ "Adjusted p-value"),
    color = "Gene classification"
  ) +
  theme(
    plot.title = element_text(face = "bold", size = 14, hjust = 0.5),
    strip.background = element_rect(fill = "#EEEEEE", color = "black"),
    strip.text = element_text(face = "bold", size = 10),
    axis.title = element_text(face = "bold"),
    legend.position = "bottom"
  )

print(figure1)
ggsave(file.path(outdir, "Figure1_Final.png"), figure1, width = 13, height = 6, dpi = 600, bg = "white")
ggsave(file.path(outdir, "Figure1_Final.pdf"), figure1, width = 13, height = 6, device = "pdf")

# =====================================================================
# PART E. ENRICHMENT PREPARATION & TABLE EXPORT
# =====================================================================
if (requireNamespace("clusterProfiler", quietly = TRUE) &&
    requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  toci_sig_symbols <- unique(na.omit(toci_gene_deg$GeneSymbol[toci_gene_deg$adj.P.Val < 0.05]))
  bg_symbols <- unique(na.omit(toci_gene_deg$GeneSymbol))
  
  gene_map <- clusterProfiler::bitr(
    toci_sig_symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  bg_map <- clusterProfiler::bitr(
    bg_symbols,
    fromType = "SYMBOL",
    toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  cat("Mapped significant genes:", length(unique(gene_map$ENTREZID)), "\n")
  cat("Mapped background genes:", length(unique(bg_map$ENTREZID)), "\n")
}

# Export formatted shared-gene summary table into outdir (replacing ad-hoc
# View()/Desktop/ls()/system("open .") test calls from colleague).
shared_table_3_1 <- data.frame(
  GeneSymbol = genes_11_results$GeneSymbol,
  logFC_BC = round(genes_11_results$logFC_BC, 3),
  adj.P.Val_BC = signif(genes_11_results$adj.P.Val_BC, 3),
  logFC_RA = round(genes_11_results$logFC_RA, 3),
  adj.P.Val_RA = signif(genes_11_results$adj.P.Val_RA, 3),
  stringsAsFactors = FALSE
)

write.csv(
  shared_table_3_1,
  file.path(outdir, "Table_3_1_Shared_Genes_BC_RA.csv"),
  row.names = FALSE
)