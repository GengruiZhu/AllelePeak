#!/usr/bin/env Rscript
# Optional downstream screening template. Requires DESeq2; not installed by the pipeline.
# Usage: Rscript examples/differential_analysis.R OUTDIR SAMPLES.tsv CONTRAST_TISSUE REFERENCE_TISSUE
# Review sample design and evidence thresholds before scientific use.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=4) stop("Expected OUTDIR SAMPLES.tsv CONTRAST_TISSUE REFERENCE_TISSUE")
out <- args[1]
meta <- read.delim(args[2], check.names=FALSE, stringsAsFactors=FALSE)
meta <- meta[meta$role=="ip", , drop=FALSE]
x <- read.delim(file.path(out,"matrix","feature_counts.tsv"), check.names=FALSE)
rownames(x) <- x$FeatureID
x <- as.matrix(x[,meta$sample,drop=FALSE]); storage.mode(x) <- "integer"
ann <- read.delim(file.path(out,"matrix","feature_annotation.tsv"), stringsAsFactors=FALSE)
ann <- ann[match(rownames(x),ann$FeatureID),,drop=FALSE]
max_nbu <- rep(0,nrow(x)); unstable <- rep(FALSE,nrow(x))
for(s in meta$sample){
  q <- read.delim(file.path(out,"quant",s,paste0(s,".quant.tsv")), check.names=FALSE)
  q <- q[match(rownames(x),q$FeatureID),,drop=FALSE]
  max_nbu <- pmax(max_nbu,q$N_BestUnique)
  unstable <- unstable | !q$Main_Converged |
    q$Evidence_Status %in% c("structurally_unresolved","boundary_or_weak_fit","not_converged") |
    q$CrossCluster_Overlap_Fraction>0 | grepl("structural_check_not_performed",q$Uncertainty_Flags)
}
# Projected and called intervals have the same opportunity to enter review.
# These are empirical screening thresholds, not a calibrated confidence claim.
keep <- ann$Type %in% c("called","projected") & rowSums(x>=5)>=3 & max_nbu>=5 & !unstable
meta$tissue <- factor(meta$tissue)
rownames(meta) <- meta$sample
# Add batch only after checking that batch and tissue are not confounded.
dds <- DESeqDataSetFromMatrix(x[keep,,drop=FALSE],meta,design=~tissue)
dds <- DESeq(dds)
r <- as.data.frame(results(dds,contrast=c("tissue",args[3],args[4])))
r$FeatureID <- rownames(r)
write.table(r,file.path(out,"matrix","differential_screen.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
message("Saved exploratory differential results. Allocation uncertainty and shared Input variation are not modeled by this template.")
