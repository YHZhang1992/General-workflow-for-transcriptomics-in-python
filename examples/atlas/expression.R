# Score pathways in bulk data and contrast donor-level single-cell aggregates.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/expression.R
# Requires: GSVA, limma, edgeR.

set.seed(1729)
out <- "atlas_expression"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages({library(edgeR); library(limma); library(GSVA)})
# Matched bulk counts and single-cell counts from 24 independent donors.
group <- factor(rep(c("A","B"),each=12))
features <- paste0("F",1:180)
donors <- paste0("D",1:24)
design <- model.matrix(~group)
effect <- outer(as.numeric(1:180<=25),as.numeric(group=="B"))
counts <- function(mu) matrix(rnbinom(length(mu),size=12,mu=mu),nrow(mu),
                                dimnames=list(features,NULL))
bulk <- counts(50*exp(effect))
colnames(bulk) <- donors
logcpm <- cpm(calcNormFactors(DGEList(bulk)),log=TRUE)
sets <- list(shifted=features[1:25],control=features[51:75],other=features[90:130])
score <- gsva(gsvaParam(logcpm,sets,kcdf="Gaussian"),verbose=FALSE)
analyze <- function(mat) {
  tab <- topTable(eBayes(lmFit(mat,design)),coef=2,number=Inf)
  data.frame(feature=rownames(tab),tab)
}
save_table(data.frame(feature=features,bulk),"bulk_input")
save_table(data.frame(donor=donors,group,t(score)),"pathway_scores")
save_table(analyze(score),"pathway_contrasts")
save_table(analyze(logcpm),"bulk_contrasts")
idx <- rep(1:24,each=30)
celltype <- rep(c("X","Y"),length.out=length(idx))
single <- counts(1.5*exp(effect[,idx]*(rep(celltype=="X",each=180))))
colnames(single) <- paste0("C",seq_along(idx))
save_table(data.frame(feature=features,single),"cell_input")
save_table(data.frame(cell=colnames(single),donor=donors[idx],celltype),"cell_metadata")
for(ct in unique(celltype)) {
  keep <- celltype==ct
  agg <- t(rowsum(t(single[,keep]),idx[keep],reorder=FALSE))
  stopifnot(ncol(agg)==length(group))
  res <- analyze(cpm(calcNormFactors(DGEList(agg)),log=TRUE))
  save_table(res,paste0("donor_contrasts_",ct))
}
stopifnot(mean(score["shifted",group=="B"])>mean(score["shifted",group=="A"]))
print(analyze(score))

