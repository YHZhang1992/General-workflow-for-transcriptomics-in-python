# Compare gene-specific and pooled correlation models for repeated expression.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/repeated_expression.R
# Requires: variancePartition, edgeR, limma.

set.seed(1729)
out <- "atlas_repeated_expression"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

suppressPackageStartupMessages({
  library(variancePartition)
  library(edgeR)
  library(limma)
})
meta <- data.frame(person=factor(rep(1:32,each=3)),visit=rep(0:2,32))
rownames(meta) <- paste0("sample",1:nrow(meta))
ng <- 160
b <- matrix(rnorm(ng*32,sd=.6),ng)
eta <- 4 + b[,meta$person] + outer(c(rep(.6,12),rep(0,ng-12)),meta$visit)
counts <- matrix(rnbinom(length(eta),mu=exp(eta),size=14),ng,
                 dimnames=list(paste0("F",1:ng),rownames(meta)))
save_table(data.frame(id=rownames(meta),meta),"subjects")
save_table(data.frame(feature=rownames(counts),counts),"counts")
d <- calcNormFactors(DGEList(counts))
form <- ~ visit + (1|person)
param <- BiocParallel::SerialParam()
w <- voomWithDreamWeights(d,form,meta,BPPARAM=param)
fit <- variancePartition::eBayes(dream(w,form,meta,BPPARAM=param))
a <- topTable(fit,coef="visit",number=Inf,sort.by="none")
design <- model.matrix(~visit,meta)
v <- voom(d,design)
rho <- duplicateCorrelation(v,design,block=meta$person)$consensus.correlation
v <- voom(d,design,block=meta$person,correlation=rho)
f <- limma::eBayes(lmFit(v,design,block=meta$person,correlation=rho))
b <- limma::topTable(f,coef="visit",number=Inf,sort.by="none")
stopifnot(is.finite(rho),identical(rownames(a),rownames(b)),nrow(a)==ng)
res <- data.frame(feature=rownames(a),dream=a$logFC,q_dream=a$adj.P.Val,
                  blocked=b$logFC,q_blocked=b$adj.P.Val,consensus_rho=rho)
save_table(res,"comparisons")
print(head(res))

