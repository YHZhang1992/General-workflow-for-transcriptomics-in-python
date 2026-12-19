# Test differences in synthetic isoform proportions with overdispersion.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/splicing.R
# Requires: base R.

set.seed(1729)
out <- "atlas_splicing"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

# Two isoforms per fictional feature. Inclusion fractions vary by sample.
group <- factor(rep(c("A","B"),each=24))
simulate <- function(i) {
  total <- rpois(length(group),150)+1
  p <- plogis(-.5 + (group=="B")*(i<=5)*1.25 + rnorm(length(group),sd=.4))
  included <- rbinom(length(group),total,p)
  data.frame(event=i, sample=seq_along(group), group, included,
             excluded=total-included, psi=included/total)
}
events <- lapply(1:70, simulate)
save_table(do.call(rbind,events),"isoform_counts")
result <- do.call(rbind,lapply(events,function(x) {
  fit <- glm(cbind(included,excluded)~group,data=x,family=quasibinomial())
  data.frame(event=x$event[1],delta_psi=diff(tapply(x$psi,x$group,mean)),
             log_odds=coef(fit)[2],p=coef(summary(fit))[2,4])
}))
result$q <- p.adjust(result$p,"BH")
stopifnot(all(result$delta_psi[1:5]>.1))
save_table(result,"differential_usage")
print(head(result))

