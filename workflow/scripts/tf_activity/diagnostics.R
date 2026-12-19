# Batch handling of the activities: both expression variants are scored; here, descriptively, how
# much each TF activity and each activity PC is explained by batch, visit, batch-pool and RNA quality, and how the
# variants agree. Nothing is excluded or selected; low batch association after adjustment is not biological validation.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "tf_activity.R"))
rule <- load_rule()
min_sd <- as.numeric(rule$params$minimum_gene_sd); n_pcs <- as.integer(rule$params$diagnostic_pcs)
# Technical fields of each person from qc's analysable table: batch, pool, visit, and our RNA-quality measures
# (library size without spike-ins, genes detected) in place of the earlier endogenous counts / detected endogenous genes.
people <- read_csv_typed(rule$input$analysable, c("participant_id", "batch", "pool", "research_stage"),
                         c("library_size", "n_genes_detected"))
samples <- read_csv_typed(rule$input$original, "participant_id")$participant_id; ns <- length(samples)
meta <- people[match(samples, people$participant_id),,drop=FALSE]
stopifnot(!anyDuplicated(people$participant_id), !anyNA(meta$participant_id))
variants <- c("original", "batch_adjusted")
scores <- list()
for (variant in variants) {
  a <- read_csv_typed(rule$input[[variant]], "participant_id")
  stopifnot(identical(a$participant_id, samples))
  scores[[variant]] <- t(as.matrix(a[-1]))   # regulators x samples
}
eligible <- rownames(scores$original)
stopifnot(identical(eligible, rownames(scores$batch_adjusted)), all(is.finite(unlist(scores))))
safe_cor <- function(x,y,method="pearson") {
  ok <- is.finite(x) & is.finite(y)
  if(sum(ok)<3L || sd(x[ok])==0 || sd(y[ok])==0) return(NA_real_)
  cor(x[ok],y[ok],method=method)
}
categorical <- list(batch=as.character(meta$batch), research_stage=as.character(meta$research_stage),
  batch_pool_joint_strata=as.character(interaction(as.character(meta$batch), as.character(meta$pool), drop=TRUE, lex.order=TRUE)))
numeric_traits <- list(log10_library_size=log10(meta$library_size), n_genes_detected=meta$n_genes_detected)
# Unadjusted R2 of a one-way grouping (small groups inflate it) and Pearson r with RNA-quality measures.
associations <- function(y, variant, feature_type, feature) {
  rows <- lapply(names(categorical), function(trait) {
    group <- categorical[[trait]]; ok <- is.finite(y) & !is.na(group) & nzchar(group)
    z <- y[ok]; f <- factor(group[ok]); n <- length(z); k <- nlevels(f)
    r2 <- adj <- NA_real_; status <- "insufficient_or_constant"
    if(n>1 && k>0 && sum((z-mean(z))^2)>0) {
      r2 <- 1 - sum((z-ave(z,f))^2)/sum((z-mean(z))^2)
      if(n>k) adj <- 1-(1-r2)*(n-1)/(n-k)
      status <- if(n>k) "ok" else "saturated_groups"
    }
    data.frame(variant=variant, feature_type=feature_type, feature=feature, trait=trait,
      n=n, missing=length(y)-n, levels=k, r_squared=r2, adjusted_r_squared=adj, pearson_r=NA_real_, status=status)
  })
  for (trait in names(numeric_traits)) {
    z <- numeric_traits[[trait]]; ok <- is.finite(y) & is.finite(z)
    r <- safe_cor(y,z)
    rows[[length(rows)+1L]] <- data.frame(variant=variant, feature_type=feature_type, feature=feature, trait=trait,
      n=sum(ok), missing=sum(!ok), levels=NA_integer_, r_squared=NA_real_, adjusted_r_squared=NA_real_,
      pearson_r=r, status=if(is.finite(r)) "ok" else "insufficient_or_constant")
  }
  do.call(rbind, rows)
}
all_associations <- list(); summaries <- list(); sample_quality <- list(); pc_summary <- list(); pc_results <- list()
for (variant in variants) {
  s <- scores[[variant]]
  sums <- do.call(rbind,lapply(seq_along(eligible), function(i) {
    x <- s[i,]
    data.frame(variant=variant, tf=eligible[i], samples=length(x), mean=mean(x), sd=sd(x),
      minimum=min(x), p05=unname(quantile(x,0.05)), median=median(x), p95=unname(quantile(x,0.95)),
      maximum=max(x), constant_activity=sd(x)<=min_sd)
  }))
  summaries[[variant]] <- sums
  sample_quality[[variant]] <- data.frame(variant=variant, participant_id=samples,
    nonfinite_regulators=colSums(!is.finite(s)), median_activity=apply(s,2,median),
    activity_sd=apply(s,2,sd), sample_excluded=FALSE)
  for(i in seq_along(eligible)) all_associations[[length(all_associations)+1L]] <- associations(s[i,],variant,"regulator",eligible[i])
  # Exact PCA on all nonconstant regulator scores, centred, not rescaled. No variance-based regulator selection.
  variable <- sums$sd > min_sd
  scores_out <- data.frame(participant_id=samples); loadings_out <- data.frame(tf=character())
  if(sum(variable)>=2L) {
    pca <- prcomp(t(s[variable,,drop=FALSE]), center=TRUE, scale.=FALSE,
                  rank.=min(n_pcs,sum(variable),ns-1L))
    for(j in seq_len(ncol(pca$rotation))) {
      if(pca$rotation[which.max(abs(pca$rotation[,j])),j]<0) {
        pca$rotation[,j] <- -pca$rotation[,j]; pca$x[,j] <- -pca$x[,j]
      }
    }
    frac <- pca$sdev[seq_len(ncol(pca$x))]^2 / sum(pca$sdev^2)
    scores_out <- data.frame(participant_id=samples,pca$x,check.names=FALSE)
    loadings_out <- data.frame(tf=rownames(pca$rotation),pca$rotation,check.names=FALSE)
    pc_summary[[variant]] <- data.frame(variant=variant,component=colnames(pca$x),variance_fraction=frac,
      regulators_used=sum(variable),status="complete_descriptive_only")
    for(j in seq_len(ncol(pca$x))) all_associations[[length(all_associations)+1L]] <- associations(pca$x[,j],variant,"PC",colnames(pca$x)[j])
    pc_results[[variant]] <- list(scores=pca$x, variance=frac)
  } else {
    pc_summary[[variant]] <- data.frame(variant=variant,component=NA_character_,variance_fraction=NA_real_,
      regulators_used=sum(variable),status="insufficient_variable_regulators")
  }
  arrow::write_csv_arrow(scores_out, rule$output[[paste0("pca_scores_", variant)]])
  arrow::write_csv_arrow(loadings_out, rule$output[[paste0("pca_loadings_", variant)]])
}
arrow::write_csv_arrow(do.call(rbind,summaries), rule$output$summary)
arrow::write_csv_arrow(do.call(rbind,sample_quality), rule$output$sample_qc)
arrow::write_csv_arrow(do.call(rbind,all_associations), rule$output$associations)
arrow::write_csv_arrow(do.call(rbind,pc_summary), rule$output$pca_variance)
comparison <- do.call(rbind,lapply(seq_along(eligible),function(i) {
  a <- scores$original[i,]; b <- scores$batch_adjusted[i,]
  data.frame(tf=eligible[i], samples=ns, pearson_r=safe_cor(a,b), spearman_r=safe_cor(a,b,"spearman"),
    rms_difference=sqrt(mean((a-b)^2)), mean_absolute_difference=mean(abs(a-b)))
}))
arrow::write_csv_arrow(comparison, rule$output$comparison)

png(rule$output$fig_pca,width=1800,height=1400,res=150)
par(mfrow=c(2,2),mar=c(4,4,3,1),oma=c(2,0,0,0))
batch <- factor(meta$batch); pal <- grDevices::hcl.colors(max(3,nlevels(batch)),"Dark 3")
q <- numeric_traits$log10_library_size
qcolors <- grDevices::hcl.colors(100,"viridis")
qindex <- if(diff(range(q))>0) 1L+floor(99*(q-min(q))/diff(range(q))) else rep(50L,ns)
for(variant in variants) for(color in c("batch","log10 library size")) {
  pc <- pc_results[[variant]]
  if(is.null(pc) || ncol(pc$scores)<2L) { plot.new(); title(paste(variant,"PCA unavailable")); next }
  plot(pc$scores[,1],pc$scores[,2],pch=16,cex=0.45,
    col=if(color=="batch") pal[as.integer(batch)] else qcolors[qindex],
    xlab=sprintf("PC1 (%.1f%%)",100*pc$variance[1]),ylab=sprintf("PC2 (%.1f%%)",100*pc$variance[2]),
    main=paste(variant,"|",color))
  if(color=="batch") legend("topright",legend=levels(batch),col=pal[seq_len(nlevels(batch))],pch=16,cex=0.38,bty="n",ncol=2)
  else legend("topright",legend=sprintf("%.2f",seq(min(q),max(q),length.out=3)),col=qcolors[c(1,50,100)],pch=16,cex=0.65,bty="n")
}
mtext("PCA axes refitted separately; descriptive full-cohort scores. No glucose outcomes or cell-composition adjustment.",outer=TRUE,side=1,cex=0.7)
invisible(dev.off())
cat("samples:", ns, "| regulators:", length(eligible), "| constant activities:",
    paste(variants, vapply(summaries, function(d) sum(d$constant_activity), 0L), sep="=", collapse=" "), "\n")
cat("median across-variant Pearson r:", format(median(comparison$pearson_r, na.rm=TRUE), digits=4), "\n")
