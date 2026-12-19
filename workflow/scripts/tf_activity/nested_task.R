# One task of the nested prediction: fit on the task's training people, forecast its evaluation people.
# inner >= 1: tuning task inside outer training, all candidate numbers of activity PCs; inner = 0: final outer-fold fit
# with the numbers chosen by tf_activity_select. Upstream RNA processing is inherited; every new transform (gene
# scaling, VIPER signature, TF standardisation, PCA, covariate scaling) is learned on training people only.
# Models as prediction/cv_fold.R: functional fastFMM::fui and scalar lmer, participant random intercept,
# forecasts from fixed effects only.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "tf_activity.R"))
rule <- load_rule(); p <- rule$params
options(stringsAsFactors=FALSE, width=150, warn=1)
library(lme4)
library(fastFMM)
outer <- as.integer(p$outer); inner <- as.integer(p$inner)
mode <- if(inner==0L) "outer" else "inner"
key <- if(mode=="inner") sprintf("outer_%02d_inner_%02d",outer,inner) else sprintf("outer_%02d_final",outer)
variants <- strsplit(p$variants, ",")[[1]]
grid <- as.integer(strsplit(p$component_grid, ",")[[1]])
min_sd <- as.numeric(p$minimum_gene_sd); min_targets <- as.numeric(p$min_targets); chunk <- as.integer(p$sample_chunk_size)
versions <- setNames(lapply(c("viper","fastFMM","lme4","arrow","mgcv"),function(pkg) as.character(packageVersion(pkg))),
                     c("viper","fastFMM","lme4","arrow","mgcv"))
cat("R:",key,"| versions:",paste(names(versions),unlist(versions),collapse=" "),"\n")
selected_components <- NULL
if(mode=="outer") {
  chosen <- read_csv_typed(rule$input$chosen, "variant")
  chosen <- chosen[chosen$outer_fold==outer,,drop=FALSE]
  stopifnot(setequal(chosen$variant, variants), !anyDuplicated(chosen$variant))
  selected_components <- setNames(as.list(as.integer(chosen$components)), chosen$variant)
}
assignment <- read_csv_typed(rule$input$assignments, c("task","participant_id","sample_id","role"))
a <- assignment[assignment$task==key,,drop=FALSE]
stopifnot(nrow(a)>0,!anyDuplicated(a$participant_id),all(a$role %in% c("training","evaluation")))
train_ids <- a$participant_id[a$role=="training"]
test_ids <- a$participant_id[a$role=="evaluation"]
stopifnot(length(train_ids)>1,length(test_ids)>0,!length(intersect(train_ids,test_ids)))
all_data <- read_csv_typed(rule$input$model_input, c("participant_id","sample_id","episode_id","batch","sex"))
times <- seq(0,180,15)
curve_cols <- sprintf("meal_%02d%02d",times %/% 60,times %% 60)
outcomes <- c("signed_incremental_auc_0_120","mean_late_excursion_120_180")
base_numeric <- c("age","bmi","baseline","carbohydrate_g","lipid_g","protein_g","dietary_fiber_g")
identifiers <- c("row_index","participant_id","episode_id","sample_id")
train <- all_data[all_data$participant_id %in% train_ids,c(identifiers,"sex","batch",base_numeric,curve_cols,outcomes),drop=FALSE]
# Evaluation response columns are never passed into a fitting/prediction frame.
test <- all_data[all_data$participant_id %in% test_ids,c(identifiers,"sex","batch",base_numeric),drop=FALSE]
rm(all_data)
stopifnot(setequal(unique(train$participant_id),train_ids),setequal(unique(test$participant_id),test_ids),
          !any(c(curve_cols,outcomes) %in% names(test)))
cat("R:",key,"| training people:",length(train_ids),"| evaluation people:",length(test_ids),"\n")
warns <- list(); diagnostics <- list(); designs <- list(); fitted <- list(); predictions <- list()
capture_warnings <- function(expr,label) withCallingHandlers(expr,warning=function(w) {
  warns[[length(warns)+1L]] <<- data.frame(task=key,context=label,message=conditionMessage(w))
  invokeRestart("muffleWarning")
})
person_rows <- !duplicated(train$participant_id)
scaling <- do.call(rbind,lapply(base_numeric,function(nm) {
  v <- train[[nm]][if(nm %in% c("age","bmi")) person_rows else rep(TRUE,nrow(train))]
  data.frame(predictor=nm,center=mean(v),scale=sd(v),n=length(v))
}))
if(any(!is.finite(scaling$scale) | scaling$scale<=0)) stop("Invalid training covariate scale")
for(j in seq_len(nrow(scaling))) {
  nm <- scaling$predictor[j]
  train[[nm]] <- (train[[nm]]-scaling$center[j])/scaling$scale[j]
  test[[nm]] <- (test[[nm]]-scaling$center[j])/scaling$scale[j]
}
category_levels <- list()
for(nm in c("sex","batch")) {
  lv <- sort(unique(train[[nm]]))
  if(length(lv)<2L || !all(test[[nm]] %in% lv)) stop("Evaluation category is absent from training")
  train[[nm]] <- factor(train[[nm]],levels=lv); test[[nm]] <- factor(test[[nm]],levels=lv)
  category_levels[[nm]] <- lv
}
train$participant_id <- factor(train$participant_id)
train$Y <- I(as.matrix(train[curve_cols]))

# Expression people: the cohort in fold order; each person has one RNA sample, a column of coexpression's matrix.
rna <- read_rna_index(rule$input$gene_qc, rule$input$sample_qc)
genes <- rna$genes
people <- read_csv_typed(rule$input$participant_folds, c("participant_id","sample_id","batch","sex"))["participant_id"]
stopifnot(!anyDuplicated(people$participant_id))
if(!all(people$participant_id %in% rna$people)) stop("A cohort participant has no RNA in coexpression's matrix")
reg <- read_regulon(rule$input$audit, rule$input$coverage)   # the exact regulon of the activity step
stopifnot(length(reg)>0,
          all(vapply(reg,function(r) length(r$tfmode)>=min_targets && all(names(r$tfmode) %in% genes) && all(abs(r$tfmode)==1),logical(1))))
itrain <- match(train_ids,people$participant_id); itest <- match(test_ids,people$participant_id)
if(anyNA(c(itrain,itest))) stop("RNA samples are missing for a training or evaluation participant")
all_columns <- c(itrain,itest)
rna_scaling <- list(); activity_transforms <- list(); pca_summary <- list()
train_by_variant <- list(); test_by_variant <- list()
for(variant in variants) {
  max_k <- if(mode=="inner") max(grid) else selected_components[[variant]]
  # k = 0 needs no RNA transform: the model is the baseline.
  if(max_k==0L) next
  x <- read_expression(rule$input[[variant]], genes, rna$people)[,people$participant_id,drop=FALSE]
  mu <- rowMeans(x[,itrain,drop=FALSE]); sdv <- numeric(nrow(x))
  for(start in seq.int(1,nrow(x),by=256L)) {
    ii <- seq.int(start,min(nrow(x),start+255L))
    sdv[ii] <- sqrt(rowSums((x[ii,itrain,drop=FALSE]-mu[ii])^2)/(length(itrain)-1L))
  }
  # Keep the activity step's whole background and target set: a degenerate training gene stops for review.
  if(any(!is.finite(mu) | !is.finite(sdv) | sdv<=min_sd)) stop("Degenerate training gene: fixed scoring background cannot be retained")
  rna_scaling[[variant]] <- data.frame(variant=variant,gene=genes,training_mean=mu,training_sd=sdv,training_people=length(itrain))
  scores <- matrix(NA_real_,nrow=length(reg),ncol=length(all_columns),
                   dimnames=list(names(reg),people$participant_id[all_columns]))
  for(start in seq.int(1,length(all_columns),by=chunk)) {
    jj <- seq.int(start,min(length(all_columns),start+chunk-1L))
    signature <- (x[,all_columns[jj],drop=FALSE]-mu)/sdv
    z <- capture_warnings(viper::viper(signature,reg,method="none",minsize=min_targets,nes=TRUE,
      pleiotropy=FALSE,bootstraps=0,adaptive.size=FALSE,eset.filter=FALSE,cores=1,verbose=FALSE),paste(variant,"VIPER"))
    if(!identical(dimnames(z),list(names(reg),colnames(scores)[jj])) || any(!is.finite(z))) stop("Invalid split-specific VIPER output")
    scores[,jj] <- z
  }
  rm(x,signature,z); gc()
  train_scores <- t(scores[,seq_along(itrain),drop=FALSE])
  if(any(apply(train_scores,2,sd)<=min_sd)) stop("Constant training TF activity; no regulator was silently removed")
  pca <- prcomp(train_scores,center=TRUE,scale.=TRUE,rank.=max_k)
  if(ncol(pca$rotation)<max_k || pca$sdev[max_k]<=as.numeric(p$pca_rank_tol)*pca$sdev[1]) stop("Insufficient training PCA rank for the fixed candidate grid")
  for(j in seq_len(max_k)) if(pca$rotation[which.max(abs(pca$rotation[,j])),j]<0) {
    pca$rotation[,j] <- -pca$rotation[,j]; pca$x[,j] <- -pca$x[,j]
  }
  # Evaluation people are projected with the training centre, scale and loadings; PC scores in training-SD units.
  projected <- sweep(predict(pca,t(scores)),2,pca$sdev[seq_len(max_k)],"/")
  pc_names <- paste0("VIPER_PC",seq_len(max_k)); colnames(projected) <- pc_names
  tr <- train; te <- test
  for(j in seq_len(max_k)) {
    tr[[pc_names[j]]] <- projected[match(as.character(tr$participant_id),rownames(projected)),j]
    te[[pc_names[j]]] <- projected[match(te$participant_id,rownames(projected)),j]
  }
  train_by_variant[[variant]] <- tr; test_by_variant[[variant]] <- te
  activity_transforms[[variant]] <- list(regulators=names(reg),center=pca$center,scale=pca$scale,
    rotation=pca$rotation,component_sd=pca$sdev[seq_len(max_k)],training_people=people$participant_id[itrain],
    evaluation_people=people$participant_id[itest],scope="Training-only gene scaling and standardized-activity PCA")
  pca_summary[[variant]] <- data.frame(variant=variant,component=seq_len(max_k),
    variance_fraction=pca$sdev[seq_len(max_k)]^2/sum(pca$sdev^2),training_people=length(itrain))
  cat("R:",key,"training-only VIPER and PCA complete |",variant,"| regulators:",length(reg),"\n")
}
control <- lme4::lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000))
fit_point <- function(dd,response,terms,label,outcome,minute=NA_real_) {
  dd$response <- response
  f <- as.formula(paste("response ~",paste(terms,collapse=" + "),"+ (1 | participant_id)"))
  fit <- capture_warnings(lme4::lmer(f,data=dd,REML=TRUE,na.action=na.fail,control=control),paste(label,outcome,minute))
  opt <- fit@optinfo$conv$opt
  if(length(fit@optinfo$conv$lme4$messages) || (length(opt) && any(opt!=0))) stop("Training lmer optimization did not converge")
  if(nobs(fit)!=nrow(dd) || !is.null(attr(lme4::getME(fit,"X"),"col.dropped"))) stop("A training model dropped rows or columns")
  diagnostics[[length(diagnostics)+1L]] <<- data.frame(task=key,model=label,outcome=outcome,minute=minute,
    training_dinners=nobs(fit),training_participants=nlevels(dd$participant_id),
    singular=lme4::isSingular(fit,tol=as.numeric(p$singular_tol)),convergence_ok=TRUE,residual_sd=sigma(fit))
  fit
}
fit_family <- function(dd,tt,terms,label,with_scalars) {
  X <- model.matrix(reformulate(terms),dd); Xt <- model.matrix(reformulate(terms),tt)
  if(qr(X)$rank!=ncol(X) || !identical(colnames(X),colnames(Xt))) stop("Nonestimable training design or inconsistent evaluation columns")
  designs[[length(designs)+1L]] <<- data.frame(task=key,model=label,columns=ncol(X),rank=qr(X)$rank,condition_number=kappa(X,exact=TRUE))
  cat("R:",key,"functional model",label,"\n")
  f <- as.formula(paste("Y ~",paste(terms,collapse=" + "),"+ (1 | participant_id)"))
  fit <- capture_warnings(fastFMM::fui(formula=f,data=dd,family="gaussian",var=FALSE,analytic=TRUE,
    parallel=FALSE,silent=TRUE,nknots_min=5,nknots_min_cov=5,smooth_method="GCV.Cp",splines="tp",
    subj_id="participant_id",n_cores=1,seed=as.integer(p$fui_seed)+outer,design_mat=FALSE,
    residuals=FALSE,randeffs=FALSE,impute_outcome=FALSE,override_zero_var=FALSE,unsmooth=TRUE),label)
  B <- fit$betaHat
  if(!identical(dim(B),c(ncol(X),length(times))) || !identical(rownames(B),colnames(X)) || any(!is.finite(B))) stop("Invalid functional coefficient contract")
  pointwise <- sapply(seq_along(times),function(j) lme4::fixef(fit_point(dd,dd$Y[,j],terms,label,"functional_point",times[j])))
  if(!identical(dim(pointwise),dim(fit$betaTilde)) || max(abs(pointwise-fit$betaTilde))>as.numeric(p$pointwise_tol)*max(1,max(abs(pointwise)))) stop("Underlying pointwise fits disagree with fastFMM")
  phat <- Xt %*% B
  pr <- tt[identifiers]; pr$fold <- outer; pr$model <- label
  for(j in seq_along(curve_cols)) pr[[paste0("pred_",curve_cols[j])]] <- phat[,j]
  scalar_beta <- list()
  if(with_scalars) for(outcome in outcomes) {
    s <- fit_point(dd,dd[[outcome]],terms,label,outcome)
    y <- as.numeric(predict(s,newdata=tt,re.form=NA,allow.new.levels=TRUE,na.action=na.fail))
    if(!isTRUE(all.equal(y,as.numeric(Xt %*% lme4::fixef(s)),tolerance=as.numeric(p$scalar_tol)))) stop("Scalar prediction is not fixed-effect only")
    pr[[paste0("pred_",outcome)]] <- y
    scalar_beta[[outcome]] <- lme4::fixef(s)
  }
  if(any(!is.finite(as.matrix(pr[grepl("^pred_",names(pr))])))) stop("Nonfinite forecast")
  fitted[[label]] <<- list(terms=terms,columns=colnames(X),functional_beta=B,scalar_beta=scalar_beta)
  pr
}
# Inner tasks tune on the curve only, so their scalar models are not fitted.
base_terms <- c(base_numeric,"sex","batch")
predictions$M0 <- fit_family(train,test,base_terms,"M0",mode=="outer")
for(variant in variants) {
  ks <- if(mode=="inner") grid[grid>0L] else selected_components[[variant]]
  for(k in ks) {
    label <- if(mode=="inner") paste0(variant,"_k",k) else paste0("VIPER_",variant)
    if(k==0L) {
      predictions[[label]] <- predictions$M0; predictions[[label]]$model <- label
      fitted[[label]] <- fitted$M0
    } else {
      terms <- c(base_terms,paste0("VIPER_PC",seq_len(k)))
      predictions[[label]] <- fit_family(train_by_variant[[variant]],test_by_variant[[variant]],terms,label,mode=="outer")
    }
  }
}
write_csv <- function(x,name) arrow::write_csv_arrow(x,rule$output[[name]])
write_csv(do.call(rbind,predictions),"predictions")
write_csv(scaling,"covariate_scaling")
write_csv(do.call(rbind,diagnostics),"fit_diagnostics")
write_csv(do.call(rbind,designs),"design_audit")
write_csv(if(length(warns)) do.call(rbind,warns) else data.frame(task=character(),context=character(),message=character()),"warnings")
write_csv(if(length(rna_scaling)) do.call(rbind,rna_scaling) else
  data.frame(variant=character(),gene=character(),training_mean=double(),training_sd=double(),training_people=integer()),"gene_scaling")
write_csv(if(length(pca_summary)) do.call(rbind,pca_summary) else
  data.frame(variant=character(),component=integer(),variance_fraction=double(),training_people=integer()),"pca_summary")
saveRDS(list(task=list(key=key,mode=mode,outer_fold=outer,inner_fold=inner,selected_components=selected_components),
             models=fitted,covariate_scaling=scaling,categorical_levels=category_levels,activity_transforms=activity_transforms,
             versions=versions,scope="Fixed-effect forecasts; frozen upstream RNA preprocessing"),rule$output$fitted,compress=FALSE)
if(mode=="outer") {
  # A person-balanced training mean at each outcome coordinate is the R2 reference.
  null <- sapply(c(curve_cols,outcomes),function(nm) mean(tapply(train[[nm]],train$participant_id,mean)))
  write_csv(data.frame(fold=outer,outcome_coordinate=names(null),training_mean=unname(null)),"null_reference")
}
cat("R:",key,"completed | models:",paste(names(predictions),collapse=" "),"| convergence checks:",length(diagnostics),
    "| singular:",sum(vapply(diagnostics,function(z) z$singular,logical(1))),"| warnings:",length(warns),"\n")
