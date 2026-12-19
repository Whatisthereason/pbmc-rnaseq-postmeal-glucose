# One held-out participant fold; all model fitting uses training rows only.
# Cross-validation step of the glucose-curve prediction, as in the co-author's earlier analysis.
# One call = one fold of one model run (rule prediction_cv_<model>_f<k>); paths, fold and model come from the rule.
source(file.path(Sys.getenv("PIPELINE_WORKFLOW"), "lib", "rule.R"))
rule <- load_rule()
options(stringsAsFactors=FALSE, width=150, warn=1)
library(lme4)
library(fastFMM)
cfg <- jsonlite::read_json(rule$input$config,simplifyVector=TRUE)
fold <- as.integer(rule$params$fold)
stopifnot(fold %in% seq_len(cfg$folds))
prefix <- sprintf("fold_%02d_",fold)
out <- function(kind) rule$output[[sprintf("%s_%02d",kind,fold)]]  # declared output of this fold, e.g. pred_03
# Model families and the extra fixed-effect block come from config (a config without these keys fits the baseline model only).
families_cfg <- if(is.null(cfg$families)) "M0" else as.character(cfg$families)
z_columns <- as.character(cfg$z_columns)
stopifnot(identical(families_cfg[1],"M0"),all(families_cfg %in% c("M0","M1","M2")),length(families_cfg)<=2,(length(families_cfg)==2)==(length(z_columns)>0))
ext_family <- if(length(families_cfg)==2) families_cfg[2] else NULL  # M1 or M2: M0 + the z_columns block
stopifnot(identical(if(is.null(ext_family)) "M0" else ext_family, rule$params$model))  # config.json matches the rule
versions <- setNames(lapply(c("fastFMM","lme4","arrow","jsonlite","mgcv"),function(p) as.character(packageVersion(p))),
                     c("fastFMM","lme4","arrow","jsonlite","mgcv"))
if (!all(c("subj_id","n_cores","unsmooth","impute_outcome") %in% names(formals(fastFMM::fui)))) stop("Unsupported fastFMM API")
capture.output(sessionInfo(),file=out("session_info"))
# CSV inputs, read with Arrow's own parser and an explicit schema (not read.csv: its text-to-double conversion
# can differ in the last bit). Ids and categories are strings, everything else double.
read_input_csv <- function(path,string_cols){
  stopifnot(file.exists(path),file.size(path)>0)
  hdr <- strsplit(readLines(path,n=1),",",fixed=TRUE)[[1]]
  stopifnot(all(string_cols %in% hdr),!anyDuplicated(hdr))
  sch <- do.call(arrow::schema,setNames(lapply(hdr,function(n) if(n %in% string_cols) arrow::utf8() else arrow::float64()),hdr))
  x <- as.data.frame(arrow::read_csv_arrow(path,col_types=sch))
  stopifnot(identical(names(x),hdr),nrow(x)>0,all(vapply(x[hdr[!hdr %in% string_cols]],is.double,logical(1))),
            all(vapply(x[string_cols],is.character,logical(1))))
  x
}
d <- read_input_csv(rule$input$model_input,c("participant_id","sample_id","episode_id","batch","sex"))
assignment <- read_input_csv(rule$input$participant_folds,c("participant_id","sample_id","batch","sex"))
stopifnot(!anyDuplicated(assignment$participant_id),nrow(assignment)==cfg$expected_participants,nrow(d)==cfg$expected_dinners)
matched <- match(d$participant_id,assignment$participant_id)
if(anyNA(matched)) stop("A dinner is missing a participant fold")
fold_for_row <- assignment$fold[matched]
train <- d[fold_for_row != fold,,drop=FALSE]
test_rows <- which(fold_for_row == fold)
times <- seq(0,180,15)
curve_cols <- sprintf("meal_%02d%02d",times %/% 60,times %% 60)
outcomes <- c("signed_incremental_auc_0_120","mean_late_excursion_120_180")
base_numeric <- c("age","bmi","baseline","carbohydrate_g","lipid_g","protein_g","dietary_fiber_g")
stopifnot(all(z_columns %in% names(d)))
person_numeric <- c("age","bmi",z_columns)
numeric_predictors <- c(base_numeric,z_columns)
identifiers <- c("row_index","participant_id","episode_id","sample_id")
# Held-out response values are deliberately absent from the prediction frame.
test <- d[test_rows,c(identifiers,"sex","batch",numeric_predictors),drop=FALSE]
stopifnot(!any(c(curve_cols,outcomes) %in% names(test)),
          !length(intersect(train$participant_id,test$participant_id)),nrow(test)>0)
rm(d)
cat("Fold",fold,"| training people:",length(unique(train$participant_id)),"| held-out people:",length(unique(test$participant_id)),"\n")
person_rows <- !duplicated(train$participant_id)
scaling <- do.call(rbind,lapply(numeric_predictors,function(nm) {
    values <- train[[nm]][if(nm %in% person_numeric) person_rows else rep(TRUE,nrow(train))]
    data.frame(fold=fold,predictor=nm,train_mean=mean(values),train_sd=sd(values),n=length(values),
               weighting=if(nm %in% person_numeric) "training_participants" else "training_dinners")
}))
if(any(!is.finite(scaling$train_sd) | scaling$train_sd<=0)) stop("Invalid training predictor scale")
for(j in seq_len(nrow(scaling))) {
    nm <- scaling$predictor[j]
    train[[nm]] <- (train[[nm]]-scaling$train_mean[j])/scaling$train_sd[j]
    test[[nm]] <- (test[[nm]]-scaling$train_mean[j])/scaling$train_sd[j]
}
categories <- list()
for(nm in c("sex","batch")) {
    lv <- sort(unique(train[[nm]]))
    if(length(lv)<2 || !all(test[[nm]] %in% lv)) stop("Held-out fixed-effect levels are unavailable in training")
    train[[nm]] <- factor(train[[nm]],levels=lv); test[[nm]] <- factor(test[[nm]],levels=lv)
    categories[[nm]] <- data.frame(fold=fold,predictor=nm,level=lv,reference=lv==lv[1])
}
train$participant_id <- factor(train$participant_id)
train$Y <- I(as.matrix(train[curve_cols]))
families <- list(M0=c(base_numeric,"sex","batch"))
if(!is.null(ext_family)) families[[ext_family]] <- c(base_numeric,"sex","batch",z_columns)
warnings_saved <- list(); diagnostic <- list(); design <- list(); fixed_models <- list(); predictions <- list()
control <- lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000))
capture_warnings <- function(expr,label) withCallingHandlers(expr,warning=function(w) {
    warnings_saved[[length(warnings_saved)+1L]] <<- data.frame(fold=fold,context=label,message=conditionMessage(w))
    invokeRestart("muffleWarning")
})
fit_scalar <- function(response,terms,label,outcome,minute=NA_real_) {
    dd <- train; dd$response <- response
    f <- as.formula(paste("response ~",paste(terms,collapse=" + "),"+ (1 | participant_id)"))
    fit <- capture_warnings(lmer(f,data=dd,REML=TRUE,na.action=na.fail,control=control),paste(label,outcome,minute))
    opt <- fit@optinfo$conv$opt
    if(length(fit@optinfo$conv$lme4$messages) || (length(opt) && any(opt!=0))) stop("Training lmer optimization did not converge")
    if(nobs(fit)!=nrow(train) || !is.null(attr(getME(fit,"X"),"col.dropped"))) stop("Training model dropped rows or fixed effects")
    diagnostic[[length(diagnostic)+1L]] <<- data.frame(fold=fold,model=label,outcome=outcome,minute=minute,
        training_dinners=nobs(fit),training_participants=nlevels(train$participant_id),
        singular=isSingular(fit,tol=1e-4),convergence_ok=TRUE,residual_sd=sigma(fit))
    fit
}
for(label in names(families)) {
    terms <- families[[label]]
    X <- model.matrix(reformulate(terms),train)
    Xt <- model.matrix(reformulate(terms),test)
    if(qr(X)$rank!=ncol(X) || !identical(colnames(X),colnames(Xt))) stop("Training design is not estimable or prediction columns differ")
    design[[label]] <- data.frame(fold=fold,model=label,training_rows=nrow(X),heldout_rows=nrow(Xt),
        columns=ncol(X),rank=qr(X)$rank,condition_number=kappa(X,exact=TRUE))
    cat("R: fold",fold,"functional",label,"| training-only smoothing\n")
    f <- as.formula(paste("Y ~",paste(terms,collapse=" + "),"+ (1 | participant_id)"))
    fit <- capture_warnings(fastFMM::fui(formula=f,data=train,family="gaussian",var=FALSE,analytic=TRUE,
        parallel=FALSE,silent=TRUE,nknots_min=5,nknots_min_cov=5,smooth_method="GCV.Cp",splines="tp",
        subj_id="participant_id",n_cores=1,seed=cfg$seed+fold,design_mat=FALSE,residuals=FALSE,
        randeffs=FALSE,impute_outcome=FALSE,override_zero_var=FALSE,unsmooth=TRUE),label)
    B <- fit$betaHat
    if(!identical(dim(B),c(ncol(X),13L)) || !identical(rownames(B),colnames(X)) || any(!is.finite(B))) stop("Invalid functional coefficient contract")
    pointwise <- sapply(seq_along(times),function(j) fixef(fit_scalar(train$Y[,j],terms,label,"functional_point",times[j])))
    if(!identical(dim(pointwise),dim(fit$betaTilde)) || max(abs(pointwise-fit$betaTilde))>2e-3*max(1,max(abs(pointwise)))) stop("Underlying training fits disagree with fastFMM")
    phat <- Xt %*% B
    p <- test[identifiers]; p$fold <- fold; p$model <- label
    for(j in seq_along(curve_cols)) p[[paste0("pred_",curve_cols[j])]] <- phat[,j]
    scalar_coef <- list()
    for(outcome in outcomes) {
        cat("R: fold",fold,"scalar",label,outcome,"\n")
        scalar <- fit_scalar(train[[outcome]],terms,label,outcome)
        predicted <- as.numeric(predict(scalar,newdata=test,re.form=NA,allow.new.levels=TRUE,na.action=na.fail))
        direct <- as.numeric(Xt %*% fixef(scalar))
        if(!isTRUE(all.equal(predicted,direct,tolerance=1e-10))) stop("Scalar prediction includes unexpected terms")
        p[[paste0("pred_",outcome)]] <- predicted
        scalar_coef[[outcome]] <- fixef(scalar)
    }
    if(any(!is.finite(as.matrix(p[grepl("^pred_",names(p))])))) stop("Nonfinite held-out prediction")
    predictions[[label]] <- p
    fixed_models[[label]] <- list(terms=terms,design_columns=colnames(X),functional_beta=B,
        scalar_beta=scalar_coef,grid_minutes=times,prediction="fixed_effects_only")
    rm(fit,scalar); gc()
}
# A person-balanced training mean at each outcome coordinate is the R2 reference.
reference <- sapply(c(curve_cols,outcomes),function(nm) mean(tapply(train[[nm]],train$participant_id,mean)))
saveRDS(list(fold=fold,models=fixed_models,scaling=scaling,categorical_levels=categories,
    null_training_mean=reference,scope="Participant-held-out; conditional on frozen full-cohort RNA representation"),
    out("fixed_models"),compress=FALSE)
write_table <- function(x,kind) arrow::write_csv_arrow(x,out(kind))
write_table(predictions[["M0"]],"pred")
if(!is.null(ext_family)) write_table(predictions[[ext_family]],paste0("pred_",tolower(ext_family)))
write_table(scaling,"scaling")
write_table(do.call(rbind,categories),"categorical_levels")
write_table(data.frame(fold=fold,outcome_coordinate=names(reference),training_mean=unname(reference)),"null")
write_table(do.call(rbind,diagnostic),"fit_diagnostics")
write_table(do.call(rbind,design),"design_audit")
write_table(if(length(warnings_saved)) do.call(rbind,warnings_saved) else data.frame(fold=integer(),context=character(),message=character()),"warnings")
complete <- list(complete=TRUE,fold=fold,training_dinners=nrow(train),heldout_dinners=nrow(test),
    training_participants=nlevels(train$participant_id),heldout_participants=length(unique(test$participant_id)),
    models=names(families),versions=versions,singular_fits=sum(vapply(diagnostic,function(x)x$singular,logical(1))),
    warnings=length(warnings_saved),convergence_checks=length(diagnostic),
    outputs=paste0(prefix,c("R_sessionInfo.txt","fixed_models.rds","predictions.csv","scaling.csv",
        "categorical_levels.csv","null_reference.csv","fit_diagnostics.csv","design_audit.csv","warnings.csv",if(!is.null(ext_family)) paste0("predictions_",tolower(ext_family),".csv"))))
jsonlite::write_json(complete,out("complete"),auto_unbox=TRUE,pretty=TRUE,na="null")
cat("R: fold",fold,"completed; all predictions use fixed effects only\n")
