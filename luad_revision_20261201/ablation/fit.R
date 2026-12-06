# Fit model and screening ablations using development data only.
# Rscript --vanilla --encoding=UTF-8 fit.R WORKSPACE AGGREGATE_DIR PRIVATE_DIR [all|primary-only|nested-only]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
mode <- if (length(args)==4L) match.arg(args[4],c("all","primary-only","nested-only")) else "all"
work <- normalizePath(args[1], winslash = "/")
out <- args[2]
private <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dir.create(private, showWarnings = FALSE, recursive = TRUE)
.libPaths(c(file.path(work, "Rlibs"), .libPaths()))
suppressPackageStartupMessages({library(survival); library(glmnet)})
write_result <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
set.seed(20261201)
grid <- c(0, .001, .003, .01, .03, .1, .3, 1, 3, 10, 30, 100, Inf)
finite_path <- rev(grid[is.finite(grid) & grid > 0])
data_dir <- file.path(work, "分析数据")
original <- file.path(data_dir, "modeling_v2")
z <- read.csv(file.path(data_dir, "clinical/TCGA-LUAD.csv"), fileEncoding = "UTF-8-BOM")
z$stage_core <- sub("^STAGE (II|I)[AB]?$", "\\1", toupper(z$stage))
z <- subset(z, include_primary == 1 & stage_core %in% c("I","II") & sex %in% c("male","female") &
              is.finite(age) & is.finite(os_time_months) & !is.na(os_event))
z$os_time_months[z$os_time_months <= 0] <- .01
z$male <- as.numeric(z$sex == "male")
z$stage_ii <- as.numeric(z$stage_core == "II")
z$time36 <- pmin(z$os_time_months, 36)
z$event36 <- as.integer(z$os_event == 1 & z$os_time_months <= 36)
clinical <- as.matrix(z[,c("age","male","stage_ii")])
common <- readLines(file.path(data_dir,"common_genes.txt"))
df <- read.delim(gzfile(file.path(data_dir, "expression/TCGA-LUAD.tsv.gz")),
                 check.names = FALSE, stringsAsFactors = FALSE)
x <- t(as.matrix(df[match(common,df[[1]]), z$sample_id, drop = FALSE]))
colnames(x) <- common
rm(df)
stopifnot(nrow(z) == 383, sum(z$event36) == 82, length(common) == 12414,
          !anyDuplicated(common), all(is.finite(x)), !anyDuplicated(z$sample_id))

folds_for <- function(indices, number, seed) {
  set.seed(seed)
  assignment <- integer(length(indices))
  for (event in 0:1) {
    positions <- which(z$event36[indices] == event)
    assignment[positions] <- sample(rep(seq_len(number), length.out = length(positions)))
  }
  assignment
}
set.seed(20261201)
random <- setNames(replicate(50, sample(common,50,replace = FALSE), simplify = FALSE),
                   sprintf("random%02i",1:50))
stopifnot(length(unique(lapply(random,sort))) == 50)
all_i <- seq_len(nrow(z))
outer <- folds_for(all_i,5,20261201)
terms_cl <- colnames(clinical)
control <- coxph.control()

unpenalised <- function(design, y) {
  coxph.fit(x=design, y=y, strata=NULL, offset=NULL, init=NULL, control=control,
            weights=NULL, method="efron", rownames=NULL, resid=FALSE, nocenter=c(-1,0,1))
}
rank_genes <- function(xtr, y) {
  # coxph.fit calls the compiled Efron fitter directly, avoiding the formula/data-frame
  # construction for each gene. Feature columns follow the archived gene order for ties.
  stats <- vapply(seq_len(ncol(xtr)), function(j) {
    m <- suppressWarnings(unpenalised(xtr[,j,drop=FALSE], y))
    stat <- abs(m$coefficients[1]) / sqrt(m$var[1,1])
    if (is.finite(stat)) stat else 0
  }, numeric(1))
  names(stats) <- colnames(xtr)
  head(sort(stats, decreasing=TRUE), 50)
}
preprocess <- function(i,j) {
  ctr <- colMeans(x[i,,drop=FALSE])
  # scale() uses n-1, as in the original TCGA and cohort-specific transformations.
  train <- scale(x[i,,drop=FALSE], center=ctr, scale=TRUE)
  spread <- attr(train,"scaled:scale")
  zero <- !is.finite(spread) | spread == 0
  if (any(zero)) {
    spread[zero] <- 1
    train[,zero] <- 0
  }
  test <- sweep(sweep(x[j,,drop=FALSE],2,ctr,"-"),2,spread,"/")
  list(train=train, test=test)
}
make_riskset <- function(i) {
  at <- sort(unique(z$time36[i][z$event36[i] == 1]))
  list(risk=base::outer(at,z$time36[i],"<=")*1,
       d=vapply(at,function(t) sum(z$time36[i] == t & z$event36[i] == 1),integer(1)))
}
baseline <- function(d, eta) {
  mu <- colMeans(eta)
  weighted_at_risk <- d$risk %*% exp(sweep(eta,2,mu,"-"))
  colSums(d$d / weighted_at_risk) * exp(-mu)
}
predict36 <- function(eta, h0) -expm1(-exp(pmin(sweep(eta,2,log(h0),"+"),700)))
ipcw <- function(i,j) {
  # Reverse KM: in a tied risk set the deaths leave before the censorings.
  time <- z$os_time_months[i]
  died <- z$os_event[i] == 1
  cens_times <- sort(unique(time[!died & time <= 36]))
  factors <- vapply(cens_times,function(t) 1-sum(time == t & !died) /
                      (sum(time >= t)-sum(time == t & died)),numeric(1))
  G <- c(1,cumprod(factors))
  event <- z$event36[j] == 1
  after <- z$os_time_months[j] > 36
  w <- numeric(length(j))
  w[event] <- 1/G[1 + vapply(z$os_time_months[j][event],function(t) sum(cens_times < t),integer(1))]
  w[after] <- 1/tail(G,1)
  stopifnot(all(is.finite(w)))
  w
}
qc_log <- list()
path_fit <- function(tr, yy, clin_b, split, panel) {
  alerts <- character()
  b0 <- withCallingHandlers(unpenalised(tr, yy)$coefficients,warning=function(w) {
    alerts <<- c(alerts,conditionMessage(w)); invokeRestart("muffleWarning")
  })
  # Match predict.coxph's convention for a nonestimable column. Rarely expressed
  # or linearly dependent random-panel genes can have no information in a fold.
  absent <- colnames(tr)[is.na(b0)]
  b0[is.na(b0)] <- 0
  qc_log[[length(qc_log)+1L]] <<- data.frame(split=split,panel=panel,
      aliased_count=length(absent),aliased_terms=paste(absent,collapse="|"),
      warning_count=length(alerts),warnings=paste(alerts,collapse=" | "))
  fit <- glmnet(tr, yy, family="cox", alpha=0, lambda=finite_path,
                penalty.factor=c(rep(0,3),rep(1,ncol(tr)-3)), standardize=FALSE,
                cox.ties="efron", control=list(thresh=1e-11,maxit=1000000))
  stopifnot(isTRUE(all.equal(fit$lambda,finite_path,check.attributes=FALSE)), fit$jerr == 0)
  out <- cbind(b0,as.matrix(coef(fit))[,rev(seq_along(finite_path)),drop=FALSE],
               c(clin_b,rep(0,ncol(tr)-3)))
  rownames(out) <- colnames(tr)
  colnames(out) <- as.character(grid)
  out
}
eval_fold <- function(i,j,panel_list,save_predictions=FALSE,split) {
  pre <- preprocess(i,j)
  y <- Surv(z$time36[i],z$event36[i])
  rank <- rank_genes(pre$train,y)
  panels <- c(list(ranked50=names(rank)),panel_list)
  train_cl <- clinical[i,,drop=FALSE]
  test_cl <- clinical[j,,drop=FALSE]
  bclinical <- unpenalised(train_cl,y)$coefficients
  riskset <- make_riskset(i)
  w <- ipcw(i,j)
  loss <- matrix(NA_real_,length(panels),length(grid), dimnames=list(names(panels),as.character(grid)))
  pred <- if (save_predictions) array(NA_real_, c(length(j),length(grid),length(panels)),
                              dimnames=list(NULL,as.character(grid),names(panels))) else NULL
  for (p in names(panels)) {
    genes <- panels[[p]]
    tr <- cbind(train_cl,pre$train[,genes,drop=FALSE])
    te <- cbind(test_cl,pre$test[,genes,drop=FALSE])
    B <- path_fit(tr,y,bclinical,split,p)
    h0 <- baseline(riskset,tr %*% B)
    risk <- predict36(te %*% B,h0)
    stopifnot(all(is.finite(risk)))
    loss[p,] <- colSums(w * (z$event36[j] - risk)^2)
    if (save_predictions) pred[,,p] <- risk
  }
  list(rank=rank,loss=loss,private=pred,idx=j,weights=w)
}

tune <- function(scores) max(which(scores == min(scores)))
if (mode!="nested-only") {
write_result(data.frame(fold=1:5,training=vapply(1:5,function(k)sum(outer!=k),integer(1)),
                        training_events=vapply(1:5,function(k)sum(z$event36[outer!=k]),integer(1)),
                        heldout=vapply(1:5,function(k)sum(outer==k),integer(1)),
                        heldout_events=vapply(1:5,function(k)sum(z$event36[outer==k]),integer(1))),"folds")
folds <- lapply(1:5,function(k) {
  message(format(Sys.time())," training fold ", k)
  eval_fold(which(outer!=k),which(outer==k),random,TRUE,paste0("fold",k))
})
loss_all <- Reduce("+",lapply(folds,"[[","loss"))/nrow(z)
ranked_idx <- tune(loss_all["ranked50",])
random_idx <- tune(colMeans(loss_all[names(random),,drop=FALSE]))
selected <- function(p,fit) {
  if (fit=="ordinary") return(1L)
  if (fit=="rankedlambda" || p=="ranked50") return(ranked_idx)
  random_idx
}
tuning <- do.call(rbind,lapply(seq_along(folds),function(k) {
  v <- as.data.frame(as.table(folds[[k]]$loss/length(folds[[k]]$idx)),stringsAsFactors=FALSE)
  names(v) <- c("panel","lambda","heldout_ipcw_brier")
  data.frame(fold=k,v)
}))
write_result(tuning,"tuning_curve")
write_result(data.frame(lambda=grid,ranked50=loss_all["ranked50",],
                        random50_mean=colMeans(loss_all[names(random),,drop=FALSE]),
                        winner_ranked=seq_along(grid)==ranked_idx,
                        winner_random=seq_along(grid)==random_idx),"lambda_selection")
message(format(Sys.time())," selected ranked lambda ",grid[ranked_idx],"; random lambda ",grid[random_idx])

pre <- preprocess(all_i,integer(0))
y <- Surv(z$time36,z$event36)
ranked <- rank_genes(pre$train,y)
reference_rank <- read.csv(file.path(original,"topk_ranked_genes.csv"))
stopifnot(identical(names(ranked), reference_rank$gene),
          max(abs(unname(ranked)-reference_rank$abs_wald)) < 1e-8)
rank_by_fold <- c(list(full=ranked),setNames(lapply(folds,"[[","rank"),paste0("fold",1:5)))
all_panels <- c(list(ranked50=names(ranked)),random)
genes <- do.call(rbind,lapply(names(rank_by_fold),function(f) {
  vals <- rank_by_fold[[f]]
  data.frame(split=f,panel="ranked50",position=seq_along(vals),gene=names(vals),abs_wald=as.numeric(vals))
}))
genes <- rbind(genes,do.call(rbind,lapply(names(random),function(p)
  data.frame(split="all",panel=p,position=1:50,gene=random[[p]],abs_wald=NA_real_))))
write_result(genes,"selected_genes")
pairs <- combn(names(rank_by_fold),2)
overlap <- data.frame(first=pairs[1,],second=pairs[2,],shared=vapply(seq_len(ncol(pairs)),function(i)
  length(intersect(names(rank_by_fold[[pairs[1,i]]]),names(rank_by_fold[[pairs[2,i]]]))),integer(1)))
overlap$jaccard <- overlap$shared/(100-overlap$shared)
write_result(overlap,"overlap")

bclinical <- unpenalised(clinical,y)$coefficients
names(bclinical) <- terms_cl
riskset <- make_riskset(all_i)
hclinical <- baseline(riskset,clinical %*% bclinical)[1]
coeffs <- list(clinical=data.frame(model="clinical",term=terms_cl,coefficient=as.numeric(bclinical)))
bases <- list(clinical=data.frame(model="clinical",horizon_months=36,cumulative_baseline_hazard=hclinical,
                                  panel="clinical",fit="clinical",lambda=Inf))
reference_b <- read.csv(file.path(original,"model_coefficients_complete.csv"))
reference_h <- read.csv(file.path(original,"model_baselines.csv"))
reference_p <- read.csv(file.path(original,"predictions_36m.csv"),check.names=FALSE)
reference_p <- subset(reference_p,cohort=="TCGA-LUAD")
reference_p <- reference_p[match(z$sample_id,reference_p$sample_id),]
check_reference <- function(ref,design,b,h0) {
  rows <- subset(reference_b,model==ref)
  b_ref <- setNames(rows$coefficient,rows$term)
  stopifnot(setequal(names(b),names(b_ref)))
  data.frame(model=ref, max_abs_coefficient_error=max(abs(b-b_ref[names(b)])),
             abs_baseline_error=abs(h0-reference_h$cumulative_baseline_hazard[reference_h$model==ref]),
             max_abs_patient_risk_error=max(abs(predict36(design %*% b,h0)-reference_p[[ref]])))
}
checks <- list(clinical=check_reference("clinical",clinical,bclinical,hclinical))
oof <- list()
for (p in names(all_panels)) {
  tr <- cbind(clinical,pre$train[,all_panels[[p]],drop=FALSE])
  B <- path_fit(tr,y,bclinical,"full",p)
  h0 <- baseline(riskset,tr %*% B)
  if (p=="ranked50") checks$ranked50 <- check_reference("top50",tr,B[,1],h0[1])
  variants <- if (p=="ranked50") c("ordinary","ridge") else c("ordinary","ridge","rankedlambda")
  for (v in variants) {
    j <- selected(p,v)
    model <- paste(p,v,sep="_")
    coeffs[[model]] <- data.frame(model=model,term=rownames(B),coefficient=unname(B[,j]))
    bases[[model]] <- data.frame(model=model,horizon_months=36,cumulative_baseline_hazard=h0[j],
                                 panel=p,fit=v,lambda=grid[j])
    oof[[model]] <- do.call(rbind,lapply(seq_along(folds),function(k) {
      f <- folds[[k]]
      n <- length(f$idx)
      risk <- f$private[,j,p]
      loss <- function(col) f$weights*(z$event36[f$idx]-f$private[,col,p])^2
      er <- loss(j)
      data.frame(fold=k,panel=p,model=model,lambda=grid[j],n=n,ipcw_brier=mean(er),
                 difference_vs_clinical=mean(er-loss(length(grid))),difference_vs_ordinary=mean(er-loss(1)))
    }))
  }
}
checks <- do.call(rbind,checks)
stopifnot(all(as.matrix(checks[,-1]) < 1e-8))
write_result(checks,"training_checks")
write_result(do.call(rbind,coeffs),"coefficients")
write_result(do.call(rbind,bases),"baselines")
oof <- do.call(rbind,oof)
write_result(oof,"oof_summary")
write_result(do.call(rbind,qc_log),"ordinary_fit_checks")
saveRDS(list(folds=folds, sample_id=z$sample_id,grid=grid, outer=outer),file.path(private,"heldout_predictions.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"training_session.txt"))
message(format(Sys.time())," exported frozen final fits")
}

# The outer hold-out contributes neither gene identities nor the ridge strength to its own
# prediction. The primary ablation is the ranked panel, so nested estimates focus on that pair.
if (mode!="primary-only") {
  outer_record <- readRDS(file.path(private,"heldout_predictions.rds"))
  stopifnot(identical(outer_record$sample_id,z$sample_id), identical(outer_record$outer,outer),
            identical(outer_record$grid,grid))
  nested_results <- list()
  inner_curves <- list()
  private_nested <- list()
  for (k in 1:5) {
    message(format(Sys.time())," nested inner selection for outer fold ",k)
    train <- which(outer!=k)
    inner <- folds_for(train,4,20261201+k)
    all_losses <- numeric(length(grid))
    for (h in 1:4) {
      f <- eval_fold(train[inner!=h],train[inner==h],list(),FALSE,paste0("outer",k,"_inner",h))
      all_losses <- all_losses+as.numeric(f$loss["ranked50",])
      inner_curves[[length(inner_curves)+1L]] <- data.frame(outer_fold=k,inner_fold=h,
          heldout=length(f$idx),heldout_events=sum(z$event36[f$idx]),lambda=grid,
          ipcw_brier=as.numeric(f$loss["ranked50",])/length(f$idx))
    }
    column <- tune(all_losses/length(train))
    f <- outer_record$folds[[k]]
    stopifnot(identical(f$idx,which(outer==k)))
    risks <- cbind(clinical=f$private[,length(grid),"ranked50"],
                   ordinary=f$private[,1,"ranked50"],ridge=f$private[,column,"ranked50"])
    losses <- f$weights*(z$event36[f$idx]-risks)^2
    means <- colMeans(losses)
    nested_results[[k]] <- data.frame(outer_fold=k,heldout=length(f$idx),events=sum(z$event36[f$idx]),
       inner_lambda=grid[column],clinical=means[["clinical"]],ordinary=means[["ordinary"]],
       ridge=means[["ridge"]],ridge_minus_ordinary=mean(losses[,"ridge"]-losses[,"ordinary"]),
       ridge_minus_clinical=mean(losses[,"ridge"]-losses[,"clinical"]))
    private_nested[[k]] <- data.frame(sample_id=z$sample_id[f$idx],outer_fold=k,risks,
                                      early_event=z$event36[f$idx],weight=f$weights)
  }
  write_result(do.call(rbind,nested_results),"nested_oof")
  write_result(do.call(rbind,inner_curves),"nested_tuning")
  write_result(do.call(rbind,Filter(function(d) grepl("_inner",d$split),qc_log)),"nested_fit_checks")
  saveRDS(do.call(rbind,private_nested),file.path(private,"nested_ranked_predictions.rds"))
  message(format(Sys.time())," exported nested ranked-panel evaluation")
}
