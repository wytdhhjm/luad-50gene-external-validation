# Review the sensitivity of the UK result to which region is assayed.
# Rscript --vanilla region_review.R <public TRACERx cache with selected.csv> <revision> <output dir>
# Packages: fst, survival, riskRegression. No patient-level output is written.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
cache <- args[1]
rev <- args[2]
out <- args[3]
suppressPackageStartupMessages({library(fst); library(survival); library(riskRegression)})
dir.create(out, recursive=TRUE, showWarnings=FALSE)
clinical <- read.csv(file.path(cache,"selected.csv"),check.names=FALSE)
stopifnot(!anyDuplicated(clinical$patient),nrow(clinical)==129)
b <- read.csv(file.path(rev,"ablation/results/coefficients.csv"))
h <- read.csv(file.path(rev,"ablation/results/baselines.csv"))
bp <- read.csv(file.path(rev,"pathology/results/coefficients.csv"))
hp <- read.csv(file.path(rev,"pathology/results/baseline.csv"))
ridge <- subset(b,model=="ranked50_ridge" & !term %in% c("age","male","stage_ii"))
genes <- ridge$term
meta <- read_fst(file.path(cache,"2022-10-18all_metadata.fst"))
patients <- readRDS(file.path(cache,"20221109_TRACERx421_all_patient_df.rds"))
index_tumour <- setNames(patients$tumour_id_muttable_cruk,patients$cruk_id)
matrix_file <- file.path(cache,"2022-10-17_rsem_tpm_mat.fst")
meta <- subset(meta, patient %in% clinical$patient & tumour_id==index_tumour[patient] &
               timing=="Surgery" & Histology=="LUAD" &
               grepl("^CRUK[0-9]+_SU_T[0-9]+-R[0-9]+$",region) &
               region %in% metadata_fst(matrix_file)$columnNames)
meta <- meta[order(meta$patient,meta$region,method="radix"),]
stopifnot(!anyDuplicated(meta$region),length(genes)==50, all(meta$lesion1_sampled))
overview <- read.delim(file.path(cache,"sampleOverview.txt"))
oi <- match(sub("-R",".R",meta$region,fixed=TRUE),overview$region)
stopifnot(all(overview$sampleType[oi[!is.na(oi)]]=="primary"))
first <- which(!duplicated(meta$patient))
last <- which(!duplicated(meta$patient,fromLast=TRUE))
ids <- match(meta$patient,clinical$patient)
stopifnot(identical(clinical$region[ids[first]],meta$region[first]),
          identical(meta$patient[first],meta$patient[last]))
tpm <- read_fst(matrix_file,columns=c("gene_id",meta$region))
gene_rows <- match(genes,tpm$gene_id)
stopifnot(!anyNA(gene_rows),!anyDuplicated(tpm$gene_id))
expr <- log2(1+t(as.matrix(tpm[gene_rows,-1,drop=FALSE])))
colnames(expr) <- genes
stopifnot(all(is.finite(expr)),identical(rownames(expr),meta$region),
          max(abs(expr[first,]-as.matrix(clinical[ids[first],genes])))<1e-10)
fixed_ref <- expr[first,,drop=FALSE]
z <- scale(expr,center=colMeans(fixed_ref),scale=apply(fixed_ref,2,sd))
d <- clinical[ids,c("os_time_months","os_event","age","stage_ii","male","pT","pN")]
d$molecular <- drop(z %*% ridge$coefficient)
d$t2 <- as.integer(startsWith(d$pT,"2"))
d$t3plus <- as.integer(grepl("^[34]",d$pT))
d$npos <- as.integer(d$pN>0)
risk <- function(data,beta,baseline) -expm1(-baseline*exp(drop(as.matrix(data[,beta$term,drop=FALSE]) %*% beta$coefficient)))
for(key in c("clinical","ranked50_ridge")) {
    beta <- subset(b,model==key & term %in% c("age","male","stage_ii"))
    if(key=="ranked50_ridge") beta <- rbind(beta,data.frame(model=key,term="molecular",coefficient=1))
    d[[key]] <- risk(d,beta,h$cumulative_baseline_hazard[h$model==key])
}
for(key in c("tn","tn_genes")) d[[key]] <- risk(d,subset(bp,model==key),hp$baseline_h36[hp$model==key])
count <- table(meta$patient)
regions <- as.integer(count)
by_id <- split(d$ranked50_ridge,meta$patient)
within_range <- vapply(by_id,function(x)diff(range(x)),numeric(1))
crosses <- vapply(by_id,function(x)any(x>=.20) && any(x<.20),logical(1))
checks <- data.frame(
    total_patients=length(count), regions=nrow(meta), multiple_patients=sum(regions>1),
    min_regions=min(regions),max_regions=max(regions),
    multi_median_range=unname(median(within_range[regions>1])),
    multi_q75_range=unname(quantile(within_range[regions>1],.75)),
    multi_max_range=max(within_range[regions>1]),
    any_region_crosses_20pct=sum(crosses),
    opposite_first_last_at_20pct=sum((d$ranked50_ridge[first]>=.2)!=(d$ranked50_ridge[last]>=.2)),
    first_above=sum(d$ranked50_ridge[first]>=.2),last_above=sum(d$ranked50_ridge[last]>=.2))
write.csv(checks,file.path(out,"region_stability.csv"),row.names=FALSE)
rows <- list()
for(selector in c("first","last")) {
    sample <- d[if(selector=="first")first else last,]
    point <- Score(as.list(sample[,c("clinical","ranked50_ridge","tn","tn_genes")]),
                   Surv(os_time_months,os_event)~1,data=sample,times=36,
                   metrics=c("brier","auc"),null.model=FALSE,se.fit=FALSE,
                   contrasts=FALSE,verbose=0)
    for(metric in c("AUC","Brier")) {
        s <- point[[metric]]$score
        value <- setNames(s[[metric]],as.character(s$model))
        for (base in c("clinical","tn")) {
            added <- if(base=="tn")"tn_genes" else "ranked50_ridge"
            rows[[length(rows)+1L]] <- data.frame(region=selector,metric=tolower(metric),base=base,
                clinical=unname(value[base]), with_genes=unname(value[added]),
                difference=unname(value[added]-value[base]))
        }
    }
}
effects <- do.call(rbind,rows)
source <- read.csv(file.path(rev,"challenge_20261202/tracerx/contrasts.csv"))
source$base[source$base=="frozen_clinical"] <- "clinical"
check <- merge(subset(effects,region=="first"),source,by=c("base","metric"))
stopifnot(nrow(check)==4,max(abs(check$difference.x-check$difference.y))<1e-8)
write.csv(effects,file.path(out,"region_performance.csv"),row.names=FALSE)
print(checks); print(effects)
cat(R.version.string,as.character(packageVersion("riskRegression")),
    as.character(packageVersion("fst")),"\n")
