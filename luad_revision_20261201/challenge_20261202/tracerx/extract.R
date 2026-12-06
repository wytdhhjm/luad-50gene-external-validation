# Export one primary surgical region per clinically eligible patient to a local
# working file. Arguments: Zenodo cache, frozen coefficients CSV, output CSV.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3, requireNamespace("fst", quietly=TRUE))
src <- function(name) file.path(args[1],name)
b <- read.csv(args[2],stringsAsFactors=FALSE)
genes <- setdiff(b$term[b$model=="ranked50_ridge"],c("age","male","stage_ii"))
p <- readRDS(src("20221109_TRACERx421_all_patient_df.rds"))
tum <- readRDS(src("20221109_TRACERx421_all_tumour_df.rds"))
m <- fst::read_fst(src("2022-10-18all_metadata.fst"))
file <- src("2022-10-17_rsem_tpm_mat.fst")
samples <- fst::metadata_fst(file)$columnNames
stopifnot(length(genes)==50,!anyDuplicated(p$cruk_id),!anyDuplicated(m$region),
          !anyDuplicated(samples),!anyDuplicated(tum$tumour_id_muttable_cruk))
e <- subset(p, histology_multi_full=="LUAD" & histology_lesion1_merged=="Invasive adenocarcinoma" &
            pathologyTNM %in% c("I","II","IA","IB","IIA","IIB") & os_time>0 & cens_os %in% 0:1 &
            age>0 & age<=120 & sex %in% c("Female","Male"))
stopifnot(nrow(e)==176)
m <- subset(m, timing=="Surgery" & Histology=="LUAD" &
              grepl("^CRUK[0-9]+_SU_T[0-9]+-R[0-9]+$",region) & region %in% samples)
m <- merge(m,e,by.x=c("patient","tumour_id"),by.y=c("cruk_id","tumour_id_muttable_cruk"))
matched <- match(m$tumour_id,tum$tumour_id_muttable_cruk)
stopifnot(!anyNA(matched), all(m$stage==m$pathologyTNM),all(m$lesion1_sampled),
          all(m$patient==tum$cruk_id[matched]), all(tum$Histology_per_tumour_id_muttable[matched]=="Invasive adenocarcinoma"))
# The author's second sample list uses ".R" rather than "-R". Check that
# labels shared with that list never identify normal or metastatic tissue.
overview <- read.delim(src("sampleOverview.txt"))
ix <- match(sub("-R",".R",m$region,fixed=TRUE),overview$region)
stopifnot(all(overview$sampleType[ix[!is.na(ix)]]=="primary"))
m <- m[order(m$patient,m$region,method="radix"),]
m <- m[!duplicated(m$patient),]
tpm <- fst::read_fst(file,columns=c("gene_id",m$region))
rows <- match(genes,tpm$gene_id)
stopifnot(!anyNA(rows),!anyDuplicated(tpm$gene_id))
expr <- t(as.matrix(tpm[rows,-1,drop=FALSE]))
colnames(expr) <- genes
stopifnot(identical(rownames(expr),m$region),all(is.finite(expr)),all(expr>=0))
clinical <- data.frame(patient=m$patient,region=m$region,age=m$age,male=as.integer(m$sex=="Male"),
                       stage_ii=as.integer(m$pathologyTNM %in% c("II","IIA","IIB")),
                       pT=as.character(m$pT_stage_per_patient),pN=as.character(m$pN_stage_per_patient),
                       os_time_months=m$os_time*12/365.25,os_event=m$cens_os)
write.csv(cbind(clinical,log2(expr+1)),args[3],row.names=FALSE)
