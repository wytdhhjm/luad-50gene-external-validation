# Emit verified morphology only on stdout for the Python analysis to read in memory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L, requireNamespace("fst", quietly=TRUE))
selected <- read.csv(args[1], stringsAsFactors=FALSE)
metadata <- fst::read_fst(args[2])
stopifnot(unname(tools::md5sum(args[3])) == "9a4bef2fc2542a5433090a1b1c28b351")
stopifnot(unname(tools::md5sum(args[4])) == "fd11bed3cc875fc20fe16ed139c150ce")
pathology <- fst::read_fst(args[3])
whole <- readRDS(args[4])
stopifnot(!anyDuplicated(selected$patient), !anyDuplicated(selected$region),
          !anyDuplicated(metadata$region), !anyDuplicated(pathology$sample_name_cruk),
          !anyDuplicated(whole[c("cruk_id", "tumour_id_muttable_cruk")]))
rna <- metadata[match(selected$region, metadata$region), ]
region <- pathology[match(selected$region, pathology$sample_name_cruk), ]
tumour_key <- function(patient, tumour) paste(patient, tumour, sep=":")
tumour <- whole[match(tumour_key(rna$patient, rna$tumour_id),
                      tumour_key(whole$cruk_id, whole$tumour_id_muttable_cruk)), ]
stopifnot(nrow(selected) == 129L, all(selected$patient == rna$patient),
          all(selected$patient == region$cruk_id), all(rna$tumour_id == region$tumour_id_muttable_cruk),
          all(region$Is.primary.tumour.Tx421 == "primary"), all(rna$timing == "Surgery"),
          all(tumour$lesion_number_in_clinical_table == "lesion1"),
          all(as.character(region$LUAD_pred_subtype_with.IMA_per_tumour) ==
              as.character(tumour$predominant_pattern)))
write.csv(data.frame(patient=selected$patient,
                     morphology=as.character(region$LUAD_pred_subtype_with.IMA_per_tumour),
                     regional_pattern_available=!is.na(region$LUAD_regional_pattern_with.IMA)),
          file=stdout(), row.names=FALSE)
