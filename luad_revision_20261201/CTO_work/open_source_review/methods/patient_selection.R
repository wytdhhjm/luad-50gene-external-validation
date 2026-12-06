# Compare the complete clinical screen with the linked expression subset.
# Arguments: public patient RDS, selected.csv from extract.R, aggregate output CSV.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
patients <- readRDS(args[1])
selected <- read.csv(args[2], check.names = FALSE)
stopifnot(!anyNA(patients$cruk_id), !anyDuplicated(patients$cruk_id),
          !anyNA(selected$patient), !anyDuplicated(selected$patient))

# Match the clinical eligibility criteria of challenge_20261202/tracerx/extract.R.
eligible <- subset(patients,
    histology_multi_full == "LUAD" & histology_lesion1_merged == "Invasive adenocarcinoma" &
    pathologyTNM %in% c("I", "IA", "IB", "II", "IIA", "IIB") &
    os_time > 0 & cens_os %in% 0:1 &
    age > 0 & age <= 120 & sex %in% c("Female", "Male"))
matched <- match(selected$patient, eligible$cruk_id)
stage_ii <- eligible$pathologyTNM %in% c("II", "IIA", "IIB")
time_months <- eligible$os_time * 12 / 365.25
stopifnot(nrow(eligible) == 176, nrow(selected) == 129, !anyNA(matched),
          all(eligible$age[matched] == selected$age),
          all((eligible$sex[matched] == "Male") == selected$male),
          all(stage_ii[matched] == selected$stage_ii),
          all(eligible$cens_os[matched] == selected$os_event),
          all(abs(time_months[matched] - selected$os_time_months) < 1e-8))
scored <- eligible$cruk_id %in% selected$patient

summarise <- function(label, include) {
    before <- include & time_months <= 36
    data.frame(group = label, n = sum(include), median_age_years = median(eligible$age[include]),
               male = sum(eligible$sex[include] == "Male"), stage_ii = sum(stage_ii[include]),
               deaths_by_36 = sum(before & eligible$cens_os == 1),
               censored_by_36 = sum(before & eligible$cens_os == 0),
               followed_beyond_36 = sum(include & time_months > 36))
}
result <- rbind(summarise("Scored", scored),
                summarise("Clinically eligible without matched RNA", !scored))
stopifnot(all(result$deaths_by_36 + result$censored_by_36 + result$followed_beyond_36 == result$n))
write.csv(result, args[3], row.names = FALSE)
