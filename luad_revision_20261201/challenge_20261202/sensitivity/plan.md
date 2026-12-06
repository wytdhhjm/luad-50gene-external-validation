# Contribution of the Grenoble cohort to the T/N comparison

This is a post hoc sensitivity analysis. The individual cohort contrasts have already been reported. We specify the following calculation before combining their patient-level bootstrap draws.

Compare the age, sex, pathological T and N Cox model with the same clinical variables plus the locked 50-gene offset. Both models were fitted in the same 377 TCGA patients. Keep the published fits and baseline hazards fixed. Use all external cohorts with T and N, in their entirety.

The main sensitivity estimand is the patient-count-weighted mean of **within-cohort paired differences** in cumulative/dynamic AUC and Brier score at 36 months among US and Canadian patients. Compare this estimate descriptively with the estimate over US, Canadian and French patients. Report each cohort, the observed number of deaths within three years and the exact sample weights. Positive AUC changes and negative Brier changes favour the genes. No cross-cohort patient pairs enter the AUC estimand.

Use independently generated, ordinary patient bootstrap samples within each cohort, preserving each cohort's size and keeping both predictions together. Estimate the censoring distribution afresh in each replicate. For 10,000 replicates (fixed seed 20261202), combine corresponding independent cohort replicate contrasts with the original sample-size weights and report pointwise percentile 95% intervals. Verify exact point estimates against the archived cohort contrasts. Investigate non-estimable draws rather than silently dropping them.

These intervals condition on the observed centres, their sample sizes and the fitted models. They do not quantify between-hospital transportability, training uncertainty or treatment benefit. Including and excluding Grenoble are correlated summaries of overlapping patients, not independent estimates for a test of between-country differences.

### Additional fixed-capacity calculation

After inspecting the AUC and Brier results above, and before calculating the combined fixed-capacity results, we added a secondary descriptive comparison using exactly the existing T/N referral rule and cohort mixtures. Re-rank both models in each patient bootstrap sample, select the highest-risk fifth in each cohort (round upwards), and estimate the number of three-year deaths among selected patients per 100 cohort members using the original Kaplan–Meier case-yield calculation. Use the same pairing, site weights, seed and interval method. The original individual cohort yields are already known. This extension asks whether gains in ranking lead to a gain in case yield at these specific assessment capacities.
