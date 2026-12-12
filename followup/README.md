# Missing three-year outcomes and fixed risk predictions

This post hoc analysis asks whether incomplete follow-up alone could change the sign of a paired comparison in the observed sample. Both fitted models use age, sex and stage I/II. The candidate also includes 50 expression measurements with ridge shrinkage. This analysis uses the jointly fitted stage model throughout, including the top-fifth lists.

## Reproduce

These commands use only the Python 3.10+ standard library. Run from the repository root.

~~~console
python followup/bounds.py --example
python followup/test_bounds.py -v
~~~

The 12 invented rows in [synthetic.csv](synthetic.csv) include three unknown outcomes. The AUC difference ranges from −0.05714 to +0.12500 and the Brier difference from −0.05854 to +0.03146. With three places in each list, the difference in deaths among selected patients ranges from 0 to 2. The tests compare the algorithm with exhaustive assignment, direct case–control counting and enumeration of valid lists in small samples.

To reproduce [aggregate.csv](aggregate.csv), follow the [restoration guide](../REPRODUCING.md) and the [expression score instructions](../luad_revision_20261201/CTO_work/revision_biology/README.md) through prepare.py and score.py. With the local scratch directory named hallmark-work, run the following command.

~~~console
python followup/bounds.py --features hallmark-work
~~~

The input file names are GSE68465, GSE31210, GSE50081, GSE37745, GSE30219, GSE72094 and TRACERx with the suffix .features.csv. Only four columns are read. To analyse a single file, run python followup/bounds.py --file followup/synthetic.csv with the desired path. Keep all actual individual records and predictions local.

| Column | Definition |
| --- | --- |
| clinical | Fixed three-year mortality probability from the clinical model |
| ridge | Fixed probability from the joint 50-gene ridge model |
| os_time_months | Follow-up time in months |
| os_event | 1 for death and 0 for censoring |

Death at or before month 36 counts as a case. A patient last seen alive at 36 months or followed beyond 36 months is a control. Only earlier censoring leaves status unknown. Real inputs should contain one complete row per patient, a known case and a known control, with unrounded probabilities. Cohort labels US and Moffitt denote separate data sources.

## Estimands and calculation

All differences are candidate minus clinical. Each missing status takes the same value for both models. Each metric reaches its own extremes across possible completions. The ranges describe unweighted complete outcomes with predictions fixed. They do not measure sampling uncertainty and need not include an inverse-probability-weighted estimate.

* Brier score. Start all unknown outcomes at zero. Changing one to a death adds 2(clinical − ridge)/n to the difference. Sum the negative increments for the lower limit and the positive increments for the upper limit.
* AUC. Give tied scores their midrank, with higher risk ranked higher. For each possible number k of extra deaths, add the k smallest or k largest rank differences among unknown patients to the sum over known deaths. Divide by D(n − D), where D is the total number of deaths after adding k. Take the extrema over k.
* List comparison. Select the highest ceiling(n/5) risks under each model. Enumerate all choices among patients tied at either cut-off. If there are more than 100 000 pairs of valid lists the program stops. For each pair, only patients selected by exactly one model can change the difference in deaths captured. The minimum equals known deaths entering minus known deaths leaving minus unknown outcomes leaving. The maximum adds unknown outcomes entering to the known difference.

In the output, places gives list size, list_pairs counts possible pairs of lists, shared counts patients on both lists and exchanged counts replacements per list. Enter denotes ridge-only and leave denotes clinical-only. Deaths in these groups are known by month 36. Unknowns in these groups were censored earlier. The suffixes min and max for list membership give the range over ties. The gain limits include both ties and missing outcomes. A positive gain means more deaths were represented on the ridge list. This comparison measures classification at a fixed capacity, without any treatment intervention.
