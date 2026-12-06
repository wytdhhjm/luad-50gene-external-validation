"""Transport a Canadian GPL570 probe and scale reference to deposited RMA matrices."""
import argparse
import csv
import gzip
from pathlib import Path
import sqlite3
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from decision import HORIZON, REV, net_benefit, predict, resample_weights
from targeted import LOWER, THRESHOLD, UPPER
from ablation.component_check import CLINICAL, breslow36
from external.validate import MATRIX_SHA, digest, load_series
from fresh.grenoble import read_target


def matrix_rows(path, required, columns=None):
    """Read the requested probes and metadata without recalculating RMA."""
    fields, traits, rows = {}, [], {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            if row[0] == "!series_matrix_table_begin":
                break
            if row[0] == "!Sample_characteristics_ch1":
                traits.append(row[1:])
            elif row[0].startswith("!Sample_"):
                fields[row[0]] = row[1:]
        reader = csv.reader(handle, delimiter="\t")
        ids = next(reader)[1:]
        assert ids == fields["!Sample_geo_accession"] and len(ids) == len(set(ids))
        assert set(fields["!Sample_platform_id"]) == {"GPL570"}
        assert all("rma" in s.lower() or "robust multi-array" in s.lower()
                   for s in fields["!Sample_data_processing"])
        use = list(range(len(ids))) if columns is None else [ids.index(i) for i in columns]
        for row in reader:
            if row and row[0] in required:
                assert row[0] not in rows and len(row) == len(ids) + 1
                rows[row[0]] = [float(row[i + 1]) for i in use]
    expr = pd.DataFrame(rows, index=[ids[i] for i in use]).T
    meta = {s: dict(t.split(": ", 1) for t in tt if ": " in t)
            for s, tt in zip(ids, zip(*traits))}
    return expr, meta


def freeze_reference(raw, genes):
    folder = raw/"公共数据"
    chip = folder/"platforms"
    symbols = pd.read_csv(chip/"Homo_sapiens.gene_info.gz", sep="\t",
                          usecols=["GeneID", "Symbol"], dtype=str).set_index("GeneID").Symbol
    with sqlite3.connect(chip/"hgu133plus2.sqlite") as con:
        mapping = pd.read_sql("SELECT probe_id, gene_id FROM probes WHERE is_multiple=0", con)
    mapping["symbol"] = mapping.gene_id.astype(str).map(symbols)
    mapping = mapping.dropna(subset=["symbol"]).drop_duplicates("probe_id", keep="last")
    mapping = mapping[mapping.symbol.isin(genes)].set_index("probe_id").symbol
    clin = pd.read_csv(raw/"分析数据/clinical/GSE50081.csv").query("include_primary == 1").set_index("sample_id")
    clin["male"] = clin.sex.eq("male").astype(int)
    clin["stage_ii"] = clin.stage.isin(["II", "IIA", "IIB"]).astype(int)
    assert len(clin) == 127 and clin.index.is_unique
    mat, _ = matrix_rows(folder/"GSE50081/GSE50081_series_matrix.txt.gz", set(mapping.index), clin.index)
    reps = mat.var(axis=1).groupby(mapping.reindex(mat.index), sort=False).idxmax().loc[genes]
    values = mat.loc[reps].set_axis(genes)
    archived = pd.read_csv(raw/"分析数据/expression/GSE50081.tsv.gz", sep="\t",
                           index_col=0).loc[genes, clin.index]
    np.testing.assert_array_equal(np.char.mod("%.7g", values.to_numpy()).astype(float), archived.to_numpy())
    ref = pd.DataFrame(dict(probe=reps, mean=values.mean(axis=1), sd=values.std(axis=1)))
    assert np.isfinite(ref[["mean", "sd"]]).all().all() and ref.sd.gt(0).all()
    return clin, values, ref


def target_clinical(meta, country):
    rows = []
    for sid, r in meta.items():
        if country == "Sweden":
            stage = r["tumor stage"]
            if r["histology"] != "adeno" or stage not in {"1a", "1b", "2a", "2b"}:
                continue
            age, sex = float(r["age"]), r["gender"]
            event = {"yes": 1, "no": 0}[r["dead"]]
            time = float(r["days to determined death status"]) / 30.4375
            second = stage.startswith("2")
        else:
            if r["histology"] != "ADC" or r["tissue"].lower() != "lung tumour" or r["pm stage"].upper() != "M0":
                continue
            tn = (r["pt stage"].upper(), r["pn stage"].upper())
            if tn not in {("T1","N0"), ("T2","N0"), ("T1","N1"), ("T2","N1"), ("T3","N0")}:
                continue
            second = tn not in {("T1","N0"), ("T2","N0")}
            age, sex = float(r["age at surgery"]), r["gender"].lower()
            time = float(r["follow-up time (months)"])
            event = {"DEAD": 1, "ALIVE": 0}[r["status"].upper()]
        assert age > 0 and sex in {"f", "m", "female", "male"} and time >= 0
        rows.append(dict(sample_id=sid, age=age, male=int(sex in {"m","male"}), stage_ii=int(second),
                         os_time_months=time, os_event=event))
    return pd.DataFrame(rows).set_index("sample_id", verify_integrity=True)


def score(clin, values, ref, coefs, base):
    z = values.loc[ref.index, clin.index].T.subtract(ref["mean"]).divide(ref.sd)
    design = pd.concat([clin[CLINICAL], z], axis=1)
    hazards = {}
    for model in base.index:
        b = coefs.loc[coefs.model.eq(model)].set_index("term").coefficient
        hazards[model] = base[model] * np.exp(design[b.index] @ b)
    h = pd.DataFrame(hazards, index=clin.index)
    assert np.isfinite(h.to_numpy()).all() and h.gt(0).all().all()
    return h


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-run", type=Path, required=True)
    parser.add_argument("--sweden", type=Path, required=True)
    parser.add_argument("--france", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=HERE/"results")
    args = parser.parse_args()
    fits = REV/"ablation/results"
    models = ["clinical", "ranked50_ridge"]
    coefs = pd.read_csv(fits/"coefficients.csv").query("model in @models")
    baseline_table = pd.read_csv(fits/"baselines.csv").set_index("model").loc[models]
    base = baseline_table.cumulative_baseline_hazard
    genes = sorted(set(coefs.term) - set(CLINICAL))
    assert len(genes) == 50 and digest(args.sweden) == MATRIX_SHA
    assert digest(args.france) == "c587ad74755691a6084d0d8fc57213e88e44cc98bce7ac910b89cc0b88bacc42"
    donor, values, ref = freeze_reference(args.raw_run, genes)
    donor_h = score(donor, values, ref, coefs, base)
    scales = {m: breslow36(donor, np.log(donor_h[m].to_numpy())) for m in models}
    # The original replay rounded each probe to seven significant digits before scaling.
    reference = pd.read_csv(fits/"core_performance.csv").query("cohort == 'GSE50081'").set_index("model")
    for m in models:
        np.testing.assert_allclose((-np.expm1(-donor_h[m])).mean(), reference.loc[m,"mean_predicted_risk"],
                                   atol=1e-6, rtol=0)
    counts, effects, bridge = [], [], []
    for country, path, n, events, seed in [("Sweden", args.sweden, 89, 33, 37745),
                                            ("France", args.france, 84, 25, 30219)]:
        expr, meta = matrix_rows(path, set(ref.probe))
        target = target_clinical(meta, country)
        assert len(target) == n and set(target.index).isdisjoint(donor.index)
        expr = expr.loc[ref.probe, target.index].set_axis(ref.index)
        h = score(target, expr, ref, coefs, base)
        # Score each subject in isolation; no fold or target aggregate may change their score.
        singles = pd.concat([score(target.loc[[s]], expr[[s]], ref, coefs, base) for s in target.index])
        np.testing.assert_allclose(h, singles, atol=1e-12, rtol=0)
        risk = -np.expm1(-h.mul(pd.Series(scales)))
        c, g = (risk[m] for m in models)
        tested = c.between(LOWER, UPPER)
        flags = {"clinical": c.ge(THRESHOLD), "universal": g.ge(THRESHOLD),
                 "selective": c.where(~tested, g).ge(THRESHOLD)}
        case = target.os_event.eq(1) & target.os_time_months.le(HORIZON)
        assert case.sum() == events and (case | target.os_time_months.gt(HORIZON)).all()
        weights = np.vstack([np.ones((1, n), dtype=int), resample_weights(n, np.random.default_rng(seed))])
        gains = {}
        for name, flag in flags.items():
            gains[name] = net_benefit(target, flag, THRESHOLD, weights)[0]
            tp, fp = int((flag & case).sum()), int((flag & ~case).sum())
            np.testing.assert_allclose((tp - .25 * fp) / n, gains[name][0], atol=1e-12)
            counts.append(dict(country=country, strategy=name, n=n, deaths=events,
                               tests={"clinical":0,"selective":int(tested.sum()),"universal":n}[name],
                               referred=int(flag.sum()), true_positives=tp, false_positives=fp,
                               mean_clinical_risk=c.mean(), mean_molecular_risk=g.mean(),
                               canadian_clinical_multiplier=scales[models[0]],
                               canadian_molecular_multiplier=scales[models[1]]))
        for a,b in [("selective","clinical"),("universal","clinical"),("selective","universal")]:
            diff = (gains[a] - gains[b]) * 100
            low, high = np.quantile(diff[1:],[.025, .975])
            effects.append(dict(country=country, strategy=a, reference=b, per_100=diff[0], low=low, high=high))
        # Isolate probe and scale transport while both arms retain the exact same Canadian baseline.
        pub = args.raw_run/"公共数据"
        if country == "Sweden":
            native_clin, native_expr, _ = load_series(path, pub)
        else:
            native_clin, native_expr, *_ = read_target(path, pub, set(genes))
        native_clin = native_clin.loc[target.index]
        np.testing.assert_allclose(native_clin[CLINICAL], target[CLINICAL])
        adaptive = predict(native_clin, native_expr, coefs, baseline_table)
        adaptive_updated = -np.expm1(np.log1p(-adaptive).mul(pd.Series(scales)))
        np.testing.assert_allclose(adaptive_updated.clinical, c, rtol=0, atol=1e-12)
        old_g = adaptive_updated[models[1]]
        for name, prior in [("universal", old_g.ge(THRESHOLD)),
                            ("selective", c.where(~tested, old_g).ge(THRESHOLD))]:
            fixed = flags[name]
            old_gain = net_benefit(target, prior, THRESHOLD, weights)[0]
            difference = 100 * (gains[name] - old_gain)
            low, high = np.quantile(difference[1:], [.025, .975])
            bridge.append(dict(country=country, strategy=name, tested=n if name=="universal" else int(tested.sum()),
                               reference_discordant=int((fixed != prior).sum()),
                               reference_net_extra_deaths_flagged=int((fixed & case).sum() - (prior & case).sum()),
                               reference_net_extra_alive_flagged=int((fixed & ~case).sum() - (prior & ~case).sum()),
                               target_adaptive_nb_per_100=100*old_gain[0], fixed_reference_nb_per_100=100*gains[name][0],
                               difference_per_100=difference[0],low=low,high=high))
    args.out.mkdir(parents=True, exist_ok=True)
    ref.rename_axis("symbol").to_csv(args.out/"canadian_probe_reference.csv")
    pd.DataFrame(counts).to_csv(args.out/"historical_counts.csv", index=False)
    pd.DataFrame(effects).to_csv(args.out/"historical_contrasts.csv", index=False)
    pd.DataFrame(bridge).to_csv(args.out/"historical_expression_only.csv", index=False)


if __name__ == "__main__":
    main()
