"""Paired, cross-fitted TRACERx pathology sensitivity analysis at 36 months."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
HORIZON = 36.0
REPLICATES = 2000
SEED = 20261202
PRIOR_SD = 1.5


def frozen_inputs(args):
    selected = args.cache / "selected.csv"
    raw = pd.read_csv(selected).set_index("patient", verify_integrity=True)
    cmd = [str(args.rscript), "--vanilla", str(HERE / "link_pathology.R"), str(selected),
           str(args.cache / "2022-10-18all_metadata.fst"), str(args.pathology), str(args.whole_tumour)]
    verified = subprocess.run(cmd, check=True, stdout=subprocess.PIPE).stdout
    morphology = pd.read_csv(io.BytesIO(verified)).set_index("patient", verify_integrity=True)
    assert morphology.index.equals(raw.index) and not raw.region.duplicated().any()
    gene_file = args.revision / "ablation/results/coefficients.csv"
    tn_file = args.revision / "pathology/results/coefficients.csv"
    hashes = {p.name + "_" + p.parent.parent.name: hashlib.sha256(p.read_bytes()).hexdigest()
              for p in (gene_file, tn_file)}
    assert hashes == {"coefficients.csv_ablation": "ca741280eb121fa3e76eb03d942d30d6d41d633b7393784c56e80f13c1b75e61",
                      "coefficients.csv_pathology": "7acde0b082849f84bcd018befc5c0ee9616ab683307b1f3183d8ec67e7edbf31"}
    gene_coef = pd.read_csv(gene_file).query("model == 'ranked50_ridge'").set_index("term").coefficient
    gene_coef = gene_coef.drop(["age", "male", "stage_ii"])
    genes = raw.loc[:, gene_coef.index]
    assert len(gene_coef) == 50 and genes.notna().all().all() and genes.std(ddof=1).gt(0).all()
    raw["molecular"] = (genes - genes.mean()).div(genes.std(ddof=1)) @ gene_coef
    raw["t2"] = raw.pT.astype(str).str.startswith("2").astype(int)
    raw["t3plus"] = raw.pT.astype(str).str.match(r"^[34]").astype(int)
    raw["npos"] = (raw.pN > 0).astype(int)
    assert raw.pT.astype(str).str.fullmatch(r"[1-4][abc]?").all() and raw.pN.isin([0, 1, 2, 3]).all()
    frozen = pd.read_csv(tn_file)
    for key in ("tn", "tn_genes"):
        beta = frozen[frozen.model.eq(key)].set_index("term").coefficient
        raw[key] = raw[beta.index] @ beta
    raw = raw.join(morphology)
    high = ["solid", "cribriform", "micropapillary"]
    low_mid = ["lepidic", "papillary", "acinar"]
    assert raw.morphology.isin(high + low_mid + ["invasive_mucinous"]).all()
    raw["high"] = raw.morphology.isin(high)
    raw["death36"] = (raw.os_event == 1) & (raw.os_time_months <= HORIZON)
    eligible = raw.loc[raw.morphology.ne("invasive_mucinous")].copy()
    assert (len(raw), int(raw.death36.sum()), len(eligible), int(eligible.death36.sum())) == (129, 26, 115, 23)
    def count(frame):
        return {"patients": len(frame), "deaths_36": int(frame.death36.sum())}
    support = {"RNA_cohort": count(raw), "region_and_patient_and_tumour_match": count(raw),
               "whole_tumour_pattern": count(raw),
               "regional_pattern_available": count(raw.loc[raw.regional_pattern_available]),
               "mucinous_excluded": count(raw.loc[raw.morphology.eq("invasive_mucinous")]),
               "predominant_high": count(eligible.loc[eligible.high]),
               "predominant_low_or_intermediate": count(eligible.loc[~eligible.high]),
               "analysed": count(eligible), "input_coefficient_sha256": hashes}
    # Stable sorting makes the bootstrap order deterministic when times are tied.
    eligible = eligible.sort_index().sort_values("os_time_months", kind="stable")
    return eligible, support


def folds_and_resamples(identifiers):
    keys = [hashlib.sha256(("TRACERx-pathology-v1:" + p).encode()).hexdigest() for p in identifiers]
    folds = np.empty(len(keys), dtype=int)
    folds[np.argsort(keys)] = np.arange(len(keys)) % 5
    rng = np.random.default_rng(SEED)
    freq = np.ones((REPLICATES + 1, len(keys)), dtype=int)
    for k in range(5):
        members = np.flatnonzero(folds == k)
        freq[1:, members] = rng.multinomial(len(members), np.full(len(members), 1 / len(members)), REPLICATES)
    return folds, freq


def reverse_sum(matrix):
    return np.cumsum(matrix[:, ::-1], axis=1)[:, ::-1]


def grouped_events(time, event, freq):
    distinct, first = np.unique(time, return_index=True)
    deaths = np.add.reduceat(freq * event, first, axis=1)
    return distinct, first, deaths


def heldout_predictions(time, event, high, linear, fold, freq, use_pathology):
    train_w = freq.copy()
    train_w[:, fold] = 0
    distinct, first, deaths = grouped_events(time, event, train_w)
    observed = (distinct <= HORIZON) & np.any(deaths > 0, axis=0)
    first = first[observed]
    deaths = deaths[:, observed]
    if (deaths.sum(axis=1) == 0).any():
        raise ValueError("At least one training fold has no deaths before month 36.")
    rates = np.exp(linear)
    base_risk = train_w * rates
    at_risk_low = reverse_sum(base_risk * (1 - high))[:, first]
    at_risk_high = reverse_sum(base_risk * high)[:, first]
    beta = np.zeros(len(freq))
    if use_pathology:
        numerator = (train_w * (high * event * (time <= HORIZON))).sum(axis=1)
        # The penalized binary Cox score is monotone in beta. Its root lies within
        # +/- PRIOR_SD² times the number of training deaths (a bound on its score).
        right = PRIOR_SD**2 * deaths.sum(axis=1) + 1
        left = -right
        for _ in range(48):
            beta = (left + right) / 2
            risk_high = at_risk_high * np.exp(beta[:, None])
            denom = at_risk_low + risk_high
            high_fraction = np.divide(risk_high, denom, out=np.zeros_like(denom), where=denom > 0)
            score = numerator - (deaths * high_fraction).sum(axis=1) - beta / PRIOR_SD**2
            left = np.where(score >= 0, beta, left)
            right = np.where(score < 0, beta, right)
    denom = at_risk_low + at_risk_high * np.exp(beta[:, None])
    assert np.all(denom[deaths > 0] > 0)
    baseline = np.divide(deaths, denom, out=np.zeros_like(denom), where=denom > 0).sum(axis=1)
    hazards = baseline[:, None] * rates[fold] * np.exp(beta[:, None] * high[fold])
    return -np.expm1(-hazards)


def evaluation_weights(time, event, freq):
    distinct, first, deaths = grouped_events(time, event, freq)
    total = np.add.reduceat(freq, first, axis=1)
    risk_after_deaths = reverse_sum(total) - deaths
    jumps = np.divide(total - deaths, risk_after_deaths, out=np.zeros_like(total, dtype=float),
                      where=risk_after_deaths > 0)
    survival = np.column_stack((np.ones(len(freq)), (1 - jumps).cumprod(axis=1)))
    cases = (event == 1) & (time <= HORIZON)
    controls = time > HORIZON
    case_g = survival[:, np.searchsorted(distinct, time[cases], side="left")]
    control_g = survival[:, np.searchsorted(distinct, HORIZON, side="right")]
    if np.any(case_g <= 0) or np.any(control_g <= 0):
        raise ValueError("Censoring probability reached zero before a required Brier contribution.")
    weight = np.zeros_like(freq, dtype=float)
    weight[:, cases] = freq[:, cases] / case_g
    weight[:, controls] = freq[:, controls] / control_g[:, None]
    return cases, weight, control_g


def main(args):
    frame, support = frozen_inputs(args)
    time = frame.os_time_months.to_numpy()
    event = frame.os_event.to_numpy(dtype=int)
    high = frame.high.to_numpy(dtype=int)
    folds, freq = folds_and_resamples(frame.index)
    cases, weight, control_g = evaluation_weights(time, event, freq)
    outputs = []
    for use_pathology in [True, False]:
        errors = {}
        for key in ["tn", "tn_genes"]:
            linear = frame[key].to_numpy()
            prediction = np.full(freq.shape, np.nan)
            for k in range(5):
                validation = folds == k
                prediction[:, validation] = heldout_predictions(time, event, high, linear, validation,
                                                                freq, use_pathology)
            assert np.isfinite(prediction).all() and np.all((prediction >= 0) & (prediction <= 1))
            errors[key] = (weight * (cases - prediction)**2).sum(axis=1) / freq.sum(axis=1)
        diff = errors["tn_genes"] - errors["tn"]
        lo, hi = np.quantile(diff[1:], [0.025, 0.975])
        outputs.append(dict(comparison="with_pathology" if use_pathology else "without_pathology",
                            n=len(frame), deaths_36=int(cases.sum()), clinical_brier=errors["tn"][0],
                            molecular_brier=errors["tn_genes"][0], difference=diff[0], lower95=lo, upper95=hi))
    early_censored = (event == 0) & (time <= HORIZON)
    support.update(early_censored_36=int(early_censored.sum()), known_beyond_36=int((time > HORIZON).sum()),
                   censor_survival_36=control_g[0], replicates=REPLICATES, failed_replicates=0, seed=SEED,
                   folds=[{"fold": k + 1, "n": int((folds == k).sum()),
                           "deaths_36": int(cases[folds == k].sum())} for k in range(5)])
    args.out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(outputs).to_csv(args.out / "contrasts.csv", index=False, float_format="%.12g")
    (args.out / "support.json").write_text(json.dumps(support, indent=2) + "\n", encoding="utf-8")
    print(pd.DataFrame(outputs).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path)
    parser.add_argument("--pathology", required=True, type=Path)
    parser.add_argument("--whole-tumour", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--revision", type=Path, default=HERE.parents[2])
    parser.add_argument("--out", type=Path, default=HERE)
    main(parser.parse_args())
