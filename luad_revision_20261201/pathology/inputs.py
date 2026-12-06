"""Read recorded pathology for the same specimens as the frozen model replay."""
import csv
import gzip
from pathlib import Path
import re
import sys

import pandas as pd


def geo_fields(source):
    characteristics = []
    accessions = None
    with gzip.open(source, "rt", encoding="utf-8", newline="") as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith(("!Sample_geo_accession", "!Sample_characteristics_ch1")):
                label, *values = next(csv.reader([line], delimiter="\t"))
                if label == "!Sample_geo_accession":
                    accessions = values
                else:
                    characteristics.append(values)
    assert accessions and len(set(accessions)) == len(accessions)
    assert all(len(row) == len(accessions) for row in characteristics)
    records = []
    for traits in zip(*characteristics):
        fields = {}
        for trait in traits:
            if ":" in trait:
                key, value = trait.split(":", 1)
                fields[key.strip().lower()] = value.strip()
        records.append(fields)
    return pd.DataFrame.from_records(records, index=pd.Index(accessions, name="sample_id"))


def normal_substage(raw):
    if pd.isna(raw) or not str(raw).strip():
        return pd.NA
    stage = str(raw).upper().removeprefix("STAGE ").strip()
    stage = re.sub(r"^([12])", lambda m: {"1": "I", "2": "II"}[m[1]], stage)
    return stage if stage in {"I", "IA", "IB", "II", "IIA", "IIB"} else pd.NA


def read_pathology(cohort, source, ids):
    """Return original-indexed numeric t_stage/n_stage and available stage metadata.

    TCGA input is cBioPortal data_clinical_patient.txt. GEO input is the
    series-matrix gzip. A grouped stage or its A/B subdivision never supplies
    an unrecorded T or N. T subclasses are collapsed to T1/T2/T3/T4.
    """
    ids = pd.Index(ids)
    assert len(ids) == ids.nunique() and not ids.hasnans
    cohort = cohort.split()[0]
    frame = pd.DataFrame(index=ids)
    if cohort == "TCGA-LUAD":
        patients = pd.read_csv(source, sep="\t", comment="#", dtype=str).set_index(
            "PATIENT_ID", verify_integrity=True)
        patient_ids = ids.str.slice(0,12)
        assert patient_ids.is_unique and patient_ids.isin(patients.index).all()
        fields = patients.loc[patient_ids].set_axis(ids)
        t, n = fields.PATH_T_STAGE, fields.PATH_N_STAGE
        frame["substage"] = fields.AJCC_PATHOLOGIC_TUMOR_STAGE.map(normal_substage)
        frame["edition"] = fields.AJCC_STAGING_EDITION
    else:
        fields = geo_fields(source).loc[ids]
        frame["substage"] = pd.NA
        frame["edition"] = pd.NA
        t = n = pd.Series(pd.NA, index=ids, dtype="string")
        if cohort == "GSE68465":
            groups = fields["disease_stage"].str.extract(r"^pN(?P<n>[0-3X])pT(?P<t>[1-4X])$")
            t, n = groups.t, groups.n
        elif cohort == "GSE50081":
            t, n = fields["t-stage"], fields["n-stage"]
            frame["substage"] = fields["stage"].map(normal_substage)
        elif cohort == "GSE30219":
            t, n = fields["pt stage"], fields["pn stage"]
        elif cohort == "GSE31210":
            frame["substage"] = fields["pathological stage"].map(normal_substage)
        elif cohort == "GSE37745":
            frame["substage"] = fields["tumor stage"].map(normal_substage)
        else:
            raise KeyError(f"Unrecognised pathology source {cohort}")
    for name, values, regex in [("t_stage", t, r"^P?T?([1-4])[ABC]?$"),
                                ("n_stage", n, r"^P?N?([0-3])[ABC]?$")]:
        category = values.astype("string").str.strip().str.upper().str.extract(regex, expand=False)
        frame[name] = pd.to_numeric(category, errors="raise").astype(float)
    # The deposited matrix/patient table for these cohorts does not give
    # greatest tumour diameter in mm; a T category is not a length.
    frame["diameter_mm"] = float("nan")
    return frame


def write_field_audit(raw_run, sweden, france, out):
    utility = Path(__file__).resolve().parents[1]/"clinical_utility"
    sys.path.insert(0, str(utility))
    from recalibrated.fresh.grenoble import metadata, clinical_frame
    from external.validate import load_series

    public = raw_run/"公共数据"
    archive = pd.read_csv(raw_run/"分析数据/modeling_v2/predictions_36m.csv")
    sw_clin, _, _ = load_series(sweden, public)
    with gzip.open(france, "rt", encoding="utf-8") as stream:
        fr_clin = clinical_frame(*metadata(stream)).query("early")
    frames = []
    for cohort, original in archive.groupby("cohort", sort=False):
        series = cohort.split()[0]
        matrix = (public/"TCGA-LUAD_PanCancerAtlas/data_clinical_patient.txt"
                  if series == "TCGA-LUAD" else public/series/(series+"_series_matrix.txt.gz"))
        frames.append((cohort, matrix, original.set_index("sample_id", verify_integrity=True)))
    frames.extend([("GSE37745",sweden,sw_clin), ("GSE30219",france,fr_clin)])
    rows = []
    for cohort, path, clin in frames:
        fields = read_pathology(cohort,path,clin.index)
        event = clin.os_event.eq(1) & clin.os_time_months.le(36)
        known = fields[["t_stage","n_stage"]].notna().all(axis=1)
        row = dict(cohort=cohort, eligible=len(fields), events_36m=int(event.sum()),
                   paired_TN=int(known.sum()), paired_TN_events_36m=int((known & event).sum()),
                   recorded_T=int(fields.t_stage.count()), recorded_N=int(fields.n_stage.count()),
                   recorded_IA_IB_IIA_IIB=int(fields.substage.isin(["IA","IB","IIA","IIB"]).sum()),
                   recorded_diameter_mm=int(fields.diameter_mm.count()))
        for field in ["t_stage","n_stage","substage","edition"]:
            counts = fields[field].value_counts().sort_index()
            row[field+"_counts"] = " | ".join(f"{key}: {n}" for key, n in counts.items())
        rows.append(row)
    result = pd.DataFrame(rows)
    assert result.eligible.sum() == 383 + 669
    out.parent.mkdir(parents=True,exist_ok=True)
    result.to_csv(out,index=False)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["raw-run","sweden","france"]:
        p.add_argument("--"+flag, type=Path,required=True)
    p.add_argument("--out",type=Path,default=Path(__file__).resolve().parent/"results/pathology_fields.csv")
    args = p.parse_args()
    write_field_audit(args.raw_run,args.sweden,args.france,args.out)
