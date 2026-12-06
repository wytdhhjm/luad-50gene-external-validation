from pathlib import Path
import csv
import gzip
import re
import statistics

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "公共数据"
OUT = ROOT / "分析数据" / "clinical"
OUT.mkdir(parents=True, exist_ok=True)
FIELDS = [
    "sample_id", "patient_id", "cohort", "age", "sex", "stage", "t_stage",
    "n_stage", "histology", "os_event", "os_time_months", "dfs_event",
    "dfs_time_months", "source", "include_primary", "exclude_reason", "expression_file",
]


def read_clinical_file(path):
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    header = lines[4].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[5:] if line.strip()]


def read_geo_metadata(path):
    ids = []
    descriptions = []
    sources = []
    characteristic_rows = []
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            row = next(csv.reader([line.rstrip("\r\n")], delimiter="\t"))
            if row[0] == "!Sample_geo_accession":
                ids = row[1:]
            elif row[0] == "!Sample_description":
                descriptions = row[1:]
            elif row[0] == "!Sample_source_name_ch1":
                sources = row[1:]
            elif row[0] == "!Sample_characteristics_ch1":
                characteristic_rows.append(row[1:])
    records = []
    for i, sample_id in enumerate(ids):
        record = {
            "sample_id": sample_id,
            "description": descriptions[i] if i < len(descriptions) else "",
            "source_name": sources[i] if i < len(sources) else "",
        }
        for row in characteristic_rows:
            if i >= len(row) or ":" not in row[i]:
                continue
            key, value = row[i].split(":", 1)
            record.setdefault(key.strip(), []).append(value.strip())
        records.append(record)
    return records


def one(record, key, default=""):
    values = record.get(key, [])
    return values[0] if values else default


def number(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def months(days):
    value = number(days)
    return round(value / 30.4375, 6) if value is not None else ""


def years_to_months(value):
    value = number(value)
    return round(value * 12, 6) if value is not None else ""


def sex(value):
    value = value.lower()
    return {"female": "female", "f": "female", "male": "male", "m": "male"}.get(value, "")


def event(value, dead_values):
    return "1" if value.lower() in dead_values else "0"


def row(sample_id, patient_id, cohort, **kwargs):
    result = {field: "" for field in FIELDS}
    result.update(sample_id=sample_id, patient_id=patient_id, cohort=cohort, **kwargs)
    return result


def tcga_rows():
    folder = DATA / "TCGA-LUAD_PanCancerAtlas"
    patients = {x["PATIENT_ID"]: x for x in read_clinical_file(folder / "data_clinical_patient.txt")}
    samples = {x["SAMPLE_ID"]: x for x in read_clinical_file(folder / "data_clinical_sample.txt")}
    with (folder / "data_mrna_seq_v2_rsem.txt").open(encoding="utf-8", errors="replace") as handle:
        expression_ids = handle.readline().rstrip("\n").split("\t")[2:]
    rows = []
    for sample_id in expression_ids:
        patient_id = sample_id[:12]
        clinical = patients.get(patient_id, {})
        sample = samples.get(sample_id, {})
        include = sample.get("SAMPLE_TYPE") == "Primary"
        rows.append(row(
            sample_id, patient_id, "TCGA-LUAD",
            age=clinical.get("AGE", ""), sex=sex(clinical.get("SEX", "")),
            stage=clinical.get("AJCC_PATHOLOGIC_TUMOR_STAGE", ""),
            t_stage=clinical.get("PATH_T_STAGE", ""),
            n_stage=clinical.get("PATH_N_STAGE", ""),
            histology=sample.get("CANCER_TYPE_DETAILED", "Lung Adenocarcinoma"),
            os_event=event(clinical.get("OS_STATUS", ""), {"1:deceased"}) if clinical.get("OS_STATUS") else "",
            os_time_months=clinical.get("OS_MONTHS", ""),
            dfs_event=event(clinical.get("DFS_STATUS", ""), {"1:recurred/progressed"}) if clinical.get("DFS_STATUS") else "",
            dfs_time_months=clinical.get("DFS_MONTHS", ""),
            source="cBioPortal PanCancer Atlas", include_primary=int(include),
            exclude_reason="" if include else "non_primary_sample",
            expression_file="公共数据/TCGA-LUAD_PanCancerAtlas/data_mrna_seq_v2_rsem.txt",
        ))
    return rows


def gse68465_rows():
    records = read_geo_metadata(DATA / "GSE68465" / "GSE68465_series_matrix.txt.gz")
    rows = []
    for record in records:
        sample_id = record["sample_id"]
        include = record["source_name"] != "Stratagene"
        stage_text = one(record, "disease_stage")
        match = re.fullmatch(r"pN(\d+)pT(\d+)", stage_text)
        rows.append(row(
            sample_id, sample_id, "GSE68465",
            age=one(record, "age"), sex=sex(one(record, "Sex")),
            t_stage=f"T{match.group(2)}" if match else "",
            n_stage=f"N{match.group(1)}" if match else "",
            histology=one(record, "disease_state"),
            os_event=event(one(record, "vital_status"), {"dead"}) if one(record, "vital_status") else "",
            os_time_months=one(record, "months_to_last_contact_or_death"),
            dfs_event=event(one(record, "first_progression_or_relapse"), {"yes"}) if one(record, "first_progression_or_relapse").lower() in {"yes", "no"} else "",
            dfs_time_months=one(record, "months_to_first_progression"),
            source=record["source_name"], include_primary=int(include),
            exclude_reason="" if include else "stratagene_reference",
            expression_file="公共数据/GSE68465/GSE68465_series_matrix.txt.gz",
        ))
    return rows


def gse31210_rows():
    records = read_geo_metadata(DATA / "GSE31210" / "GSE31210_series_matrix.txt.gz")
    rows = []
    for record in records:
        sample_id = record["sample_id"]
        primary = record["description"] == "Gene expression data from primary lung ADC"
        exclusion = one(record, "exclude for prognosis analysis due to incomplete resection or adjuvant therapy")
        include = primary and exclusion != "exclude"
        reason = "" if include else ("normal_lung" if not primary else "incomplete_resection_or_adjuvant_therapy")
        rows.append(row(
            sample_id, sample_id, "GSE31210",
            age=one(record, "age (years)"), sex=sex(one(record, "gender")),
            stage=one(record, "pathological stage"),
            histology="Lung Adenocarcinoma" if primary else "Normal lung",
            os_event=event(one(record, "death"), {"dead"}) if one(record, "death") else "",
            os_time_months=months(one(record, "days before death/censor")),
            dfs_event=event(one(record, "relapse"), {"relapsed"}) if one(record, "relapse") else "",
            dfs_time_months=months(one(record, "days before relapse/censor")),
            source=record["source_name"], include_primary=int(include), exclude_reason=reason,
            expression_file="公共数据/GSE31210/GSE31210_series_matrix.txt.gz",
        ))
    return rows


def gse50081_rows():
    records = read_geo_metadata(DATA / "GSE50081" / "GSE50081_series_matrix.txt.gz")
    stage_map = {"1A": "IA", "1B": "IB", "2A": "IIA", "2B": "IIB"}
    rows = []
    for record in records:
        sample_id = record["sample_id"]
        histology = one(record, "histology")
        include = histology == "adenocarcinoma"
        t_stage = one(record, "t-stage")
        n_stage = one(record, "n-stage")
        rows.append(row(
            sample_id, sample_id, "GSE50081",
            age=one(record, "age"), sex=sex(one(record, "Sex")),
            stage=stage_map.get(one(record, "Stage"), one(record, "Stage")),
            t_stage=f"T{t_stage}" if t_stage else "", n_stage=f"N{n_stage}" if n_stage else "",
            histology=histology,
            os_event=event(one(record, "status"), {"dead"}) if one(record, "status") else "",
            os_time_months=years_to_months(one(record, "survival time")),
            dfs_event=event(one(record, "recurrence"), {"y"}) if one(record, "recurrence") else "",
            dfs_time_months=years_to_months(one(record, "disease-free survival time")),
            source=record["source_name"], include_primary=int(include),
            exclude_reason="" if include else f"histology_{histology}",
            expression_file="公共数据/GSE50081/GSE50081_series_matrix.txt.gz",
        ))
    return rows


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def summarize(cohort, rows):
    included = [x for x in rows if x["include_primary"] == 1]
    times = [number(x["os_time_months"]) for x in included]
    times = [x for x in times if x is not None]
    return {
        "cohort": cohort,
        "records": len(rows),
        "included": len(included),
        "excluded": len(rows) - len(included),
        "deaths": sum(x["os_event"] == "1" for x in included),
        "missing_os_event": sum(x["os_event"] == "" for x in included),
        "missing_os_time": sum(x["os_time_months"] == "" for x in included),
        "missing_age": sum(x["age"] == "" for x in included),
        "missing_sex": sum(x["sex"] == "" for x in included),
        "missing_stage": sum(x["stage"] == "" and x["t_stage"] == "" for x in included),
        "median_os_months": round(statistics.median(times), 3) if times else "",
    }


def main():
    groups = [tcga_rows(), gse68465_rows(), gse31210_rows(), gse50081_rows()]
    expected = {
        "TCGA-LUAD": (510, 0),
        "GSE68465": (443, 19),
        "GSE31210": (204, 42),
        "GSE50081": (127, 54),
    }
    summaries = []
    for rows in groups:
        cohort = rows[0]["cohort"]
        summary = summarize(cohort, rows)
        assert (summary["included"], summary["excluded"]) == expected[cohort], (cohort, summary)
        summaries.append(summary)
        write_csv(OUT / f"{cohort}.csv", rows, FIELDS)
        print(summary)
    write_csv(OUT.parent / "cohort_summary.csv", summaries, list(summaries[0]))


if __name__ == "__main__":
    main()
