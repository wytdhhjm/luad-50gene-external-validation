from pathlib import Path
import csv
import gzip
import json
import math
import sqlite3
import statistics
from prepare_clinical import DATA, ROOT

OUT = ROOT / "分析数据" / "expression"
OUT.mkdir(parents=True, exist_ok=True)


def included_samples(cohort):
    with (ROOT / "分析数据" / "clinical" / f"{cohort}.csv").open(encoding="utf-8-sig", newline="") as handle:
        return [x["sample_id"] for x in csv.DictReader(handle) if x["include_primary"] == "1"]


def gene_info():
    symbols = {}
    aliases = {}
    with gzip.open(DATA / "platforms" / "Homo_sapiens.gene_info.gz", "rt", encoding="utf-8", errors="replace", newline="") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            symbol = record["Symbol"]
            symbols[record["GeneID"]] = symbol
            for alias in record.get("Synonyms", "").split("|"):
                if alias and alias != "-":
                    aliases.setdefault(alias, set()).add(symbol)
    return symbols, {alias: next(iter(values)) for alias, values in aliases.items() if len(values) == 1}


def chip_map(platform, symbols):
    database = DATA / "platforms" / f"{platform}.sqlite"
    connection = sqlite3.connect(database)
    result = {}
    stats = {"unmapped_annotation_ids": 0, "multiple_mapping_rows_excluded": 0}
    for probe_id, gene_id, is_multiple in connection.execute("select probe_id, gene_id, is_multiple from probes"):
        if is_multiple:
            stats["multiple_mapping_rows_excluded"] += 1
        elif gene_id in symbols:
            result[probe_id] = symbols[gene_id]
        else:
            stats["unmapped_annotation_ids"] += 1
    connection.close()
    return result, stats


def parse_value(text, log_transform):
    if text.strip().lower() in {"", "na", "nan", "null", "."}:
        return None
    try:
        value = float(text)
    except ValueError:
        return None
    if not math.isfinite(value) or (log_transform and value < 0):
        return None
    return math.log2(value + 1) if log_transform else value


def process_matrix(cohort, input_path, log_transform, sample_mapper, expected_samples):
    with gzip.open(input_path, "rt", encoding="utf-8", errors="replace", newline="") if input_path.suffix == ".gz" else input_path.open("r", encoding="utf-8", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        if input_path.suffix == ".gz":
            for line in reader:
                if line and line[0] == "!series_matrix_table_begin":
                    header = next(reader)
                    break
        else:
            header = next(reader)
        annotation_columns = 2 if cohort == "TCGA-LUAD" else 1
        sample_ids = header[annotation_columns:]
        if len(sample_ids) != len(set(sample_ids)) or len(expected_samples) != len(set(expected_samples)):
            raise ValueError(f"{cohort}: duplicate sample identifiers")
        # Store absolute column positions from the raw header for each patient.
        positions = {name: idx for idx, name in enumerate(header) if idx >= annotation_columns}
        indices = [positions[sample_id] for sample_id in expected_samples]
        best = {}
        stats = {"input_rows": 0, "unmapped_rows": 0, "empty_rows": 0, "missing_values": 0}
        for fields in reader:
            if not fields or fields[0] == "!series_matrix_table_end":
                continue
            stats["input_rows"] += 1
            if len(fields) != len(header):
                raise ValueError(f"{cohort}: matrix row and header have different widths")
            values = [parse_value(fields[index], log_transform) for index in indices]
            stats["missing_values"] += sum(value is None for value in values)
            symbol = sample_mapper(fields)
            if not symbol:
                stats["unmapped_rows"] += 1
                continue
            observed = [value for value in values if value is not None]
            if not observed:
                stats["empty_rows"] += 1
                continue
            variance = statistics.variance(observed) if len(observed) > 1 else 0.0
            if symbol not in best or variance > best[symbol][0]:
                best[symbol] = (variance, values)
    output = OUT / f"{cohort}.tsv.gz"
    with gzip.open(output, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_symbol", *expected_samples])
        for symbol in sorted(best):
            values = best[symbol][1]
            writer.writerow([symbol, *("" if value is None else f"{value:.7g}" for value in values)])
    stats.update({
        "cohort": cohort,
        "samples": len(expected_samples),
        "genes": len(best),
        "collapsed_rows": stats["input_rows"] - stats["unmapped_rows"] - stats["empty_rows"] - len(best),
        "log2_transform": log_transform,
        "output": str(output.relative_to(ROOT)),
    })
    return stats, set(best)


def tcga(symbols, aliases):
    cohort = "TCGA-LUAD"
    samples = included_samples(cohort)
    def mapper(fields):
        entrez = fields[1]
        if entrez in symbols:
            return symbols[entrez]
        hugo = fields[0].strip()
        return aliases.get(hugo, hugo)
    return process_matrix(cohort, DATA / "TCGA-LUAD_PanCancerAtlas" / "data_mrna_seq_v2_rsem.txt", True, mapper, samples)


def geo(cohort, platform, symbols):
    samples = included_samples(cohort)
    mapping, annotation_stats = chip_map(platform, symbols)
    stats, genes = process_matrix(
        cohort,
        DATA / cohort / f"{cohort}_series_matrix.txt.gz",
        cohort != "GSE50081",
        lambda fields: mapping.get(fields[0], ""),
        samples,
    )
    stats.update(annotation_stats)
    return stats, genes


def main():
    symbols, aliases = gene_info()
    summaries = []
    gene_sets = []
    for args in [
        (tcga, (symbols, aliases)),
        (geo, ("GSE68465", "hgu133a", symbols)),
        (geo, ("GSE31210", "hgu133plus2", symbols)),
        (geo, ("GSE50081", "hgu133plus2", symbols)),
    ]:
        function, arguments = args
        stats, genes = function(*arguments)
        summaries.append(stats)
        gene_sets.append(genes)
        print(stats, flush=True)
    common = sorted(set.intersection(*gene_sets))
    (OUT.parent / "common_genes.txt").write_text("\n".join(common) + "\n", encoding="utf-8")
    with (OUT.parent / "expression_summary.json").open("w", encoding="utf-8") as handle:
        json.dump({"cohorts": summaries, "common_genes": len(common)}, handle, ensure_ascii=False, indent=2)
    print("Common genes:", len(common))


if __name__ == "__main__":
    main()
