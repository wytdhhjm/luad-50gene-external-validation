"""Verify the reconstructed TCGA matrix by patient and gene; compare GEO and clinical outputs.

Usage: python check_alignment.py WORKDIR [ORIGINAL_PROJECT] REPORT_DIR
"""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def digest(path):
    read = gzip.open if path.suffix == ".gz" else open
    with read(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(work, original, output):
    data = work / "分析数据"
    raw = work / "公共数据"
    participants = pd.read_csv(data / "clinical/TCGA-LUAD.csv").query("include_primary == 1").sample_id.tolist()
    exp = pd.read_csv(data / "expression/TCGA-LUAD.tsv.gz", sep="\t", index_col=0)
    assert list(exp.columns) == participants and len(set(participants)) == 510
    gene_ids = pd.read_csv(raw / "platforms/Homo_sapiens.gene_info.gz", sep="\t", dtype=str,
                           usecols=["GeneID", "Symbol", "Synonyms"], keep_default_na=False)
    idmap = dict(zip(gene_ids.GeneID, gene_ids.Symbol))
    alias_sets = {}
    for sym, value in zip(gene_ids.Symbol, gene_ids.Synonyms):
        for a in value.split("|"):
            if a and a != "-":
                alias_sets.setdefault(a,set()).add(sym)
    aliases = {a:next(iter(v)) for a,v in alias_sets.items() if len(v)==1}
    matrix = raw / "TCGA-LUAD_PanCancerAtlas/data_mrna_seq_v2_rsem.txt"
    best = {}
    with matrix.open(encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        order = [header.index(patient) for patient in participants]
        assert min(order)>=2 and sorted(order)==list(range(2,len(header)))
        for row in reader:
            sym = idmap.get(row[1], aliases.get(row[0].strip(), row[0].strip()))
            if not sym:
                continue
            values = np.array([float(row[j]) if row[j] not in {"", "NA", "NaN"} else np.nan for j in order])
            values = np.log2(1.0 + values)
            if not np.isfinite(values).any():
                continue
            variance = np.nanvar(values, ddof=1)
            if sym not in best or variance > best[sym][0]:
                best[sym] = variance,values
    assert set(best)==set(exp.index)
    diff = 0.
    for symbol, (_, v) in best.items():
        v_out = exp.loc[symbol].to_numpy()
        at_export_precision = np.array([float(format(value, ".7g")) for value in v])
        np.testing.assert_array_equal(v_out, at_export_precision)
        diff = max(diff, np.nanmax(np.abs(v_out-v)))
    summary = dict(corrected_tcga_patients=len(participants),corrected_tcga_genes=len(best),
                   corrected_tcga_expression_entries=len(participants)*len(best),
                   max_absolute_error_from_unrounded_raw=diff,
                   corrected_common_genes=len((data/"common_genes.txt").read_text().splitlines()))
    if original is not None:
        archive = original / "分析数据"
        archive_exp = pd.read_csv(archive / "expression/TCGA-LUAD.tsv.gz", sep="\t", index_col=0)
        assert list(archive_exp.columns) == participants
        checks = []
        for folder, suffix, patterns in [("clinical", ".csv", ("TCGA-LUAD", "GSE68465", "GSE31210", "GSE50081")),
                                         ("expression", ".tsv.gz", ("GSE68465", "GSE31210", "GSE50081"))]:
            for name in patterns:
                rel = Path(folder) / (name + suffix)
                new_hash = digest(data / rel)
                assert new_hash == digest(archive / rel)
                checks.append({"output": rel.as_posix(), "identical_to_archived": True,
                               "sha256_uncompressed": new_hash})
        assert digest(data / "common_genes.txt") == digest(archive / "common_genes.txt")
        summary.update(other_verified_sources=checks, identical_common_gene_list=True)
    output.mkdir(parents=True, exist_ok=True)
    (output/"alignment_check.json").write_text(json.dumps(summary, indent=2)+"\n",encoding="utf-8")
    print(json.dumps({k:v for k,v in summary.items() if k!='other_verified_sources'},indent=2))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("original", type=Path, nargs="?", help="Optional pre-correction project for historical comparisons")
    p.add_argument("output", type=Path)
    a = p.parse_args()
    verify(a.work.resolve(), a.original, a.output.resolve())
