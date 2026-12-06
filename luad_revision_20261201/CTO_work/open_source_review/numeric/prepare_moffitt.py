"""Prepare the working input for the R review using the published extraction rule."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("revision", type=Path)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("annotation", type=Path)
    parser.add_argument("private_output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.revision / "challenge_20261202/moffitt"))
    from validate import CLINICAL, extract, read_annotation, read_table_bytes

    audit_path = args.revision / "challenge_20261202/moffitt/audit.json"
    frozen = json.loads(audit_path.read_text(encoding="utf-8"))
    with args.matrix.open("rb") as source:
        matrix_digest = hashlib.file_digest(source, "sha256").hexdigest()
    platform_digest = hashlib.sha256(read_table_bytes(args.annotation)).hexdigest()
    if (matrix_digest != frozen["sha256"]["GSE72094_series_matrix.txt.gz"]
            or platform_digest != frozen["platform_table_sha256"]):
        raise ValueError("The public expression matrix or platform table differs from the study release.")
    coefficients = pd.read_csv(args.revision / "ablation/results/coefficients.csv")
    genes = set(coefficients.loc[coefficients.model.eq("ranked50_ridge"), "term"]) - set(CLINICAL)
    targets = read_annotation(args.annotation, args.revision / "replay/resources/Homo_sapiens.gene_info.gz", genes)
    clinical, expression, _, _ = extract(args.matrix, targets, genes)
    clinical[CLINICAL + ["os_time_months", "os_event"]].join(expression.T).to_csv(args.private_output, index=False)


if __name__ == "__main__":
    main()
