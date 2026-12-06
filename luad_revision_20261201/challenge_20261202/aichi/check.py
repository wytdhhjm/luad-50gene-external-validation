"""Audit GPL6480 coverage of the frozen TCGA 50-gene score in GSE13213."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
URL = 'https://ftp.ncbi.nlm.nih.gov/geo/'
FILES = {
    'GSE13213_series_matrix.txt.gz': ('series/GSE13nnn/GSE13213/matrix/', '2b178ac570728a3f67303b943bc15d729221727f342547b1ed4e158f4a357f36'),
    'GPL6480.annot.gz': ('platforms/GPL6nnn/GPL6480/annot/', 'aacec81b2d95f183f0827b43e769388a92917811b81920c13ecc8fe148c5a3ab'),
}


def table_start(f, key):
    for line in f:
        if line.strip() == key:
            return
    raise ValueError(f'Missing marker {key}')


def clinical_headers(handle):
    ids, chars = [], []
    for line in handle:
        if line.strip()=='!series_matrix_table_begin':
            break
        if line.startswith('!Sample_geo_accession\t'):
            ids = next(csv.reader([line],delimiter='\t'))[1:]
        elif line.startswith('!Sample_characteristics_ch1\t'):
            chars.append(next(csv.reader([line],delimiter='\t'))[1:])
    assert ids and all(len(v)==len(ids) for v in chars)
    records = []
    for sid, values in zip(ids,zip(*chars)):
        field = {}
        for value in values:
            key, _, val = value.partition(':')
            field[key.strip().casefold()] = val.strip()
        records.append(dict(source_record=sid,subset=field['cohort'],age=float(field['age']),sex=field['sex'],
                            stage=field['stage (pathological )'], histology=field['histology'],
                            os_event={'Dead':1,'Alive':0}[field['status']],
                            os_months=float(field['survival (days)'])*12/365.25))
    return pd.DataFrame(records).set_index('source_record',verify_integrity=True)


def run(raw,download=False):
    for name, (_, checksum) in FILES.items():
        if download and not (raw/name).is_file():
            raw.mkdir(parents=True,exist_ok=True)
            with urlopen(URL+FILES[name][0]+name,timeout=120) as response:
                data = response.read()
            assert hashlib.sha256(data).hexdigest()==checksum,name
            (raw/name).write_bytes(data)
        assert hashlib.sha256((raw/name).read_bytes()).hexdigest() == checksum, name
    coef = pd.read_csv(REV/'ablation/results/coefficients.csv')
    genes = set(coef.query("model == 'ranked50_ridge'").term) - {'age','male','stage_ii'}
    assert len(genes) == 50
    info = pd.read_csv(REV/'replay/resources/Homo_sapiens.gene_info.gz', sep='\t', dtype=str,
                       usecols=['GeneID','Symbol']).set_index('GeneID').Symbol
    mapped = {}
    with gzip.open(raw/'GPL6480.annot.gz','rt',encoding='utf-8',newline='') as handle:
        table_start(handle, '!platform_table_begin')
        for row in csv.DictReader(handle, delimiter='\t'):
            gid = row.get('Gene ID') or ''
            # The deposited annotation joins multi-gene mappings with ///.
            if not gid.isdecimal() or gid not in info.index:
                continue
            symbol = info.loc[gid]
            if symbol in genes:
                assert row['ID'] not in mapped
                mapped[row['ID']] = symbol
    expr = {}
    with gzip.open(raw/'GSE13213_series_matrix.txt.gz','rt',encoding='utf-8',newline='') as handle:
        clinical=clinical_headers(handle)
        assert len(clinical)==117 and clinical.histology.eq('AD').all()
        include=(clinical.stage.isin(['I','IA','IB','II','IIA','IIB']) & clinical.age.between(1,120) &
                 clinical.sex.isin(['M','F']) & clinical.os_months.gt(0))
        eligible=clinical.loc[include]
        reader = csv.reader(handle,delimiter='\t')
        header = next(reader)[1:]
        assert len(header)==117 and set(header)==set(clinical.index)
        for row in reader:
            if row[0] in mapped:
                assert row[0] not in expr and len(row)==len(header)+1
                expr[row[0]] = pd.to_numeric(pd.Series(row[1:]), errors='coerce').values
    value = pd.DataFrame.from_dict(expr,orient='index',columns=header)
    weight = coef.query("model=='ranked50_ridge'").set_index('term').coefficient
    coverage = []
    reps = {}
    for gene in sorted(genes):
        probes = [p for p in value.index if mapped[p]==gene]
        x = value.loc[probes]
        complete = x.notna().all(axis=1)
        # Same outcome-blind rule as replay/scripts/prepare_expression.py:
        # choose probe by sample variance over observed expression values.
        var = x.var(axis=1,ddof=1)
        keep = var[var>0]
        if len(keep):
            reps[gene] = keep.idxmax()
        coverage.append(dict(gene=gene,coefficient=weight[gene],platform_probes=sum(g==gene for g in mapped.values()),
                             measured_probes=len(x),complete_probes_in_117=int(complete.sum()),
                             max_nonmissing_among_92=int(x[eligible.index].notna().sum(axis=1).max()) if len(x) else 0,
                             selected_probe=reps.get(gene,''), selected_nonmissing_among_92=int(
                                 x.loc[reps[gene],eligible.index].notna().sum()) if gene in reps else 0))
    cov = pd.DataFrame(coverage)
    cov.to_csv(HERE/'coverage.csv',index=False)
    result = {'enrolled':len(clinical),'eligible':len(eligible),'three_year_deaths':int(((eligible.os_event==1)&(eligible.os_months<=36)).sum()),
              'early_censored':int(((eligible.os_event==0)&(eligible.os_months<=36)).sum()),
              'platform_genes':int((cov.platform_probes>0).sum()),'measured_genes':int((cov.measured_probes>0).sum()),
              'genes_with_complete_probe':int(cov.complete_probes_in_117.gt(0).sum()),'genes_with_no_probe':cov.loc[cov.measured_probes.eq(0),'gene'].tolist(),
              'genes_without_complete_probe':cov.loc[cov.complete_probes_in_117.eq(0),'gene'].tolist(),
              'complete_eligible_per_gene_maximum':int((cov.max_nonmissing_among_92==len(eligible)).sum())}
    selected = value.loc[[reps[g] for g in sorted(reps)],eligible.index].set_axis(sorted(reps))
    assert len(selected)==50
    complete = selected.notna().all(axis=0)
    death = eligible.os_months.le(36)&eligible.os_event.eq(1)
    result['complete_eligible_patients'] = int(complete.sum())
    result['three_year_deaths_in_complete_patients'] = int(death[complete].sum())
    subset_counts = []
    for name,g in eligible.groupby('subset'):
        ids = g.index
        subset_counts.append({'subset':name,'n':len(g),'deaths':int(death[ids].sum()),
                             'complete':int(complete[ids].sum()),'complete_deaths':int((death[ids]&complete[ids]).sum())})
    result['subsets'] = subset_counts
    (HERE/'coverage.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result))
    return eligible, value, cov

if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('raw',type=Path)
    parser.add_argument('--download',action='store_true')
    args = parser.parse_args()
    run(args.raw,args.download)
