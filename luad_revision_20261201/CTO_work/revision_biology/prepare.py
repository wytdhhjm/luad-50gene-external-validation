"""Prepare public expression batches. Patient-level intermediates stay in a user-specified scratch directory."""
import argparse
import csv
import gzip
import importlib.util
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from library import REV, WORK, HERE, PROGRAMS, COVARS, GENE_INFO, enrichment, library, nomenclature

def load_module(name, path):
    spec=importlib.util.spec_from_file_location(name,path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def originals(setgenes,raw_run):
    pre = raw_run/'分析数据'
    import hashlib
    correct=REV/'replay/aggregate_results/model_coefficients_complete.csv'
    assert hashlib.sha256((pre/'modeling_v2/model_coefficients_complete.csv').read_bytes()).digest()==hashlib.sha256(correct.read_bytes()).digest()
    archived=pd.read_csv(REV/'ablation/results/coefficients.csv').query("model=='ranked50_ordinary'").set_index('term').coefficient
    h0=pd.read_csv(REV/'ablation/results/baselines.csv').set_index('model').loc['ranked50_ordinary','cumulative_baseline_hazard']
    rows = pd.read_csv(pre/'modeling_v2/predictions_36m.csv')
    available = {}
    for label in ['TCGA-LUAD','GSE68465 external','GSE31210','GSE50081']:
        code=label.split()[0]
        frozen = rows[rows.cohort.eq(label)].set_index('sample_id',verify_integrity=True)
        clin=pd.read_csv(pre/'clinical'/f'{code}.csv').set_index('sample_id',verify_integrity=True).loc[frozen.index]
        clin['male']=clin.sex.eq('male').astype(int)
        clin['stage_ii']=frozen.stage_num.eq(2).astype(int)
        clin['os_time_months']=frozen.os_time_months
        np.testing.assert_array_equal(clin.os_event, frozen.os_event)
        expr = pd.read_table(pre/'expression'/f'{code}.tsv.gz',index_col=0)
        keep = expr.index.intersection(setgenes,sort=False)
        selected=expr.loc[keep,clin.index]
        design=selected.T
        design=(design-design.mean())/design.std(ddof=1)
        design=pd.concat([clin[COVARS],design],axis=1)
        pred=-np.expm1(-h0*np.exp(design[archived.index].to_numpy()@archived.to_numpy()))
        np.testing.assert_allclose(pred,frozen.top50.to_numpy(),atol=1e-9,rtol=0)
        available[code] = clin,selected
    return available

def deposited_geo(args, targets, original):
    ext=load_module('sweden',REV/'external/validate.py')
    assert ext.digest(args.sweden)==ext.MATRIX_SHA
    clin, expr, _ = ext.load_series(args.sweden,args.raw_run/'公共数据')
    available={'GSE37745':(clin,expr.loc[expr.index.intersection(targets),clin.index])}
    gren=load_module('grenoble_hallmark',REV/'clinical_utility/recalibrated/fresh/grenoble.py')
    assert gren.digest(args.france)==gren.MATRIX_SHA
    # Both deposited GPL570 series use the same probe annotation.
    gene_candidates=targets & set(original['GSE31210'][1].index) & set(expr.index)
    clin,expr,*_ = gren.read_target(args.france,args.raw_run/'公共数据',gene_candidates)
    available['GSE30219']=(clin,expr)
    return available

def candidates(path, gene_targets, is_moffitt):
    info = pd.read_table(GENE_INFO,usecols=['GeneID','Symbol'],dtype=str).set_index('GeneID').Symbol
    if is_moffitt:
        raw = path.read_text(encoding='utf-8').split('!platform_table_begin\n')[-1].split('!platform_table_end')[0]
        import io
        ann=pd.read_table(io.StringIO(raw),dtype=str)
        key='EntrezGeneID'
    else:
        with gzip.open(path,'rt',encoding='utf-8') as f:
            for line in f:
                if line.strip()=='!platform_table_begin':
                    break
            ann=pd.read_table(f,dtype=str)
        key='Gene ID'
    single=ann[ann[key].str.fullmatch(r'\d+',na=False)].set_index('ID')
    mapped=single[key].map(info)
    return mapped[mapped.isin(gene_targets)]

def read_probes(path, mapping, eligible, sparse):
    recovered={}
    with gzip.open(path,'rt',encoding='utf-8',newline='') as f:
        for line in f:
            if line.strip()=='!series_matrix_table_begin':
                break
        rd=csv.reader(f,delimiter='\t')
        header=next(rd)[1:]
        for row in rd:
            if row and row[0] in mapping.index:
                if sparse:
                    recovered[row[0]]=pd.to_numeric(pd.Series(row[1:]),errors='coerce').to_numpy()
                else:
                    recovered[row[0]]=np.asarray(row[1:],dtype=float)
    expr=pd.DataFrame.from_dict(recovered,orient='index',columns=header)
    var=expr.var(axis=1,ddof=1)
    frame=pd.DataFrame(dict(symbol=mapping.loc[expr.index],variance=var))
    reps=frame.loc[frame.variance.gt(0)].groupby('symbol',sort=False).variance.idxmax()
    x=expr.loc[reps,eligible].set_axis(reps.index)
    if not sparse:
        assert np.isfinite(x.to_numpy()).all()
        x=pd.DataFrame(np.char.mod('%.7g',x.to_numpy()).astype(float),index=x.index,columns=x.columns)
    return x

def moffitt(args, targets, panel):
    m=load_module('moffitt_hallmark',REV/'challenge_20261202/moffitt/validate.py')
    import json, hashlib
    audit=json.loads((REV/'challenge_20261202/moffitt/audit.json').read_text())
    with args.moffitt.open('rb') as f:
        assert hashlib.file_digest(f,'sha256').hexdigest()==audit['sha256']['GSE72094_series_matrix.txt.gz']
    ann=args.moffitt_annotation
    chosen=m.read_annotation(ann,GENE_INFO,panel)
    clin,original,*_=m.extract(args.moffitt,chosen,panel)
    mapping=candidates(ann,targets,True)
    expr=read_probes(args.moffitt,mapping,clin.index,False)
    np.testing.assert_array_equal(expr.loc[original.index],original)
    return clin, expr

def aichi(args,targets):
    a=load_module('aichi_hallmark',REV/'challenge_20261202/aichi/check.py')
    import hashlib
    for filename, (_,digest) in a.FILES.items():
        assert hashlib.sha256((args.aichi/filename).read_bytes()).hexdigest()==digest,filename
    path=args.aichi/'GSE13213_series_matrix.txt.gz'
    with gzip.open(path,'rt',encoding='utf-8') as f:
        clin=a.clinical_headers(f)
    clin=clin.loc[clin.stage.isin(['I','IA','IB','II','IIA','IIB']) & clin.age.between(1,120) &
                  clin.sex.isin(['M','F']) & clin.os_months.gt(0)].copy()
    assert len(clin)==92
    clin['male']=clin.sex.eq('M').astype(int)
    clin['stage_ii']=clin.stage.str.match('^II(?:A|B)?$').astype(int)
    clin['os_time_months']=clin.os_months
    mapping=candidates(args.aichi/'GPL6480.annot.gz',targets,False)
    return clin,read_probes(path,mapping,clin.index,True)

def tracerx(args,targets):
    cache=args.tracerx
    sel=args.scratch/'tracerx_selected.csv'
    subprocess.run([args.rscript,'--vanilla',str(REV/'challenge_20261202/tracerx/extract.R'),str(cache),
                    os.path.relpath(REV/'ablation/results/coefficients.csv'),str(sel)],check=True)
    candidates=pd.Series({**{s:s for s in targets},**{a:c for a,c in nomenclature().items() if c in targets}},
                          name='canonical').rename_axis('source')
    target_path=args.scratch/'tracerx_target.tsv'
    candidates.to_csv(target_path,sep='\t')
    result_path=args.scratch/'tracerx_programs.tsv'
    subprocess.run([args.rscript,'--vanilla',str(HERE/'tracerx_expression.R'),str(sel),str(target_path),
                    str(cache/'2022-10-17_rsem_tpm_mat.fst'),str(result_path)],check=True)
    clin=pd.read_csv(sel).set_index('region',verify_integrity=True)
    expr=pd.read_table(result_path,index_col=0)
    original=clin.columns.intersection(expr.index)
    np.testing.assert_allclose(clin[original],expr.loc[original,clin.index].T,atol=1e-12)
    return clin,expr

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for opt in ['raw-run','scratch','sweden','france','moffitt','moffitt-annotation','tracerx','aichi']:
        p.add_argument('--'+opt,type=Path,required=True)
    p.add_argument('--rscript',default='Rscript')
    p.add_argument('--out',type=Path,default=HERE)
    args=p.parse_args()
    args.scratch.mkdir(parents=True,exist_ok=True)
    args.out.mkdir(parents=True,exist_ok=True)
    sets=library(args.scratch,args.out)
    panel=enrichment(sets,args.out,args.raw_run)
    targets=panel|set.union(*(sets[p] for p in PROGRAMS))
    data=originals(targets,args.raw_run)
    data.update(deposited_geo(args,targets,data))
    data['GSE72094']=moffitt(args,targets,panel)
    data['TRACERx']=tracerx(args,targets)
    data['GSE13213']=aichi(args,targets)
    for name,(c,e) in data.items():
        assert c.index.is_unique and e.index.is_unique and e.columns.equals(c.index)
        print(name,len(c),len(e),flush=True)
        clinical=c[COVARS+['os_time_months','os_event']].copy()
        if name=='GSE31210':
            inp=load_module('pathology_inputs',REV/'pathology/inputs.py')
            mutation=inp.geo_fields(args.raw_run/'公共数据/GSE31210/GSE31210_series_matrix.txt.gz')['gene alteration status']
            clinical['alteration']=mutation.loc[c.index]
        clinical.to_csv(args.scratch/f'{name}.clinical.csv')
        e.T.to_csv(args.scratch/f'{name}.expression.csv.gz',compression='gzip')
if __name__=='__main__':
    main()
