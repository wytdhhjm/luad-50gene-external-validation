"""MSigDB release, IDs, universe, exact ORA and fold stability."""
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, false_discovery_control

HERE = Path(__file__).resolve().parent
REV = HERE.parents[1]
WORK = REV.parent
GMT = 'h.all.v2026.1.Hs.symbols.gmt'
GMT_URL = 'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.1.Hs/' + GMT
GMT_HASH = 'eecaf6dad908334ae885406ec72bdc0646d8917588ed7c219fac92fc5363f596'
GENE_INFO = REV / 'replay/resources/Homo_sapiens.gene_info.gz'
PROGRAMS = ['HALLMARK_HYPOXIA', 'HALLMARK_G2M_CHECKPOINT']
COVARS = ['age', 'male', 'stage_ii']

def nomenclature():
    names = pd.read_table(GENE_INFO, usecols=['Symbol', 'Synonyms'], dtype=str).fillna('-')
    official, aliases = set(names.Symbol), defaultdict(set)
    for row in names.itertuples():
        for alias in row.Synonyms.split('|'):
            if alias != '-':
                aliases[alias].add(row.Symbol)
    return {s: next(iter(values)) for s, values in aliases.items() if s not in official and len(values) == 1}

def library(cache, out):
    path = cache/GMT
    if not path.exists():
        with urlopen(GMT_URL, timeout=90) as response:
            path.write_bytes(response.read())
    assert sha256(path.read_bytes()).hexdigest() == GMT_HASH
    aliases = nomenclature()
    sets, changes = {}, []
    for line in path.read_text(encoding='utf-8').splitlines():
        name, source, *genes = line.split('\t')
        assert name not in sets and len(genes) == len(set(genes))
        sets[name] = {aliases.get(s,s) for s in genes}
        changes += [(name, s, aliases[s]) for s in genes if s in aliases]
    assert len(sets) == 50 and all(len(sets[p]) == 200 for p in PROGRAMS)
    pd.DataFrame(changes,columns=['hallmark','msigdb_symbol','ncbi_symbol']).to_csv(out/'alias_changes.csv',index=False)
    return sets

def enrichment(sets, out, raw_run):
    source=raw_run/'分析数据/common_genes.txt'
    assert sha256(source.read_bytes()).hexdigest()=='6c8c8cfb367eba7fb277f8b54c4e04704a1ae768626ea2447d0e5f88bbc42319'
    universe=set(source.read_text().splitlines())
    ranks = pd.read_csv(REV/'ablation/results/selected_genes.csv').query("panel=='ranked50'")
    panel = set(ranks.loc[ranks.split.eq('full'), 'gene'])
    assert len(universe) == 12414 and len(panel) == 50 and panel <= universe
    rows = []
    for name, members in sets.items():
        genes = panel & members
        K = len(universe & members)
        rows.append((name, len(members), K, len(genes), 50*K/len(universe),
                     hypergeom.sf(len(genes)-1, len(universe), K, len(panel)), ';'.join(sorted(genes))))
    result = pd.DataFrame(rows, columns=['hallmark','members','background_members','hits','expected','p','genes'])
    result['q'] = false_discovery_control(result.p,method='bh')
    result.sort_values('p').to_csv(out/'enrichment.csv', index=False)
    overlap = pd.read_csv(REV/'ablation/results/overlap.csv').query("first!='full' and second!='full'")
    assert len(overlap) == 10
    observed = [len(set(ranks.loc[ranks.split.eq(r.first),'gene']) & set(ranks.loc[ranks.split.eq(r.second),'gene']))
                for r in overlap.itertuples()]
    np.testing.assert_array_equal(overlap.shared,observed)
    repeat = ranks.loc[ranks.split.ne('full')].groupby('gene').split.nunique()
    ranks.loc[ranks.split.eq('full'),['position','gene']].assign(
        outer_training_folds=lambda d:d.gene.map(repeat).fillna(0).astype(int)).to_csv(out/'selection_frequency.csv',index=False)
    return panel
