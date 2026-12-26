"""Population holdout diagnostic, not validation on admixed people or of the HMM.

Compare the historical 1.5.2 individual-pooled East Bantu source with equal Kenya /
Mozambique regional frequencies. Each evaluated population is excluded from
training first. Both alternatives use the same markers for each holdout.
No personal genotypes, commercial percentages, or expected weights are used.
"""
from copy import deepcopy
from pathlib import Path
import json
import sys

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel

from diagnosticos import KENYA, MOZAMBIQUE


def verify_original_counts(panel, prefix, *, on_verified=None):
    """Independently reconstruct every Semo count on the included SNP panel."""
    prefix=Path(prefix)
    fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
    if fam[1].duplicated().any():
        raise ValueError('Repeated individuals in source FAM')
    z=panel.z
    target=pd.DataFrame(dict(ch=z['chr'].astype(str),rs=z['rsid'],pos=z['pos'].astype(str),
        t1=z['a1'],t2=z['a2'],target=np.arange(len(z['rsid']))))
    found=[]
    offset=0
    for chunk in pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None,dtype=str,chunksize=100000):
        chunk.columns=['ch','rs','cm','pos','s1','s2']
        chunk['source']=np.arange(offset,offset+len(chunk))
        found.append(chunk[chunk.rs.isin(target.rs)].merge(target,on=['ch','rs','pos']))
        offset+=len(chunk)
    matched=pd.concat(found,ignore_index=True)
    matched=matched[~matched.target.duplicated(keep=False)].copy()
    paired=matched.s1+matched.s2
    matched=matched[~paired.isin(['AT','TA','CG','GC'])].copy()
    direct=(matched.s1==matched.t1)&(matched.s2==matched.t2)
    swapped=(matched.s1==matched.t2)&(matched.s2==matched.t1)
    if not (direct|swapped).all():
        raise ValueError('Unexpected allele orientation; investigate before comparing counts')
    rows=matched.source.to_numpy(dtype=int)
    targets=matched.target.to_numpy(dtype=int)
    flip=swapped.to_numpy()
    stride=(len(fam)+3)//4
    with prefix.with_suffix('.bed').open('rb') as f:
        if f.read(3)!=b'\x6c\x1b\x01':raise ValueError('Invalid BED encoding')
    bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,mode='r',shape=(offset,stride))
    checked=[]
    for record in panel.catalog:
        if not record['id'].startswith('Semo2019_'):continue
        ids=fam.index[fam[0]==record['id'].removeprefix('Semo2019_')].to_numpy()
        if len(ids)!=record['n']:raise ValueError('Population size mismatch')
        bits=(bed[np.ix_(rows,ids//4)]>>(2*(ids%4)))&3
        called=(bits!=1)
        dosage=np.array([2,0,1,0])[bits]
        dosage=np.where(flip[:,None]&called,2-dosage,dosage)
        ac=np.zeros(len(target),dtype=int);nn=ac.copy()
        ac[targets]=dosage.sum(1);nn[targets]=called.sum(1)
        i=panel.index[record['id']]
        if not (np.array_equal(ac,z['ac'][:,i]) and np.array_equal(nn,z['called'][:,i])):
            raise ValueError('Imported counts mismatch: '+record['id'])
        if on_verified is not None:
            on_verified(record['id'], fam.loc[ids,1].tolist(), targets, dosage, called)
        checked.append(dict(population=record['id'],n=len(ids)))
    return dict(compatible_snps=len(targets),populations=checked,unique_individuals=fam[1].nunique(),
                result='All 15 Semo population count columns exactly reproduce the original PLINK, including zero calls outside typed markers')


def pooled(panel, populations):
    cols = [panel.index[p] for p in populations]
    ac = panel.z['ac'][:, cols].sum(1, dtype=float)
    called = panel.z['called'][:, cols].sum(1, dtype=float)
    total = sum(panel.catalog_by_id[p]['n'] for p in populations)
    return (ac + .5) / (2 * called + 1), called / total


def evaluate(panel):
    sources = [deepcopy(s) for s in panel.models['América Latina'] if s['section'] == 'Subsaariano']
    labels = [s['label'] for s in sources]
    west = next(s for s in sources if s['label'] == 'Bantos Ocidentais')
    east = next(s for s in sources if s['label'] == 'Bantos Orientais')
    # Keep the 1.5.2 audit recipe reproducible after the default switches to Kenya.
    east['populations'] = KENYA + MOZAMBIQUE
    groups = {p: 'Bantos Ocidentais' for p in west['populations']}
    groups.update({p: 'Bantos Orientais' for p in east['populations']})
    output = []
    z = panel.z
    unambiguous = ~np.isin(np.char.add(z['a1'], z['a2']), ['AT', 'TA', 'CG', 'GC'])
    for holdout, expected in groups.items():
        matrices = []
        coverages = []
        for balanced in [False, True]:
            freqs, coverage = [], []
            for src in sources:
                pops = [p for p in src['populations'] if p != holdout]
                if balanced and src['label'] == 'Bantos Orientais':
                    regional = [[p for p in pops if p in KENYA], [p for p in pops if p not in KENYA]]
                    values = [pooled(panel, g) for g in regional]
                    f, c = np.mean([v[0] for v in values], 0), np.mean([v[1] for v in values], 0)
                else:
                    f, c = pooled(panel, pops)
                freqs.append(f)
                coverage.append(c)
            matrices.append(np.stack(freqs, 1))
            coverages.append(np.stack(coverage, 1))
        i = panel.index[holdout]
        n = panel.catalog_by_id[holdout]['n']
        mask = unambiguous & (z['map_morgans'] > 0) & (z['called'][:, i] / n >= .8)
        for c in coverages:
            mask &= (c >= .8).all(1)
        # Same thinning policy as the app; no resampling by outcome.
        chosen = []
        last_ch, last_cm = -1, -1e9
        for row in np.flatnonzero(mask):
            ch, cm = int(z['chr'][row]), 100 * z['map_morgans'][row]
            if ch != last_ch or cm - last_cm >= .02:
                chosen.append(row)
                last_ch, last_cm = ch, cm
        a = z['ac'][chosen, i].astype(float)
        b = 2 * z['called'][chosen, i] - a
        fits = []
        for P in matrices:
            P = P[chosen]
            def objective(w):
                f = P @ w
                return -np.mean(a * np.log(f) + b * np.log1p(-f))
            def gradient(w):
                f = P @ w
                return -(P.T @ (a / f - b / (1 - f))) / len(P)
            fit = minimize(objective, np.full(len(sources), 1 / len(sources)), jac=gradient,
                method='SLSQP', bounds=[(0, 1)] * len(sources),
                constraints={'type': 'eq', 'fun': lambda w: w.sum() - 1, 'jac': lambda w: np.ones(len(w))},
                options={'ftol': 1e-10, 'maxiter': 200})
            if not fit.success:
                raise RuntimeError(str(fit.message))
            fits.append(dict(zip(labels, (100 * fit.x).tolist())))
        output.append(dict(population=holdout, expected_group=expected, n=n, snps=len(chosen),
                           individual_pool=fits[0], equal_kenya_mozambique=fits[1]))
    return dict(method='Leave-one-population-out independent-allele likelihood; not HMM or personal-ancestry validation',
                panel_sha256=panel.manifest['panel_sha256'], rows=output,
                mean_matching_reference_weight={mode: {group: float(np.mean([r[mode][group] for r in output if r['expected_group'] == group]))
                    for group in ['Bantos Ocidentais', 'Bantos Orientais']} for mode in ['individual_pool', 'equal_kenya_mozambique']})


if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--plink-prefix',type=Path)
    args=parser.parse_args()
    panel = Panel(Path(__file__).resolve().parents[1] / 'referencias')
    result=evaluate(panel)
    if args.plink_prefix:
        result['original_count_check']=verify_original_counts(panel,args.plink_prefix)
    print(json.dumps(result, ensure_ascii=False, indent=2))
