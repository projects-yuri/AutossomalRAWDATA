"""Compare public Italian reference frequencies on identical covered loci.

This measures reference dissimilarity, not personal ancestry, genealogical
origin, or a guarantee of separation from Jewish or MENA populations.
"""
from pathlib import Path
import json
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from ancestralidade import Panel


def evaluate(panel):
    candidates={'Calábria e Sicília':['Italian_Calabria.HO','Sicilian.HO'],
                'Toscani in Italia (TSI)':['Tuscany_TSI.DG'],
                'Norte da Itália — comparação':['Italian_North.HO']}
    comparisons={'Ashkenazi':['Jew_Ashkenazi.HO'],
                 'Judeus da Turquia':['Turkish_Jew.HO'],
                 'Marrocos':['Moroccan.HO']}
    def counts(pops):
        cols=[panel.index[p] for p in pops]
        a=panel.z['ac'][:,cols].sum(1,dtype=float)
        n=2*panel.z['called'][:,cols].sum(1,dtype=float)
        total=2*sum(panel.catalog_by_id[p]['n'] for p in pops)
        return a,n,n/total
    values={name:counts(pops) for name,pops in {**candidates,**comparisons}.items()}
    common=(panel.z['map_morgans']>0)&~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
    for a,n,c in values.values():common&=(c>=.8)&(n>2)
    rows=[]
    for candidate,pops in candidates.items():
        a,n,_=values[candidate];a,n=a[common],n[common];x=a/n
        for control in comparisons:
            b,m,_=values[control];b,m=b[common],m[common];y=b/m
            numerator=(x-y)**2-x*(1-x)/(n-1)-y*(1-y)/(m-1)
            denominator=x*(1-y)+y*(1-x)
            rows.append(dict(candidate=candidate,comparison=control,snps=int(common.sum()),
                hudson_fst=float(numerator.sum()/denominator.sum()),
                n_individuals=sum(panel.catalog_by_id[p]['n'] for p in pops)))
    return dict(method='Hudson-style finite-sample corrected reference-frequency dissimilarity; not an ancestry percentage or genealogical validation',
                panel_sha256=panel.manifest['panel_sha256'],rows=rows)


if __name__=='__main__':
    print(json.dumps(evaluate(Panel(Path(__file__).resolve().parents[1]/'referencias')),ensure_ascii=False,indent=2))
