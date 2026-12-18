"""Ashkenazi public reference specificity and individual holdouts; no private RAW."""
from copy import deepcopy
from pathlib import Path
import hashlib,json,sys
import numpy as np
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ancestralidade import Panel,BRAZIL_CONTROLLED
from revisao_europeia import conservative_european_sources
from controle_ashkenazi import ashkenazi_variants,ashkenazi_leave_one_out_panels,ASH_LABEL,ASH_POPULATION,SEPH_LABEL

TARGETS={
    'Galicia':['Spanish_Galicia.HO','IberiaV66_Galicia'],
    'Andalucia':['Spanish_Andalucia.HO'],
    'German':['German_GSE73996'],
    'Czech':['Czech.HO'],
    'Northern Italy':['Italian_North.HO','Italian_North_Additional.DG'],
    'Campania':['Italian_Campania.HO'],
    'Emilia':['Italian_Emilia.HO'],
    'Ukrainian Lviv':['Ukrainian_Lviv.HO'],
}


def fit_candidates(panel,a,called,n,variants,excluded=()):
    excluded=set(excluded)
    excluded.update(p['id'] for p in panel.catalog if p.get('subset_of') in excluded)
    common=(called/n>=.8)&(panel.z['map_morgans']>0)
    common&=~np.isin(np.char.add(panel.z['a1'],panel.z['a2']),['AT','TA','CG','GC'])
    candidates=[]
    for name,sources in variants:
        sources=deepcopy(sources)
        for s in sources:
            s['populations']=[p for p in s['populations'] if p not in excluded]
            if 'optional_populations' in s:
                s['optional_populations']=[p for p in s['optional_populations'] if p not in excluded]
                if not s['optional_populations'] or set(s['optional_populations'])==set(s['populations']):
                    s.pop('optional_populations')
        sources=[s for s in sources if s['populations']]
        P,C,_=panel.frequencies(sources)
        common&=(C>=.8).all(1)
        candidates.append((name,sources,P))
    output=[]
    for name,sources,P in candidates:
        pp=P[common];aa=a[common];bb=2*called[common]-aa;k=len(sources)
        def fun(w):
            f=pp@w;return -np.mean(aa*np.log(f)+bb*np.log1p(-f))
        def jac(w):
            f=pp@w;return -(pp.T@(aa/f-bb/(1-f)))/len(pp)
        fit=minimize(fun,np.ones(k)/k,jac=jac,method='SLSQP',bounds=[(0,1)]*k,
            constraints={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)},
            options={'ftol':1e-10,'maxiter':300})
        if not fit.success:raise RuntimeError(fit.message)
        output.append(dict(variant=name,snps=int(common.sum()),
            loci_sha256=hashlib.sha256(np.flatnonzero(common).astype('<i8').tobytes()).hexdigest(),
            excluded_populations=sorted(excluded),training_sources=sources,
            reference_n=panel.catalog_by_id[ASH_POPULATION]['n'],
            weights={s['label']:float(w*100) for s,w in zip(sources,fit.x)}))
    return output


def evaluate(panel,prefix):
    frozen=json.loads((panel.folder/'modelo_v1252_historico.json').read_text())['models'][BRAZIL_CONTROLLED]
    sources=conservative_european_sources(frozen)
    variants=ashkenazi_variants(sources)[:3]
    rows=[]
    for name,pops in TARGETS.items():
        cols=[panel.index[p] for p in pops]
        n=sum(panel.catalog_by_id[p]['n'] for p in pops)
        a=panel.z['ac'][:,cols].sum(1,dtype=float)
        called=panel.z['called'][:,cols].sum(1,dtype=float)
        for r in fit_candidates(panel,a,called,n,variants,pops):
            rows.append(dict(target=name,kind='population_mean_sensitivity',**r))
    cohort=[]
    for variant,heldout in ashkenazi_leave_one_out_panels(panel,prefix):
        cohort.append(variant.manifest['temporary_reference_variant'])
        for r in fit_candidates(variant,heldout['dosage'].astype(float),heldout['called'].astype(float),1,variants):
            rows.append(dict(target='Ashkenazi reference '+str(heldout['index']),kind='positive_individual_holdout',
                reference_variant=variant.manifest['temporary_reference_variant'],**r))
    summary=[]
    for name,_ in variants:
        negative=[r['weights'][ASH_LABEL] for r in rows if r['variant']==name and r['kind']=='population_mean_sensitivity']
        positive=[r['weights'][ASH_LABEL] for r in rows if r['variant']==name and r['kind']=='positive_individual_holdout']
        summary.append(dict(variant=name,population_mean_ashkenazi_range=[min(negative),max(negative)],
            positive_individual_holdout_ashkenazi_range=[min(positive),max(positive)],
            positive_individual_holdout_ashkenazi_median=float(np.median(positive))))
    return dict(method=__doc__,panel_sha256=panel.manifest['panel_sha256'],summary=summary,rows=rows,
        cohort_audit=cohort,
        interpretation='Independent-locus likelihood controls, not individual HMM accuracy, an empirical false-positive probability or a calibrated ancestry threshold. Population means and individual holdouts are different target types and are summarized separately. Each positive target is removed from its Ashkenazi reference counts; all Ignore_* families remain excluded. All three candidates share loci within a target. No percentages are capped, selected to match a private RAW, or reassigned.')


if __name__=='__main__':
    print(json.dumps(evaluate(Panel(ROOT/'referencias'),sys.argv[1]),ensure_ascii=False,indent=2))
