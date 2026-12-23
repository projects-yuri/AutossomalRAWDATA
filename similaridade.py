"""Exploratory, conditional similarity ranking; never an admixture percentage.

Scores compare genotype likelihoods on identical fitted loci. The HMM
context at each locus excludes its own emission; ancestry weights and all
other source frequencies are fixed. Only the named source is substituted.
"""
import hashlib
import numpy as np

MIN_COMMON_SNPS = 200
MIN_EFFECTIVE_SNPS = 50.0
MIN_REFERENCE_N = 2
MAX_DISPLAY_POPULATIONS = 3
TITLE = 'Índice de semelhança'
LEGEND = 'Azul: maior · Amarelo: intermediária · Vermelho: menor · Cinza: sem classificação'
NOTE = 'Semelhança relativa às referências comparadas; não é percentual de ancestralidade.'
NO_SUPPORT = 'Dados insuficientes para comparar'
IBERIAN = 'Península Ibérica'
ITALIAN = 'Península Itálica & Mediterrâneo'
from cone_sul import CONE_SUL_IBERIAN_LABEL
# Diagnostic-only observed regional cohorts. Country-level Spanish remains
# in the ancestry fit; it is never a region in the similarity ranking.
SPAIN_REGIONS = [
    ('Spanish_Andalucia.HO','Andaluzia'),
    ('Spanish_Aragon.HO','Aragão'),
    ('Basque_Spanish.HO','País Basco'),
    ('Spanish_Galicia.HO','Galícia'),
    ('Spanish_Extremadura.HO','Extremadura'),
    ('Spanish_Castilla_y_Leon.HO','Castela e Leão'),
    ('Spanish_Castilla_la_Mancha.HO','Castela-La Mancha'),
    ('Spanish_Catalonia.HO','Catalunha'),
    ('Spanish_Valencia.HO','Valência'),
    ('Spanish_Murcia.HO','Múrcia'),
    ('Spanish_Cantabria.HO','Cantábria'),
]
ITALY_REGIONS = [
    ('Italian_North.HO', 'Norte da Itália'),
    ('Italian_Campania.HO', 'Campânia'),
    ('Italian_Calabria.HO', 'Calábria'),
    ('Sicilian.HO', 'Sicília'),
]
LABELS = {
    'ESN.HO': 'Esan',
    'Mende.HO': 'Mende',
    'Mende.DG': 'Mende',
    'Igbo.DG': 'Igbo',
    'IberiaV66_Spanish': 'Espanha',
    'Spanish_Andalucia.HO': 'Andaluzia',
    'Spanish_Galicia.HO': 'Galícia',
    'IBS_CanaryIslands.HO': 'Canárias',
    'Spanish_Baleares.HO': 'Baleares',
    'Spanish_Menorca.HO': 'Menorca',
    'ConeSul_ItalianCampania3': 'Campânia',
    'Italian_Lombardy.HO': 'Lombardia',
    'Czech_Restricted2.HO': 'Tchecos',
    'ConeSul_FrenchBrittany6': 'Bretanha francesa',
    'LWK.HO': 'Luhya (LWK)',
    'Ju_hoan_North.HO': "Juǀ’hoan North",
    'Mandenka_Controlled8.HO': 'Mandenka',
    'Turkish_Jew.HO': 'Judeus da Turquia',
    'Sephardic_Bulgaria_GSE21478': 'Sefarditas da Bulgária',
    'Moroccan_Jew.HO': 'Judeus marroquinos',
    'Jew_Moroccan.HO': 'Judeus marroquinos (adicionais)',
    'German_GSE73996': 'Alemães',
    'German_Controlled4_GSE73996': 'Alemães',
    'Czech.HO': 'Tchecos',
    'Polish.DG': 'Poloneses',
    'Ukrainian.HO': 'Ucranianos',
    'Ukrainian_North.HO': 'Ucranianos do Norte',
    'Ukrainian_Lviv.HO': 'Ucranianos de Lviv',
    'Belarusian.HO': 'Bielorrussos',
    'Moroccan.HO': 'Marroquinos',
    'French_Brittany.HO': 'Bretanha francesa',
    'Jew_Ashkenazi.HO': 'Judeu Ashkenazi',
}

def candidate_groups(panel, sources, j):
    s = sources[j]
    if s['label']==CONE_SUL_IBERIAN_LABEL:
        def root(x):
            while panel.catalog_by_id[x].get('subset_of'):
                x=panel.catalog_by_id[x]['subset_of']
            return x
        occupied={root(x) for k,other in enumerate(sources) if k!=j for x in other['populations']}
        return [(label,[p]) for p,label in SPAIN_REGIONS
                if p in panel.index and root(p) not in occupied]
    if s['label'] == ITALIAN and 'ConeSul_ItalianCampania3' not in s['populations']:
        # Diagnostic-only reference candidates, not new admixture sources.
        # Do not reuse an independently selected regional source/its subset.
        def root(x):
            while panel.catalog_by_id[x].get('subset_of'):
                x=panel.catalog_by_id[x]['subset_of']
            return x
        occupied={root(x) for k,other in enumerate(sources) if k!=j for x in other['populations']}
        regions=[(p,label) for p,label in ITALY_REGIONS if p in panel.index and root(p) not in occupied]
        if regions:
            return [(label,[p]) for p,label in regions]
    groups=[]
    for p in s['populations']:
        label=LABELS.get(p,panel.catalog_by_id[p]['label'])
        if p.startswith('Semo2019_'):
            label=p.removeprefix('Semo2019_')
        if p.startswith('Jew_Ashkenazi') or p.startswith('Ashkenazi_'):
            label='Judeu Ashkenazi'
        # Labels are disambiguated; a population name is not inferred from
        # another country or substituted for an unavailable cohort.
        if label=='Mende' and any(name=='Mende' for name,_ in groups):
            next(pops for name,pops in groups if name=='Mende').append(p)
        else:
            groups.append((label,[p]))
    return groups

def score_candidates(P, g, context, j, frequencies, mask):
    """Mean conditional predictive log likelihood, identical locus weights."""
    # Ordered diploid state weights, counting the (j,j) state exactly once.
    state=context[:,j,:]+context[:,:,j]
    state[:,j]=context[:,j,j]
    mass=state.sum(axis=1)
    keep=mask & (mass>1e-12)
    state=state[keep]
    mass=mass[keep]
    total=float(mass.sum())
    if int(keep.sum())<MIN_COMMON_SNPS or total<MIN_EFFECTIVE_SNPS:
        return [],keep,total
    state=state/mass[:,None]
    P=P[keep]
    g=g[keep,None]
    scores=[]
    for f in frequencies:
        a=f[keep,None]
        b=P.copy()
        b[:,j]=a[:,0]
        probability=np.where(g==2,a*b,np.where(g==0,(1-a)*(1-b),a*(1-b)+(1-a)*b))
        likelihood=(state*probability).sum(axis=1)
        scores.append(float((mass*np.log(np.maximum(likelihood,1e-300))).sum()/total))
    return scores,keep,total

def relative_tiers(scores):
    # Equal scores receive equal colors. All equal means no ordinal evidence.
    levels=[]
    for x in sorted(scores,reverse=True):
        if not levels or abs(levels[-1]-x)>1e-10:
            levels.append(x)
    if len(levels)<2:
        return ['neutral']*len(scores)
    return ['high' if abs(x-levels[0])<=1e-10 else
            'low' if abs(x-levels[-1])<=1e-10 else 'mid' for x in scores]

def compute_similarity(panel, sources, ids, g, P, context, coverage):
    result={}
    for j,s in enumerate(sources):
        if s['label']==IBERIAN:
            result[s['label']]=dict(status='pending_subregions',
                candidates=[dict(label=IBERIAN,tier='neutral')])
            continue
        groups=candidate_groups(panel,sources,j)
        records=[]; eligible=[]; af=[]; masks=[]
        for label,pops in groups:
            cols=[panel.index[p] for p in pops]
            n=sum(panel.catalog_by_id[p]['n'] for p in pops)
            called=panel.z['called'][np.ix_(ids,cols)].sum(axis=1,dtype=float)
            weight=np.array([panel.catalog_by_id[p].get('ploidy',2)/2 for p in pops])
            count=panel.z['ac'][np.ix_(ids,cols)].astype(float).dot(weight)
            effective_called=panel.z['called'][np.ix_(ids,cols)].astype(float).dot(weight)
            covered=called/n>=coverage
            record=dict(label=label,populations=pops,n=n,tier='neutral',
                covered_snps=int(covered.sum()))
            records.append(record)
            if n<MIN_REFERENCE_N:
                record['reason']='small_reference'
            elif covered.sum()<MIN_COMMON_SNPS:
                record['reason']='insufficient_coverage'
            else:
                eligible.append(record);masks.append(covered);af.append((count+.5)/(2*effective_called+1))
        info=dict(status='single_reference' if len(records)==1 else 'insufficient_support',
                  candidates=records)
        if len(records)>1 and len(eligible)>1:
            scores,keep,mass=score_candidates(P,g,context,j,af,np.logical_and.reduce(masks))
            info.update(common_snps=int(keep.sum()),effective_snps=mass,
                common_loci_sha256=hashlib.sha256(ids[keep].astype('<i8').tobytes()).hexdigest())
            if scores:
                for record,score,tier in zip(eligible,scores,relative_tiers(scores)):
                    record.update(log_likelihood_per_effective_snp=score,tier=tier)
                info['status']='ranked' if any(r['tier']!='neutral' for r in eligible) else 'tied'
                info['candidates']=sorted(records,key=lambda r:-r.get('log_likelihood_per_effective_snp',-float('inf')))
        # The published exome averages remain in the HMM pooled source; they
        # are not ranked alongside full genotypes on incomparable SNP sets.
        if s.get('frequency_supplements'):
            info['unranked_frequency_supplements']=list(s['frequency_supplements'])
        result[s['label']]=info
    return dict(method='conditional_predictive_log_likelihood; focal emission omitted from HMM state context; fixed fitted weights; common SNPs within source',
                min_common_snps=MIN_COMMON_SNPS,min_effective_snps=MIN_EFFECTIVE_SNPS,
                min_reference_n=MIN_REFERENCE_N,sources=result)

def similarity_items(result, row):
    info=result.get('similarity',{}).get('sources',{}).get(row['source'])
    if not info:
        return []
    if info['status']=='insufficient_support':
        return [(NO_SUPPORT,'neutral')]
    return [(c['label'],c['tier']) for c in info['candidates'][:MAX_DISPLAY_POPULATIONS]]
