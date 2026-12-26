"""Exploratory, conditional similarity ranking; never an admixture percentage.

Scores compare genotype likelihoods on identical fitted loci. The HMM
context at each locus excludes its own emission; ancestry weights and all
other source frequencies are fixed. Only the named source is substituted.
"""
import hashlib
import numpy as np

from amazon_frequencies import DEFAULT_AMAZON_FREQUENCIES, EFFECTIVE_ALLELE_WEIGHT
from cone_sul import CONE_SUL_IBERIAN_LABEL
from perfis import (PORTUGAL, REGIONAL_TRIAL, TRIALS, SAME_GROUP,
                    REGIONAL_MAINLAND, EAST_SEPHARDIC, MAGHREB_JEWISH)
import turquia_caucaso as tc
import caribe as cb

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

def iberian_display_name(entry):
    # Preserve original cohort IDs in the audit trail and saved models.
    key=entry['id']
    if key in ('IberiaV66_Galicia','IberiaV66_Castilla_y_Leon','IberiaV66_Extremadura'):
        return dict(SPAIN_REGIONS)['Spanish_'+key.removeprefix('IberiaV66_')+'.HO']+' — adicionais'
    if key in cb.CANARIES:
        return 'Canárias — '+key.removeprefix('Canary2018_').replace('_',' ')
    if key in ('Italian_Calabria.HO','Italian_Emilia.HO','Italian_Piedmont.HO','Italian_Campania.HO','Italian_Lombardy.HO','Sicilian.HO'):
        return {'Italian_Calabria.HO':'Calábria','Italian_Emilia.HO':'Emília','Italian_Piedmont.HO':'Piemonte',
                'Italian_Campania.HO':'Campânia','Italian_Lombardy.HO':'Lombardia','Sicilian.HO':'Sicília'}[key]
    if key=='IberiaV66_Spanish':
        return 'Espanha — adicionais'
    if key.startswith('Spanish_') or key=='Basque_Spanish.HO':
        return LABELS.get(key,dict(SPAIN_REGIONS).get(key,entry['label'].removeprefix('Spanish ')))
    return entry['label']


AMAZON_GROUPS = (
    ('Macro-Jê · Kayapó/Xikrin', ('KAY',)),
    ('Tupi-Guarani', ('AKW','ARW','WPI','ZOE')),
    ('Karib · Arara', ('ARA',)),
)
PIAPOCO = ['Piapoco.HO','Piapoco_Additional.DG']


def brazil_native(source):
    return (source['section']=='Indígena americano'
            and set(source['populations'])=={'Surui.HO','Karitiana.HO'}
            and source['label'] in ('Indígenas Americanos','Indígena americano'))


def amazon_index(panel, ids, g, P, context, j):
    """Compare only like-for-like published frequencies on jointly observed SNPs."""
    records, frequencies = [], []
    for label,codes in AMAZON_GROUPS:
        pops=['Amazon2020_'+code for code in codes]
        # Equal cohort weights, no inferred per-locus allele counts. A missing
        # value in any cohort removes that SNP for all three candidates.
        mean=np.mean([panel.published_frequencies[p][ids] for p in pops],axis=0)
        frequencies.append((mean*EFFECTIVE_ALLELE_WEIGHT+.5)/(EFFECTIVE_ALLELE_WEIGHT+1))
        records.append(dict(label=label,populations=pops,tier='neutral',
            participants=sum(panel.published_catalog[p]['n'] for p in pops),
            covered_snps=int(np.isfinite(mean).sum())))
    mask=np.isfinite(frequencies).all(axis=0)
    scores,keep,mass=score_candidates(P,g,context,j,frequencies,mask)
    info=dict(status='insufficient_support',basis='amazon_published_frequencies',
              common_snps=int(keep.sum()),effective_snps=mass,
              common_loci_sha256=hashlib.sha256(ids[keep].astype('<i8').tobytes()).hexdigest(),
              candidates=records)
    if scores:
        rank_candidates(info,records,scores)
    return info


def rank_candidates(info, eligible, scores):
    for record,score,tier in zip(eligible,scores,relative_tiers(scores)):
        record.update(log_likelihood_per_effective_snp=score,tier=tier)
    info['status']='ranked' if any(r['tier']!='neutral' for r in eligible) else 'tied'
    info['candidates'].sort(key=lambda r:-r.get('log_likelihood_per_effective_snp',-float('inf')))


REGIONAL_CANDIDATES = (
    ('Norte de Portugal', (REGIONAL_MAINLAND[0], 'IberiaV66_Galicia')),
    ('Centro de Portugal', (REGIONAL_MAINLAND[1], 'IberiaV66_Extremadura')),
    ('Sul de Portugal', (REGIONAL_MAINLAND[2],)),
    ('Madeira', ('IBS_CanaryIslands.HO', *cb.CANARIES)),
    ('Baleares', ('Spanish_Baleares.HO',)),
    ('Menorca', ('Spanish_Menorca.HO',)),
    ('Sefardita ibérico', EAST_SEPHARDIC),
    ('Sefardita do Norte da África', MAGHREB_JEWISH),
)


def regional_comparison(s):
    """Match the actual selected cohorts, independent of user-edited labels."""
    selected = set(s['populations'])
    groups = []
    for name, ids in REGIONAL_CANDIDATES:
        members = [p for p in ids if p in selected]
        if members:
            groups.append((name,members))
    return groups or None


def candidate_groups(panel, sources, j):
    s = sources[j]
    profile = getattr(panel, 'reference_options', {}).get('profile')
    if profile == REGIONAL_TRIAL:
        comparison = regional_comparison(s)
        if comparison:
            return comparison
        if s['label']==IBERIAN:
            # Never silently reintroduce all Spanish regions after editing.
            return [(LABELS.get(k, panel.catalog_by_id[k]['label']), [k]) for k in s['populations']]
    def root(x):
        while panel.catalog_by_id[x].get('subset_of'):
            x=panel.catalog_by_id[x]['subset_of']
        return x
    occupied={root(x) for k,other in enumerate(sources) if k!=j for x in other['populations']}
    if s['label']==cb.NORTH_AFRICA and set(s['populations'])=={cb.DOM_MOROCCO,cb.DOM_ALGERIA}:
        return [('Marrocos',['ConeSul_Moroccan4']),('Argélia',['Algerian_Controlled3.HO'])]
    if s['label'] in (IBERIAN,CONE_SUL_IBERIAN_LABEL,cb.DOM_MAINLAND):
        if s['populations'] == [PORTUGAL]:
            return [('Portugal', [PORTUGAL])]
        groups = [(label,[p]) for p,label in SPAIN_REGIONS
                  if p in panel.index and root(p) not in occupied]
        if PORTUGAL in s['populations'] and root(PORTUGAL) not in occupied:
            groups.append(('Portugal', [PORTUGAL]))
        return groups
    if brazil_native(s):
        groups=[('Tupi · Suruí',['Surui.HO']),('Tupi · Karitiana',['Karitiana.HO'])]
        if all(p in panel.index and root(p) not in occupied for p in PIAPOCO):
            groups.append(('Piapoco · Colômbia',PIAPOCO.copy()))
        return groups
    from perfis import ITALY
    if s['label']==ITALIAN and set(s['populations'])==set(ITALY):
        return list(zip(('Piemonte','Lombardia','Emília','Campânia','Calábria','Sicília'),[[k] for k in ITALY]))
    if s['label'] == ITALIAN and 'ConeSul_ItalianCampania3' not in s['populations']:
        regions=[(p,label) for p,label in ITALY_REGIONS if p in panel.index and root(p) not in occupied]
        if regions:
            return [(label,[p]) for p,label in regions]
    groups=[]
    regional=s['label'] in tc.POOLS and set(s['populations'])<=set(tc.POOLS[s['label']])
    for p in s['populations']:
        label=LABELS.get(p,panel.catalog_by_id[p]['label'])
        if s['label']==cb.NORTH_AFRICA:
            label={'Moroccan.HO':'Marrocos','ConeSul_Moroccan4':'Marrocos',
                   'Algerian_Controlled3.HO':'Argélia'}.get(p,label)
        if regional:
            label=tc.LOCALITIES.get(p,label)
        if p in cb.CANARIES:
            label=label.replace('Canárias 2018','Canárias')
        if p.startswith('Semo2019_'):
            label=p.removeprefix('Semo2019_')
        if p.startswith('Jew_Ashkenazi') or p.startswith('Ashkenazi_'):
            label='Judeu Ashkenazi'
        # Labels are disambiguated; a population name is not inferred from
        # another country or substituted for an unavailable cohort.
        if profile in TRIALS:
            group = SAME_GROUP.get(p, p)
            previous = next((members for _, members in groups
                             if SAME_GROUP.get(members[0], members[0]) == group), None)
            if previous is not None:
                previous.append(p)
                continue
            if group != p:
                label = LABELS.get(group, panel.catalog_by_id[group]['label'])
        if label=='Mende' and any(name=='Mende' for name,_ in groups):
            next(pops for name,pops in groups if name=='Mende').append(p)
        else:
            groups.append((label,[p]))
    return groups

def score_candidates(P, g, context, j, frequencies, mask, matched_counts=None, contributions=None):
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
    if matched_counts is not None:
        counts=[(a[keep],n[keep]) for a,n in matched_counts]
        return tc.matched_log_scores(P,g[keep],state,mass,j,counts,contributions),keep,total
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
        amazon=None
        if brazil_native(s) and set(s.get('frequency_supplements',[]))==set(DEFAULT_AMAZON_FREQUENCIES):
            amazon=amazon_index(panel,ids,g,P,context,j)
            if amazon['status']!='insufficient_support':
                result[s['label']]=amazon
                continue
        groups=candidate_groups(panel,sources,j)
        records=[]; eligible=[]; af=[]; masks=[]
        maghreb=s['label']==cb.NORTH_AFRICA
        held_out=maghreb and set(s['populations'])=={cb.DOM_MOROCCO,cb.DOM_ALGERIA}
        dominican_islands=cb.is_dominican(sources) and set(s['populations']) in (
            set(cb.INSULAR_SUBSETS),{*cb.DOM_BALEARIC,*cb.CRI_CANARIES},{*cb.CANARIES,'Spanish_Baleares.HO','Spanish_Menorca.HO'})
        canary_pool=set(cb.CANARIES).issubset(s['populations'])
        regional = (getattr(panel, 'reference_options', {}).get('profile') == REGIONAL_TRIAL
                    and regional_comparison(s) is not None)
        portuguese = s['label'] == IBERIAN and PORTUGAL in s['populations'] and len(groups)>1 and not regional
        match_depth=regional or portuguese or cb.is_native(s) or maghreb or dominican_islands or canary_pool or (
            s['label'] in tc.POOLS and set(s['populations'])<=set(tc.POOLS[s['label']]))
        counts=[]
        for label,pops in groups:
            cols=[panel.index[p] for p in pops]
            n=sum(panel.catalog_by_id[p]['n'] for p in pops)
            called=panel.z['called'][np.ix_(ids,cols)].sum(axis=1,dtype=float)
            weight=np.array([panel.catalog_by_id[p].get('ploidy',2)/2 for p in pops])
            count=panel.z['ac'][np.ix_(ids,cols)].astype(float).dot(weight)
            effective_called=panel.z['called'][np.ix_(ids,cols)].astype(float).dot(weight)
            if held_out:
                # Compare unused members of each parent pool, excluding the fitted singleton.
                excluded=cb.DOM_MOROCCO if pops==['ConeSul_Moroccan4'] else cb.DOM_ALGERIA
                col=panel.index[excluded]
                n-=1
                called-=panel.z['called'][ids,col]
                effective_called-=panel.z['called'][ids,col]
                count-=panel.z['ac'][ids,col]
            covered=called/n>=coverage
            record=dict(label=label,populations=pops,n=n,tier='neutral',
                covered_snps=int(covered.sum()))
            if held_out:
                record['excluded_from_comparison']=[excluded]
            records.append(record)
            # Only the explicitly selected Canary island cohorts can participate
            # with one observed person. Equal-depth comparisons and SNP QC still apply.
            singleton=(dominican_islands and n==1 and len(pops)==1 and pops[0] in cb.CRI_CANARIES)
            if singleton:
                record['singleton_island']=True
            if n<MIN_REFERENCE_N and not singleton:
                record['reason']='small_reference'
            elif covered.sum()<MIN_COMMON_SNPS:
                record['reason']='insufficient_coverage'
            else:
                eligible.append(record);masks.append(covered);af.append((count+.5)/(2*effective_called+1))
                if match_depth:
                    counts.append((count.astype(int),(2*effective_called).astype(int)))
        info=dict(status='single_reference' if len(records)==1 else 'insufficient_support',
                  candidates=records)
        if regional:
            info['experimental_proxies'] = True
        # Sparse chip overlap must not erase a supported Spanish comparison.
        pt_index = next((i for i, r in enumerate(eligible) if r['populations'] == [PORTUGAL]), None)
        if portuguese and pt_index is not None:
            common = np.logical_and.reduce(masks)
            mass = context[:,j,:].sum(1) + context[:,:,j].sum(1) - context[:,j,j]
            common &= mass > 1e-12
            if common.sum() < MIN_COMMON_SNPS or mass[common].sum() < MIN_EFFECTIVE_SNPS:
                eligible.pop(pt_index)['reason'] = 'insufficient_common_support'
                masks.pop(pt_index)
                af.pop(pt_index)
                counts.pop(pt_index)
                pt_index = None
        if portuguese:
            match_depth = pt_index is not None
        if any(c.get('singleton_island') for c in records):
            info['singleton_islands']=True
        if len(records)>1 and len(eligible)>1:
            contributions=[]
            common=np.logical_and.reduce(masks)
            scores,keep,mass=score_candidates(P,g,context,j,af,common,counts if match_depth else None,contributions)
            if match_depth and scores:
                tc.record_stability(eligible,contributions,panel.z["chr"][ids[keep]])
                depth=np.minimum.reduce([n[keep] for _,n in counts])
                info.update(basis='matched_allele_depth_expected_log_likelihood',
                            min_alleles_per_locus=int(depth.min()),max_alleles_per_locus=int(depth.max()))
            info.update(common_snps=int(keep.sum()),effective_snps=mass,
                common_loci_sha256=hashlib.sha256(ids[keep].astype('<i8').tobytes()).hexdigest())
            if scores:
                rank_candidates(info,eligible,scores)
        if brazil_native(s):
            info['basis']='genotypes'
            if amazon is not None:
                info['amazon_support']={k:amazon[k] for k in ('status','common_snps','effective_snps')}
        if s.get('frequency_supplements'):
            info['unranked_frequency_supplements']=list(s['frequency_supplements'])
        result[s['label']]=info
    return dict(method='conditional_predictive_log_likelihood; focal emission omitted from HMM state context; fixed fitted weights; common SNPs within source',
                min_common_snps=MIN_COMMON_SNPS,min_effective_snps=MIN_EFFECTIVE_SNPS,
                min_reference_n=MIN_REFERENCE_N,sources=result)

def similarity_title(row, result=None):
    info=(result or {}).get('similarity',{}).get('sources',{}).get(row['source'],{})
    if info.get('experimental_proxies'):
        return 'Índice de semelhança experimental'
    if row['source'] == IBERIAN and row.get('populations') == [PORTUGAL]:
        return 'Referência peninsular única'
    return TITLE


def similarity_items(result, row):
    info=result.get('similarity',{}).get('sources',{}).get(row['source'])
    if not info:
        return []
    control=result.get('qc',{}).get('sephardic_control',{})
    if control.get('source')==row['source'] and control.get('status')!='favored':
        return [(cb.WEAK if control['status']=='weak' else cb.INCONCLUSIVE,'neutral')]
    if cb.is_dominican(result.get('config',{}).get('sources',[])) and (
            row['source'] in (cb.DOM_NATIVE,cb.JEWISH_LABEL)):
        return []
    if info['status']=='insufficient_support':
        return [(NO_SUPPORT,'neutral')]
    candidates = info['candidates']
    if info.get('experimental_proxies') and info['status']!='single_reference':
        candidates = [c for c in candidates if 'log_likelihood_per_effective_snp' in c]
    return [(c['label']+(' · n=1' if c.get('singleton_island') else ''),c['tier'])
            for c in candidates[:MAX_DISPLAY_POPULATIONS]]
