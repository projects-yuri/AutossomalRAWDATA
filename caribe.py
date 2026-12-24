"""Caribbean regional presets share the Iberian and African Southern Cone pools."""
from cone_sul import colonial_sources, MODERN_IMMIGRANT_POOLS

REGION = 'Caríbe'
COLONIAL = REGION + ' — Modelo Colonial Padrão'
MODERN = REGION + ' — Modelo Moderno (Imigrantes Controlados)'
DOMINICAN = 'Dominicano'
GENERAL_PRESETS = (COLONIAL, MODERN)
CRIOLLO = 'Dominicano - Descendente de Ibéricos Recentes (Criollo)'
PRESETS = (*GENERAL_PRESETS, DOMINICAN, CRIOLLO)
DOM_NATIVE = 'Indígenas dominicanos pré-colombianos'
DOM_ISLAND = 'Caribe_Dominicana'
DOM_MAINLAND = 'Ibérico Peninsular'
CANARY_COVERAGE = 'As referências das Canárias contribuíram em {v0} dos {v1} SNPs usados.'
DOM_MOROCCO = 'Dominicano_Marrocos1'
DOM_ALGERIA = 'Dominicano_Argelia1'
DOM_JEWISH = 'Dominicano_Diaspora1'
DOM_REFS = (DOM_MOROCCO, DOM_ALGERIA, DOM_JEWISH)
CANARIES = tuple('Canary2018_'+name for name in (
    'El_Hierro','Fuerteventura','Gran_Canaria','La_Gomera','La_Palma','Lanzarote','Tenerife'))
DOM_BALEARIC = ('Dom_Baleares2','Dom_Menorca2')
DOM_CANARIES = tuple('Dom_'+parent.removeprefix('Canary2018_') for parent in CANARIES)
INSULAR_SUBSETS = {
    DOM_BALEARIC[0]: ('Spanish_Baleares.HO',2),
    DOM_BALEARIC[1]: ('Spanish_Menorca.HO',2),
    **{child:(parent,n) for child,parent,n in zip(DOM_CANARIES,CANARIES,(1,1,2,2,1,2,2))},
}
CRI_CANARIES = tuple(k if INSULAR_SUBSETS[k][1]==1 else k.replace('Dom_', 'Cri_') for k in DOM_CANARIES)
CRI_AFRICA = {'ConeSul_Yoruba5':'Cri_Yoruba2', 'ConeSul_Esan3':'Cri_Esan2',
              'ConeSul_Mandenka3':'Cri_Mandenka2', 'ConeSul_BantuKenya3':'Cri_Kenya2'}
CRI_REFS = [*CRI_AFRICA.values(),*(k for k in CRI_CANARIES if k not in DOM_CANARIES)]
CRI_NOTE = ('O Criollo amplia a referência peninsular com Cantábria e Castela e Leão. Usa sete referências '
            'canárias, uma por ilha, e quatro de Baleares e Menorca. Mantém cinco referências indígenas '
            'dominicanas, uma sefardita e 21 subsaarianas. O modelo não determina a geração dos antepassados.')
DOM_NOTE = ('A fonte indígena reúne cinco pessoas da atual República Dominicana, anteriores a 1492. '
            'O grupo insular tem 15 referências, com duas de Baleares, duas de Menorca e 11 das sete ilhas canárias '
            'nos SNPs com cobertura suficiente. O Norte da África reúne uma referência marroquina '
            'e uma argelina. A diáspora judaica usa uma referência. Esses grupos pequenos têm maior incerteza.')
DOM_INDEX = ('O índice de Marrocos e Argélia usa amostras adicionais apenas para a comparação. '
             'O cálculo dos percentuais mantém uma pessoa de cada país. A classificação exige suporte suficiente.')
ISLAND_NOTE = ('Nas Canárias, n=1 indica uma única pessoa. A posição dessa ilha no índice é exploratória '
               'e pode mudar com a referência escolhida.')
DOM_STRICT = 'O modo conservador usa apenas transversões nas cinco referências indígenas dominicanas.'
DOM_EXPANDED = ('O modo ampliado mantém as transversões e só admite transições medidas nas cinco '
                'referências indígenas dominicanas. As estimativas com referências antigas são exploratórias.')
NATIVE = 'Indígenas do Caribe'
ISLANDS = {
    'Caribe_Cuba': 'Cuba · pré-cerâmico',
    'Caribe_Dominicana': 'República Dominicana',
    'Caribe_PuertoRico': 'Porto Rico',
    'Caribe_Bahamas': 'Bahamas',
    'Caribe_SaintLucia': 'Santa Lúcia',
    'Caribe_Curacao': 'Curaçao',
}
NORTH_AFRICA = 'Norte da África'
SEPHARDIC = 'Caribe_TurkishJew2'
JEWISH_LABEL = 'Judeus Sefarditas'
LEGACY_JEWISH_SECTION = 'Diáspora judaica'
JEWISH_SECTION = 'Ásia Ocidental e Norte da África'
SEPHARDIC_PROXY = 'Judeus da Turquia · aproximação sefardita'
NOTE = ('O índice compara seis grupos indígenas pré-coloniais. A amostra de Cuba é pré-cerâmica. '
        'Os locais de coleta não identificam povos ou nacionalidades. Duas referências judaicas da Turquia '
        'representam uma aproximação sefardita. O Norte da África reúne quatro referências marroquinas, '
        'três mozabitas e três argelinas em uma fonte separada. Sem Ashkenazi. '
        'Essa seleção pode redistribuir afinidades entre as fontes e não limita os percentuais.')
MODERN_NOTE = ('O modelo moderno acrescenta referências controladas da Itália, da Alemanha e de povos eslavos. '
               'A cobertura alemã reduz a quantidade de SNPs disponíveis.')
WARNING = ('Referências indígenas pré-coloniais do Caribe, com uma chamada por pessoa e marcador. '
           'A análise usa apenas transversões. A cobertura e o número de referências variam entre as ilhas.')
OTHER_ANCIENT = 'A análise com referências antigas usa apenas transversões.'
INDEX_NOTE = ('A semelhança compara as referências de cada fonte nos mesmos SNPs. '
              'O índice indígena iguala a quantidade de alelos por marcador. A ordem pode variar com a cobertura.')
STABILITY_NOTE = 'A coluna “Em primeiro” conta quantas vezes a referência liderou ao retirar um cromossomo de cada vez, com os pesos do modelo fixos.'


def sources(source, modern=False):
    # Preserve the independent, controlled Maghreb pool, never the Jewish pool.
    shared = [s for s in colonial_sources(source)
              if s['section'] in ('Europeu', 'Subsaariano') or s['label']==NORTH_AFRICA]
    if modern:
        immigrants = [source(label, MODERN_IMMIGRANT_POOLS[label], 'Europeu') for label in (
            'Península Itálica & Mediterrâneo', 'Alemanha & Europa Central', 'Povos Eslavos & Polacos')]
        shared[2:2] = immigrants
    return shared + [
        source(NATIVE, ISLANDS, 'Indígena americano'),
        source(JEWISH_LABEL, [SEPHARDIC], JEWISH_SECTION),
    ]


def dominican_sources(source):
    base = sources(source)
    mainland, insular = base[:2]
    mainland['label'] = DOM_MAINLAND
    insular = source(insular['label'], INSULAR_SUBSETS, 'Europeu', optional_populations=DOM_CANARIES)
    africa = [s for s in base if s['section']=='Subsaariano'
              and not set(s['populations']).intersection(('ConeSul_Mbuti3','ConeSul_Juhoan2'))]
    return [mainland, insular, *africa,
            source(NORTH_AFRICA, [DOM_MOROCCO, DOM_ALGERIA], 'Ásia Ocidental e Norte da África'),
            source(DOM_NATIVE, [DOM_ISLAND], 'Indígena americano'),
            source(JEWISH_LABEL, [DOM_JEWISH], JEWISH_SECTION)]


def criollo_sources(source):
    recipe=dominican_sources(source)
    recipe[0]['populations'].extend(['Spanish_Cantabria.HO','Spanish_Castilla_y_Leon.HO'])
    recipe[1]=source(recipe[1]['label'],[*DOM_BALEARIC,*CRI_CANARIES],'Europeu',optional_populations=CRI_CANARIES)
    for group in recipe:
        group['populations']=[CRI_AFRICA.get(p,p) for p in group['populations']]
    return recipe


def model_note(recipe):
    if any(k in CRI_REFS for s in recipe for k in s['populations']):
        return CRI_NOTE
    return DOM_NOTE if is_dominican(recipe) else NOTE


def is_dominican(recipe):
    return any(s['populations']==[DOM_ISLAND] and s['label']==DOM_NATIVE for s in recipe)


def marker_note(recipe, mode):
    if is_dominican(recipe):
        return DOM_EXPANDED if mode==EXPANDED else DOM_STRICT
    return EXPANDED_NOTE if mode==EXPANDED else WARNING


def is_caribbean(recipe):
    return any(p in ISLANDS or p in (SEPHARDIC, DOM_JEWISH) for s in recipe for p in s['populations'])


def is_native(s):
    return bool(s['populations']) and set(s['populations']) <= ISLANDS.keys()

WEAK = 'Sinal sefardita incerto'
INCONCLUSIVE = 'Comparação sefardita inconclusiva'
WEAK_NOTE = ('Nos mesmos SNPs, o critério BIC não favoreceu acrescentar a referência sefardita. '
             'O percentual foi mantido para auditoria e pode refletir sobreposição entre as referências.')
CONTROL_NOTE = ('O controle sefardita compara dois ajustes nos mesmos SNPs. Um ΔBIC positivo favorece manter '
                'a fonte adicional. Essa comparação exploratória não confirma origem familiar.')
CONTROL_FAIL = 'Não foi possível concluir o controle sefardita. Interprete o percentual com cautela.'


EXPANDED = 'expanded'
STRICT = 'transversions'
MODES = {EXPANDED:'Ampliado · experimental', STRICT:'Conservador · só transversões'}
MODE_LABEL = 'Marcadores do Caribe'
MODE_ERROR = 'Seleção de marcadores incompatível com o modelo.'
EXPANDED_NOTE = ('O modo ampliado mantém as transversões e admite transições com pelo menos 90% de cobertura '
                 'nas referências indígenas do Caribe. Transições são mais sensíveis a danos no DNA antigo. '
                 'Interprete diferenças pequenas com cautela.')
SNP_COUNTS = '{v0} transversões + {v1} transições'
MIN_TRANSITION_COVERAGE = .90


def can_expand(recipe):
    # Never relax the filter except for a full Caribbean or Dominican indigenous pool.
    island_rows=[s for s in recipe if set(s['populations']).intersection(ISLANDS)]
    return (len(island_rows)==1 and (set(island_rows[0]['populations'])==ISLANDS.keys()
            or is_dominican(recipe))
            and not island_rows[0].get('optional_populations')
            and not any(p.startswith('ConeSul_') and p.endswith('_Precolonial')
                        for s in recipe for p in s['populations']))


def resolve_mode(recipe, mode):
    eligible=can_expand(recipe)
    if mode is None:
        return EXPANDED if eligible else STRICT
    if mode not in (STRICT,EXPANDED) or (mode==EXPANDED and not eligible):
        raise ValueError(MODE_ERROR)
    return mode


def transition_filter(panel, ids, recipe, coverage):
    import numpy as np
    j=next(i for i,s in enumerate(recipe) if is_native(s))
    a,b=panel.z['a1'][ids],panel.z['a2'][ids]
    is_transition=np.isin(np.char.add(a,b),('AG','GA','CT','TC'))
    return is_transition & (coverage[ids,j]>=MIN_TRANSITION_COVERAGE)


def thin_with_priority(chromosomes, cm, tv, spacing):
    """Retain every spaced transversion, then fill gaps with transitions.

    Inputs are in physical order. Both neighboring retained transversions
    constrain any extra site, including at a chromosome boundary.
    """
    import numpy as np
    anchors=np.zeros(len(tv),dtype=bool)
    prev=None
    for i in np.flatnonzero(tv):
        if prev is None or chromosomes[i]!=chromosomes[prev] or cm[i]-cm[prev]>=spacing:
            anchors[i]=True
            prev=i
    right=np.full(len(tv),np.inf)
    limit=np.inf
    for i in range(len(tv)-1,-1,-1):
        if i+1==len(tv) or chromosomes[i]!=chromosomes[i+1]:
            limit=np.inf
        if anchors[i]:
            limit=cm[i]
        right[i]=limit
    keep=anchors.copy()
    left=-np.inf
    for i in range(len(tv)):
        if not i or chromosomes[i]!=chromosomes[i-1]:
            left=-np.inf
        if not tv[i] and cm[i]-left>=spacing and right[i]-cm[i]>=spacing:
            keep[i]=True
        if keep[i]:
            left=cm[i]
    return np.flatnonzero(keep)


def compare_sephardic(sources, E, retention, weights, forward):
    """Refit minus one mixture component, preserving emissions and loci.

    BIC(reduced) - BIC(full) uses one extra free mixture weight and the
    number of retained sites. Diagnostic only. Never edit the primary fit.
    """
    import numpy as np
    from scipy.optimize import minimize
    j = next((i for i,s in enumerate(sources) if s['populations'] in ([SEPHARDIC],[DOM_JEWISH])), None)
    if j is None or len(sources)<3:
        return None
    n=len(E)
    reduced=np.ascontiguousarray(np.delete(np.delete(E,j,axis=1),j,axis=2))
    w=np.delete(weights,j)
    k=len(w)
    obj=lambda v:-forward(reduced,retention,np.ascontiguousarray(v))/n
    attempts=[]
    for start in (w/w.sum(),np.ones(k)/k):
        fit=minimize(obj,start,method='SLSQP',bounds=[(1e-8,1)]*k,
                     constraints={'type':'eq','fun':lambda v:v.sum()-1,'jac':lambda v:np.ones(k)},
                     options={'maxiter':200,'ftol':1e-10})
        if fit.success and np.isfinite(fit.fun) and abs(fit.x.sum()-1)<1e-6 and (fit.x>=0).all():
            attempts.append(float(-n*fit.fun))
    full=float(forward(E,retention,weights))
    report=dict(source=sources[j]['label'], n_snps=n, log_likelihood_full=full,
                status='inconclusive', converged_starts=len(attempts))
    if attempts:
        null=max(attempts)
        delta=float(2*(full-null)-np.log(n))
        report.update(log_likelihood_reduced=null,delta_bic_reduced_minus_full=delta)
        if len(attempts)==2 and full>=null-1e-3:
            report['status']='favored' if delta>0 else 'weak'
    return report
