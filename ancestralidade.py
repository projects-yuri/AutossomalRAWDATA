"""yAdmixture: independent exploratory unphased diploid HMM.

Counts are A1 dosages, not 23andMe or Global25 coordinates. No ethnic labels or
expected proportions enter estimation. The supplied panel is a small HO subset.
"""
from __future__ import annotations
from pathlib import Path
from collections import Counter
import csv, gzip, hashlib, html, io, json, re, zipfile
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from numba import njit
from i18n import translate, html_translation
from haplogrupos import estimate_haplogroups, haplogroup_line
from leitura_linhagens import file_header, is_vcf, declared_builds
from interface import BRAND_PURPLE, REPORT_COLORS, TRACE_COLOR, DARK_REPORT, SIMILARITY_COLORS
from similaridade import compute_similarity, similarity_items, TITLE as SIMILARITY_TITLE
from north_africa import load_north_africa, NORTH_AFRICAN_POPULATIONS, CONTROLLED_NORTH_AFRICAN
from cone_sul import (CONE_SUL_IBERIAN_LABEL, CONE_SUL_INSULAR_LABEL, INSULAR_POPULATIONS, CONE_SUL_COLONIAL, CONE_SUL_MODERN, CONE_SUL_ANCIENT_WARNING, colonial_sources, modern_sources, load_cone_sul, _load_counts, has_ancient_sources, transversion_mask)
from amazon_frequencies import DEFAULT_AMAZON_FREQUENCIES, load_amazon_frequencies, mix_published_frequencies, EFFECTIVE_ALLELE_WEIGHT

import turquia_caucaso as tc
import caribe as cb

import perfis as pf
from cone_sul import CONE_SUL_NATIVE, CONE_EXPANDED_NOTE, complete_southern_pool, southern_transitions

VERSION = '1.49.0'
MAX_SOURCES = 17
MAX_RAW_BYTES = 64_000_000
SECTIONS = REPORT_COLORS.copy()

def source(label, pops, section, optional_populations=None, frequency_supplements=None):
    result = dict(label=label, populations=list(pops), section=section)
    if optional_populations:
        result['optional_populations'] = list(optional_populations)
    if frequency_supplements:
        result['frequency_supplements'] = list(frequency_supplements)
    return result

def african_sources():
    return [
        source('África ocidental',['Yoruba.HO','ESN.HO','Mandenka.HO','Mende.HO'],'Subsaariano'),
        source('Bantu — Malawi e África austral',['Malawi_Chewa.HO','Malawi_Tumbuka.HO','Malawi_Yao.HO','Malawi_Ngoni.HO','BantuSA.HO','BantuSA_Herero.HO','BantuSA_Ovambo.HO'],'Subsaariano'),
        source('Bantu — África oriental',['BantuKenya.HO','LWK.HO','Luhya.HO'],'Subsaariano'),
        source('Florestas centro-africanas',CENTRAL_HUNTER_POPULATIONS,'Subsaariano'),
    ]


def european_sources(catalog):
    available={p['id'] for p in catalog}
    iberia=sorted(p for p in available if p.startswith('Spanish_') or p=='Basque_Spanish.HO')
    return [source('Península Ibérica',iberia,'Europeu'),
        source('Península Itálica & Mediterrâneo',LATAM_MEDITERRANEAN_POPULATIONS,'Europeu'),
        source('Broadly Northern European — proxy',['Orcadian.HO','French_Brittany.HO','Norwegian.HO'],'Europeu')]


JEWISH_POPULATIONS = ['Turkish_Jew.HO','Libyan_Jew.HO','Georgian_Jew.HO','Iranian_Jew.HO',
                      'Moroccan_Jew.HO','Tunisian_Jew.HO','Iraqi_Jew.HO',
                      'Jew_Libyan.HO','Jew_Moroccan.HO','Jew_Iraqi.DG']


def jewish_source(recent=False, intermediate=False):
    # Only actually Jewish reference populations belong in this pool. Regional
    # heterogeneity still prevents treating it as a validated genealogical test.
    return source(SEPHARDIC_MENA_EUROPE_LABEL,
        SEPHARDIC_INTERMEDIATE_POPULATIONS if intermediate else SEPHARDIC_RECENT_POPULATIONS if recent else SEPHARDIC_MENA_EUROPE_POPULATIONS,
        'Ásia Ocidental e Norte da África',
        optional_populations=['Sephardic_Bulgaria_GSE21478'] if recent or intermediate else None)


def levantine_comparison_source():
    return source('Levante — proxy druso',['Druze.HO'],'Ásia Ocidental e Norte da África')


def ashkenazi_source():
    return source('Judeu Ashkenazi',['Jew_Ashkenazi.HO'],'Europeu')


def demonstration_sources(catalog):
    return [european_sources(catalog)[0],
        source('Subsaariano',sum((s['populations'] for s in african_sources()),[]),'Subsaariano'),
        source('Indígena americano',NATIVE_AMERICAN_POPULATIONS,'Indígena americano',frequency_supplements=DEFAULT_AMAZON_FREQUENCIES)]


LATAM_IBERIAN_ADDITIONS = ['IberiaV66_Spanish','IberiaV66_Galicia',
    'IberiaV66_Castilla_y_Leon','IberiaV66_Extremadura',
    'IberiaV66_Castilla_la_Mancha','IberiaV66_Catalonia','IberiaV66_Murcia','IberiaV66_Valencia']
LATAM_BROAD_POPULATIONS = ['German_GSE73996','Czech.HO']
LATAM_MEDITERRANEAN_POPULATIONS = ['Italian_Lombardy.HO','Italian_Campania.HO']
FRENCH_LABEL = 'França'
FRENCH_POPULATIONS = ['French_Brittany.HO']
LATAM_SLAVIC_POPULATIONS = ['Polish.DG','Ukrainian.HO','Ukrainian_Lviv.HO','Ukrainian_North.HO','Belarusian.HO']
LATAM_EASTERN_BANTU_POPULATIONS = ['BantuKenya.HO','LWK.HO','Luhya.HO']
LATAM_WESTERN_BANTU_POPULATIONS = ['Kongo.DG','Semo2019_Umbundu','Semo2019_Nyaneka','Semo2019_Ganguela']
SEPHARDIC_BALKAN_LABEL = 'Judeu Sefardita — Balcãs'
SEPHARDIC_BALKAN_POPULATIONS = ['Sephardic_Bulgaria_GSE21478']
SEPHARDIC_IBERIA_LABEL = 'Judeu Sefardita — Ibéria'
SEPHARDIC_IBERIA_REASON = 'Não estimado: faltam referências autossômicas sefarditas ibéricas adequadas.'
BRAZIL_NO_RECENT = 'Brasil - Sem Amostras de Imigrantes Recentes'
BRAZIL_RECENT = 'Brasil - Amostra com Imigrantes Recentes'
BRAZIL_CONTROLLED = 'Brasil - Imigrantes Controlados'
BRAZIL_OUTLIERS = 'Amostras imigrantes controladas (Outlier Brasileiros)'
BRAZIL_RESTRICTED = 'Brasil - Imigrantes Supercontrolados (experimental)'
BRAZIL_NATIVE_JEWISH_CONTROLLED = 'Brasil - Sem Imigrantes & Indigena/Judeu Controlado'
RESTRICTED_IMMIGRANT_POPULATIONS = {
    'Alemanha & Europa Central': ['German_Controlled4_GSE73996'],
    'Península Itálica & Mediterrâneo': ['Italian_Lombardy_Fixed2.HO', 'Italian_Campania_Fixed2.HO'],
    'Povos Eslavos & Polacos': ['Polish.DG'],
    'Judeu Ashkenazi': ['Jew_Ashkenazi_Restricted1.HO'],
}
CONTROLLED_GERMAN_POPULATION = 'German_Controlled4_GSE73996'
CONTROLLED_IMMIGRANT_POPULATIONS = {
    'Alemanha & Europa Central': [CONTROLLED_GERMAN_POPULATION, 'Czech.HO'],
    'Península Itálica & Mediterrâneo': ['Italian_Lombardy.HO', 'Italian_Campania.HO'],
    'Povos Eslavos & Polacos': ['Polish.DG', 'Ukrainian_Lviv.HO'],
}
# Modern, geographically documented Brazilian cohorts; do not substitute
# ancient DNA or populations outside Brazil for missing contemporary references.
NATIVE_AMERICAN_POPULATIONS = ['Surui.HO','Karitiana.HO']
CENTRAL_HUNTER_POPULATIONS = ['Mbuti.HO']
SOUTHERN_HUNTER_POPULATIONS = ['Ju_hoan_North.HO']
SENEGAMBIA_LABEL = 'Senegâmbia & Mandingas'
MANDENKA_SUBSET = 'Mandenka_Controlled8.HO'
SENEGAMBIA_POPULATIONS = [MANDENKA_SUBSET]
IMMIGRANT_SOURCE_LABELS = {'Alemanha & Europa Central','Península Itálica & Mediterrâneo','Povos Eslavos & Polacos',FRENCH_LABEL}
REDUCED_IBERIAN_POPULATIONS = ['Spanish_Galicia.HO','IberiaV66_Galicia','Spanish_Andalucia.HO','Spanish_Extremadura.HO','IberiaV66_Extremadura']
SEPHARDIC_MENA_EUROPE_LABEL = 'Judeu Sefardita — MENA & Europa'
SEPHARDIC_MENA_EUROPE_POPULATIONS = ['Turkish_Jew.HO','Libyan_Jew.HO','Jew_Libyan.HO','Moroccan_Jew.HO','Jew_Moroccan.HO','Tunisian_Jew.HO','Sephardic_Bulgaria_GSE21478']
SEPHARDIC_RECENT_POPULATIONS = ['Turkish_Jew.HO','Sephardic_Bulgaria_GSE21478']
SEPHARDIC_INTERMEDIATE_POPULATIONS = SEPHARDIC_RECENT_POPULATIONS + ['Moroccan_Jew.HO','Jew_Moroccan.HO']
NORTH_AFRICAN_EXPANDED_POPULATIONS = ['Moroccan.HO','Mozabite.HO']
IBERIAN_PENINSULAR_LABEL = 'Península Ibérica'
BRAZIL_INSULAR_LABEL = 'Insular Ibérico'
BALEARIC_PREFIXES = ('Spanish_Baleares.', 'Spanish_Eivissa.', 'Spanish_Mallorca.', 'Spanish_Menorca.')
IBERIAN_ATLANTIC_LABEL = 'Ibéricos Atlânticos — Açores & Madeira'
IBERIAN_BASQUE_LABEL = 'Ibérico Penínsular — Basco'
IBERIAN_GALICIA_LABEL = 'Ibérico Penínsular — Galícia'
IBERIAN_CONTINENTAL_LABEL = 'Ibérico Penínsular — Espanholas provisórias'
IBERIAN_CANARY_LABEL = 'Ibérico Atlântico — Açores & Canárias'
IBERIAN_PORTUGAL_LABEL = 'Ibérico Penínsular — Portugal'
IBERIAN_AZORES_LABEL = 'Ibérico Atlântico — Açores'
IBERIAN_ATLANTIC_PARTIAL_NOTE = 'Somente Canárias disponíveis; Açores ainda sem dados no painel.'
IBERIAN_REGIONAL_ALIASES = {
    'Península Ibérica — Basco':IBERIAN_BASQUE_LABEL,
    'Península Ibérica — Galícia':IBERIAN_GALICIA_LABEL,
    'Península Ibérica — Demais referências espanholas':IBERIAN_CONTINENTAL_LABEL,
    'Península Ibérica — Canárias':IBERIAN_CANARY_LABEL,
}
IBERIAN_MISSING_REASON = 'Não estimado: falta importar uma referência autossômica portuguesa moderna adequada. Portugal será tratado como uma fonte única, sem divisão norte/sul; o modelo atual permanece até obter os dados.'
IBERIAN_AZORES_REASON = 'Açores ainda sem referência autossômica adequada. Ibérico Atlântico — Açores & Canárias usa somente canários nesta versão; não há percentual específico açoriano.'
IBERIAN_REGIONAL_NOTE = 'No modelo sem imigrantes, Ibérico Penínsular separa Basco, Galícia e Espanholas provisórias. Esta última aguarda substituição por uma referência portuguesa moderna adequada, em uma fonte única: Ibérico Penínsular — Portugal. A divisão norte/sul foi retirada; o modelo atual permanece até obter os dados. Ibérico Atlântico — Açores & Canárias contém apenas os 416 canários modernos disponíveis, sem misturar as duas referências HO por possível sobreposição. Açores permanece sem dados e não recebe percentual específico. Esta separação é experimental: a cobertura canária limita os SNPs comuns e as afinidades regionais não comprovam genealogia.'


def regional_iberian_sources(catalog):
    """Disjoint documented cohorts; Spanish samples never stand for Portugal."""
    full=european_sources(catalog)[0]['populations']+LATAM_IBERIAN_ADDITIONS
    basque=['Basque_Spanish.HO']
    galicia=['Spanish_Galicia.HO','IberiaV66_Galicia']
    remaining=[p for p in full if p not in basque+galicia]
    canaries=sorted(p['id'] for p in catalog if p['id'].startswith('Canary2018_'))
    return [source(IBERIAN_BASQUE_LABEL,basque,'Europeu'),
        source(IBERIAN_GALICIA_LABEL,galicia,'Europeu'),
        source(IBERIAN_CONTINENTAL_LABEL,remaining,'Europeu'),
        source(IBERIAN_CANARY_LABEL,canaries,'Europeu')]


def unavailable_iberian_references(sources):
    # Reference provenance stays in the catalog and audit metadata; no missing
    # Portuguese-region cards are shown in the application or reports.
    return []


DISPLAY_THRESHOLD = 0.01
TRACE_THRESHOLD = 0.5
DISPLAY_NOTE = 'Componentes de 0,01% até menos de 0,50% aparecem em Traço, ao final. Componentes abaixo de 0,01% não são listados. Traço é uma organização visual, não uma medida de confiança. Valores integrais e categorias de origem permanecem no JSON, sem renormalização.'
JEWISH_PROXY_NOTE = 'No modelo 1, Judeu Sefardita — MENA & Europa usa 20 referências. Os modelos 2–5 usam 14: Turquia (8) e Bulgária (6), com Bulgária como suplemento opcional. O modelo 6 usa somente o núcleo turco (8), sem suplemento búlgaro. Os recortes de 8, 14, 20 e 36 medem sensibilidade às referências, sem limites de percentual ou confirmação genealógica. Ashkenazi permanece separado; nos modelos 5 e 6 usa uma referência.'
LATAM_REFERENCE_NOTE = 'Os seis modelos usam 20 referências indígenas brasileiras por genótipos e frequências publicadas de seis populações amazônicas adicionais (35 participantes), complementares e não equivalentes a novos genótipos completos. Mbuti (10) e Ju hoan North (5) permanecem. Os recortes não garantem percentuais desejados nem maior exatidão.'




PENINSULAR_LABELS = (IBERIAN_PENINSULAR_LABEL, CONE_SUL_IBERIAN_LABEL, cb.DOM_MAINLAND)
INSULAR_LABELS = (BRAZIL_INSULAR_LABEL, CONE_SUL_INSULAR_LABEL)
PENINSULAR_ADDITIONS = ('IberiaV66_Galicia','Spanish_Extremadura.HO','IberiaV66_Extremadura',
                         'IberiaV66_Castilla_y_Leon','IberiaV66_LeonExtra')


def presets(catalog, *, previous=False):
    eu=european_sources(catalog)
    africa=african_sources()
    mena='Ásia Ocidental e Norte da África'
    broad=LATAM_BROAD_POPULATIONS
    latin=[
        source('Península Ibérica',eu[0]['populations']+LATAM_IBERIAN_ADDITIONS,'Europeu'),
        source('Alemanha & Europa Central',broad,'Europeu',optional_populations=['German_GSE73996']),
        source('Península Itálica & Mediterrâneo',LATAM_MEDITERRANEAN_POPULATIONS,'Europeu'),
        source('Povos Eslavos & Polacos',LATAM_SLAVIC_POPULATIONS,'Europeu'),ashkenazi_source(),
        source('Golfo da Guiné',['Yoruba.HO','ESN.HO'],'Subsaariano'),
        source(SENEGAMBIA_LABEL,SENEGAMBIA_POPULATIONS,'Subsaariano'),
        source('Bantos Ocidentais',LATAM_WESTERN_BANTU_POPULATIONS,'Subsaariano'),
        source('Bantos Orientais',LATAM_EASTERN_BANTU_POPULATIONS,'Subsaariano'),
        source('Caçadores-coletores da África Central',CENTRAL_HUNTER_POPULATIONS,'Subsaariano'),
        source('Caçadores-coletores da África Austral',SOUTHERN_HUNTER_POPULATIONS,'Subsaariano'),
        source('Indígenas Americanos',NATIVE_AMERICAN_POPULATIONS,'Indígena americano',frequency_supplements=DEFAULT_AMAZON_FREQUENCIES),
        source('Norte da África',NORTH_AFRICAN_POPULATIONS,mena,optional_populations=CONTROLLED_NORTH_AFRICAN),
        jewish_source(recent=True)]
    from copy import deepcopy
    without=[deepcopy(src) for src in latin if src['label'] not in IMMIGRANT_SOURCE_LABELS]
    with_recent=[jewish_source(recent=True) if src['label']==SEPHARDIC_MENA_EUROPE_LABEL else deepcopy(src) for src in latin]
    next(src for src in with_recent if src['label']=='Península Ibérica')['populations']=REDUCED_IBERIAN_POPULATIONS.copy()
    controlled=deepcopy(latin)
    for src in controlled:
        if src['label'] in CONTROLLED_IMMIGRANT_POPULATIONS:
            src['populations']=CONTROLLED_IMMIGRANT_POPULATIONS[src['label']].copy()
            src.pop('optional_populations',None)
            if src['label']=='Alemanha & Europa Central':
                src['optional_populations']=[CONTROLLED_GERMAN_POPULATION]
    for src in without:
        if src['label']==SEPHARDIC_MENA_EUROPE_LABEL:
            src.update(jewish_source(intermediate=True))
    outliers=deepcopy(controlled)
    outliers.insert(2,source(FRENCH_LABEL,FRENCH_POPULATIONS,'Europeu'))
    restricted=deepcopy(controlled)
    for src in restricted:
        if src['label'] in RESTRICTED_IMMIGRANT_POPULATIONS:
            src['populations']=RESTRICTED_IMMIGRANT_POPULATIONS[src['label']].copy()
            src.pop('optional_populations',None)
    native_jewish=deepcopy(without)
    for src in native_jewish:
        if src['label']=='Judeu Ashkenazi':
            src['populations']=['Jew_Ashkenazi_Restricted1.HO']
        elif src['label']==SEPHARDIC_MENA_EUROPE_LABEL:
            src['populations']=['Turkish_Jew.HO']
            src.pop('optional_populations',None)
    models={BRAZIL_NO_RECENT:without,BRAZIL_RECENT:with_recent,BRAZIL_CONTROLLED:controlled,BRAZIL_OUTLIERS:outliers,BRAZIL_RESTRICTED:restricted,BRAZIL_NATIVE_JEWISH_CONTROLLED:native_jewish}
    brazil = set(models)
    for recipe in models.values():
        mainland=recipe[0]
        mainland['populations']=[p for p in mainland['populations'] if not p.startswith(BALEARIC_PREFIXES)]
        recipe.insert(1,source(BRAZIL_INSULAR_LABEL,INSULAR_POPULATIONS,'Europeu'))
    models[CONE_SUL_COLONIAL]=colonial_sources(source)
    models[CONE_SUL_MODERN]=modern_sources(source)
    models[tc.MODEL]=tc.regional_sources(source)
    models[cb.COLONIAL]=cb.sources(source)
    models[cb.MODERN]=cb.sources(source, modern=True)
    models[cb.DOMINICAN]=cb.dominican_sources(source)
    models[cb.CRIOLLO]=cb.criollo_sources(source)
    available={p['id'] for p in catalog}
    for name,sources in models.items():
        if not previous and sources[0]['label'] in PENINSULAR_LABELS:
            mainland=sources[0]['populations']
            mainland.extend(p for p in PENINSULAR_ADDITIONS if p not in mainland)
            if name in brazil:
                mainland.append(pf.PORTUGAL)
                sources[0]['optional_populations'] = [pf.PORTUGAL]
        used=[]
        for src in sources:
            if src['label']=='Golfo da Guiné':
                src['populations'] += ['Igbo.DG','Mende.HO','Mende.DG']
            missing=set(src['populations'])-available
            if missing:raise ValueError(f'Referências ausentes: {missing}')
            used+=src['populations']
        if len(used)!=len(set(used)):raise ValueError('Referências duplicadas no modelo.')
    return models


class Panel:
    def __init__(self, folder, *, load_subsets=True):
        self.folder = Path(folder)
        self.catalog = json.loads((self.folder/'populacoes.json').read_text())
        self.manifest = json.loads((self.folder/'manifesto.json').read_text())
        path = self.folder/'painel_contagens.npz'
        if hashlib.sha256(path.read_bytes()).hexdigest()!=self.manifest['panel_sha256']:
            raise ValueError('O painel foi alterado ou está incompleto. Reextraia o pacote original.')
        with np.load(path,allow_pickle=False) as z:
            self.z = {k:z[k] for k in z.files}
        load_north_africa(self.folder,self.z,self.catalog,self.manifest)
        load_cone_sul(self.folder,self.z,self.catalog,self.manifest)
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'gulf_guinea_counts.json','gulf_guinea',['Mende.DG'])
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'piapoco_counts.json','piapoco',['Piapoco_Additional.DG'])
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'turquia_caucaso_counts.json','turquia_caucaso',tc.EXTENSION)
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'caribe_counts.json','caribe',list(cb.ISLANDS)+[cb.SEPHARDIC])
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'dominicano_counts.json','dominicano',cb.DOM_REFS)
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'dominicano_insular.json','dominicano_insular',cb.INSULAR_SUBSETS)
        entries=self.manifest['dominicano_insular']['cohorts']
        if {e['id']:(e['subset_of'],e['n']) for e in entries}!=cb.INSULAR_SUBSETS:
            raise ValueError('Composição insular dominicana incompatível.')
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'criollo_counts.json','criollo',cb.CRI_REFS)
        _load_counts(self.folder,self.z,self.catalog,self.manifest,'iberia_leon.json','iberia_leon',['IberiaV66_LeonExtra'])
        _load_counts(self.folder, self.z, self.catalog, self.manifest,
                     'portugal_counts.json', 'portugal', [pf.PORTUGAL])
        portugal = self.manifest['portugal']
        if ([(c['id'], c['n']) for c in portugal['cohorts']] != [(pf.PORTUGAL, 10)]
                or portugal['data_sha256'] != '67a8bea53638dcfdeaa32ee1b20c253821ab02b8c1b108a47e4b74453d314fb5'):
            raise ValueError('Referência portuguesa incompatível.')
        from similaridade import iberian_display_name
        for entry in self.catalog:
            entry['label']=iberian_display_name(entry)
            if entry['id'] in (cb.DOM_JEWISH,cb.SEPHARDIC):
                entry['region']=cb.JEWISH_SECTION
        self.index = {p:i for i,p in enumerate(self.z['populations'])}
        self.catalog_by_id = {p['id']:p for p in self.catalog}
        self.published_frequencies,self.published_catalog,meta=load_amazon_frequencies(self.folder,self.z,self.manifest['panel_sha256'])
        self.manifest['amazon2020_frequency_supplement']=meta
        self.size_options = pf.load_sizes(self.folder,self.manifest) if load_subsets else {}
        self.previous_models = presets(self.catalog,previous=True)
        self.models = presets(self.catalog)

    def validate_sources(self, sources):
        if not 2<=len(sources)<=MAX_SOURCES:
            raise ValueError('Escolha entre 2 e 17 fontes para comparar.')
        seen,labels,seen_freq = set(),set(),set()
        for s in sources:
            label = str(s.get('label','')).strip()
            if not label or len(label)>100 or label in labels:
                raise ValueError('Cada fonte precisa de um nome único, com até 100 caracteres.')
            labels.add(label)
            if s.get('section') not in SECTIONS:
                raise ValueError('Categoria inválida para a fonte '+label)
            pops = s.get('populations',[])
            if not pops or len(pops)!=len(set(pops)):
                raise ValueError('Selecione referências distintas para '+label)
            missing = set(pops)-set(self.index)
            if missing:
                raise ValueError('Referências ausentes: '+', '.join(sorted(missing)))
            overlap=seen.intersection(pops)
            if overlap:
                raise ValueError('Uma população está em duas fontes: '+', '.join(sorted(overlap)))
            optional=s.get('optional_populations', [])
            if (not isinstance(optional,list) or any(not isinstance(x,str) for x in optional) or len(optional)!=len(set(optional))
                    or not set(optional)<=set(pops) or set(optional)==set(pops)):
                raise ValueError('Referências opcionais precisam pertencer à fonte e deixar uma população obrigatória.')
            supplements=s.get('frequency_supplements',[])
            if (not isinstance(supplements,list) or any(not isinstance(x,str) for x in supplements)
                    or len(supplements)!=len(set(supplements))
                    or not set(supplements)<=set(getattr(self,'published_catalog',{}))
                    or seen_freq.intersection(supplements)):
                raise ValueError('Frequências complementares inválidas ou duplicadas.')
            if supplements and (s['section']!='Indígena americano' or not set(pops)<=set(NATIVE_AMERICAN_POPULATIONS)):
                raise ValueError('As frequências amazônicas exigem uma fonte indígena brasileira baseada em genótipos.')
            seen_freq.update(supplements)
            seen.update(pops)
        # A sampled subset and its parent are alternative views of the same
        # participants, never independent cohorts, including across sources.
        for population in seen:
            parent=self.catalog_by_id[population].get('subset_of')
            if parent in seen:
                raise ValueError(translate('Uma subamostra e sua população original estão no mesmo modelo: {v0}',v0=population))
        families={}
        for population in seen:
            root=population
            visited=set()
            while self.catalog_by_id[root].get('subset_of'):
                if root in visited:raise ValueError('Ciclo na origem da subamostra.')
                visited.add(root);root=self.catalog_by_id[root]['subset_of']
            if root in families:
                raise ValueError('Uma subamostra e outra vista da mesma população estão no mesmo modelo: '+population)
            families[root]=population
        return sources

    def frequencies(self, sources, coverage=.8):
        self.validate_sources(sources)
        p,cov,manifest=[],[],[]
        for s in sources:
            cols = [self.index[x] for x in s['populations']]
            population_n=np.array([self.catalog_by_id[x]['n'] for x in s['populations']])
            called=self.z['called'][:,cols].astype(np.float64)
            counts=self.z['ac'][:,cols].astype(np.float64)
            optional=np.array([x in s.get('optional_populations', []) for x in s['populations']])
            use=(~optional)[None,:] | (called/population_n>=coverage)
            # PLINK stores ancient pseudo-haploid calls as doubled homozygous
            # dosages; count one observed allele per person, not two.
            weight=np.array([self.catalog_by_id[x].get('ploidy',2)/2 for x in s['populations']])
            opts=getattr(self,'reference_options',{})
            factors,plan=pf.group_plan(self,s,{},opts.get('weighting','observed'),opts.get('weight_caps',{}))
            weight=weight*factors
            a = np.where(use,counts,0).dot(weight)
            n = np.where(use,called,0).dot(weight)
            total = sum(self.catalog_by_id[x]['n'] for x in s['populations'])
            supplements=s.get('frequency_supplements',[])
            p.append(mix_published_frequencies(a,n,getattr(self,'published_frequencies',{}),supplements))
            # Supplemental arrays cannot veto the markers measured by the
            # required populations. Their missing calls contribute no alleles.
            cov.append(called[:,~optional].sum(axis=1)/population_n[~optional].sum())
            manifest.append(dict(**s,n=total,population_details=[self.catalog_by_id[x] for x in s['populations']],
                coverage_populations=[x for x in s['populations'] if x not in s.get('optional_populations',[])],
                frequency_estimator='observed individual counts; (A1 + 0.5) / (2 * called + 1)'))
            if any(self.catalog_by_id[x].get('ploidy')==1 for x in s['populations']):
                manifest[-1]['frequency_estimator']='Observed alleles; pseudo-haploid calls count once; (A1 + 0.5) / (alleles + 1)'
            if supplements:
                manifest[-1].update(
                    published_frequency_details=[self.published_catalog[x] for x in supplements],
                    published_frequency_participants=sum(self.published_catalog[x]['n'] for x in supplements),
                    frequency_estimator='Observed counts plus optional published AF; 2 effective allele-weight units per measured cohort, not observed counts',
                    effective_allele_weight_per_cohort=EFFECTIVE_ALLELE_WEIGHT)
            manifest[-1]['balance_groups']=plan
            if (factors!=1).any():
                manifest[-1]['frequency_estimator']=(
                    'Within-population weight / selected N applied to observed allele counts, '
                    'one allele for pseudo-haploid calls. Published AF supplements retain their declared weight.')
        return np.stack(p,1),np.stack(cov,1),manifest

    def reference_metrics(self, sources, ids, coverage=.8):
        """Actual support per fitted locus, independent of ancestry weights."""
        result=[]
        for s in sources:
            cols=[self.index[x] for x in s['populations']]
            sizes=np.array([self.catalog_by_id[x]['n'] for x in s['populations']])
            called=self.z['called'][np.ix_(ids,cols)].astype(np.float64)
            rate=called/sizes
            optional=np.array([x in s.get('optional_populations',[]) for x in s['populations']])
            used=(~optional)[None,:] | (rate>=coverage)
            support=np.where(used,called,0).sum(1)
            result.append(dict(source=s['label'],selected_individuals=int(sizes.sum()),
                called_individuals_min=int(support.min()),called_individuals_median=float(np.median(support)),
                called_individuals_max=int(support.max()),
                populations=[dict(id=x,n=int(sizes[j]),required=not bool(optional[j]),
                    covered_snps=int((rate[:,j]>=coverage).sum()),
                    coverage_percent=float(100*(rate[:,j]>=coverage).mean())) for j,x in enumerate(s['populations'])]))
            supplements=s.get('frequency_supplements',[])
            if supplements:
                result[-1]['published_frequency_participants']=sum(self.published_catalog[x]['n'] for x in supplements)
                result[-1]['published_frequency_populations']=[dict(id=x,n=self.published_catalog[x]['n'],
                    matched_fitted_snps=int(np.isfinite(self.published_frequencies[x][ids]).sum())) for x in supplements]
                result[-1]['published_frequency_matched_fitted_snps']=int(np.any([np.isfinite(self.published_frequencies[x][ids]) for x in supplements],axis=0).sum())
        return result

def unpack_raw(data: bytes, filename: str):
    if len(data)>MAX_RAW_BYTES:
        raise ValueError('O arquivo excede 64 MB. Envie somente o RAW de uma pessoa.')
    bio=io.BytesIO(data)
    if data[:2]==b'\x1f\x8b':
        with gzip.GzipFile(fileobj=bio) as f:
            data=f.read(MAX_RAW_BYTES+1)
    elif zipfile.is_zipfile(bio):
        with zipfile.ZipFile(bio) as z:
            choices=[i for i in z.infolist() if not i.is_dir() and
                     not i.filename.startswith('__MACOSX/') and
                     i.filename.lower().endswith(('.txt','.csv','.tsv','.vcf'))]
            if len(choices)!=1:
                raise ValueError('O ZIP deve conter apenas um arquivo TXT, CSV, TSV ou VCF.')
            if choices[0].file_size>MAX_RAW_BYTES:
                raise ValueError('O RAW descompactado excede 64 MB.')
            data=z.read(choices[0])
    if len(data)>MAX_RAW_BYTES:
        raise ValueError('O RAW descompactado excede 64 MB.')
    for encoding in ['utf-8-sig','cp1252']:
        try:
            return data.decode(encoding)
        except UnicodeDecodeError:
            pass
    raise ValueError('Não foi possível ler o texto do RAW.')

def read_raw(data: bytes, filename='raw.txt', build='37', allowed_loci=None):
    if str(build)!='37':
        raise ValueError('Este painel aceita apenas GRCh37/b37. Converta as coordenadas antes de analisar.')
    text=unpack_raw(data,filename)
    comments=file_header(text)
    if is_vcf(comments) or filename.lower().endswith(('.vcf','.vcf.gz')):
        raise ValueError('Para VCF, use Analisar somente haplogrupos.')
    declared=declared_builds(comments)
    if '38' in declared:
        raise ValueError('O RAW declara build 38; o painel está em build 37.')
    if declared-{'37'}:
        raise ValueError('Este painel usa apenas build 37.')
    comp=str.maketrans('ACGT','TGCA')
    lookup={}; blocked=set(); qc=Counter()
    # Iterate instead of allocating millions of strings for a combined kit.
    for line in io.StringIO(text, newline=None):
        line=line.strip()
        if not line or line.startswith('#'):
            continue
        if '\t' in line:
            row=next(csv.reader([line],delimiter='\t'))
        elif ',' in line:
            row=next(csv.reader([line]))
        else:
            row=re.split(r'\s+',line)
        row=[x.strip().strip('"').upper() for x in row]
        if len(row)<4:
            continue
        rs,ch,pos=row[:3]
        ch=ch.removeprefix('CHR')
        try:
            chromosome=int(ch); position=int(pos)
        except ValueError:
            continue  # header
        qc['rows']+=1
        if not 1<=chromosome<=22 or position<=0:
            qc['non_autosomal_or_invalid_position']+=1
            continue
        key=(rs.lower(),chromosome,position)
        if allowed_loci is not None and key not in allowed_loci:
            qc['outside_reference_panel']+=1
            continue
        calls=[]
        if len(row)==4:
            gt=row[3].replace('/','').replace('|','')
            if len(gt)==2:
                calls=[gt]
        else:
            # Ancestry (2 allele columns), including the prior unified RAW
            # with two pairs. Never concatenate conflicting origins.
            calls=[row[j]+row[j+1] for j in range(3,len(row)-1,2)]
        calls=[g for g in calls if len(g)==2 and set(g)<=set('ACGT')]
        if not calls:
            qc['missing_or_invalid_call']+=1
            continue
        canonical=[]
        for g in calls:
            pair=''.join(sorted(g)); reverse=''.join(sorted(g.translate(comp)))
            canonical.append(min(pair,reverse))
        if key in blocked:
            continue
        if len(set(canonical))>1:
            qc['conflicting_loci']+=1; blocked.add(key); lookup.pop(key,None)
            continue
        old=lookup.get(key)
        if old is not None:
            qc['duplicates']+=1
            pair=''.join(sorted(old)); reverse=''.join(sorted(old.translate(comp)))
            if min(pair,reverse)!=canonical[0]:
                qc['conflicting_loci']+=1; blocked.add(key); lookup.pop(key,None)
            continue
        lookup[key]=calls[0]
    if not lookup:
        raise ValueError('Nenhum genótipo autossômico válido. Use RAW Ancestry, 23andMe ou MyHeritage, não G25/K36.')
    qc['unique_valid_loci']=len(lookup)
    return lookup,dict(qc)

def harmonize(panel, raw, filename='raw.txt', build='37'):
    allowed={(rs.lower(),int(ch),int(pos)) for rs,ch,pos in zip(panel.z['rsid'],panel.z['chr'],panel.z['pos'])}
    lookup,qc=read_raw(raw,filename,build,allowed_loci=allowed)
    z=panel.z; ids=[]; dosage=[]; counts=Counter()
    comp=str.maketrans('ACGT','TGCA')
    for i,(rs,ch,pos,a1,a2) in enumerate(zip(z['rsid'],z['chr'],z['pos'],z['a1'],z['a2'])):
        if len(a1)!=1 or len(a2)!=1 or a1==a2 or set(a1+a2)-set('ACGT'):
            counts['invalid_panel_alleles']+=1; continue
        if a1+a2 in ('AT','TA','CG','GC'):
            counts['ambiguous_panel_markers_excluded']+=1; continue
        gt=lookup.get((rs.lower(),int(ch),int(pos)))
        if gt is None:
            continue
        if set(gt)<={a1,a2}:
            counts['direct']+=1
        elif set(gt.translate(comp))<={a1,a2}:
            gt=gt.translate(comp); counts['complement']+=1
        else:
            counts['allele_mismatch']+=1; continue
        ids.append(i); dosage.append(int(gt[0]==a1)+int(gt[1]==a1))
    qc.update(counts)
    qc['harmonized']=len(ids)
    qc['raw_sha256']=hashlib.sha256(raw).hexdigest()
    if len(ids)<200:
        raise ValueError(f'Apenas {len(ids)} SNPs compatíveis. Verifique formato, rsIDs e build 37; mínimo técnico: 200.')
    return np.array(ids,dtype=int),np.array(dosage,dtype=np.int8),qc

@njit(cache=True)
def hmm_forward(E, retention, w):
    n,k,_=E.shape
    a=np.zeros((k,k)); ll=0.0
    for t in range(n):
        r=a.sum(axis=1); c=a.sum(axis=0)
        x=retention[t]; y=1-x
        b=np.empty((k,k)); total=0.0
        for i in range(k):
            for j in range(k):
                prior=w[i]*w[j] if t==0 else x*x*a[i,j]+x*y*(r[i]*w[j]+w[i]*c[j])+y*y*w[i]*w[j]
                b[i,j]=prior*E[t,i,j]; total+=b[i,j]
        if total<=0 or not np.isfinite(total):
            return -1e300
        ll+=np.log(total); a=b/total
    return ll

@njit(cache=True)
def hmm_posterior_context(E, retention, w):
    n,k,_=E.shape
    hist=np.empty((n,k,k)); scales=np.empty(n); a=np.zeros((k,k))
    for t in range(n):
        r=a.sum(axis=1); c=a.sum(axis=0)
        x=retention[t]; y=1-x
        b=np.empty((k,k)); total=0.0
        for i in range(k):
            for j in range(k):
                prior=w[i]*w[j] if t==0 else x*x*a[i,j]+x*y*(r[i]*w[j]+w[i]*c[j])+y*y*w[i]*w[j]
                b[i,j]=prior*E[t,i,j]; total+=b[i,j]
        a=b/total; scales[t]=total; hist[t]=a
    b=np.ones((k,k)); q=np.empty((n,k))
    for t in range(n-1,-1,-1):
        post=hist[t]*b; post/=post.sum(); q[t]=post.sum(axis=1)
        # Reuse the forward buffer for the predictive state distribution.
        # E is strictly positive for smoothed allele frequencies.
        predictive=post/np.maximum(E[t],1e-300)
        hist[t]=predictive/predictive.sum()
        if t==0:
            break
        v=b*E[t]/scales[t]
        r=v@w; c=w@v; total=w@v@w
        x=retention[t]; y=1-x
        for i in range(k):
            for j in range(k):
                b[i,j]=x*x*v[i,j]+x*y*(r[i]+c[j])+y*y*total
    return q,hist

@njit(cache=True)
def hmm_posterior(E, retention, w):
    q,_=hmm_posterior_context(E,retention,w)
    return q

def emissions(P,g):
    a=P[:,:,None]; b=P[:,None,:]
    return np.ascontiguousarray(np.where(g[:,None,None]==2,a*b,
            np.where(g[:,None,None]==0,(1-a)*(1-b),a*(1-b)+(1-a)*b)),dtype=np.float64)

def analyze(panel, raw, sources, name='Minha análise', filename='raw.txt', build='37',
            spacing_cm=pf.SPACING, generations=8, coverage=0.8, progress=None, marker_ids=None, snp_mode=None,
            sample_sizes=None,weight_caps=None,weighting='balanced',profile='base'):
    if not .005<=spacing_cm<=.2 or not 1<=generations<=30 or not .5<=coverage<=1:
        raise ValueError('Parâmetros avançados fora dos limites permitidos.')
    def say(s):
        if progress:
            progress(s)
    say('Conferindo o RAW e harmonizando alelos…')
    sources=json.loads(json.dumps(sources))
    panel.validate_sources(sources)
    panel=pf.analysis_panel(panel,sources,sample_sizes=sample_sizes,weight_caps=weight_caps,weighting=weighting,profile=profile)
    P,cov,manifest=panel.frequencies(sources,coverage=coverage)
    ids,g,qc=harmonize(panel,raw,filename,build)
    strict=np.ones(len(ids),dtype=bool)
    for s in sources:
        cols=[panel.index[x] for x in s['populations']]
        total=sum(panel.catalog_by_id[x]['n'] for x in s['populations'])
        strict &= panel.z['called'][np.ix_(ids,cols)].sum(1,dtype=float)/total>=coverage
    qc['after_strict_reference_coverage']=int((strict & (panel.z['map_morgans'][ids]>0)).sum())
    ok=(cov[ids]>=coverage).all(axis=1)&(panel.z['map_morgans'][ids]>0)
    uses_ancient=has_ancient_sources(panel.catalog_by_id,sources)
    mode=pf.resolve_mode(sources,snp_mode)
    southern=complete_southern_pool(sources)
    qc['after_core_coverage']=int(ok.sum())
    extended=mode==cb.EXPANDED
    if uses_ancient:
        tv_mask=transversion_mask(panel.z)
        if extended:
            allowed=set(CONE_SUL_NATIVE) if southern else set(cb.ISLANDS)
            if any(panel.catalog_by_id[p].get('ploidy')==1 and p not in allowed
                   for s in sources for p in s['populations']):
                raise ValueError(cb.MODE_ERROR)
            transitions= southern_transitions(panel,ids) if southern else cb.transition_filter(panel,ids,sources,cov)
            ok &= tv_mask[ids] | transitions
        else:
            ok &= tv_mask[ids]
    if marker_ids is not None:
        ok &= np.isin(ids,marker_ids)
    ids,g=ids[ok],g[ok]
    order=np.lexsort((panel.z['pos'][ids],panel.z['chr'][ids]))
    ids,g=ids[order],g[order]
    if extended:
        chosen=cb.thin_with_priority(panel.z['chr'][ids],100*panel.z['map_morgans'][ids],
                                     tv_mask[ids],spacing_cm)
    else:
        chosen=[];last_ch=-1;last_cm=-1e9
        for j,i in enumerate(ids):
            ch=int(panel.z['chr'][i]); cm=100*panel.z['map_morgans'][i]
            if ch!=last_ch or cm-last_cm>=spacing_cm:
                chosen.append(j);last_ch=ch;last_cm=cm
    qc['after_reference_coverage']=len(ids)
    ids,g=ids[chosen],g[chosen]
    if len(ids)<200:
        raise ValueError(f'Restaram {len(ids)} SNPs após filtros. Reduza fontes com pouca cobertura ou use outro RAW compatível.')
    P=P[ids]; ch=panel.z['chr'][ids]; pos=panel.z['pos'][ids]; maps=panel.z['map_morgans'][ids]
    retention=np.exp(-generations*np.r_[0,np.maximum(0,np.diff(maps))])
    retention[np.r_[True,ch[1:]!=ch[:-1]]]=0
    E=emissions(P,g); k=len(sources); n=len(ids)
    bounds=[(1e-8,1)]*k
    constraint={'type':'eq','fun':lambda w:w.sum()-1,'jac':lambda w:np.ones(k)}
    # Initializer from an independent-locus likelihood; it is not the final model.
    def indep(w):
        f=P@w
        return -np.mean(g*np.log(f)+(2-g)*np.log1p(-f))
    init=minimize(indep,np.ones(k)/k,method='SLSQP',bounds=bounds,constraints=constraint,
                  options={'maxiter':200,'ftol':1e-10})
    starts=[np.ones(k)/k, init.x if init.success else np.linspace(1,2,k)/np.linspace(1,2,k).sum()]
    objective=lambda w:-hmm_forward(E,retention,np.ascontiguousarray(w))/n
    fits=[]
    for i,start in enumerate(starts):
        say(f'Estimando {k} fontes com {n:,} SNPs — ajuste {i+1}/2…')
        fit=minimize(objective,start,method='SLSQP',bounds=bounds,constraints=constraint,
                     options={'maxiter':200,'ftol':1e-10})
        fits.append(fit)
    successful=[f for f in fits if f.success and np.isfinite(f.fun) and
                abs(f.x.sum()-1)<1e-6 and (f.x>=0).all()]
    if not successful:
        raise RuntimeError('A otimização não convergiu. Reduza fontes próximas e tente novamente. '+str(fits[0].message))
    best=min(successful,key=lambda f:f.fun)
    w=np.ascontiguousarray(best.x/best.x.sum())
    say('Calculando o resumo e preparando o relatório…')
    q,context=hmm_posterior_context(E,retention,w)
    valid=(ch[1:]==ch[:-1])&(np.diff(pos)>0)&(np.diff(pos)<2_000_000)
    length=np.where(valid,np.diff(pos),0)
    if length.sum()==0:
        raise ValueError('Não há intervalos físicos suficientes entre os SNPs compatíveis.')
    pairs=.5*(q[:-1]+q[1:])*length[:,None]
    pct=100*pairs.sum(axis=0)/length.sum()
    assert np.isfinite(pct).all() and abs(pct.sum()-100)<1e-5
    rows=[]
    for i,s in enumerate(manifest):
        rows.append(dict(source=s['label'],section=s['section'],percent=float(pct[i]),
                         reference_n=s['n'],populations=s['populations']))
    chromosomes=[]
    for c in np.unique(ch):
        mask=ch[:-1]==c; covered=int(length[mask].sum())
        if covered:
            chromosomes.append(dict(chromosome=int(c),covered_bp=covered,
                **{s['label']:float(v) for s,v in zip(sources,100*pairs[mask].sum(0)/covered)}))
    unavailable_references=unavailable_iberian_references(sources)
    warnings=[]
    if uses_ancient:
        ancient_ids={k for s in sources for k in s['populations'] if panel.catalog_by_id[k].get('ploidy')==1}
        if ancient_ids.intersection(cb.ISLANDS) or southern:
            warnings.append((CONE_EXPANDED_NOTE if extended else CONE_SUL_ANCIENT_WARNING)
                            if southern else cb.marker_note(sources,mode))
            anchor_ids=ids[tv_mask[ids]]
            qc.update(snp_mode=mode,transversions=len(anchor_ids),transitions=n-len(anchor_ids),
                      transversion_loci_sha256=hashlib.sha256(anchor_ids.astype('<i8').tobytes()).hexdigest())
            if extended:
                qc['min_transition_native_coverage']=1. if southern else max(coverage,cb.MIN_TRANSITION_COVERAGE)
        if not southern and 'ConeSul_Uruguay_Precolonial' in ancient_ids:
            warnings.append(CONE_SUL_ANCIENT_WARNING)
        if not warnings:
            warnings.append(cb.OTHER_ANCIENT)
    if any(s['label']=='Alemanha & Europa Central' for s in sources) and not any(
            s['label']=='Península Itálica & Mediterrâneo' for s in sources):
        warnings.append('Modelo sem fonte italiana: a ausência foi definida na seleção de referências; não é uma estimativa de 0% de origem italiana.')
    if n<5000:
        warnings.append('Poucos SNPs aproveitados (<5.000); o ajuste pode ser muito instável.')
    if len(np.unique(ch))<20:
        warnings.append('Menos de 20 autossomos representados; o resumo não cobre todo o conjunto autossômico.')
    small=[s['label'] for s in manifest if s['n']<5]
    if small:
        warnings.append('Fontes com menos de 5 indivíduos: '+', '.join(small))
    if len(successful)<len(fits):
        warnings.append('Somente um dos dois ajustes convergiu; revise a sensibilidade do painel.')
    spread=float(np.max(np.abs(fits[0].x-fits[1].x))*100)
    if spread>2:
        warnings.append(f'Os pontos iniciais produziram pesos com diferença de até {spread:.1f} pontos percentuais.')
    qc.update(n_snps=n, n_chromosomes=int(len(np.unique(ch))),covered_bp_per_homolog=int(length.sum()),
              analyzed_loci_sha256=hashlib.sha256(ids.astype('<i8').tobytes()).hexdigest(),
              reference_metrics=panel.reference_metrics(sources,ids,coverage=coverage))
    qc['spacing_cm']=spacing_cm
    qc['weighting']=weighting
    qc['profile']=profile
    if cb.is_dominican(sources) or any(set(s['populations']).intersection(cb.CANARIES) for s in sources):
        canary_support=np.zeros(n,dtype=bool)
        for s in sources:
            for pop in set(s['populations']).intersection((*cb.DOM_CANARIES,*cb.CANARIES,*cb.CRI_CANARIES)):
                called=panel.z['called'][ids,panel.index[pop]]
                cutoff=coverage*panel.catalog_by_id[pop]['n'] if pop in s.get('optional_populations',[]) else 1
                canary_support |= called>=cutoff
        qc['canary_snps']=int(canary_support.sum())
    similarity=compute_similarity(panel,sources,ids,g,P,context,coverage)
    control=cb.compare_sephardic(sources,E,retention,w,hmm_forward)
    if control is not None:
        control['loci_sha256']=qc['analyzed_loci_sha256']
        qc['sephardic_control']=control
        if pct[next(i for i,s in enumerate(sources) if s['label']==control['source'])]>=DISPLAY_THRESHOLD:
            if control['status']=='weak':
                warnings.append(cb.WEAK_NOTE)
            elif control['status']=='inconclusive':
                warnings.append(cb.CONTROL_FAIL)
    haplogroups = estimate_haplogroups(unpack_raw(raw, filename), build=build)
    panel_info=panel.manifest
    if any(cb.DOM_JEWISH in s['populations'] for s in sources):
        # Avoid exporting the full catalog and geographic parent of this reference.
        panel_info={k:panel.manifest[k] for k in ('panel_sha256','n_snps','doi')}
        for group in manifest:
            group['population_details']=[
                {k:v for k,v in r.items() if k not in ('subset_of','selected_ids_sha256')}
                if r['id']==cb.DOM_JEWISH else r for r in group['population_details']]
    return dict(version=VERSION,name=str(name)[:100],haplogroups=haplogroups,method='HMM diploide não faseado; máxima verossimilhança',
                rows=rows,similarity=similarity,qc=qc,config=dict(sources=sources,spacing_cm=spacing_cm,generations=generations,
                reference_min_coverage=coverage,build='37',**panel.reference_options,
                **({'snp_mode':mode} if pf.expanded_available(sources) else {})),reference_manifest=manifest,
                panel=panel_info,warnings=warnings,unavailable_references=unavailable_references,chromosomes=chromosomes,
                optimizer=dict(converged=True,log_likelihood=float(-best.fun*n),
                    mixture_parameters_percent=(100*w).tolist(),
                    starts=[dict(converged=bool(f.success),message=str(f.message),
                                 mean_negative_log_likelihood=float(f.fun)) for f in fits]),
                interpretation='Pesos exploratórios condicionais às fontes escolhidas. Não identificam etnia, religião ou origem familiar. Sem validação externa ou intervalos de confiança.')

def reference_description(row, result,language='pt'):
    detail=next(s for s in result['reference_manifest'] if s['label']==row['source'])
    names=[translate(tc.LOCALITIES.get(p['id'],p['label']) if detail['label'] in tc.POOLS
                     else p['label'],language) for p in detail['population_details']]
    brazil_native = (
        detail['label'] in ('Indígenas Americanos','Indígena americano')
        and bool(detail['populations'])
        and set(detail['populations']) <= set(NATIVE_AMERICAN_POPULATIONS)
    )
    text=translate('Indígenas Brasileiros',language) if brazil_native else ', '.join(names[:4])
    if not brazil_native and len(names)>4:
        text+=translate(' e mais {v0} populações',language,v0=len(names)-4)
    if detail.get('published_frequency_details'):
        text+=' · '+translate('Frequências amazônicas complementares',language)
    if detail['label']==IBERIAN_CANARY_LABEL and all(p.startswith('Canary2018_') for p in detail['populations']):
        text=translate(IBERIAN_ATLANTIC_PARTIAL_NOTE,language)+' · '+text
    if detail['label']=='Península Itálica & Mediterrâneo':
        text+=' · '+translate('Afinidade regional; não comprova origem italiana recente.',language)
    if detail['label']=='Judeu Ashkenazi':
        if result.get('ashkenazi_control'):
            text+=' · '+translate('Controle de estabilidade aplicado; sinal não confirmado.',language)
        else:
            text+=' · '+translate('Afinidade de referência; pode se sobrepor a ibéricos e mediterrâneos. Não confirma ancestralidade Ashkenazi.',language)
    if detail['label']==FRENCH_LABEL:
        text+=' · '+translate('Referência regional da Bretanha francesa; não representa toda a França.',language)
    template='{v0} referência · {v1}' if detail['n']==1 else '{v0} referências · {v1}'
    return translate(template,language,v0=detail['n'],v1=text)

def percent(value,language='pt'):
    if value < DISPLAY_THRESHOLD:
        return ''
    if .495 <= value < TRACE_THRESHOLD:
        return '<0.50%' if language=='en' else '<0,50%'
    value_string=f'{value:.2f}%'.replace('.',',')
    return value_string.replace(',','.') if language=='en' else value_string

def report_sections(result):
    """Move small components to a final Trace section without changing the fit."""
    sections=[]
    for section,color in SECTIONS.items():
        all_rows=[r for r in result['rows'] if r['section']==section and r['percent']>=TRACE_THRESHOLD]
        rows=sorted((r for r in all_rows if r['percent']>=DISPLAY_THRESHOLD),
                    key=lambda r:-r['percent'])
        if rows:
            title=section
            if cb.is_dominican(result.get('config',{}).get('sources',[])):
                title={'Indígena americano':'Indígenas Americanos'}.get(section,section)
            sections.append((title,color,rows,sum(r['percent'] for r in all_rows)))
    sections=sorted(sections,key=lambda item:-item[3])
    small=[r for r in result['rows'] if r['percent']<TRACE_THRESHOLD]
    visible=sorted((r for r in small if r['percent']>=DISPLAY_THRESHOLD),key=lambda r:-r['percent'])
    if visible:
        sections.append(('Trace',TRACE_COLOR,visible,sum(r['percent'] for r in small)))
    return sections


def report_rows(result):
    return [dict(r,report_section=section) for section,_,rows,_ in report_sections(result) for r in rows]


def _similarity_markup(row,result,language):
    items=similarity_items(result,row)
    if not items:
        return ''
    esc=html.escape
    names=''.join(
        f'<li class="aa-sim-{tier}">{esc(translate(label,language))}</li>' for label,tier in items)
    return f'<div class="aa-similarity"><span class="aa-sim-prefix">✦ {esc(translate(SIMILARITY_TITLE,language))}:</span><ul class="aa-sim-list">{names}</ul></div>'


def _render_html_pt(result,language='pt',show_references=True):
    esc=html.escape
    cards=[]
    for section,color,rows,total in report_sections(result):
        header=f'<div class="aa-band" style="background:{color}"><span>{esc(translate(section,language))}</span><b>{esc(percent(total,language))}</b></div>'
        body=''.join(f'<div class="aa-row"><i style="background:{color}"></i><div><strong>{esc(translate(r["source"],language))}</strong>'+
                     _similarity_markup(r,result,language)+
                     (f'<small>{esc(reference_description(r,result,language=language))}</small>' if show_references else '')+f'</div><b>{esc(percent(r["percent"],language))}</b></div>' for r in rows)
        cards.append(header+body)
    warnings=''.join(f'<li>{esc(x)}</li>' for x in result['warnings'])
    warning_box=f'<div class="aa-notice"><b>Qualidade do ajuste</b><ul>{warnings}</ul></div>' if warnings else ''
    unavailable=''.join(f'<p><strong>{esc(translate(x["label"],language))}</strong>: {esc(translate(x["reason"],language))}</p>' for x in result.get('unavailable_references',[]))
    unavailable_box=f'<div class="aa-notice">{unavailable}</div>' if unavailable else ''
    c=DARK_REPORT;sc=SIMILARITY_COLORS
    return f'''<!doctype html><html lang="pt-BR"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(result['name'])} — yAdmixture</title><style>
html,body{{margin:0;background:{c['canvas']};color:{c['ink']};color-scheme:dark}}
.aa-report{{--aa-muted:{c['muted']};--aa-high:{sc['high']};--aa-mid:{sc['mid']};--aa-low:{sc['low']};--aa-neutral:{sc['neutral']};font-family:Arial,sans-serif;background:{c['background']};color:{c['ink']};max-width:1100px;margin:0 auto;line-height:1.4;border:1px solid {c['edge']};border-radius:16px;overflow:hidden}}
.aa-head{{padding:32px 38px 26px}}.aa-head-top h1{{min-width:0;overflow-wrap:anywhere}}.aa-brand-wrap{{white-space:nowrap}}.aa-brand{{display:inline;white-space:nowrap;font-weight:800;letter-spacing:-.5px}}.aa-brand-y,.aa-brand-word{{color:{c['brand']}}}.aa-head h1{{font-size:34px;margin:0 0 8px;line-height:1.25}}.aa-head p{{color:var(--aa-muted);margin:7px 0}}.aa-head .aa-haplogroups{{font-size:20px;line-height:1.4;color:{c['ink']};margin-top:14px;overflow-wrap:anywhere}}
.aa-band{{display:flex;justify-content:space-between;gap:18px;padding:16px 38px;color:white;font-size:26px;font-weight:700}}.aa-band b{{white-space:nowrap;font-size:30px}}
.aa-row{{display:flex;align-items:flex-start;gap:22px;padding:18px 38px;border-bottom:1px solid {c['edge']}}}.aa-row i{{width:15px;height:15px;border-radius:50%;flex:none;margin-top:10px;outline:1px solid #ffffff40}}.aa-row div{{min-width:0}}.aa-row>div{{flex:1}}.aa-row strong{{font-size:25px;overflow-wrap:anywhere}}.aa-row b{{font-size:30px;white-space:nowrap}}.aa-clean .aa-row{{padding-top:14px;padding-bottom:14px}}.aa-row small{{display:block;color:var(--aa-muted);font-size:17px;margin-top:8px}}
.aa-similarity{{font-size:19px;line-height:1.38;margin-top:4px;margin-inline-start:.45rem;font-weight:600;overflow-wrap:anywhere}}.aa-sim-prefix{{display:block;color:var(--aa-muted);font-weight:400}}.aa-sim-list{{display:block;list-style:disc outside;margin:3px 0 0;padding-inline-start:1.5em}}.aa-sim-list li{{display:list-item;margin:0;padding:0}}.aa-sim-list li+li{{margin-top:1px}}.aa-sim-high{{color:var(--aa-high)}}.aa-sim-mid{{color:var(--aa-mid)}}.aa-sim-low{{color:var(--aa-low)}}.aa-sim-neutral{{color:var(--aa-neutral)}}
.aa-notice{{padding:18px 38px;background:#302217;color:#f8dca3;font-size:17px}}
@media(max-width:600px){{.aa-head,.aa-row,.aa-notice{{padding:16px 18px}}.aa-head h1{{font-size:25px}}.aa-head .aa-haplogroups{{font-size:16px}}.aa-band{{padding:14px 18px;font-size:20px}}.aa-row{{gap:12px}}.aa-row strong{{font-size:20px}}.aa-row b,.aa-band b{{font-size:23px}}.aa-similarity{{font-size:16px}}.aa-row small{{font-size:15px}}}}
</style><article class="aa-report{'' if show_references else ' aa-clean'}"><header class="aa-head">
<div class="aa-head-top"><h1>{esc(result['name'])} <span class="aa-brand-wrap">— <span class="aa-brand"><span class="aa-brand-y">y</span><span class="aa-brand-word">Admixture</span></span></span></h1></div><p class="aa-haplogroups"><strong>{esc(haplogroup_line(result,language))}</strong></p></header>
{warning_box}{''.join(cards)}{unavailable_box}</article></html>'''


def render_html(result, language='pt', show_references=True, embedded=False):
    from copy import deepcopy
    view=deepcopy(result)
    view['warnings']=[translate(w,language) for w in result['warnings']]
    markup = _render_html_pt(view,language,show_references=show_references)
    if embedded:
        # Keep the app theme native: never inject document-level CSS into it.
        markup = '<style>' + markup.split('<style>',1)[1].rsplit('</html>',1)[0]
        markup = markup.replace(f"html,body{{margin:0;background:{DARK_REPORT['canvas']};color:{DARK_REPORT['ink']};color-scheme:dark}}",'',1)
        markup = markup.replace('<article class="aa-report', '<article class="aa-report aa-live',1)
    return html_translation(markup,language,protected=[result['name']])


def save_png(result,path,language='pt',show_references=True):
    from report_png import render_png
    render_png(result,path,language,show_references,report_sections,percent,reference_description)

def export_result(result, folder,language='pt'):
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    (folder/'relatorio.html').write_text(render_html(result,language=language,show_references=False),encoding='utf-8')
    (folder/'resultado.json').write_text(json.dumps(dict(result,report_language=language,display_policy=dict(trace_below=TRACE_THRESHOLD,hidden_below=DISPLAY_THRESHOLD,trace_label=translate('Trace',language))),ensure_ascii=False,indent=2),encoding='utf-8')
    (folder/'modelo.json').write_text(json.dumps(dict(version=VERSION,**result['config']),ensure_ascii=False,indent=2))
    frame=pd.DataFrame(report_rows(result),columns=['source','section','report_section','percent','reference_n','populations']);frame['populations']=frame['populations'].map(';'.join)
    caribbean=cb.is_caribbean(result['config']['sources'])
    iberian_labels=PENINSULAR_LABELS+INSULAR_LABELS
    frame['source']=frame['source'].map(lambda name:translate(name,language)
                                        if caribbean or name in iberian_labels else name)
    frame['section']=frame['section'].map(lambda section:translate(section,language))
    frame['report_section']=frame['report_section'].map(lambda section:translate(section,language))
    frame.to_csv(folder/'percentuais.csv',index=False,na_rep='')
    recipe=result['config']['sources']
    if (tc.regional_model(recipe) or cb.is_caribbean(recipe) or any(s['label'] in INSULAR_LABELS for s in recipe)) and 'similarity' in result:
        table=tc.similarity_table(result,lambda text:translate(text,language))
        pd.DataFrame(table).convert_dtypes().to_csv(folder/'similaridade.csv',index=False,encoding='utf-8-sig')
    balance=[]
    tr=lambda key:translate(key,language)
    for src in result.get('reference_manifest',[]):
        details={e['id']:e for e in src.get('population_details',[])}
        for row in src.get('balance_groups',[]):
            entries=[details[p] for p in row['populations']]
            balance.append({tr('Fonte'):tr(src['label']),
                tr('População'):' / '.join(tr(e['label']) for e in entries),
                tr('Pessoas disponíveis'):sum(e.get('available_n',e['n']) for e in entries),
                tr('Pessoas selecionadas'):row['selected'],tr('Peso automático'):row['automatic'],
                tr('Peso no grupo'):row['weight']})
    if balance:
        pd.DataFrame(balance).to_csv(folder/'balanceamento.csv',index=False,encoding='utf-8-sig')
    pd.DataFrame(result['chromosomes']).to_csv(folder/'cromossomos.csv',index=False)
    save_png(result,folder/'ancestralidade.png',language=language,show_references=False)
    archive=folder.parent/(folder.name+'.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.iterdir()):
            if p.is_file():
                z.write(p,p.name)
    return archive

def simulated_raw(panel, seed=24):
    """Demonstration under the model's own assumptions; not external validation."""
    rng=np.random.default_rng(seed)
    sources=demonstration_sources(panel.catalog)
    P,_,_=panel.frequencies(sources)
    weights=np.array([.55,.35,.10])
    g=np.empty(len(P),dtype=np.int8)
    latent=rng.choice(3,size=2,p=weights)
    for i in range(len(P)):
        if i==0 or panel.z['chr'][i]!=panel.z['chr'][i-1]:
            latent=rng.choice(3,size=2,p=weights)
        else:
            keep=np.exp(-8*max(0,panel.z['map_morgans'][i]-panel.z['map_morgans'][i-1]))
            for h in range(2):
                if rng.random()>keep:
                    latent[h]=rng.choice(3,p=weights)
        g[i]=int(rng.random()<P[i,latent[0]])+int(rng.random()<P[i,latent[1]])
    lines=['# DEMONSTRAÇÃO SIMULADA — não é o DNA de uma pessoa', '# genome build 37',
           'rsid\tchromosome\tposition\tallele1\tallele2']
    for i in range(len(g)):
        a1,a2=panel.z['a1'][i],panel.z['a2'][i]
        a=a1 if g[i]>0 else a2; b=a1 if g[i]==2 else a2
        lines.append(f"{panel.z['rsid'][i]}\t{panel.z['chr'][i]}\t{panel.z['pos'][i]}\t{a}\t{b}")
    return ('\n'.join(lines)+'\n').encode()
