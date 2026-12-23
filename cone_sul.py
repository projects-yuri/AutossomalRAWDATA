"""Southern Cone colonial comparison, with explicit ancient reference caveats."""
import base64
import hashlib
import json
import zlib
import numpy as np

CONE_SUL_MODERN = "Cone Sul — Modelo Moderno (Imigrantes Controlados)"
CONE_SUL_COLONIAL = 'Cone Sul — Modelo Colonial Padrão'
CONE_SUL_NATIVE_LABEL = 'Indígenas do Cone Sul'
CONE_SUL_IBERIAN_LABEL = 'Península Ibérica — Espanha'
CONE_SUL_INSULAR_LABEL = 'Ibérico Insular'
CONE_SUL_NATIVE = ['ConeSul_Chile_Precolonial', 'ConeSul_Argentina_Precolonial', 'ConeSul_Uruguay_Precolonial']
CONE_SUL_NOTE = ('Modelo colonial experimental: referências indígenas pré-coloniais do Chile, Argentina e Uruguai; '
    'o Uruguai tem apenas um indivíduo independente de baixa cobertura, usado quando medido e sem classificação de similaridade. '
    'Canárias e Baleares representam o Ibérico Insular. As afinidades não determinam nacionalidade ou origem familiar.')
CONE_SUL_MODERN_NOTE = ('Modelo moderno experimental: mantém o painel colonial do Cone Sul e acrescenta fontes de imigração '
    'controladas, com até seis referências por grupo, aproximadamente um quarto das 27 referências ibéricas. '
    'Sem França; Alemanha e Europa Central têm cinco referências (quatro alemãs e uma tcheca). '
    'Esse limite é amostral e não limita os percentuais estimados.')
CONE_SUL_ANCIENT_WARNING = ('Referências indígenas antigas e pseudo-haploides; somente transversões foram usadas. '
    'O Uruguai tem uma única referência independente de baixa cobertura. Resultados são exploratórios.')

def colonial_sources(source):
    mena='Ásia Ocidental e Norte da África'
    afr='Subsaariano'
    return [
        source(CONE_SUL_IBERIAN_LABEL,['IberiaV66_Spanish','Spanish_Andalucia.HO','Spanish_Galicia.HO'],'Europeu'),
        source(CONE_SUL_INSULAR_LABEL,['IBS_CanaryIslands.HO','Spanish_Baleares.HO','Spanish_Menorca.HO'],'Europeu'),
        source('Golfo da Guiné',['ConeSul_Yoruba5','ConeSul_Esan3'],afr),
        source('Senegâmbia & Mandingas',['ConeSul_Mandenka3'],afr),
        source('Bantos Ocidentais',['Kongo.DG','Semo2019_Ganguela'],afr),
        source('Bantos Orientais',['ConeSul_BantuKenya3','Luhya.HO'],afr),
        source('Caçadores-coletores da África Central',['ConeSul_Mbuti3'],afr),
        source('Caçadores-coletores da África Austral',['ConeSul_Juhoan2'],afr),
        source(CONE_SUL_NATIVE_LABEL,CONE_SUL_NATIVE,'Indígena americano',optional_populations=[CONE_SUL_NATIVE[-1]]),
        source('Norte da África',['ConeSul_Moroccan4','Mozabite_Controlled3.HO','Algerian_Controlled3.HO'],mena,
            optional_populations=['Mozabite_Controlled3.HO','Algerian_Controlled3.HO']),
        source('Judeu Sefardita — MENA & Europa',['ConeSul_TurkishJew4'],mena),
    ]

MODERN_IMMIGRANT_POOLS = {
    'Península Itálica & Mediterrâneo': ['Italian_Lombardy.HO','ConeSul_ItalianCampania3'],
    'Alemanha & Europa Central': ['German_Controlled4_GSE73996','ConeSul_Czech1'],
    'Povos Eslavos & Polacos': ['Polish.DG','Ukrainian_Lviv.HO'],
    'Judeu Ashkenazi': ['Jew_Ashkenazi_Restricted4.HO'],
}
def modern_sources(source):
    result=colonial_sources(source)
    immigrants=[source(label,pops,'Europeu',
        optional_populations=['German_Controlled4_GSE73996'] if label=='Alemanha & Europa Central' else None)
        for label,pops in MODERN_IMMIGRANT_POOLS.items()]
    return result[:2]+immigrants+result[2:]

def has_ancient_sources(catalog, sources):
    return any(catalog[p].get('ploidy') == 1 for s in sources for p in s['populations'])

def transversion_mask(z):
    a,b=np.char.upper(z['a1'].astype(str)),np.char.upper(z['a2'].astype(str))
    purines=np.isin(a,['A','G']); purines_b=np.isin(b,['A','G'])
    return np.isin(a,['A','C','G','T']) & np.isin(b,['A','C','G','T']) & (purines != purines_b)

def load_cone_sul(folder,z,catalog,manifest):
    _load_counts(folder,z,catalog,manifest,'cone_sul_counts.json','cone_sul',CONE_SUL_NATIVE)
    _load_counts(folder,z,catalog,manifest,'cone_sul_immigrants.json','cone_sul_immigrants',['ConeSul_ItalianCampania3','ConeSul_FrenchBrittany6'])
    _load_counts(folder,z,catalog,manifest,'cone_sul_czech.json','cone_sul_czech',['ConeSul_Czech1'])

def _load_counts(folder,z,catalog,manifest,filename,key,required):
    doc=json.loads((folder/filename).read_text())
    if doc['parent_panel_sha256']!=manifest['panel_sha256'] or doc['source_bed_sha256']!=manifest['bed_sha256'] or doc['marker_count']!=len(z['rsid']):
        raise ValueError(f'Extensão do painel incompatível: {filename}.')
    raw=zlib.decompress(base64.b64decode(doc.pop('data'),validate=True))
    if hashlib.sha256(raw).hexdigest()!=doc['data_sha256']:
        raise ValueError(f'Contagens alteradas: {filename}.')
    entries=doc['cohorts']
    ids=[p['id'] for p in entries]
    if len(ids)!=len(set(ids)) or set(ids)&set(z['populations']) or not set(required)<=set(ids):
        raise ValueError(f'Referências inválidas: {filename}.')
    data=np.frombuffer(raw,dtype=np.uint8).reshape(len(z['rsid']),2*len(entries)).astype(np.int64)
    ac,called=data[:,::2],data[:,1::2]
    index={p:i for i,p in enumerate(z['populations'])}
    for j,p in enumerate(entries):
        if (called[:,j]>p['n']).any() or (ac[:,j]>2*called[:,j]).any():
            raise ValueError(f'Contagens impossíveis: {filename}.')
        if p.get('ploidy')==1 and (ac[:,j]%2).any():
            raise ValueError('Codificação pseudo-haploide inválida.')
        if p.get('subset_of'):
            i=index[p['subset_of']]
            a=z['ac'][:,i].astype(np.int64);c=z['called'][:,i].astype(np.int64)
            if (ac[:,j]>a).any() or (called[:,j]>c).any() or (2*called[:,j]-ac[:,j]>2*c-a).any():
                raise ValueError(f'Subamostra inconsistente: {filename}.')
    z['ac']=np.column_stack([z['ac'],ac.astype(z['ac'].dtype)])
    z['called']=np.column_stack([z['called'],called.astype(z['called'].dtype)])
    z['populations']=np.append(z['populations'],ids)
    catalog.extend(entries);catalog.sort(key=lambda p:p['id'])
    manifest['n_populations']=len(catalog)
    manifest['n_individuals']=sum(p['n'] for p in catalog)
    manifest[key]=doc
