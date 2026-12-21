"""Verified, optional published allele-frequency supplement; not DNA genotypes."""
import csv,hashlib,json
import numpy as np

DEFAULT_AMAZON_FREQUENCIES=['Amazon2020_'+code for code in ('AKW','ARA','ARW','KAY','WPI','ZOE')]
ALL_AMAZON_FREQUENCIES=['Amazon2020_'+code for code in ('AKW','ARA','ARW','AST','AWA','KAY','WPI','ZOE')]
# Conservative fixed prior weight, one diploid-equivalent per measured cohort;
# not actual observed allele counts or an estimate of per-locus sample size.
EFFECTIVE_ALLELE_WEIGHT=2.0

def load_amazon_frequencies(folder,z,panel_sha):
    metadata=json.loads((folder/'amazon2020_manifest.json').read_text())
    table=folder/'amazon2020_frequencies.tsv'
    if metadata['parent_panel_sha256']!=panel_sha or hashlib.sha256(table.read_bytes()).hexdigest()!=metadata['table_sha256']:
        raise ValueError('A tabela de frequências amazônicas foi alterada ou não corresponde ao painel.')
    catalog={c['id']:c for c in metadata['cohorts']}
    if list(catalog)!=ALL_AMAZON_FREQUENCIES:raise ValueError('Coortes amazônicas inválidas.')
    idx={str(rs):i for i,rs in enumerate(z['rsid'])}
    af={k:np.full(len(z['rsid']),np.nan) for k in catalog}
    seen=set()
    with table.open(encoding='utf-8',newline='') as stream:
        for row in csv.DictReader(stream,delimiter='\t'):
            i=idx[row['rsid']]
            if i in seen or (int(row['chrom']),int(row['pos']),row['a1'],row['a2'])!=(z['chr'][i],z['pos'][i],z['a1'][i],z['a2'][i]):
                raise ValueError('Marcador amazônico incompatível ou duplicado.')
            seen.add(i)
            for k,c in catalog.items():
                v=row[c['code']]
                if v!='':
                    f=float(v)
                    if not np.isfinite(f) or not 0<=f<=1:raise ValueError('Frequência alélica inválida.')
                    af[k][i]=f
    if len(seen)!=metadata['matched_loci'] or any(np.isfinite(af[k]).sum()!=c['matched_loci'] for k,c in catalog.items()):
        raise ValueError('Contagem de marcadores amazônicos incompatível.')
    return af,catalog,metadata

def mix_published_frequencies(ac,called,af,selected):
    """Return frequency estimate, preserving observed counts and denominator."""
    numerator=ac+0.5; denominator=2*called+1
    for k in selected:
        f=af[k];measured=np.isfinite(f)
        numerator=numerator+np.where(measured,EFFECTIVE_ALLELE_WEIGHT*f,0.)
        denominator=denominator+EFFECTIVE_ALLELE_WEIGHT*measured
    return numerator/denominator
