"""Validated count extension to the pinned base panel; no fabricated persons."""
import base64, hashlib, json, zlib
import numpy as np

CONTROLLED_NORTH_AFRICAN=['Mozabite_Controlled3.HO','Algerian_Controlled3.HO']
NORTH_AFRICAN_POPULATIONS=['Moroccan.HO']+CONTROLLED_NORTH_AFRICAN

def load_north_africa(folder,z,catalog,manifest):
    doc=json.loads((folder/'north_africa_controlled.json').read_text())
    if (doc['parent_panel_sha256']!=manifest['panel_sha256'] or
        doc['source_bed_sha256']!=manifest['bed_sha256'] or
        doc['marker_count']!=len(z['rsid'])):
        raise ValueError('Contagens do Norte da África incompatíveis com o painel.')
    raw=zlib.decompress(base64.b64decode(doc.pop('data'),validate=True))
    if hashlib.sha256(raw).hexdigest()!=doc['data_sha256']:
        raise ValueError('Contagens do Norte da África alteradas.')
    data=np.frombuffer(raw,dtype=np.uint8).reshape(len(z['rsid']),4).astype(np.int64)
    entries=doc['cohorts']
    if [x['id'] for x in entries]!=CONTROLLED_NORTH_AFRICAN or any(x['n']!=3 for x in entries):
        raise ValueError('Coortes do Norte da África inválidas.')
    ac=data[:,::2];called=data[:,1::2]
    if (ac>2*called).any() or (called>3).any():
        raise ValueError('Contagens impossíveis.')
    index={p:i for i,p in enumerate(z['populations'])}
    for k,entry in enumerate(entries):
        if entry['id'] in index:raise ValueError('Referência duplicada.')
        if entry.get('subset_of'):
            i=index[entry['subset_of']]
            a=z['ac'][:,i].astype(np.int64);c=z['called'][:,i].astype(np.int64)
            if ((ac[:,k]>a).any() or (called[:,k]>c).any() or
                (2*called[:,k]-ac[:,k]>2*c-a).any()):
                raise ValueError('Subamostra inconsistente com a população original.')
    z['ac']=np.column_stack([z['ac'],ac.astype(z['ac'].dtype)])
    z['called']=np.column_stack([z['called'],called.astype(z['called'].dtype)])
    z['populations']=np.append(z['populations'],CONTROLLED_NORTH_AFRICAN)
    catalog.extend(entries);catalog.sort(key=lambda p:p['id'])
    manifest['base_n_populations']=manifest['n_populations']
    manifest['base_n_individuals']=manifest['n_individuals']
    manifest['n_populations']=len(catalog)
    # Existing catalog totals count alternative subset views, not unique people.
    manifest['n_individuals']=sum(p['n'] for p in catalog)
    manifest['north_africa_controlled']=doc
