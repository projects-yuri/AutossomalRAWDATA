"""Import an explicitly experimental seven-person omission control, not a QC filter."""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from ancestralidade import Panel
from controle_ashkenazi import ashkenazi_leave_one_out_panels,ASH_POPULATION

POPULATION='Jew_Ashkenazi_Omit06.HO'

def extend(prefix):
    folder=ROOT/'referencias';panel=Panel(folder)
    if POPULATION in panel.index:raise ValueError('Omission control already imported')
    variant,heldout=next((p,h) for p,h in ashkenazi_leave_one_out_panels(panel,prefix) if h['index']==6)
    j=panel.index[ASH_POPULATION]
    data={k:v.copy() for k,v in panel.z.items()}
    data['ac']=np.column_stack([data['ac'],variant.z['ac'][:,j]])
    data['called']=np.column_stack([data['called'],variant.z['called'][:,j]])
    data['populations']=np.append(data['populations'],POPULATION)
    catalog=panel.catalog+[dict(id=POPULATION,label='Ashkenazi — omissão experimental da referência 6 (7)',
        region='Europeu',n=7,subset_of=ASH_POPULATION,source='AADR v66 — verified original HO counts',
        omitted_reference_index=6,
        omitted_reference_id_sha256=variant.manifest['temporary_reference_variant']['removed_id_sha256'],
        selection_reason='Explicit sensitivity control, not independent quality exclusion or validated ancestry refinement')]
    catalog.sort(key=lambda x:x['id'])
    path=folder/'painel_contagens.npz';np.savez_compressed(path,**data)
    (folder/'populacoes.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2))
    pd.DataFrame(catalog).to_csv(folder/'populacoes.csv',index=False)
    manifest=panel.manifest.copy()
    manifest.update(version='1.26.0',n_populations=len(catalog),n_individuals=sum(p['n'] for p in catalog),
        panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    manifest['ashkenazi_omission_control']=dict(id=POPULATION,subset_of=ASH_POPULATION,n=7,
        parent_panel_sha256=panel.manifest['panel_sha256'],
        source_bed_sha256=panel.manifest['bed_sha256'],parent_counts_verified=True,
        omitted_reference_index=6,
        omitted_reference_id_sha256=variant.manifest['temporary_reference_variant']['removed_id_sha256'],
        note='Seven existing references, not seven new people. Experimental omission control; no quality failure established, no target percentage guaranteed. Parent remains default and cannot be selected with subset.')
    (folder/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))

if __name__=='__main__':extend(sys.argv[1])
