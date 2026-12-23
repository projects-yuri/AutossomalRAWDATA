"""Check aggregate consistency on the public AADR v66 HO subset.

No sample identifiers, alleles or per-sample estimates are written.
Run: python scripts/audit_y_panel.py <plink-prefix> <janno-file>
"""
from collections import Counter,defaultdict
import csv,hashlib,json,re,sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
import haplogrupos as h


def subset(prefix,janno):
    prefix=Path(prefix)
    manifest=json.loads((ROOT/'referencias/manifesto.json').read_text())
    if hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()!=manifest['bed_sha256']:
        raise ValueError('Expected the pinned public reference subset.')
    expected={prefix.with_suffix('.bim'):'6330a538f0e95230c97654b009fce6c938335d0a612cae228e43a84c1cb539c4',
              prefix.with_suffix('.fam'):'63435fc7d723423df31c6a60e9a7b6f9a4f57028041fb811769cf14dfa303451',
              Path(janno):'f7f88a791a8ab13e9c09b46276fca62eebbbb2b0e66f7f758376b59304649410'}
    if any(hashlib.sha256(path.read_bytes()).hexdigest()!=digest for path,digest in expected.items()):
        raise ValueError('Different marker map, sample ordering or annotations')
    with prefix.with_suffix('.fam').open() as handle:
        ids=[row.split()[1] for row in handle]
    with prefix.with_suffix('.bim').open() as handle:
        loci=[row.split() for row in handle]
    with Path(janno).open() as handle:
        anno={r['Poseidon_ID']:r for r in csv.DictReader(handle,delimiter='\t')}
    if len(ids)!=len(set(ids)) or not anno.keys()<=set(ids):raise ValueError('Check public sample metadata')
    bed=np.memmap(prefix.with_suffix('.bed'),mode='r',dtype=np.uint8,offset=3,shape=(len(loci),(len(ids)+3)//4))
    indexes=np.arange(len(ids))
    cols={}
    markers=[h.paternal_markers(kind) for kind in ('y','yfull')]
    for i,(chrom,rs,cm,pos,a,b) in enumerate(loci):
        if chrom!='24' or not 2649520<int(pos)<59034050:continue
        p=int(pos)
        if not any(p in m and set(m[p][0][:2])=={a,b} for m in markers):continue
        if p in cols:raise ValueError('Overlapping public loci')
        bits=(bed[i,indexes//4]>>(2*(indexes%4)))&3
        cols[p]=np.array([a,'','',b])[bits]
    keep={}
    for i,label in enumerate(ids):
        if label not in anno:continue
        row=anno[label]
        # Use one record per public individual with a named major group.
        # Exclude deep backbone letters that can be ancestral to other major groups.
        annotated=row['AADR_Y_Haplogroup_ISOGG']
        if not re.fullmatch(r'[BCDEGHIJLMNOQRST](?:[0-9][0-9a-z]*)?',annotated):continue
        individual=row['AADR_Individual_ID']
        if individual in ('','..','n/a'):continue
        calls={p:str(v[i]) for p,v in cols.items() if v[i]}
        if len(calls)<10:continue
        if individual not in keep or len(calls)>len(keep[individual][1]):
            keep[individual]=(annotated,calls)
    return len(cols),list(keep.values())


def audit(prefix,janno):
    n,records=subset(prefix,janno)
    counts=Counter()
    by_support=defaultdict(Counter)
    for annotated,calls in records:
        r=h.paternal_expanded(calls)
        name=r.get('haplogroup') or ''
        if not name:
            counts['unresolved']+=1
        elif not re.match(r'^[BCDEGHIJLMNOQRST](?:[0-9-]|$)',name):
            counts['other_or_backbone']+=1
        else:
            state='same_major_group' if name[0]==annotated[0] else 'different_major_group'
            counts[state]+=1
            support=sum(x.get('status')=='estimated' for x in r['analyses'].values())
            by_support[support][state]+=1
    return dict(usable_panel_positions=n,individuals=len(records),counts=dict(sorted(counts.items())),by_support=by_support)


if __name__=='__main__':print(json.dumps(audit(*sys.argv[1:]),indent=2))
