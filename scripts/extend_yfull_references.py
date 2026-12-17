"""Build a pinned, independent YFull v14 reference from Yleaf's public tables.

Usage: python scripts/extend_yfull_references.py /path/to/tree.json /path/to/new_positions.txt
No personal RAW is an input. Original ISOGG and mitochondrial references stay intact.
"""
from collections import deque,Counter
from pathlib import Path
import gzip,hashlib,json,sys

ROOT=Path(__file__).resolve().parents[1]/'referencias'/'haplogrupos'
COMMIT='063f17e5882a9b85179bac8c229153f57cb51a8f'
TREE_SHA256='b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86'
MARKERS_SHA256='1c259a8a093fbe11a604ad971c5002d5bf1e7b579fec9fa0b641c2979ef96af0'


def build(tree_bytes,marker_bytes):
    if hashlib.sha256(tree_bytes).hexdigest()!=TREE_SHA256 or hashlib.sha256(marker_bytes).hexdigest()!=MARKERS_SHA256:
        raise ValueError('Reference files do not match the pinned public Yleaf snapshot')
    tree=json.loads(tree_bytes)
    parent={}
    for node,children in tree.items():
        for child in children:
            if child in parent:raise ValueError('Duplicate tree parent: '+child)
            parent[child]=node
    roots=set(tree)-set(parent)
    if len(roots)!=1:raise ValueError('Expected one tree root')
    queue=deque([(roots.pop(),-1)]);nodes=[];index={}
    while queue:
        node,p=queue.popleft()
        if node in index:raise ValueError('Tree cycle')
        index[node]=len(nodes);nodes.append([node,p])
        queue.extend((child,index[node]) for child in sorted(tree.get(node,[])))
    if set(index)!=set(tree)|set(parent):raise ValueError('Disconnected tree')
    markers=set();excluded=Counter()
    for line in marker_bytes.decode().splitlines():
        fields=line.split('\t')
        if len(fields)!=7:raise ValueError('Unexpected marker columns')
        chrom,name,node,pos,mutation,anc,der=fields
        if node not in index:raise ValueError('Marker outside tree: '+node)
        if chrom.lower() not in ('chry','y'):raise ValueError('Unexpected chromosome')
        if len(anc)!=1 or len(der)!=1 or anc not in 'ACGT' or der not in 'ACGT' or anc==der:
            excluded['non_biallelic_snp']+=1;continue
        pos=int(pos)
        if not 2649520<pos<59034050:
            excluded['outside_msy']+=1;continue
        markers.add((pos,anc,der,index[node],name))
    return dict(source='Yleaf / YFull v14 hg19, commit '+COMMIT,nodes=nodes,markers=sorted(markers),
        source_files=dict(tree=dict(url=f'https://github.com/genid/Yleaf/blob/{COMMIT}/yleaf/data/hg_prediction_tables/tree.json',sha256=TREE_SHA256),
            markers=dict(url=f'https://github.com/genid/Yleaf/blob/{COMMIT}/yleaf/data/hg19/new_positions.txt',sha256=MARKERS_SHA256)),
        exclusions=dict(excluded),policy='Independent tree, forward-strand b37 observed biallelic MSY SNPs only; recurrent incompatible positions excluded by classifier; no imputed ancestral calls')


def extend(tree_file,markers_file):
    data=build(Path(tree_file).read_bytes(),Path(markers_file).read_bytes())
    path=ROOT/'yfull.json.gz';path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    manifest_path=ROOT/'manifesto.json';manifest=json.loads(manifest_path.read_text());manifest['sha256'][path.name]=hashlib.sha256(path.read_bytes()).hexdigest()
    manifest['expansion']=dict(name='YFull v14 independent reference',source_commit=COMMIT,nodes=len(data['nodes']),marker_records=len(data['markers']),unique_marker_positions=len({m[0] for m in data['markers']}))
    manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(nodes=len(data['nodes']),marker_records=len(data['markers']),compressed_bytes=path.stat().st_size)))

if __name__=='__main__':extend(*sys.argv[1:])
