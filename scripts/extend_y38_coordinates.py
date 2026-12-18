"""Build an unambiguous marker crosswalk from pinned Yleaf hg38 SNP tables.

Match marker name, tree placement and both forward-strand alleles. No chain
liftover, coordinate offsets, complemented alleles, individual data or imputation.
"""
from collections import defaultdict
from pathlib import Path
import gzip,hashlib,json,re,sys
ROOT=Path(__file__).resolve().parents[1]/'referencias/haplogrupos'
COMMIT='063f17e5882a9b85179bac8c229153f57cb51a8f'
FILES={'new_positions.txt':('yfull','c249a86420fb115e12348253d7bdaed061887eb5c093ab3795a1569d74c0df90'),
 'isogg_positions_hg38.txt':('y','150332a8f39fd6d419676ad51c839d2644a7aa29223e5f38230d6eae4fe9de00')}

def build(folder):
 pairs=set();sources=[]
 for filename,(kind,digest) in FILES.items():
  raw=(Path(folder)/filename).read_bytes()
  if hashlib.sha256(raw).hexdigest()!=digest:raise ValueError('Unexpected hg38 source: '+filename)
  data=json.loads(gzip.decompress((ROOT/(kind+'.json.gz')).read_bytes()));nodes=data['nodes'];index=defaultdict(set)
  for pos,anc,der,node,name in data['markers']+data.get('approximate_major_markers',[]):
   index[(name,nodes[node][0],anc,der)].add(pos)
  for line in raw.decode().splitlines():
   chrom,name,group,pos,mutation,anc,der=line.split('\t')
   if chrom.lower() not in ('chry','y') or len(anc)!=1 or len(der)!=1 or anc==der or anc not in 'ACGT' or der not in 'ACGT':continue
   if kind=='y' and group.endswith('~'):
    match=re.fullmatch(r'([B-T])(?:[0-9][A-Za-z0-9]*)?~',group)
    if not match:continue
    group=match[1]
   positions=index.get((name,group,anc,der),set())
   if len(positions)==1:pairs.add((int(pos),next(iter(positions)),anc,der))
  sources.append(dict(url=f'https://github.com/genid/Yleaf/blob/{COMMIT}/yleaf/data/hg38/{filename}',sha256=digest))
 forward=defaultdict(set);reverse=defaultdict(set)
 for p38,p37,anc,der in pairs:
  forward[p38].add((p37,anc,der));reverse[p37].add((p38,anc,der))
 rows=sorted((p38,*next(iter(options))) for p38,options in forward.items() if len(options)==1 and len(reverse[next(iter(options))[0]])==1)
 return dict(source='Yleaf hg38/hg19 marker crosswalk, commit '+COMMIT,markers=rows,source_files=sources,
  policy='one-to-one positions, identical marker name, placement and forward alleles; ambiguous/recurrent mappings excluded; explicit observed alleles only')

def extend(folder):
 data=build(folder);path=ROOT/'y38.json.gz';path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
 mp=ROOT/'manifesto.json';m=json.loads(mp.read_text());m['sha256'][path.name]=hashlib.sha256(path.read_bytes()).hexdigest();m['paternal_build38']=dict(mapped_positions=len(data['markers']),source_commit=COMMIT,method=data['policy']);mp.write_text(json.dumps(m,indent=2)+'\n')
 print(json.dumps(dict(mapped_positions=len(data['markers']),compressed_bytes=path.stat().st_size)))
if __name__=='__main__':extend(sys.argv[1])
