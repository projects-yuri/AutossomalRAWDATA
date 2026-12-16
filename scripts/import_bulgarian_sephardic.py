"""Import the six Bulgarian Sephardic samples in GEO GSE21478 (GPL8887).

For NON-palindromic biallelic SNPs, Illumina allele A denotes A/T and B
denotes C/G, invariant under complementation (Illumina Knowledge #1521).
Require exact rsID and uniquely lifted hg18 -> hg19 position agreement.
Unknown calls and ambiguous alleles are uncalled, never imputed. Original
sample genotypes remain outside the app repository; only counts are saved.
"""
from pathlib import Path
import hashlib,json,sys
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
ACCESSIONS={
 'GSM536658':'8ae1b3f7838987d049042564173e29ed411d7a1bff89d5ff1a4bb24d0d535b55',
 'GSM536659':'bb6513a7370fd120573ab46db5dd83f66343ac487b47827174f9ffc60756c17e',
 'GSM536660':'0faf03246638854a0504d7abb3c0733a2c33dbc32c8580f3b5e5272805926429',
 'GSM536661':'d77bff436d77108bcd16c158c13e043c147d13bfcea35f471f095df46f8715de',
 'GSM536662':'8e9e6a6bde486ac96c248157baed0711cd359da7ec45edc4234bc261ac9ab53d',
 'GSM536663':'9d0043a219fd89633c4dabdc0f4e83f70e42246c9b7deed87912c7f3d2511f6d'}
POPULATION='Sephardic_Bulgaria_GSE21478'
PLATFORM_SHA256='da66d3b383ae456a4cd1a72cfac9679fa07076f459015d2b0bd7804142868f6b'


def ab_dosage(call,a1,a2):
    if len(a1)!=1 or len(a2)!=1 or set((a1,a2)) not in (
            {'A','C'},{'A','G'},{'T','C'},{'T','G'}):return -1
    if call=='AB' or call=='BA':return 1
    if call not in ('AA','BB'):return -1
    return 2 if (call=='AA')==(a1 in 'AT') else 0


def sample_calls(path,acc,target,alleles):
    calls=np.full(len(alleles),-1,dtype=np.int8)
    text=path.read_text();head=text.split('!sample_table_begin',1)[0]
    if ('!Sample_geo_accession = '+acc) not in head or 'bul Human610' not in head:
        raise ValueError('Unexpected sample metadata: '+acc)
    if '!Sample_platform_id = GPL8887' not in head or '!sample_table_end' not in text:
        raise ValueError('Unexpected or incomplete sample platform')
    body=text.split('!sample_table_begin',1)[1].split('!sample_table_end',1)[0].strip().splitlines()
    seen=set()
    for line in body[1:]:
        fields=line.split('\t',2);rs=fields[0]
        if rs not in target:continue
        if rs in seen:raise ValueError('Duplicate source marker: '+rs)
        seen.add(rs);i=target[rs];calls[i]=ab_dosage(fields[1],*alleles[i])
    return calls


def extend(folder,chain,prefix):
    from pyliftover import LiftOver
    folder,chain,prefix=Path(folder),Path(chain),Path(prefix)
    ref=ROOT/'referencias';path=ref/'painel_contagens.npz'
    manifest=json.loads((ref/'manifesto.json').read_text())
    catalog=json.loads((ref/'populacoes.json').read_text())
    if any(p['id']==POPULATION for p in catalog):return
    if hashlib.sha256(path.read_bytes()).hexdigest()!=manifest['panel_sha256']:
        raise ValueError('Panel checksum mismatch')
    if hashlib.sha256(chain.read_bytes()).hexdigest()!='f1e57673d8f306ea4ed1553ea5fc2001b3cc3d149eef501fc97305b3b3e2a9d6':
        raise ValueError('Chain checksum mismatch')
    with np.load(path,allow_pickle=False) as z:data={k:z[k] for k in z.files}
    index={rs:i for i,rs in enumerate(data['rsid'])};lifter=LiftOver(str(chain));target={}
    if hashlib.sha256((folder/'platform.soft').read_bytes()).hexdigest()!=PLATFORM_SHA256:
        raise ValueError('GPL8887 checksum mismatch')
    with (folder/'platform.soft').open() as f:
        for line in f:
            if line.startswith('!platform_table_begin'):break
        platform=pd.read_csv(f,sep='\t',comment='!',dtype=str)
    overlap=platform[platform.ID.isin(index)]
    for row in overlap.itertuples(index=False):
        i=index[row.ID];m=lifter.convert_coordinate('chr'+row.Chr,int(row.MapInfo)-1)
        if (len(m or [])==1 and m[0][0]=='chr'+str(data['chr'][i]) and m[0][1]+1==data['pos'][i]
                and ab_dosage('AB',data['a1'][i],data['a2'][i])>=0):target[row.ID]=i
    if len(target)<5000 or len(target)/len(overlap)<.95:
        raise ValueError('Insufficient exact coordinate/allele support')
    alleles=list(zip(data['a1'],data['a2']));calls=[]
    for acc,sha in ACCESSIONS.items():
        p=folder/(acc+'.soft')
        if hashlib.sha256(p.read_bytes()).hexdigest()!=sha:raise ValueError('Sample hash mismatch: '+acc)
        g=sample_calls(p,acc,target,alleles)
        if np.count_nonzero(g>=0)/len(target)<.9:raise ValueError('Low call rate: '+acc)
        calls.append(g)
    calls=np.array(calls)
    # Duplicate check against the original source genotypes and within the new
    # cohort, on a deterministic, widely spaced subset of typed loci.
    if hashlib.sha256(prefix.with_suffix('.bed').read_bytes()).hexdigest()!=manifest['bed_sha256']:
        raise ValueError('Original reference BED mismatch')
    fam=pd.read_csv(prefix.with_suffix('.fam'),sep=r'\s+',header=None,dtype=str)
    bim=pd.read_csv(prefix.with_suffix('.bim'),sep=r'\s+',header=None)
    original_rows=np.flatnonzero(bim[0].between(1,22))
    for col,key in [(1,'rsid'),(0,'chr'),(3,'pos'),(4,'a1'),(5,'a2')]:
        if not np.array_equal(bim[col].to_numpy()[original_rows],data[key]):raise ValueError('Original marker mismatch')
    selected=np.array(sorted(target.values()))[::max(1,len(target)//1000)][:1000]
    bed=np.memmap(prefix.with_suffix('.bed'),dtype=np.uint8,offset=3,shape=(len(bim),(len(fam)+3)//4))
    ids=np.arange(len(fam));bits=(bed[np.ix_(original_rows[selected],ids//4)]>>(2*(ids%4)))&3
    original=np.array([2,-1,1,0],dtype=np.int8)[bits]
    for j,g in enumerate(calls):
        actual=g[selected,None];valid=(actual>=0)&(original>=0)
        n=valid.sum(0);diff=((actual!=original)&valid).sum(0)
        if np.any((n>=700)&(diff/np.maximum(n,1)<.005)):
            raise ValueError('A source sample is already represented in the original data')
        for previous in calls[:j]:
            valid=(g>=0)&(previous>=0)
            if np.count_nonzero(valid)>700 and np.mean(g[valid]!=previous[valid])<.005:
                raise ValueError('Duplicate new samples')
    data['ac']=np.column_stack([data['ac'],np.where(calls>=0,calls,0).sum(0).astype(np.uint16)])
    data['called']=np.column_stack([data['called'],(calls>=0).sum(0).astype(np.uint16)])
    data['populations']=np.append(data['populations'],POPULATION)
    np.savez_compressed(path,**data)
    catalog.append(dict(id=POPULATION,label='Sephardic Jewish Bulgaria — Balkans',region='Europeu',n=len(calls),
        source='Behar et al. 2010; GEO GSE21478; six Bulgarian Sephardic samples',
        source_url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE21478'))
    catalog.sort(key=lambda p:p['id'])
    (ref/'populacoes.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2))
    pd.DataFrame(catalog).drop(columns=['deduplication'],errors='ignore').to_csv(ref/'populacoes.csv',index=False)
    manifest.update(version='1.13.0',n_populations=len(catalog),n_individuals=sum(p['n'] for p in catalog),
        panel_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    manifest['bulgarian_sephardic_extension']=dict(population=POPULATION,n=len(calls),sample_sha256=ACCESSIONS,
        platform_sha256=hashlib.sha256((folder/'platform.soft').read_bytes()).hexdigest(),
        eligible_exact_loci=len(target),source_overlap=len(overlap),
        duplicate_check='1000 deterministic typed loci vs all original genotypes; >=700 shared calls, <0.5% discordance rejected',
        allele_rule='Nonpalindromic Illumina A=A/T, B=C/G only; rsID and unique hg18->hg19 coordinate match; no imputation',
        allele_rule_source='https://knowledge.illumina.com/microarray/general/microarray-general-reference_material-list/000001521')
    (ref/'manifesto.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2))
    print(json.dumps(manifest['bulgarian_sephardic_extension'],indent=2))


if __name__=='__main__':extend(*sys.argv[1:])
