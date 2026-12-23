"""Read observed Y/MT calls from consumer arrays and one-sample VCFs."""
import csv
import io
import re
from collections import Counter

BASES = frozenset('ACGT')
MSY = {'37': (2649520, 59034050), '38': (2781479, 56887903)}
MIN_VCF_DP, MIN_VCF_GQ = 5, 20
CHROMS = {'24':'Y', 'Y':'Y', '26':'MT', 'MT':'MT', 'M':'MT',
          'NC_012920.1':'MT', 'NC_000024.9':'Y', 'NC_000024.10':'Y'}
VCF_HEADER = ['#CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT']


def file_header(text):
    """Only leading metadata is authoritative. Never scan a sample's alleles."""
    headers=[]
    for line in io.StringIO(text):
        line=line.strip().lstrip('\ufeff')
        if not line:
            continue
        if not line.startswith('#'):
            break
        headers.append(line)
    return '\n'.join(headers)


def declared_builds(header):
    header='\n'.join(x for x in header.splitlines() if not x.startswith('#CHROM\t'))
    builds=set(re.findall(r'(?i)(?:GRCh|NCBI\s*build|genome\s*build|build|\bb)\s*[:=]?\s*(3[6-9])\b',header))
    for hg in re.findall(r'(?i)hg(18|19|37|38)\b',header):
        builds.add({'18':'36','19':'37'}.get(hg,hg))
    for acc,build in [('NC_000024.9','37'),('NC_000024.10','38')]:
        if acc in header:builds.add(build)
    return builds


def is_vcf(header):
    return any(line.startswith('##fileformat=VCF') or line.split('\t')[:8]==VCF_HEADER[:8]
               for line in header.splitlines())


def _raw_layout(row):
    names=[re.sub('[^A-Z0-9]','',x.upper()) for x in row]
    def find(*labels):
        return next((i for i,name in enumerate(names) if name in labels),None)
    chrom=find('CHROMOSOME','CHROM','CHR','CROMOSSOMO','CROMOSOMA')
    pos=find('POSITION','POS','POSICAO','POSICION','BP')
    gt=find('GENOTYPE','GENOTIPO','RESULT','RESULTADO','CALL','ALLELES','GT')
    a,b=find('ALLELE1','ALELO1'),find('ALLELE2','ALELO2')
    if None not in (chrom,pos):
        if gt is not None:return chrom,pos,(gt,)
        if a is not None and b is not None:return chrom,pos,(a,b)
    return None


def _vcf_call(row,stats):
    """Use the explicit sample GT only. Never expand gVCF reference blocks."""
    if len(row)!=10:
        stats['invalid_rows']+=1
        return None
    ref,alt=row[3].upper(),row[4].upper()
    if row[6] not in ('PASS','.') or re.search(r'(?:^|;)END=',row[7]):
        stats['filtered_rows']+=1
        return None
    fields=row[8].split(':')
    sample=row[9].split(':')
    if len(fields)!=len(set(fields)) or len(sample)>len(fields):
        stats['invalid_rows']+=1
        return None
    info=dict(zip(fields,sample))
    if info.get('FT','.') not in ('PASS','.'):
        stats['filtered_rows']+=1
        return None
    for key,minimum in [('DP',MIN_VCF_DP),('GQ',MIN_VCF_GQ)]:
        value=info.get(key,'.')
        if value!='.' and (not re.fullmatch(r'[0-9]{1,10}',value) or int(value)<minimum):
            stats['low_quality_rows']+=1
            return None
    gt=info.get('GT','.')
    if not re.fullmatch(r'[0-9]{1,4}(?:[/|][0-9]{1,4})?',gt):
        stats['missing_or_nonhaploid']+=1
        return None
    indexes=[int(x) for x in re.split(r'[/|]',gt)]
    alleles=[ref]+([] if alt=='.' else alt.split(','))
    if max(indexes)>=len(alleles) or len(set(alleles))!=len(alleles) or any(a not in BASES for a in alleles):
        stats['non_snp_or_invalid_rows']+=1
        return None
    return ''.join(alleles[i] for i in indexes)


def read_calls(text,build,mt_reference=None,header=None):
    build=str(build)
    if build not in MSY:
        raise ValueError('Build não suportado')
    if header is None:header=file_header(text)
    vcf=is_vcf(header)
    if vcf:
        fields=[line.split('\t') for line in header.splitlines() if line.startswith('#CHROM\t')]
        if len(fields)!=1 or len(fields[0])!=10 or fields[0][:9]!=VCF_HEADER:
            raise ValueError('Use um VCF com uma única amostra e cabeçalho #CHROM.')
    calls={'Y':{},'MT':{}}
    blocked={k:set() for k in calls}
    qc={k:Counter() for k in calls}
    layout=None
    header='\n'.join(x for x in header.splitlines() if not x.startswith('#CHROM\t'))
    legacy_mt=bool(re.search(r'(?i)NC_001807|(?:^|\W)RSRS\b|(?:^|\W)Yoruba\s+mtDNA',header))
    legacy_chrm=bool(re.search(r'(?i)hg19\b',header)) and not re.search(r'(?i)rCRS|NC_012920',header)
    for line in header.splitlines():
        if line.startswith('##contig=<') and re.search(r'(?i)\bID=(?:chr)?(?:M|MT|26|NC_012920\.1)[,>]',line):
            length=re.search(r'(?i)\blength=(\d+)',line)
            if length and length[1]!='16569':legacy_mt=True
    for line in io.StringIO(text):
        line=line.strip(' \r\n\ufeff')
        if not line:continue
        if line.startswith('#'):
            if vcf or layout or not re.match(r'(?i)^#\s*(?:rsid|chrom|chr\b|snp)',line):
                continue
            line=line[1:].strip()
        if vcf:
            row=line.split('\t')
            if len(row)<2:continue
            raw_chrom,raw_pos=row[0].upper(),row[1]
        else:
            delimiter=next((x for x in ('\t',';',',') if x in line),None)
            row=next(csv.reader([line],delimiter=delimiter)) if delimiter else line.split()
            row=[x.strip().strip('"').upper() for x in row]
            if not layout and len(row)>=3 and any(x in ('CHROMOSOME','CHROM','CHR','CROMOSSOMO','CROMOSOMA') for x in row):
                detected=_raw_layout(row)
                if detected:
                    layout=detected
                    continue
            if layout:
                ci,pi,gt=layout
                if len(row)<=max(ci,pi,*gt):continue
                raw_chrom,raw_pos=row[ci],row[pi]
            elif len(row)>=4:
                raw_chrom,raw_pos=row[1:3]
            else:continue
        chrom=CHROMS.get(raw_chrom.removeprefix('CHR'))
        if not chrom:continue
        stats=qc[chrom]
        stats['rows']+=1
        if chrom=='MT' and (legacy_mt or (legacy_chrm and raw_chrom=='CHRM')):
            stats['incompatible_reference_rows']+=1
            continue
        if (raw_chrom=='NC_000024.9' and build!='37') or (raw_chrom=='NC_000024.10' and build!='38'):
            stats['incompatible_reference_rows']+=1
            continue
        try:pos=int(raw_pos)
        except ValueError:
            stats['invalid_positions']+=1
            continue
        if pos<=0 or (chrom=='MT' and pos>16569):
            stats['invalid_positions']+=1
            continue
        if chrom=='Y' and not MSY[build][0]<pos<MSY[build][1]:
            stats['outside_msy']+=1
            continue
        if vcf:
            value=_vcf_call(row,stats)
            if value is None:continue
            if chrom=='MT' and mt_reference is not None and row[3].upper()!=mt_reference[pos-1]:
                stats['reference_mismatch_rows']+=1
                continue
            values=[value]
        elif layout:
            values=[''.join(row[i] for i in gt)]
        elif len(row)==4:
            values=[row[3]]
        else:
            values=[row[i]+row[i+1] for i in range(3,len(row)-1,2)]
        valid=set()
        for value in values:
            if len(value)==3 and value[1] in '/|':value=value[0]+value[2]
            if len(value) in (1,2) and set(value)<=BASES:
                if len(set(value))>1:
                    calls[chrom].pop(pos,None)
                    blocked[chrom].add(pos)
                    stats['nonhaploid_positions']+=1
                    break
                valid.add(value[0])
        else:
            if not valid:
                stats['missing_or_nonhaploid']+=1
                continue
            if pos in blocked[chrom]:continue
            if len(valid)>1 or (pos in calls[chrom] and calls[chrom][pos] not in valid):
                calls[chrom].pop(pos,None)
                blocked[chrom].add(pos)
                stats['conflicting_positions']+=1
                continue
            if pos in calls[chrom]:stats['duplicate_rows']+=1
            calls[chrom][pos]=next(iter(valid))
    for chrom in calls:
        qc[chrom]['called_positions']=len(calls[chrom])
        qc[chrom]['blocked_positions']=len(blocked[chrom])
    return calls,{k:dict(v) for k,v in qc.items()}
