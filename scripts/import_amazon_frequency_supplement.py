"""Import public, rounded aggregate AFs (not genotypes or observed allele counts).

Source: Ribeiro-dos-Santos et al. (2020), doi:10.3389/fgene.2020.548507;
Supplementary Table 1, Figshare file 25313894 (CC BY 4.0).
Run: python scripts/import_amazon_frequency_supplement.py path/to/table.xlsx
"""
from pathlib import Path
import csv,hashlib,json,sys,math
import numpy as np
from openpyxl import load_workbook

ROOT=Path(__file__).resolve().parents[1]
COHORTS=[
 ('AKW','Asurini do Koatinemo',5),('ARA','Arara / Arara do Iriri',6),
 ('ARW','Araweté',6),('AST','Asurini do Trocará',16),
 ('AWA','Awá-Guajá',7),('KAY','Kayapó / Xikrin',8),
 ('WPI','Wajãpi',5),('ZOE','Zo’é',5)]
MD5='4b2e9e33c6b17dd9c9f82e1de3093cf5'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main(path, folder=ROOT/'referencias'):
 path=Path(path);folder=Path(folder)
 if hashlib.md5(path.read_bytes()).hexdigest()!=MD5:raise ValueError('Source checksum differs')
 panel=folder/'painel_contagens.npz'
 with np.load(panel,allow_pickle=False) as z: a={k:z[k] for k in ('chr','pos','rsid','a1','a2')}
 keys={(int(c),int(pos),rs,tuple(sorted((a1,a2)))):i for i,(c,pos,rs,a1,a2) in enumerate(zip(a['chr'],a['pos'],a['rsid'],a['a1'],a['a2']))}
 rows={};duplicates=set();workbook=load_workbook(path,read_only=True,data_only=True)
 it=workbook.active.iter_rows(values_only=True);header=next(it)
 for r in it:
  try:c,pos,rs,ref,alt=int(r[0]),int(r[1]),r[2],r[3],r[4]
  except (TypeError,ValueError):continue
  if ref not in ('A','C','G','T') or alt not in ('A','C','G','T') or ref==alt:continue
  i=keys.get((c,pos,rs,tuple(sorted((ref,alt)))))
  if i is None:continue
  if i in rows:duplicates.add(i);continue
  f=[]
  for code,_,_ in COHORTS:
   v=r[header.index(code)]
   f.append('' if not isinstance(v,(int,float)) or not math.isfinite(v) or not 0<=v<=1 else f'{v if a["a1"][i]==alt else 1-v:.3f}')
  if any(x!='' for x in f):rows[i]=[rs,c,pos,a['a1'][i],a['a2'][i],*f]
 workbook.close()
 for i in duplicates:rows.pop(i,None)
 out=folder/'amazon2020_frequencies.tsv'
 with out.open('w',encoding='utf-8',newline='') as stream:
  w=csv.writer(stream,delimiter='\t',lineterminator='\n')
  w.writerow(['rsid','chrom','pos','a1','a2',*[c for c,_,_ in COHORTS]])
  for i in sorted(rows):w.writerow(rows[i])
 meta=dict(source='Ribeiro-dos-Santos et al. (2020), Exome Sequencing of Native Populations From the Amazon Reveals Patterns on the Peopling of South America',
  doi='10.3389/fgene.2020.548507',license='CC BY 4.0',license_url='https://creativecommons.org/licenses/by/4.0/',
  source_url='https://doi.org/10.3389/fgene.2020.548507.s012',source_file_url='https://ndownloader.figshare.com/files/25313894',
  source_md5=MD5,source_sha256=sha(path),parent_panel_sha256=sha(panel),table_sha256=sha(out),
  build='GRCh37',matched_loci=len(rows),discarded_duplicate_loci=len(duplicates),
  analysis='Published rounded per-cohort allele frequencies aligned by rsID, chromosome, position and exact allele pair; A1 orientation. Absent values are missing, not zero. No individual genotypes or allele-call denominators are available.',
  estimator='Optional regularization: 2 effective allele-weight units per measured cohort at that locus. This is model weight, NOT a called allele count; mandatory count-based coverage unchanged.',
  screening_source='https://github.com/andremrsantos/paper-sa-population/blob/master/data/admixed.txt',
  screening_note='Study analysis list flags 2 individuals in AST and 2 in AWA. The public AF table is aggregated; these two cohorts are catalogued but not automatically selected.',
  cohorts=[dict(id='Amazon2020_'+code,label=label,code=code,region='Indígena americano',n=n,reference_type='published_frequency',default_enabled=code not in ('AST','AWA'),matched_loci=sum(row[5+j]!='' for row in rows.values())) for j,(code,label,n) in enumerate(COHORTS)])
 (folder/'amazon2020_manifest.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2)+'\n')
 print('Aligned loci:',len(rows),'cohorts:',len(COHORTS),'participants:',sum(n for _,_,n in COHORTS))
if __name__=='__main__':main(sys.argv[1])
