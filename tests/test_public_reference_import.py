"""Checks known diploid genotypes through strand/swap harmonization and missingness."""
from pathlib import Path
from tempfile import TemporaryDirectory
import contextlib,io,json,sys,unittest
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import import_plink_reference as importer
from extend_european_references import unique_groups
from extend_german_references import harmonize_rows

class PublicReferenceImportTests(unittest.TestCase):
 def test_reference_build_conversion_preserves_bases_and_rejects_ambiguous_mappings(self):
  rows=[['1','forward','0','101','A','G'],['1','reverse','0','201','A','G'],
        ['1','missing','0','301','A','G'],['1','multiple','0','401','A','G']]
  mappings={100:[('chr1',109,'+',1)],200:[('chr2',209,'-',1)],300:[],
            400:[('chr1',409,'+',1),('chr2',509,'+',1)]}
  result=list(harmonize_rows(rows,lambda chrom,pos:mappings[pos]))
  self.assertEqual(result[0],('1','forward','0','110','A','G'))
  self.assertEqual(result[1],('2','reverse','0','210','T','C'))
  self.assertTrue(all(row[0]=='0' and row[3]=='0' for row in result[2:]))

 def test_ho_dg_duplicates_are_excluded_before_adding_references(self):
  fam=pd.DataFrame([['Existing.HO','person1.HO'],['New.DG','person1.DG'],
                    ['New.DG','person2.DG'],['New.DG','person2.DG'],
                    ['Other.HO','person2.HO'],['Other.HO','person3.HO']])
  groups=unique_groups(fam,{'Existing.HO'},[('N','New.DG','New'),('O','Other.HO','Other')])
  self.assertEqual(groups[0][3],[2])
  self.assertEqual(groups[0][4]['excluded_duplicate_n'],2)
  self.assertEqual(groups[1][3],[5])
  self.assertEqual(groups[1][4]['excluded_duplicate_n'],1)

 def test_direct_swap_complement_and_untyped_positions(self):
  with TemporaryDirectory() as tmp:
   root=Path(tmp);folder=root/'referencias';folder.mkdir()
   n=300
   old_ac=np.full((n,1),2,dtype=np.uint16)
   np.savez_compressed(folder/'painel_contagens.npz',ac=old_ac,called=np.full((n,1),2,dtype=np.uint16),
    rsid=np.array([f'rs{i}' for i in range(n)]),chr=np.ones(n,dtype=int),pos=np.arange(n)+100,
    a1=np.array(['A']*n),a2=np.array(['G']*n),populations=np.array(['Existing']))
   (folder/'populacoes.json').write_text(json.dumps([dict(id='Existing',label='Existing',region='Europeu',n=2)]))
   (folder/'manifesto.json').write_text('{}')
   prefix=root/'source'
   prefix.with_suffix('.fam').write_text('New one 0 0 1 -9\nNew two 0 0 2 -9\n')
   pairs=[('A','G'),('G','A'),('T','C'),('C','T')]
   prefix.with_suffix('.bim').write_text(''.join(f'1 rs{i} 0 {100+i} {pairs[i%4][0]} {pairs[i%4][1]}\n' for i in range(250)))
   # Sample one is A1/A1; sample two is A1/A2, or missing at every fifth locus.
   prefix.with_suffix('.bed').write_bytes(b'\x6c\x1b\x01'+bytes(4 if i%5==0 else 8 for i in range(250)))
   old_root=importer.ROOT;importer.ROOT=root
   try:
    with contextlib.redirect_stdout(io.StringIO()):
     qc=importer.append_groups(prefix,[dict(id='New',label='New',region='Europeu',families=['New'])],dict(doi='test'))
   finally:importer.ROOT=old_root
   with np.load(folder/'painel_contagens.npz',allow_pickle=False) as z:
    np.testing.assert_array_equal(z['ac'][:,0],old_ac[:,0])
    for i in range(250):
     expected=(0 if i%4 in (1,3) else 2)+(0 if i%5==0 else 1)
     self.assertEqual(z['ac'][i,1],expected)
     self.assertEqual(z['called'][i,1],1 if i%5==0 else 2)
    self.assertTrue((z['called'][250:,1]==0).all())
    self.assertTrue((z['ac'][250:,1]==0).all())
   self.assertEqual(qc['compatible'],250)
   self.assertTrue(all(qc[k]>0 for k in ['direct','swapped','complement','complement_swapped']))

if __name__=='__main__':unittest.main(verbosity=2)
