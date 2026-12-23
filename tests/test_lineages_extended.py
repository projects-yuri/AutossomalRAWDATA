"""All fixtures are generated locally from public trees or fabricated SNPs."""
import gzip
import io
import json
from pathlib import Path
from unittest.mock import patch
import zipfile

import pytest

from ancestralidade import read_raw, unpack_raw
import haplogrupos as h
from leitura_linhagens import declared_builds, file_header, is_vcf

ROOT=Path(__file__).resolve().parents[1]
HEAD='##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'


def variant(pos,gt='1',dp='10',gq='40',filt='PASS',chrom='chrM',ref=None,alt=None):
    if ref is None:ref=h.reference('mt')['reference'][pos-1]
    if alt is None:alt=next(a for a in 'ACGT' if a!=ref)
    return f'{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t.\tGT:DP:GQ\t{gt}:{dp}:{gq}\n'


def mt_calls(name):
    d=h.reference('mt')
    profiles,positions=h.maternal_profiles()
    profile=profiles[next(i for i,r in enumerate(d['nodes']) if r[0]==name)]
    return {p:profile.get(p,d['reference'][p-1]) for p in sorted(positions)}


def test_raw_reordered_columns_no_calls_and_separators():
    text='position;rsid;genotype;chromosome;confidence\n750;a;GG;chrM;99\n1438;b;C/T;MT;100\n3000000;c;A;Y;98'
    calls,qc=h.read_lineages(text)
    assert calls=={'Y':{3000000:'A'},'MT':{750:'G'}}
    assert qc['MT']['blocked_positions']==1
    text='rsid,chromosome,position,allele1,allele2\na,26,750,G,G\nb,26,750,G,G\nc,24,3000000,A,T\nd,25,1438,C,C'
    calls,qc=h.read_lineages(text)
    assert calls=={'Y':{},'MT':{750:'G'}}
    assert qc['MT']['duplicate_rows']==1


def test_vcf_missing_mixed_filtered_ref_and_haploid():
    text=HEAD+variant(750,'0/0')+variant(1438,'1|1')+variant(263,'0/1')+variant(263,'1')
    text+=variant(73,'./.')+variant(8860,dp='2')+variant(15326,gq='10')+variant(7028,filt='LowQual')
    text+=variant(2706,alt='AA')+variant(10398,gt='2',alt='G,T')
    text+=variant(3000000,chrom='chrY',ref='A',alt='C')
    calls,qc=h.read_lineages(text,'38')
    assert calls['Y']=={3000000:'C'}
    assert calls['MT']=={750:h.reference('mt')['reference'][749],1438:'C',10398:'T'}
    assert qc['MT']['low_quality_rows']==2 and qc['MT']['filtered_rows']==1
    assert qc['MT']['nonhaploid_positions']==1
    assert qc['MT']['non_snp_or_invalid_rows']==1
    assert h.estimate_haplogroups(text)['maternal']['status']=='insufficient_data'
    with pytest.raises(ValueError,match='única amostra'):
        h.estimate_haplogroups(HEAD.replace('sample\n','a\tb\n')+variant(750))
    with pytest.raises(ValueError,match='VCF'):
        read_raw(text.encode(),filename='sample.vcf')


def test_build38_mt_matches_37_both_arrays_and_vcf():
    ref=h.reference('mt')['reference']
    calls=mt_calls('U4c1a')
    raw='\n'.join(f'rs{i} 26 {p} {v}' for i,(p,v) in enumerate(calls.items()))
    vcf=HEAD+''.join(variant(p,'0' if ref[p-1]==v else '1',alt='.' if ref[p-1]==v else v) for p,v in calls.items())
    for text in (raw,'# GRCh38\n'+raw,vcf):
        mt=h.estimate_haplogroups(text)['maternal']
        assert mt['haplogroup']=='U4c1a'
        assert mt['informative_positions']==len(calls)
        assert mt['terminal_supporting_positions']==[3654]
        assert mt['coordinate_reference']=='rCRS'
        assert mt['input_build']==('37' if text==raw else '38')
    for name,contents in [('single.vcf.gz',gzip.compress(vcf.encode())),('single.vcf',vcf.encode())]:
        assert unpack_raw(contents,name)==vcf
    buf=io.BytesIO()
    with zipfile.ZipFile(buf,'w') as z:z.writestr('single.vcf',vcf)
    assert unpack_raw(buf.getvalue(),'single.zip')==vcf
    assert h.estimate_haplogroups(vcf+variant(750,ref='C'))['maternal']['reason']=='mt_reference_mismatch'


def test_unknown_and_incompatible_builds_and_masks():
    for header in ['# build 36','# hg18','# GRCh38\n# hg19','# GRCh37\n# GRCh38']:
        result=h.estimate_haplogroups(header+'\nrs1 MT 750 G')
        assert all(r['status']=='unsupported_build' for r in result.values())
    for header in ['# hg19','# mtDNA NC_001807','# RSRS']:
        r=h.estimate_haplogroups(header+'\nrs1 chrM 750 G')
        assert r['maternal']['reason']=='incompatible_reference'
    assert h.read_lineages('# hg19\nrs1 chrMT 750 G')[0]['MT']=={750:'G'}
    calls,qc=h.read_lineages('rs1 24 2781479 G\nrs2 Y 2781480 A\nrs3 Y 56887903 G','38')
    assert calls['Y']=={2781480:'A'} and qc['Y']['outside_msy']==2
    assert declared_builds(file_header('# genome build 38\n'))=={'38'}


def test_failed_y38_reference_does_not_discard_mt():
    text='# GRCh38\nr Y 3000000 A\n'+'\n'.join(f'rs{p} MT {p} {a}' for p,a in mt_calls('A2').items())
    with patch('haplogrupos.map_paternal_build38',side_effect=OSError()):
        result=h.estimate_haplogroups(text)
    assert result['maternal']['haplogroup']=='A2'
    assert result['paternal']['status']=='unavailable'


def test_compatible_singleton_does_not_suppress_parent_or_call_child():
    nodes=[['ROOT',-1],['B',0],['B-A',1],['R',0]]
    markers=[[3000000+i,'A','C',node,'m'+str(i)] for i,node in enumerate([1]*3+[2]+[3]*20)]
    calls={p:('A' if node==3 else 'C') for p,_,_,node,_ in markers}
    d=dict(nodes=nodes,markers=markers,source='synthetic')
    h.paternal_markers.cache_clear()
    try:
        with patch('haplogrupos.reference',return_value=d):
            result=h._paternal(calls,'yfull')
            assert result['haplogroup']=='B'
            assert result['compatible_unresolved_positions']==[3000003]
            assert 3000003 not in result['supporting_positions']
            assert result['partial_subclades'][0]['haplogroup']=='B-A'
            calls[3000004]='C'
            assert h._paternal(calls,'yfull')['haplogroup'] is None
    finally:
        h.paternal_markers.cache_clear()


def test_discordant_maternal_snp_cannot_overresolve():
    # Two simulated reading errors, one coincidentally matches a child.
    calls=mt_calls('U4c1')
    calls[3654]='T'
    calls[73]=next(a for a in 'ACGT' if a!=calls[73])
    mt=h.maternal(calls)
    assert mt['haplogroup']=='U4c1'
    assert mt['resolution_guard']=='one_step_competitors'
    assert mt['best_fit_branch']=='U4c1a'
    assert 3654 not in mt['supporting_positions']
    json.dumps(mt)


def test_uploaded_vcf_standalone_and_language_switch():
    from streamlit.testing.v1 import AppTest
    at=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    data=gzip.compress((HEAD+variant(750)+variant(8860,gq='2')).encode())
    at.file_uploader(key='raw_upload_0').set_value(('one.vcf.gz',data,'application/gzip')).run()
    assert not at.exception
    assert next(b for b in at.button if b.label=='Analisar DNA').disabled
    at.button(key='lineage_only_run').click().run()
    assert not at.exception
    r=at.session_state.lineage_only_result['lineages']['maternal']
    assert r['input_build']=='38' and r['qc']['low_quality_rows']==1
    for lang in ('en','es'):
        at.selectbox(key='language').select(lang).run()
        assert not at.exception
        assert at.session_state.result is None
        assert any('VCF' in c.value for c in at.caption)


def test_nested_singletons_and_incompatible_siblings():
    nodes=[['ROOT',-1],['B',0],['B-A',1],['B-B',2],['R',0]]
    markers=[[3000000+i,'A','C',node,'m'+str(i)] for i,node in enumerate([1]*3+[2,3]+[4]*20)]
    calls={p:('A' if node==4 else 'C') for p,_,_,node,_ in markers}
    d=dict(nodes=nodes,markers=markers,source='synthetic')
    h.paternal_markers.cache_clear()
    try:
        with patch('haplogrupos.reference',return_value=d):
            r=h._paternal(calls,'yfull')
            assert r['haplogroup']=='B' and r['compatible_unresolved_positions']==[3000003,3000004]
            nodes[3][1]=1
            assert h._paternal(calls,'yfull')['haplogroup'] is None
    finally:
        h.paternal_markers.cache_clear()


def test_verified_ancestor_cross_tree_requires_two_distinct_markers():
    d=dict(nodes=[['ROOT',-1],['F',0],['I',1]],source='synthetic',
           markers=[[p,'A','G',node,str(p)] for p,node in [(3000000,1),(3000001,1),(4000000,2),(4000001,2)]])
    old=dict(haplogroup='I',node_index=2,status='estimated',terminal_supporting_positions=[4000000,4000001])
    new=dict(haplogroup='F',node_index=1,status='estimated',terminal_supporting_positions=[3000000,3000001])
    calls={p:'G' for p,*_ in d['markers']}
    h.paternal_markers.cache_clear()
    try:
        with patch('haplogrupos.reference',return_value=d),patch('haplogrupos._paternal',side_effect=[old,new,old,new]):
            r=h.paternal_expanded(calls)
            assert r['haplogroup']=='I' and 'backbone' in r['selection_policy']
            del calls[3000001]
            assert h.paternal_expanded(calls)['status']=='inconclusive'
    finally:
        h.paternal_markers.cache_clear()


def test_build_detection_ignores_vcf_sample_name():
    assert declared_builds(HEAD.replace('sample','hg19'))=={'38'}
    assert not is_vcf('#CHROM\tPOS\tGENOTYPE')
    assert h.read_lineages('rs1 26 750 G/\nrs2 26 1438 G|G')[0]['MT']=={1438:'G'}


def test_lineages_release_preserves_previous_autosomal_models():
    from ancestralidade import Panel
    from modelos import validate_config
    panel=Panel(ROOT/'referencias')
    for sources in panel.models.values():
        assert validate_config(panel,dict(version='1.39.0',sources=sources))['sources']==sources
