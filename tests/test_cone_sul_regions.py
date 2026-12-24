from _reference_revision_expectations import expected_iberian_split
import json
from copy import deepcopy
from pathlib import Path
from ancestralidade import Panel,VERSION
from cone_sul import CONE_SUL_MODERN,CONE_SUL_COLONIAL,CONE_SUL_IBERIAN_LABEL
from modelos import validate_config
from similaridade import candidate_groups,SPAIN_REGIONS
from i18n import translate

ROOT=Path(__file__).resolve().parents[1]

def test_upgrade_changes_modern_only_and_preserves_custom():
    p=Panel(ROOT/'referencias')
    old=json.loads((p.folder/'modelo_v1370_historico.json').read_text())['models']
    for name,previous in old.items():
        new=p.models[name]
        if name!=CONE_SUL_MODERN:assert expected_iberian_split(previous)==new
        else:
            expected=deepcopy(previous)
            expected=[s for s in expected if s['label']!='França']
            germany=next(s for s in expected if s['label']=='Alemanha & Europa Central')
            germany['populations']=['German_Controlled4_GSE73996']
            germany.pop('optional_populations',None)
            assert new==expected_iberian_split(expected)
        assert validate_config(p,dict(version='1.37.0',sources=previous))['sources']==new
    v138=json.loads((p.folder/'modelo_v1380_historico.json').read_text())['models']
    for name,previous in v138.items():
        assert validate_config(p,dict(version='1.38.0',sources=previous))['sources']==p.models[name]
    custom=deepcopy(old[CONE_SUL_MODERN]);custom[0]['label']='Minha fonte'
    assert validate_config(p,dict(version='1.37.0',sources=custom))['sources']==custom

def test_spain_regions_are_actual_diagnostic_cohorts():
    p=Panel(ROOT/'referencias')
    labels={label for _,label in SPAIN_REGIONS}
    assert {'Andaluzia','Aragão','País Basco'}<=labels and 'Espanha' not in labels
    for name in (CONE_SUL_COLONIAL,CONE_SUL_MODERN):
        s=p.models[name]
        before=deepcopy(s)
        j=next(i for i,x in enumerate(s) if x['label']==CONE_SUL_IBERIAN_LABEL)
        ranks=candidate_groups(p,s,j)
        assert len(ranks)==11 and {label for label,_ in ranks}==labels
        assert all(p.catalog_by_id[k]['n']>=2 for _,pops in ranks for k in pops)
        assert s==before
        assert 'IberiaV66_Spanish' in s[j]['populations']
    assert translate('Aragão','es')=='Aragón'
    assert translate('País Basco','en')=='Basque Country'
