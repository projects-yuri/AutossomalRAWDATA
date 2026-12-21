"""Independent expected reference policy when comparing historical recipes."""
from copy import deepcopy

def expected_reference_revision(sources):
    result=deepcopy(sources)
    for src in result:
        if src['label']=='Indígenas Americanos':
            src['populations']=['Surui.HO','Karitiana.HO']
        elif src['label']=='Caçadores-coletores da África Central':
            src['populations']=['Mbuti.HO']
        elif src['label']=='Caçadores-coletores da África Austral':
            src['populations']=['Ju_hoan_North.HO']
    return result
