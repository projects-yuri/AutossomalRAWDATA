"""Independent expected reference policy when comparing historical recipes."""
from copy import deepcopy

def expected_reference_revision(sources):
    result=deepcopy(sources)
    for src in result:
        if src['label']=='Golfo da Guiné':
            src['populations']+=['Igbo.DG','Mende.HO','Mende.DG']
        elif src['label']=='Indígenas Americanos':
            src['populations']=['Surui.HO','Karitiana.HO']
            src['frequency_supplements']=['Amazon2020_'+code for code in ('AKW','ARA','ARW','KAY','WPI','ZOE')]
        elif src['label']=='Caçadores-coletores da África Central':
            src['populations']=['Mbuti.HO']
        elif src['label']=='Caçadores-coletores da África Austral':
            src['populations']=['Ju_hoan_North.HO']
        elif src['label']=='Norte da África':
            src['populations']=['Moroccan.HO','Mozabite_Controlled3.HO','Algerian_Controlled3.HO']
            src['optional_populations']=['Mozabite_Controlled3.HO','Algerian_Controlled3.HO']
    return result
