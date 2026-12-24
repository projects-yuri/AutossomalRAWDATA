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
    return expected_iberian_split(result)


def expected_iberian_split(recipe):
    result=deepcopy(recipe)
    if result[0]['label']=='Península Ibérica':
        islands={'Spanish_Baleares.HO','Spanish_Baleares.DG','Spanish_Mallorca.HO',
                 'Spanish_Menorca.HO','Spanish_Eivissa.HO'}
        result[0]['populations']=[k for k in result[0]['populations'] if k not in islands]
        result.insert(1,dict(label='Insular Ibérico',section='Europeu',
            populations=['IBS_CanaryIslands.HO','Spanish_Baleares.HO','Spanish_Menorca.HO']))
    if result[0]['label'] in ('Península Ibérica','Península Ibérica — Espanha','Ibérico Peninsular'):
        mainland=result[0]['populations']
        for code in ('IberiaV66_Galicia','Spanish_Extremadura.HO','IberiaV66_Extremadura',
                     'IberiaV66_Castilla_y_Leon','IberiaV66_LeonExtra'):
            if code not in mainland:
                mainland.append(code)
    if result[0]['label'] == 'Península Ibérica':
        result[0]['populations'].append('Portugal_GSE129663')
        result[0]['optional_populations'] = ['Portugal_GSE129663']
    return result
