"""Import remaining modern mainland Iberians and Jewish reference families.

Use the pinned original PLINK subset. Exclude previously represented identities,
including source families imported under catalog aliases. No personal targets or
genetic-affinity filters select individuals. Iraq is included as Mizrahi, not as
a substitute for an Iberian Sephardic reference.
"""
import sys
from extend_european_references import extend

REQUESTED = [
    ('IberiaV66_Castilla_la_Mancha', 'Spanish_Castilla_la_Mancha.DG', 'Castilla-La Mancha — adicionais'),
    ('IberiaV66_Catalonia', 'Spanish_Catalonia.DG', 'Catalonia — adicionais'),
    ('IberiaV66_Murcia', 'Spanish_Murcia.DG', 'Murcia — adicionais'),
    ('IberiaV66_Valencia', 'Spanish_Valencia.DG', 'Valencia — adicionais'),
    ('Jew_Libyan.HO', 'Jew_Libyan.HO', 'Libyan Jewish — adicionais'),
    ('Jew_Moroccan.HO', 'Jew_Moroccan.HO', 'Moroccan Jewish — adicionais'),
    ('Jew_Iraqi.DG', 'Jew_Iraqi.DG', 'Iraqi Jewish — adicionais'),
]

if __name__ == '__main__':
    extend(sys.argv[1], requested=REQUESTED, version='1.10.0', metadata_key='iberian_jewish_extension',
           regions={p:'Ásia Ocidental e Norte da África' for p,_,_ in REQUESTED if p.startswith('Jew_')})
