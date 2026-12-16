"""Complete available Balearic and northern Italian modern regional families.

Import whole eligible families, with original BED/allele checks and global
identity deduplication. No personal genotypes or ancestry targets are used.
"""
import sys
from extend_european_references import extend

REQUESTED = [(p,p,label) for p,label in [
    ('Spanish_Baleares.HO','Baleares'),
    ('Spanish_Baleares.DG','Baleares — adicionais'),
    ('Spanish_Eivissa.HO','Eivissa'),
    ('Spanish_Mallorca.HO','Mallorca'),
    ('Spanish_Menorca.HO','Menorca'),
    ('Italian_Emilia.HO','Emilia'),
    ('Italian_Lombardy.HO','Lombardy'),
    ('Italian_Piedmont.HO','Piedmont'),
    ('Italian_Veneto.HO','Veneto'),
    ('Italian_Trentino_Alto_Adige.HO','Trentino-Alto Adige'),
    ('Italian_North_Additional.DG','Northern Italy — adicionais'),
]]
# Catalog alias avoids suggesting the DG family has not been deduplicated.
REQUESTED[-1]=('Italian_North_Additional.DG','Italian_North.DG','Northern Italy — adicionais')

if __name__=='__main__':
    extend(sys.argv[1],requested=REQUESTED,version='1.12.0',metadata_key='regional_european_extension')
