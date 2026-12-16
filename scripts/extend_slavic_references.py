"""Add complete available modern Polish and Ukrainian regional families."""
import sys
from extend_european_references import extend

REQUESTED=[('Polish.DG','Polish.DG','Polish'),
           ('Ukrainian_Lviv.HO','Ukrainian_Lviv.HO','Ukrainian Lviv'),
           ('Ukrainian_North.HO','Ukrainian_North.HO','Ukrainian North'),
           ('Italian_Campania.HO','Italian_Campania.HO','Italian Campania')]

if __name__=='__main__':
    extend(sys.argv[1],requested=REQUESTED,version='1.13.0',metadata_key='slavic_southern_extension')
