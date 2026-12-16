"""Import the entire modern Toscani in Italia (TSI) cohort, without trait filters.

Usage: python scripts/extend_tuscan_references.py /path/to/ho_merged_plink
Reuses pinned BED/marker checks and HO/DG identity deduplication. No individual
is selected or rejected using Jewish, MENA, or personal ancestry percentages.
"""
import sys
from extend_european_references import extend

REQUESTED=[('Tuscany_TSI.DG','Tuscany.DG','Toscani in Italia (TSI)')]


if __name__=='__main__':
    extend(sys.argv[1],requested=REQUESTED,version='1.9.0',metadata_key='tuscan_extension')
