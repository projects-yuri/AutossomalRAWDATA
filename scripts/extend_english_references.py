"""Reproduce the modern English extension; no Irish/German proxies are relabeled."""
import sys
from extend_european_references import extend

REQUESTED = [
    ('EnglishV66_English', 'English.DG', 'English — adicionais'),
    ('EnglishV66_Cornwall', 'English_Cornwall.DG', 'English Cornwall — adicionais'),
    ('EnglishV66_Kent', 'English_Kent.DG', 'English Kent — adicionais'),
    ('EnglishV66_Cornwall_Devon', 'English_Cornwall_Devon.DG', 'English Cornwall/Devon — adicionais'),
]

if __name__ == '__main__':
    extend(sys.argv[1], requested=REQUESTED, version='1.5.0', metadata_key='english_extension')
