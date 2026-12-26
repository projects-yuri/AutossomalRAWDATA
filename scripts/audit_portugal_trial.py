"""Internal leave-one-out check. Only aggregate summaries leave the process.

Usage: python scripts/audit_portugal_trial.py GEO_MATRIX_GZ ILLUMINA_CSV [--workers 2]
Participants come from one study. This cannot validate estimates in Brazilians.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from copy import copy
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from ancestralidade import Panel, BRAZIL_NO_RECENT, VERSION
from diagnosticos import compare_portugal
from modelos import validate_config
import perfis as pf
from scripts.build_portugal import assay, extract, MIN_CALLED, N, COHORT


def read_calls(panel, matrix, chip):
    z = panel.z
    index = {rs: i for i, rs in enumerate(z['rsid'])}
    loci = dict(zip(z['rsid'], zip(z['chr'], z['pos'], z['a1'], z['a2'])))
    calls, _ = extract(matrix, assay(chip, loci), index)
    calls[(calls >= 0).sum(1) < MIN_CALLED] = -1
    column = panel.index[COHORT]
    np.testing.assert_array_equal(calls.clip(min=0).sum(1), z['ac'][:, column])
    np.testing.assert_array_equal((calls >= 0).sum(1), z['called'][:, column])
    return calls


def omit(panel, calls, held_out):
    """Rebuild every Portuguese allele count without the held-out person."""
    training = np.delete(calls, held_out, axis=1)
    test = copy(panel)
    test.z = panel.z.copy()
    test.catalog_by_id = panel.catalog_by_id.copy()
    test.catalog_by_id[COHORT] = dict(panel.catalog_by_id[COHORT], n=training.shape[1])
    test.catalog = [test.catalog_by_id[p['id']] for p in panel.catalog]
    called = (training >= 0).sum(1)
    counts = training.clip(min=0).sum(1)
    for key, values in [('called', called), ('ac', counts)]:
        test.z[key] = panel.z[key].copy()
        test.z[key][:, panel.index[COHORT]] = np.where(called >= MIN_CALLED, values, 0)
    return test


def check(args):
    calls, i = args
    p = omit(Panel(ROOT/'referencias'), calls, i)
    source, sizes = pf.profile_sources(p, BRAZIL_NO_RECENT, pf.PORTUGAL_TRIAL)
    cfg = validate_config(p, dict(version=VERSION, profile=pf.PORTUGAL_TRIAL,
                                  sources=source, sample_sizes=sizes))
    z = p.z
    lines = ['# genome build 37', 'rsid\tchromosome\tposition\tallele1\tallele2']
    for j in np.flatnonzero(calls[:, i] >= 0):
        g = calls[j, i]
        a, b = z['a1'][j], z['a2'][j]
        lines.append(f"{z['rsid'][j]}\t{z['chr'][j]}\t{z['pos'][j]}\t{a if g else b}\t{a if g == 2 else b}")
    result = compare_portugal(p, ('\n'.join(lines)+'\n').encode(), cfg)
    rows = {r['source']: r for r in result['rows']}
    metrics = dict(snps=result['n_snps'])
    for key in ('portugal','mixed','baseline'):
        mainland = rows[source[0]['label']][key]
        metrics[key+'_mainland'] = mainland
        metrics[key+'_mainland_plus_islands'] = mainland + rows[source[1]['label']][key]
    return metrics


def audit(matrix, chip, workers=2):
    calls = read_calls(Panel(ROOT/'referencias'), matrix, chip)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        folds = list(pool.map(check, [(calls, i) for i in range(N)]))
    return dict(version=VERSION, omitted_each_time=1, folds=N, training_portuguese=N-1,
                comparison='Same loci within each fold. Held-out calls excluded from all reference panels.',
                scope='Internal sensitivity only. Country labels provide no known ancestry percentages.',
                summaries={key:dict(zip(('min','median','max'),
                    np.percentile([row[key] for row in folds], [0,50,100]).round(2).tolist()))
                    for key in folds[0]})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix', type=Path)
    parser.add_argument('chip', type=Path)
    parser.add_argument('--workers', type=int, default=2)
    print(json.dumps(audit(**vars(parser.parse_args())), indent=2))
