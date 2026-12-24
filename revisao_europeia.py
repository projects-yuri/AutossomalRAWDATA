"""Reference competition controls; never impose ancestry percentages.

The expanded cohorts already exist in the public reference panel. Tuscany and
Emilia describe a central/north-central Italian alternative, not all Italians.
All broad comparisons share exactly the same loci. The German-supported pair
is a separate experiment, because requiring German calls changes the loci.
"""
import perfis as pf
from copy import deepcopy
import hashlib

import numpy as np

from ancestralidade import analyze, harmonize, LATAM_SLAVIC_POPULATIONS, CONTROLLED_IMMIGRANT_POPULATIONS

GERMAN_LABEL = 'Alemanha & Europa Central'
ITALIAN_LABEL = 'Península Itálica & Mediterrâneo'
SLAVIC_LABEL = 'Povos Eslavos & Polacos'
ASHKENAZI_LABEL = 'Judeu Ashkenazi'
GERMAN_POPULATION = 'German_GSE73996'
CENTRAL_ITALIAN_POPULATIONS = ['Tuscany_TSI.DG', 'Italian_Emilia.HO']
BALANCED_ITALIAN_POPULATIONS = ['Tuscany_Controlled8.DG', 'Italian_Emilia.HO']


def expanded_european_sources(sources, balanced=False):
    """An explicit alternative recipe, independent of the person's genotypes."""
    revised = deepcopy(sources)
    groups = {s['label']: s for s in revised}
    if not {GERMAN_LABEL, ITALIAN_LABEL, SLAVIC_LABEL, ASHKENAZI_LABEL} <= groups.keys():
        raise ValueError('A revisão europeia requer as fontes alemã, italiana, eslava e Ashkenazi.')
    replacements = {
        GERMAN_LABEL: [GERMAN_POPULATION, 'Czech.HO'],
        ITALIAN_LABEL: BALANCED_ITALIAN_POPULATIONS if balanced else CENTRAL_ITALIAN_POPULATIONS,
        SLAVIC_LABEL: LATAM_SLAVIC_POPULATIONS,
    }
    for label, populations in replacements.items():
        groups[label]['populations'] = list(populations)
        groups[label].pop('optional_populations', None)
    groups[GERMAN_LABEL]['optional_populations'] = [GERMAN_POPULATION]
    return revised


def conservative_european_sources(sources):
    """Keep expanded German/Slavic cohorts and restore the previous Italian pool.

    This is an explicit reference restriction, not a cap or an accuracy claim.
    Tuscany/Emilia alternatives remain available only as diagnostic controls.
    """
    revised = expanded_european_sources(sources)
    italian = next(s for s in revised if s['label'] == ITALIAN_LABEL)
    italian['populations'] = list(CONTROLLED_IMMIGRANT_POPULATIONS[ITALIAN_LABEL])
    return revised


def european_variants(sources):
    baseline = deepcopy(sources)
    revised = expanded_european_sources(sources)
    variants = [('Fontes atuais', baseline)]
    for label, title in [
        (GERMAN_LABEL, 'Alemanha ampliada'),
        (ITALIAN_LABEL, 'Itália central'),
        (SLAVIC_LABEL, 'Eslavos ampliados'),
    ]:
        variant = [deepcopy(next(r for r in revised if r['label'] == label))
                   if s['label'] == label else deepcopy(s) for s in baseline]
        variants.append((title, variant))
    variants.append(('Revisão combinada', revised))
    variants.append(('Revisão sem Ashkenazi',
                     [deepcopy(s) for s in revised if s['label'] != ASHKENAZI_LABEL]))
    balanced = expanded_european_sources(sources, balanced=True)
    variants.append(('Revisão central com 15 referências', balanced))
    variants.append(('Revisão central sem Ashkenazi',
                     [deepcopy(s) for s in balanced if s['label'] != ASHKENAZI_LABEL]))
    conservative = conservative_european_sources(sources)
    variants.append(('Revisão com italiano restrito', conservative))
    variants.append(('Italiano restrito sem Ashkenazi',
                     [deepcopy(s) for s in conservative if s['label'] != ASHKENAZI_LABEL]))
    return variants


def _compare(panel, raw, config, filename, variants, marker_ids, progress=None):
    analyses, rows = [], []
    for title, sources in variants:
        if progress:
            progress(title)
        result = analyze(panel, raw, sources, filename=filename,
                         build=config['build'], spacing_cm=config['spacing_cm'],
                         generations=config['generations'],
                         coverage=config['reference_min_coverage'], marker_ids=marker_ids,**pf.options_for(config,sources))
        values = {r['source']: r['percent'] for r in result['rows']}
        rows.append(dict(variant=title, german=values.get(GERMAN_LABEL),
                         italian=values.get(ITALIAN_LABEL), slavic=values.get(SLAVIC_LABEL),
                         france=values.get('França'),
                         ashkenazi=values.get(ASHKENAZI_LABEL),
                         iberian=values.get('Península Ibérica'),
                         insular=values.get('Insular Ibérico'), snps=result['qc']['n_snps']))
        analyses.append(dict(variant=title, config=result['config'], rows=result['rows'],
                             qc=result['qc'], optimizer=result['optimizer']))
    if len({a['qc']['analyzed_loci_sha256'] for a in analyses}) != 1:
        raise RuntimeError('As comparações não usaram os mesmos SNPs.')
    return dict(rows=rows, analyses=analyses)


def compare_european(panel, raw, config, filename='raw.txt', progress=None):
    """Ten broad controls plus two requiring observed German calls."""
    variants = european_variants(config['sources'])
    ids, _, _ = harmonize(panel, raw, filename, config['build'])
    threshold = config['reference_min_coverage']
    common = np.ones(len(ids), dtype=bool)
    for _, sources in variants:
        _, coverage, _ = pf.analysis_panel(panel,sources,**pf.options_for(config,sources)).frequencies(sources, coverage=threshold)
        common &= (coverage[ids] >= threshold).all(1)
    common_ids = ids[common]
    broad = _compare(panel, raw, config, filename, variants, common_ids, progress)
    # A different locus stratum: report separately, with its own shared hash.
    n = panel.catalog_by_id[GERMAN_POPULATION]['n']
    j = panel.index[GERMAN_POPULATION]
    supported_ids = common_ids[panel.z['called'][common_ids, j] / n >= threshold]
    german_supported = None
    german_error = None
    try:
        german_supported = _compare(panel, raw, config, filename, variants[-2:],
                                    supported_ids, progress)
    except ValueError as error:
        german_error = str(error)
    return dict(
        method='Reference sensitivity on identical loci within each experiment; not genealogical confirmation, calibrated accuracy or a confidence interval',
        raw_sha256=hashlib.sha256(raw).hexdigest(),
        panel_sha256=panel.manifest['panel_sha256'],
        rows=broad['rows'], analyses=broad['analyses'],
        german_supported=german_supported, german_supported_error=german_error,
        interpretation='The German group uses Czech frequencies where German calls are unavailable. The separate German-supported experiment requires actual German calls. Omission controls reveal model competition; they do not determine the true destination of ancestry. No result is applied to the main report.',
    )
