"""Offline, conservative SNP-only lineage estimates; independent of autosomal fit.

Only observed forward-strand b37 calls are compared. Missing sites never become
reference alleles. These exploratory rules are not HaploGrep/Yleaf algorithms.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import csv
import gzip
import json
import re

DATA = Path(__file__).resolve().parent / 'referencias' / 'haplogrupos'
BASES = set('ACGT')
MT_HOTSPOTS = {309, 310, 315, 16182, 16183, 16519}
MAX_MT_MISMATCH_FRACTION = .2
MIN_Y_BRANCH_AGREEMENT = .8
MAX_Y_OFF_PATH_FRACTION = .1


@lru_cache(maxsize=2)
def reference(kind):
    with gzip.open(DATA / (kind + '.json.gz'), 'rt') as stream:
        return json.load(stream)


def read_lineages(text):
    """Support CSV/TSV/whitespace and haploid or doubled haploid calls.

    23andMe 24=Y and 26=MT. Chromosome 25 is PAR, never mitochondrial.
    Conflicting duplicates, heterozygous calls and indels are excluded.
    """
    calls = {'Y': {}, 'MT': {}}
    blocked = {'Y': set(), 'MT': set()}
    qc = {'Y': Counter(), 'MT': Counter()}
    for line in text.splitlines():
        line = line.strip()
        if not line or line.startswith('#'):
            continue
        delimiter = '\t' if '\t' in line else ',' if ',' in line else None
        row = next(csv.reader([line], delimiter=delimiter)) if delimiter else line.split()
        row = [value.strip().strip('"').upper() for value in row]
        if len(row) < 4:
            continue
        chrom = row[1].removeprefix('CHR')
        chrom = {'24': 'Y', '26': 'MT', 'M': 'MT'}.get(chrom, chrom)
        if chrom not in calls:
            continue
        qc[chrom]['rows'] += 1
        try:
            pos = int(row[2])
        except ValueError:
            continue
        if pos <= 0 or (chrom == 'MT' and pos > 16569):
            continue
        if chrom == 'Y' and not 2649520 < pos < 59034050:
            qc[chrom]['outside_msy'] += 1
            continue
        values = row[3:] if len(row) == 4 else [row[j] + row[j + 1] for j in range(3, len(row) - 1, 2)]
        valid = []
        heterozygous = False
        for value in values:
            value = value.replace('/', '').replace('|', '')
            if len(value) == 2 and set(value) <= BASES and len(set(value)) > 1:
                heterozygous = True
            if 1 <= len(value) <= 2 and set(value) <= BASES and len(set(value)) == 1:
                valid.append(value[0])
        if heterozygous:
            calls[chrom].pop(pos, None)
            blocked[chrom].add(pos)
            qc[chrom]['nonhaploid_positions'] += 1
            continue
        if not valid:
            qc[chrom]['missing_or_nonhaploid'] += 1
            continue
        if pos in blocked[chrom]:
            continue
        if len(set(valid)) != 1 or (pos in calls[chrom] and calls[chrom][pos] != valid[0]):
            calls[chrom].pop(pos, None)
            blocked[chrom].add(pos)
            qc[chrom]['conflicting_positions'] += 1
            continue
        calls[chrom][pos] = valid[0]
    for chrom in calls:
        qc[chrom]['called_positions'] = len(calls[chrom])
    return calls, {chrom: dict(stats) for chrom, stats in qc.items()}


def lineage_path(nodes, node):
    path = []
    seen = set()
    while node >= 0 and node not in seen:
        seen.add(node)
        path.append(node)
        node = nodes[node][1]
    return path[::-1]


def common_ancestor(nodes, candidates):
    if not candidates:
        return None
    paths = [lineage_path(nodes, node) for node in candidates]
    common = None
    for column in zip(*paths):
        if len(set(column)) != 1:
            break
        common = column[0]
    return common


def unavailable(status='insufficient_data', **details):
    return dict(haplogroup=None, status=status, **details)


@lru_cache(maxsize=1)
def maternal_profiles():
    data = reference('mt')
    profiles = []
    positions = set()
    for name, parent, changes in data['nodes']:
        profile = dict(profiles[parent]) if parent >= 0 else {}
        for pos, base in changes:
            if pos in MT_HOTSPOTS or not 1 <= pos <= 16569:
                continue
            positions.add(pos)
            if base == data['reference'][pos - 1]:
                profile.pop(pos, None)
            else:
                profile[pos] = base
        profiles.append(profile)
    return profiles, frozenset(positions)


def maternal(calls):
    if len(calls) < 50:
        return unavailable(called_positions=len(calls))
    data = reference('mt')
    profiles, positions = maternal_profiles()
    measured = {p: a for p, a in calls.items() if p in positions}
    observed = {p: a for p, a in measured.items() if data['reference'][p - 1] != a}
    if len(measured) < 50 or len(observed) < 2:
        return unavailable(called_positions=len(calls), informative_positions=len(measured))
    # Hamming mismatch on measured SNPs only. Unknown/deleted reference sites
    # cannot support a branch and are penalized rather than assumed ancestral.
    best = None
    candidates = []
    for i, profile in enumerate(profiles):
        expected = {p: a for p, a in profile.items() if p in measured}
        mismatches = sum(measured[p] != a for p, a in expected.items())
        mismatches += sum(p not in expected for p in observed)
        if best is None or mismatches < best:
            best, candidates = mismatches, [i]
        elif mismatches == best:
            candidates.append(i)
    details = dict(called_positions=len(calls), informative_positions=len(measured),
                   mismatches=best, candidate_count=len(candidates),
                   candidates=[data['nodes'][i][0] for i in candidates[:100]],
                   reference=data['source'], method='observed-SNP distance; common tied branch')
    ancestor = common_ancestor(data['nodes'], candidates)
    if ancestor is None or best / len(observed) > MAX_MT_MISMATCH_FRACTION:
        return unavailable('inconclusive', **details)
    profile = profiles[ancestor]
    supporting = [str(p) + a for p, a in observed.items() if profile.get(p) == a]
    # Do not resolve a terminal branch from one isolated derived observation.
    while ancestor >= 0 and len(supporting) < 2:
        ancestor = data['nodes'][ancestor][1]
        if ancestor >= 0:
            profile = profiles[ancestor]
            supporting = [str(p) + a for p, a in observed.items() if profile.get(p) == a]
    if ancestor < 0:
        return unavailable('inconclusive', **details)
    details['discordant_positions'] = sorted(
        p for p in measured if measured[p] != profile.get(p, data['reference'][p - 1]))
    return dict(haplogroup=data['nodes'][ancestor][0], status='estimated',
                supporting_markers=sorted(supporting), **details)


@lru_cache(maxsize=1)
def paternal_markers():
    data = reference('y')
    grouped = defaultdict(list)
    for pos, ancestral, derived, node, name in data['markers']:
        grouped[pos].append((ancestral, derived, node, name, False))
    # Approximate ISOGG placements may only support the broad major group.
    # A negative call at a provisional child never rejects its major group.
    for pos, ancestral, derived, node, name in data.get('approximate_major_markers', []):
        grouped[pos].append((ancestral, derived, node, name, True))
    result = {}
    for pos, rows in grouped.items():
        if len({r[:2] for r in rows}) != 1:
            continue
        # Recurrent sites mapped to incompatible branches cannot resolve Y.
        nodes = {row[2] for row in rows}
        if any(a not in lineage_path(data['nodes'], b) and b not in lineage_path(data['nodes'], a)
               for a in nodes for b in nodes):
            continue
        result[pos] = rows
    return result


def paternal(calls):
    if len(calls) < 10:
        return unavailable(called_positions=len(calls))
    data = reference('y')
    markers = paternal_markers()
    derived, ancestral = defaultdict(set), defaultdict(set)
    approximate = defaultdict(set)
    stable_derived = defaultdict(set)
    names = {}
    for pos, allele in calls.items():
        for anc, der, node, name, provisional in markers.get(pos, []):
            if allele == der:
                derived[node].add(pos)
                names[pos] = name
                if provisional:
                    approximate[node].add(pos)
                else:
                    stable_derived[node].add(pos)
            elif allele == anc and not provisional:
                ancestral[node].add(pos)
    informative = len({p for values in list(derived.values()) + list(ancestral.values()) for p in values})
    details = dict(called_positions=len(calls), informative_positions=informative,
                   reference=data['source'],
                   method='observed-SNP path ranking; approximate placements support major groups only')
    if informative < 10:
        return unavailable(**details)
    observed = set().union(*derived.values()) if derived else set()
    def supported(node):
        return len(stable_derived.get(node, set())) >= 2 or len(approximate.get(node, set())) >= 3

    def agreement(node):
        d, a = len(derived.get(node, set())), len(ancestral.get(node, set()))
        return d / (d + a) if d + a else 1.

    candidates = []
    for node, support in derived.items():
        if not supported(node):
            continue
        path = lineage_path(data['nodes'], node)
        if any(agreement(parent) < MIN_Y_BRANCH_AGREEMENT for parent in path):
            continue
        explained = set().union(*(derived.get(parent, set()) for parent in path))
        conflicts = set().union(*(ancestral.get(parent, set()) for parent in path))
        outside = observed - explained
        if len(outside) / len(observed) > MAX_Y_OFF_PATH_FRACTION:
            continue
        # Strong evidence on incompatible lineages must remain inconclusive.
        # Isolated positives or mostly ancestral rival branches are not vetoes.
        rivals = [other for other in derived
                  if other not in path and node not in lineage_path(data['nodes'], other)
                  and supported(other) and agreement(other) >= MIN_Y_BRANCH_AGREEMENT]
        if rivals:
            continue
        candidates.append((len(outside) + len(conflicts), node))
    best = min((score for score, _ in candidates), default=None)
    tied = [node for score, node in candidates if score == best]
    details.update(candidate_count=len(tied),
                   candidates=[data['nodes'][node][0] for node in tied], mismatches=best)
    ancestor = common_ancestor(data['nodes'], tied)
    if ancestor is None:
        return unavailable('inconclusive', **details)
    path = lineage_path(data['nodes'], ancestor)
    support = set().union(*(derived.get(parent, set()) for parent in path))
    if len(support) < 2 or not supported(ancestor):
        return unavailable('inconclusive', **details)
    details['off_path_positions'] = sorted(observed - support)
    details['discordant_positions'] = sorted(set().union(*(ancestral.get(p, set()) for p in path)))
    details['approximate_major_support'] = len(set().union(*(approximate.get(p, set()) for p in path)))
    return dict(haplogroup=data['nodes'][ancestor][0], status='estimated',
                supporting_markers=[names[p] for p in sorted(support)], **details)


def estimate_haplogroups(text, build='37', simulation=False):
    if simulation:
        return {kind: unavailable('simulation') for kind in ('paternal', 'maternal')}
    if str(build) != '37' or re.search(r'(?:GRCh|hg|build\s*[:=]?\s*)38\b', '\n'.join(text.splitlines()[:100]), re.I):
        return {kind: unavailable('unsupported_build') for kind in ('paternal', 'maternal')}
    calls, qc = read_lineages(text)
    result = {}
    for key, classifier, chrom in [('paternal', paternal, 'Y'), ('maternal', maternal, 'MT')]:
        try:
            result[key] = classifier(calls[chrom])
        except (OSError, ValueError, KeyError):
            # A missing reference must not discard an otherwise valid autosomal
            # report. Preserve a machine-readable reason instead of a guess.
            result[key] = unavailable('unavailable', reason='reference_unavailable')
    for key, chrom in [('paternal', 'Y'), ('maternal', 'MT')]:
        result[key]['qc'] = qc[chrom]
    return result


def haplogroup_line(result, language='pt'):
    from i18n import translate
    values = []
    for key in ('paternal', 'maternal'):
        row = result.get('haplogroups', {}).get(key, {})
        status = row.get('status', 'insufficient_data')
        fallback = {'inconclusive': 'Inconclusivo', 'simulation': 'Não aplicável',
                    'unavailable': 'Não disponível', 'unsupported_build': 'Build não suportado'}.get(status, 'Dados insuficientes')
        values.append(row.get('haplogroup') or translate(fallback, language))
    return f'Paternal Haplogroup: {values[0]} — Maternal Haplogroup: {values[1]}'
