"""Offline, conservative SNP-only lineage estimates; independent of autosomal fit.

Only observed forward-strand b37 calls are compared. Missing sites never become
reference alleles. These exploratory rules are not HaploGrep/Yleaf algorithms.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path
import csv
import gzip
import hashlib
import json
import re

DATA = Path(__file__).resolve().parent / 'referencias' / 'haplogrupos'
BASES = set('ACGT')
MT_HOTSPOTS = {309, 310, 315, 16182, 16183, 16519}
MIN_MT_BROAD_POSITIONS = 20
MIN_MT_FINE_POSITIONS = 50
MT_BROAD_GROUPS = set('M N R H HV V J T U K I W X A B C D E F G Z O P Q S Y L0 L1 L2 L3 L4 L5 L6'.split())
MAX_MT_MISMATCH_FRACTION = .2
MIN_Y_BRANCH_AGREEMENT = .8
MAX_Y_OFF_PATH_FRACTION = .1
MAX_Y_PATH_MISMATCH_FRACTION = .1
MAX_Y_ISOLATED_ANCESTOR_NEGATIVES = 1


@lru_cache(maxsize=5)
def reference(kind):
    if kind not in {'mt','y','yfull','y38'}:raise ValueError('Unknown lineage reference')
    filename=kind+'.json.gz'
    raw=(DATA/filename).read_bytes()
    manifest=json.loads((DATA/'manifesto.json').read_text())
    if hashlib.sha256(raw).hexdigest()!=manifest['sha256'][filename]:
        raise ValueError('Lineage reference checksum mismatch')
    return json.loads(gzip.decompress(raw))


def read_lineages(text, build='37'):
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
        if chrom == 'Y' and str(build)=='37' and not 2649520 < pos < 59034050:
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


@lru_cache(maxsize=1)
def maternal_tree():
    """Orient only ancestry paths at mt-MRCA; keep rCRS dosage profiles intact."""
    data=reference('mt');nodes=data['nodes']
    roots=[i for i,n in enumerate(nodes) if n[0]=='mt-MRCA']
    if len(roots)!=1:raise ValueError('Missing biological mitochondrial root')
    links=[[] for _ in nodes]
    for i,n in enumerate(nodes):
        if n[1]>=0:
            links[i].append(n[1]);links[n[1]].append(i)
    parents={roots[0]:-1};queue=[roots[0]]
    for node in queue:
        for child in links[node]:
            if child not in parents:parents[child]=node;queue.append(child)
    if len(parents)!=len(nodes):raise ValueError('Disconnected mitochondrial tree')
    return [[n[0],parents[i]] for i,n in enumerate(nodes)]


@lru_cache(maxsize=1)
def maternal_branch_changes():
    profiles,_=maternal_profiles();tree=maternal_tree();ref=reference('mt')['reference'];changes=[]
    for i,node in enumerate(tree):
        parent=node[1]
        if parent<0:changes.append({});continue
        before,after=profiles[parent],profiles[i]
        changes.append({p:after.get(p,ref[p-1]) for p in set(before)|set(after)
            if before.get(p,ref[p-1]) in BASES and after.get(p,ref[p-1]) in BASES
            and before.get(p,ref[p-1])!=after.get(p,ref[p-1])})
    return changes


def maternal_support(node,measured):
    profiles,_=maternal_profiles();tree=maternal_tree();changes=maternal_branch_changes();ref=reference('mt')['reference']
    final=profiles[node];support={}
    for ancestor in lineage_path(tree,node):
        for pos,base in changes[ancestor].items():
            if measured.get(pos)==base and final.get(pos,ref[pos-1])==base:support[pos]=base
    return sorted(str(p)+a for p,a in support.items())


def maternal(calls):
    if len(calls) < MIN_MT_BROAD_POSITIONS:
        return unavailable(called_positions=len(calls))
    data = reference('mt')
    profiles, positions = maternal_profiles()
    measured = {p: a for p, a in calls.items() if p in positions}
    observed = {p: a for p, a in measured.items() if data['reference'][p - 1] != a}
    partial=len(measured)<MIN_MT_FINE_POSITIONS
    if len(measured)<MIN_MT_BROAD_POSITIONS:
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
    tree=maternal_tree()
    ancestor = common_ancestor(tree, candidates)
    if ancestor is None or data['nodes'][ancestor][0]=='mt-MRCA':
        return unavailable('inconclusive', **details)
    if partial:
        # Sparse chips can support only a conventional broad group. Never
        # promote a terminal subclade by relaxing the informative-site floor.
        broad=[i for i in lineage_path(tree,ancestor) if data['nodes'][i][0] in MT_BROAD_GROUPS]
        if not broad:return unavailable('inconclusive',resolution_scope='broad_only',**details)
        ancestor=broad[-1]
    profile = profiles[ancestor]
    supporting = maternal_support(ancestor,measured)
    # Require multiple independent observed states on the selected ancestry path.
    while ancestor >= 0 and len(supporting) < (3 if partial else 2):
        ancestor = tree[ancestor][1]
        if ancestor >= 0:
            profile = profiles[ancestor]
            supporting = maternal_support(ancestor,measured)
    if ancestor < 0 or (partial and data['nodes'][ancestor][0] not in MT_BROAD_GROUPS) or best/max(len(observed),len(supporting),1)>MAX_MT_MISMATCH_FRACTION:
        return unavailable('inconclusive', **details)
    details['resolution_scope']='broad_only' if partial else 'observed_branch'
    details['reference_nodes']=len(data['nodes'])
    mismatched=[{p for p in measured if measured[p]!=profiles[c].get(p,data['reference'][p-1])} for c in candidates]
    details['discordant_positions']=sorted(set.intersection(*mismatched))
    differing=set().union(*(profiles[c].keys() for c in candidates))
    details['untyped_discriminating_positions']=sorted(p for p in differing if p not in measured
        and len({profiles[c].get(p,data['reference'][p-1]) for c in candidates})>1
        and all(profiles[c].get(p,data['reference'][p-1]) in BASES for c in candidates))
    details['ancestry_root']='mt-MRCA'
    details['coordinate_reference']='rCRS'
    details['distance_scope']='minimum distance to observed best-fit profiles; discordant positions shared by all tied profiles'
    return dict(haplogroup=data['nodes'][ancestor][0], status='estimated',
                supporting_markers=sorted(supporting), **details)


@lru_cache(maxsize=2)
def paternal_markers(kind='y'):
    data = reference(kind)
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
        if len(nodes)>1 and any(a not in lineage_path(data['nodes'], b) and b not in lineage_path(data['nodes'], a)
               for a in nodes for b in nodes):
            continue
        result[pos] = rows
    return result


def _paternal(calls,kind='y'):
    if len(calls) < 10:
        return unavailable(called_positions=len(calls))
    data = reference(kind)
    markers = paternal_markers() if kind=='y' else paternal_markers(kind)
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

    paths={node:lineage_path(data['nodes'],node) for node in derived}
    candidates = []
    for node, support in derived.items():
        if not supported(node):
            continue
        path = paths[node]
        isolated={p for parent in path if parent!=node and not derived.get(parent) and len(ancestral.get(parent,set()))==1 for p in ancestral[parent]}
        if len(isolated)>MAX_Y_ISOLATED_ANCESTOR_NEGATIVES:
            continue
        if any(agreement(parent)<MIN_Y_BRANCH_AGREEMENT for parent in path
               if not (parent!=node and not derived.get(parent) and len(ancestral.get(parent,set()))==1)):
            continue
        explained = set().union(*(derived.get(parent, set()) for parent in path))
        conflicts = set().union(*(ancestral.get(parent, set()) for parent in path))
        outside = observed - explained
        if len(conflicts)/max(len(explained|conflicts),1)>MAX_Y_PATH_MISMATCH_FRACTION:
            continue
        if len(outside) / len(observed) > MAX_Y_OFF_PATH_FRACTION:
            continue
        # Strong evidence on incompatible lineages must remain inconclusive.
        # Isolated positives or mostly ancestral rival branches are not vetoes.
        rivals = [other for other in derived
                  if other not in path and node not in paths[other]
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
    details['node_index']=ancestor
    details['tree']='ISOGG' if kind=='y' else 'YFull v14'
    details['reference_nodes']=len(data['nodes'])
    details['supporting_positions']=sorted(support)
    details['terminal_supporting_positions']=sorted(stable_derived.get(ancestor,set()))
    details['off_path_positions'] = sorted(observed - support)
    details['discordant_positions'] = sorted(set().union(*(ancestral.get(p, set()) for p in path)))
    details['tolerated_isolated_ancestor_positions']=sorted({p for parent in path if parent!=ancestor and not derived.get(parent) and len(ancestral.get(parent,set()))==1 for p in ancestral[parent]})
    details['partial_subclades']=[dict(haplogroup=data['nodes'][child][0],independent_support=len(stable_derived[child]),
        status='not_resolved',supporting_positions=sorted(stable_derived[child]))
        for child in sorted(stable_derived) if len(stable_derived[child])==1 and child not in path
        and ancestor in paths[child] and agreement(child)>=MIN_Y_BRANCH_AGREEMENT]
    details['approximate_major_support'] = len(set().union(*(approximate.get(p, set()) for p in path)))
    return dict(haplogroup=data['nodes'][ancestor][0], status='estimated',
                supporting_markers=[names[p] for p in sorted(support)], **details)


def paternal(calls):
    """Retain the original independent ISOGG classifier for comparison."""
    return _paternal(calls,'y')


def _cross_tree_conflicts(calls,origin,destination,kind):
    """Compare observed SNPs defining the called node, not tree name strings."""
    data=reference(kind);node=destination['node_index']
    path=set(lineage_path(data['nodes'],node));markers=paternal_markers() if kind=='y' else paternal_markers(kind)
    conflicts=set()
    for pos in origin.get('terminal_supporting_positions',origin.get('supporting_positions',[])):
        for anc,der,other,name,provisional in markers.get(pos,[]):
            if not provisional and calls.get(pos)==der and other not in path and node not in lineage_path(data['nodes'],other):
                conflicts.add(pos)
    return conflicts


def paternal_expanded(calls):
    """Two independent trees; YFull preferred, incompatible evidence rejected."""
    analyses={}
    for label,kind in [('ISOGG','y'),('YFull v14','yfull')]:
        try:analyses[label]=_paternal(calls,kind)
        except (OSError,ValueError,KeyError):
            analyses[label]=unavailable('unavailable',reason='reference_unavailable')
    old,new=analyses['ISOGG'],analyses['YFull v14']
    estimated=[r for r in (new,old) if r['status']=='estimated']
    if not estimated:
        base=new if new.get('informative_positions',0)>=old.get('informative_positions',0) else old
        return dict(base,analyses=analyses)
    if len(estimated)==2:
        major=lambda r:re.match(r'^([A-T])(?:[0-9-]|$)',r['haplogroup'])
        a,b=major(old),major(new)
        conflicts=_cross_tree_conflicts(calls,old,new,'yfull')|_cross_tree_conflicts(calls,new,old,'y')
        if (a and b and a[1]!=b[1]) or len(conflicts)>=2:
            return unavailable('inconclusive',called_positions=len(calls),
                informative_positions=max(r.get('informative_positions',0) for r in estimated),
                reason='discordant_reference_trees',cross_tree_conflicting_positions=sorted(conflicts),analyses=analyses)
    selected=new if new['status']=='estimated' else old
    return dict(selected,analyses=analyses,
        selection_policy='Independent YFull v14 preferred when supported; ISOGG retained as comparison. Names are not asserted equivalent; conflicting observed branch placements remain inconclusive.')


@lru_cache(maxsize=1)
def paternal_build38_map():
    return {p38:(p37,anc,der) for p38,p37,anc,der in reference('y38')['markers']}


def map_paternal_build38(calls):
    mapping=paternal_build38_map();converted={};blocked=set();unmapped=0;incompatible=0
    for pos,allele in calls.items():
        if pos not in mapping:
            unmapped+=1;continue
        target,anc,der=mapping[pos]
        if allele not in (anc,der):
            incompatible+=1;continue
        if target in blocked:continue
        if target in converted and converted[target]!=allele:
            converted.pop(target);blocked.add(target);continue
        converted[target]=allele
    return converted,dict(mapped_positions=len(converted),unmapped_positions=unmapped,
        incompatible_allele_positions=incompatible,conflicting_mapped_positions=len(blocked))


def estimate_haplogroups(text, build='37', simulation=False):
    if simulation:
        return {kind: unavailable('simulation') for kind in ('paternal', 'maternal')}
    build=str(build)
    headers='\n'.join(line for line in text.splitlines()[:100] if line.lstrip().startswith('#'))
    declared=set(re.findall(r'(?:GRCh|hg|build\s*[:=]?\s*)(37|38)\b',headers,re.I))
    if build not in {'37','38'} or len(declared)>1 or (build=='38' and declared=={'37'}):
        return {kind: unavailable('unsupported_build') for kind in ('paternal', 'maternal')}
    if declared=={'38'}:build='38'
    calls, qc = read_lineages(text,build)
    original_y_positions=len(calls['Y'])
    if build=='38':
        try:
            calls['Y'], mapping_qc=map_paternal_build38(calls['Y'])
            qc['Y'].update(mapping_qc)
        except (OSError,ValueError,KeyError):
            return dict(paternal=unavailable('unavailable',reason='reference_unavailable',input_build=build),
                maternal=unavailable('unsupported_build'))
    result = {}
    for key, classifier, chrom in [('paternal', paternal_expanded, 'Y'), ('maternal', maternal, 'MT')]:
        try:
            result[key] = unavailable('unsupported_build') if build=='38' and chrom=='MT' else classifier(calls[chrom])
        except (OSError, ValueError, KeyError):
            # A missing reference must not discard an otherwise valid autosomal
            # report. Preserve a machine-readable reason instead of a guess.
            result[key] = unavailable('unavailable', reason='reference_unavailable')
    for key, chrom in [('paternal', 'Y'), ('maternal', 'MT')]:
        result[key]['qc'] = qc[chrom]
        result[key]['input_build']=build
        if key=='paternal':
            result[key]['coordinate_build']='37'
            result[key]['input_called_positions']=original_y_positions
            if build=='38':result[key]['coordinate_method']='Pinned one-to-one hg38/hg19 marker mapping; no whole-genome conversion'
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
    paternal_label=translate('Haplogrupo paterno',language)
    maternal_label=translate('Haplogrupo materno',language)
    return f'{paternal_label}: {values[0]} — {maternal_label}: {values[1]}'
