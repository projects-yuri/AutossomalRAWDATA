"""Offline regression checks on generated reference profiles. No personal RAW input.

Usage: python scripts/audit_lineages.py
Run the same script on an older source tree to compare results.
"""
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import haplogrupos as h

MT_TARGETS='A2 B2 C1 D1 H2a2a1 L1b L2a1 L3e U4c1a J1 T2 K1'.split()
Y_TARGETS='B-M8633 E-M2 Q-L275 R-M269 C-M217 T-M70 D-M174 A0 J I O N'.split()


def score(table,result,truth,tree):
    name=result.get('haplogroup')
    allowed=[tree[i][0] for i in h.lineage_path(tree,truth)]
    if not name:table['undetermined']+=1
    elif name==allowed[-1]:table['exact']+=1
    elif name in allowed:table['ancestor']+=1
    else:table['incompatible']+=1


def audit():
    tables=defaultdict(Counter)
    d=h.reference('mt')
    tree=h.maternal_tree()
    profiles,positions=h.maternal_profiles()
    for name in MT_TARGETS:
        node=next(i for i,r in enumerate(tree) if r[0]==name)
        calls={p:profiles[node].get(p,d['reference'][p-1]) for p in sorted(positions)}
        for build in ('37','38'):
            text=f'# GRCh{build}\n'+'\n'.join(f'rs{p} MT {p} {a}' for p,a in calls.items())
            score(tables['mt_'+build],h.estimate_haplogroups(text)['maternal'],node,tree)
        # Inject a derived state from a one-step child and one unrelated
        # disagreement. An over-specific child is incompatible with the truth.
        neighbors=[]
        for i,r in enumerate(tree):
            if r[1]!=node:continue
            changed=h.maternal_branch_changes()[i]
            if len(changed)==1:neighbors.append(changed)
        for changed in neighbors[:2]:
            noisy=dict(calls)
            noisy.update(changed)
            pos=next(p for p in (73,750,1438) if p not in changed)
            noisy[pos]=next(a for a in 'ACGT' if a!=noisy[pos])
            score(tables['mt_two_errors'],h.maternal(noisy),node,tree)
    y=h.reference('yfull')['nodes']
    markers=h.paternal_markers('yfull')
    stable=defaultdict(list)
    for p,rows in sorted(markers.items()):
        if len({r[2] for r in rows})==1:stable[rows[0][2]].append(p)
    for name in Y_TARGETS:
        parent=next(i for i,r in enumerate(y) if r[0]==name)
        child=next(i for i,r in enumerate(y) if r[1]==parent and len(stable[i])>=2)
        path=set(h.lineage_path(y,child))
        negatives=[p for p in sorted(markers) if not any(r[2] in path for r in markers[p])][:20]
        calls={p:markers[p][0][0] for p in negatives}
        for p in stable[parent][:3]:calls[p]=markers[p][0][1]
        for i,label in enumerate(('sparse','resolved')):
            p=stable[child][i]
            calls[p]=markers[p][0][1]
            score(tables['yfull_'+label],h._paternal(calls,'yfull'),child,y)
            score(tables['paternal_'+label],h.paternal_expanded(calls),child,y)
    return {k:{label:v[label] for label in ('exact','ancestor','incompatible','undetermined')}
            for k,v in sorted(tables.items())}


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
