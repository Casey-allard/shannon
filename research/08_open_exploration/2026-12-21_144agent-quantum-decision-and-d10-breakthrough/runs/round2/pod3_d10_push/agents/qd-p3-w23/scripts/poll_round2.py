#!/usr/bin/env python3
"""Concise poll: round2 candidate witnesses, watcher alerts, ledger snapshot stats."""
import json, collections
from pathlib import Path
HERE=Path(__file__).resolve().parent; MY=HERE.parent
R2=MY.parent
rows=[]
for ag in sorted(list(R2.glob('qd-p3-w*'))+list(R2.glob('qd-pod3'))):
    if ag.name=='qd-p3-w23': continue
    for p in sorted(ag.rglob('*.json')):
        try: o=json.loads(p.read_text())
        except Exception: continue
        if isinstance(o,dict) and o.get('kind')=='discrete_z7':
            rows.append((ag.name,o.get('d'),len(o.get('points',[])),str(p.relative_to(R2))))
by=collections.Counter((r[0],r[1],r[2]) for r in rows)
print("candidate files:",len(rows),"unique(size/agent groups):",len(by))
big=[r for r in rows if isinstance(r[2],int) and r[2]>134753]
print("M>134753 witness files:",len(big))
for b in big[:30]: print("  BIG",b)
al=MY/'outputs/ALERT_candidates_above_134753.json'
print("ALERT file:", "present" if al.exists() else "none")
wl=MY/'outputs/watch_new_candidates.jsonl'
if wl.exists():
    lines=[json.loads(x) for x in wl.read_text().splitlines() if x.strip()]
    print("watch verified sets:",len(lines),"last:",lines[-1]['ts'] if lines else None,
          "max M:",max((x['M'] for x in lines),default=None),
          "conflicts:",sum(1 for x in lines if not x['valid_boxsum']))
lp=MY/'ROUND2_verification_ledger.json'
if lp.exists():
    L=json.loads(lp.read_text())
    print("ledger:",L['scan'],"invalid/retracted:",len(L.get('invalid_or_retracted',[])),
          "above134753:",len(L.get('candidates_exceeding_134753',[])),"beating:",L.get('n_baseline_beating'))
    print("best_valid_by_d:",{k:v['M'] for k,v in L.get('best_valid_by_d_round2_candidates',{}).items()})
# presence of submissions/readmes
subs=sum(1 for ag in R2.glob('qd-p3-w*') if (ag/'submission.json').exists())
rds=sum(1 for ag in R2.glob('qd-p3-w*') if (ag/'README.md').exists())
print("round2 agent submissions:",subs,"readmes:",rds)
