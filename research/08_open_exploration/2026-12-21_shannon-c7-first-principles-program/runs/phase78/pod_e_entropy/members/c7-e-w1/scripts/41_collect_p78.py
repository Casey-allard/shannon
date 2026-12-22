#!/usr/bin/env python3
"""Collect all wave states/queues/histories; archive unique exact records by K."""
from __future__ import annotations
import argparse,json,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/'outputs'
sys.path.insert(0,HERE)
import n21_lib as L

def keyK(r):
    return tuple(tuple(int(x) for x in row) for row in r['K'])

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--tag',default='wave1'); args=ap.parse_args()
    recs={}; sources={}; worker_totals={}; worker_best={}
    # states
    for p in sorted((OUT/'states').glob('*.json')):
        try: st=json.loads(p.read_text())
        except Exception: continue
        role=st.get('role') or p.stem
        b=st.get('best')
        if isinstance(b,dict) and 'K' in b:
            k=keyK(b); recs.setdefault(k,b); sources.setdefault(k,set()).add('state:'+p.stem)
            worker_best[p.stem]={'role':role,'R_phi':b.get('R_phi'),'R2':b.get('R2'),'D':b.get('D'),'pivots':b.get('pivots'),'elapsed_sec':st.get('elapsed_sec'),'complete':st.get('complete'),'counts':st.get('counts')}
        for r in st.get('archive') or []:
            if isinstance(r,dict) and 'K' in r:
                k=keyK(r); recs.setdefault(k,r); sources.setdefault(k,set()).add('state:'+p.stem)
        worker_totals[p.stem]=st.get('counts',{})
    # queues
    for p in sorted((OUT/'queue').glob('*.jsonl')):
        try:
            with open(p) as f:
                for line in f:
                    try: r=json.loads(line)
                    except Exception: continue
                    if isinstance(r,dict) and 'K' in r:
                        k=keyK(r); recs.setdefault(k,r); sources.setdefault(k,set()).add('queue:'+p.stem)
        except Exception: pass
    # history
    for p in sorted((OUT/'history').glob('*.jsonl')):
        try:
            with open(p) as f:
                for line in f:
                    try: r=json.loads(line)
                    except Exception: continue
                    if isinstance(r,dict) and 'K' in r:
                        k=keyK(r); recs.setdefault(k,r); sources.setdefault(k,set()).add('history:'+p.stem)
        except Exception: pass
    items=[]
    for k,r in recs.items():
        rr=dict(r); rr['K']=[list(row) for row in r['K']]
        items.append(rr)
    items.sort(key=lambda r: float(r['R_phi']))
    # totals over current workers
    totals={}
    for role,c in worker_totals.items():
        for k,v in (c or {}).items():
            if isinstance(v,(int,float)): totals[k]=totals.get(k,0)+v
    hist_counts={}
    for p in sorted((OUT/'history').glob('*.jsonl')):
        try:
            with open(p) as _f: hist_counts[p.stem]=sum(1 for _ in _f)
        except Exception: pass
    # distinct D among top 200
    ds={}
    for r in items[:300]:
        ds[str(r['D'])]=ds.get(str(r['D']),0)+1
    out={'generated':time.strftime('%Y-%m-%d %H:%M:%S'),'tag':args.tag,
         'n_unique_records':len(items),'n_worker_states':len(worker_best),
         'worker_best':worker_best,'worker_counts':worker_totals,'totals':totals,
         'history_lines':hist_counts,'distinct_D_top300':ds,
         'global_best':items[0] if items else None,
         'top':items[:80],
         'top20_src':{str(i):sorted(sources.get(keyK(r),[])) for i,r in enumerate(items[:20])}}
    L.save_json(OUT/f'archive_summary_{args.tag}.json',out)
    if items: L.save_json(OUT/'best_overall.json',dict(items[0],archive_unique=len(items),collected=out['generated']))
    print(json.dumps({k:out[k] for k in ['tag','n_unique_records','n_worker_states','totals','history_lines','global_best']},indent=1)[:4000])
    print('TOP10')
    for i,r in enumerate(items[:10]): print(i,repr(r['R_phi']),repr(r.get('R2')),r['D'],r.get('pivots'),sorted(sources.get(keyK(r),[]))[:6])
if __name__=='__main__': main()
