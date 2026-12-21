#!/usr/bin/env python3
"""k=1: all 2801 projective lines; |F| distribution and greedy MIS stats."""
import numpy as np, json, time, sys
from collections import Counter
from d5q import *

def qline(v):
    v=canon_vec(v); piv=int(np.nonzero(v)[0][0]); keep=[c for c in range(5) if c!=piv]
    Pm=np.zeros((4,5),dtype=np.int64)
    for idx,c in enumerate(keep):
        Pm[idx,c]=1; Pm[idx,piv]=(-int(v[c]))%7
    return Pm

def main():
    lines=all_lines()
    rng=np.random.default_rng(20261221)
    rows=[]
    t0=time.time()
    for li,v in enumerate(lines):
        if not line_valid(v): continue
        Pm=qline(v); F=quotient_F(Pm)
        rows.append({'line':[int(x) for x in canon_vec(v)],'piv':int(np.nonzero(v)[0][0]),'nF':len(F)})
    nF=np.array([r['nF'] for r in rows])
    print('valid lines',len(rows),'|F| min',int(nF.min()),'max',int(nF.max()),'mean',float(nF.mean()),'hist',sorted(Counter(nF.tolist()).items())[:25],flush=True)
    # greedy 1 trial each (fast) to rank
    for r in rows:
        v=np.array(r['line']); Pm=qline(v); F=quotient_F(Pm)
        sh,N=shift_tables(4,F)
        I=greedy_mis(sh,N,rng,n_trials=1)
        r['greedy1']=len(I)
    g=np.array([r['greedy1'] for r in rows])
    print('greedy1 min',int(g.min()),'max',int(g.max()),'mean',float(g.mean()),'hist',sorted(Counter(g.tolist()).items()),flush=True)
    order=sorted(range(len(rows)), key=lambda i:(-rows[i]['greedy1'], rows[i]['nF']))
    top=[rows[i] for i in order[:20]]
    print('TOP by greedy1:',json.dumps(top[:10]),flush=True)
    order2=sorted(range(len(rows)), key=lambda i:(rows[i]['nF'], -rows[i]['greedy1']))
    print('SMALL nF lines:',json.dumps([rows[i] for i in order2[:15]]),flush=True)
    json.dump({'valid':len(rows),'nF_hist':sorted(Counter(nF.tolist()).items()),'greedy1_hist':sorted(Counter(g.tolist()).items()),'rows':rows},open('k1_scan.json','w'),indent=1)
    print('elapsed',round(time.time()-t0,1),flush=True)

if __name__=='__main__': main()
