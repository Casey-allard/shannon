#!/usr/bin/env python3
"""Fast k=1 exhaustive scan: all 2680 valid projective lines in F7^5.
For each: quotient G=F7^4 (N=2401), F=pi(B)\\{0}, greedy multi-start MIS.
Saves per-line |F| and greedy results; prioritized strongest for ILS."""
import numpy as np, json, time, sys, itertools
from d5q import all_lines, line_valid, canon_vec, quotient_F, B5
from d5qfast import shift_tables_digit, greedy_mis_fast

def qline(v):
    v=canon_vec(v); piv=int(np.nonzero(v)[0][0]); keep=[c for c in range(5) if c!=piv]
    Pm=np.zeros((4,5),dtype=np.int64)
    for idx,c in enumerate(keep):
        Pm[idx,c]=1; Pm[idx,piv]=(-int(v[c]))%7
    return Pm

def main():
    lines=all_lines(); rng=np.random.default_rng(20261221)
    valid=[v for v in lines if line_valid(v)]
    rows=[]
    t0=time.time()
    ntrials=int(sys.argv[1]) if len(sys.argv)>1 else 4
    for idx,v in enumerate(valid):
        Pm=qline(v); F=quotient_F(Pm)
        sh=shift_tables_digit(4,F)
        I=greedy_mis_fast(sh,2401,rng,n_trials=ntrials)
        rows.append({'line':[int(x) for x in canon_vec(v)],'piv':int(np.nonzero(v)[0][0]),'nF':len(F),'greedy':len(I)})
        if (idx+1)%200==0:
            g=np.array([r['greedy'] for r in rows])
            print(f'{idx+1}/{len(valid)} elapsed {time.time()-t0:.1f}s best {int(g.max())} mean {g.mean():.1f}',flush=True)
    g=np.array([r['greedy'] for r in rows]); nF=np.array([r['nF'] for r in rows])
    from collections import Counter
    print('nF hist',sorted(Counter(nF.tolist()).items()))
    print('greedy hist',sorted(Counter(g.tolist()).items()))
    top=sorted(rows,key=lambda r:(-r['greedy'],r['nF']))[:20]
    print('TOP greedy:',[(r['greedy'],r['nF'],r['line']) for r in top[:10]])
    small=sorted(rows,key=lambda r:(r['nF'],-r['greedy']))[:20]
    print('SMALL nF:',[(r['greedy'],r['nF'],r['line']) for r in small[:10]])
    json.dump({'valid':len(rows),'ntrials':ntrials,'rows':rows,'nF_hist':sorted(Counter(nF.tolist()).items()),'greedy_hist':sorted(Counter(g.tolist()).items()),'seconds':time.time()-t0},open('k1_fast.json','w'),indent=1)
    print('DONE elapsed',round(time.time()-t0,1),flush=True)

if __name__=='__main__': main()
