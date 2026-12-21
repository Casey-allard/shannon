#!/usr/bin/env python3
"""ILS MIS on k=1 lines with smallest |F|."""
import numpy as np, json, time, sys
from d5q import *
from d5qfast import shift_tables_digit, greedy_mis_fast, ils_mis
from k1_fast import qline

def run_for_line(v,rng,seconds,ntrials=6):
    Pm=qline(v); F=quotient_F(Pm)
    sh=shift_tables_digit(4,F)
    I0=greedy_mis_fast(sh,2401,rng,n_trials=ntrials)
    I=ils_mis(sh,2401,rng,start=I0,seconds=seconds)
    return len(F),len(I0),I

if __name__=='__main__':
    secs=float(sys.argv[1]) if len(sys.argv)>1 else 10.0
    maxlines=int(sys.argv[2]) if len(sys.argv)>2 else 8
    rng=np.random.default_rng(7)
    lines=all_lines(); valid=[canon_vec(v) for v in lines if line_valid(v)]
    t0=time.time()
    rows=[]
    for v in valid:
        rows.append((len(quotient_F(qline(v))),v))
    rows.sort(key=lambda t:(t[0],tuple(t[1])))
    print('smallest nF lines:',[(r[0],[int(x) for x in r[1]]) for r in rows[:maxlines]],flush=True)
    out=[]
    for nF,v in rows[:maxlines]:
        t=time.time()
        nf,i0,I=run_for_line(v,rng,secs)
        print(f'line {v.tolist()} nF={nf} greedy={i0} ils={len(I)} secs={time.time()-t:.1f}',flush=True)
        out.append({'line':[int(x) for x in v],'nF':nf,'greedy':i0,'ils':len(I),'I':[int(x) for x in I]})
        json.dump(out,open('ils_small_result.json','w'),indent=1)
    print('done total',round(time.time()-t0,1),flush=True)
