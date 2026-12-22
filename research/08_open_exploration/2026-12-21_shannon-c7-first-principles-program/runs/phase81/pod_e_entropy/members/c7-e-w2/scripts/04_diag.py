#!/usr/bin/env python3
import sys, time, json, itertools, numpy as np
from pathlib import Path
HERE=Path(__file__).resolve().parent; sys.path.insert(0,str(HERE))
import n21_lib as L, ordereval as OE
K21=np.array([
[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],
[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],
[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],
[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],
[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],
[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],
[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
D,wt=L.buildD(K21)
fe=OE.FastEval(D,wt)
o0=list(range(21)); base=fe(o0)
print('base',repr(base))
def moves_single(n=21):
    out=[]
    for i in range(n):
        for j in range(i+1,n):
            o=o0[:]; o[i],o[j]=o[j],o[i]; out.append(('swap',i,j,o))
    for i in range(n):
        for j in range(n):
            if i==j: continue
            o=o0[:]; x=o.pop(i); o.insert(j,x); out.append(('ins',i,j,o))
    for i in range(n):
        for j in range(i+2,n):
            o=o0[:]; o[i:j+1]=o[i:j+1][::-1]; out.append(('rev',i,j,o))
    return out
t0=time.time(); mv=moves_single(); vals=[]; best=None
for tag,i,j,o in mv:
    v=fe(o); vals.append(v)
vals=np.array(vals); d=vals-base
print('single moves n=',len(mv),'time',round(time.time()-t0,2))
print('min delta',d.min(),'max delta',d.max(),'#strict improve <-1e-9',int((d<-1e-9).sum()),
      '#tie |d|<=1e-12',int((abs(d)<=1e-12).sum()),'#tie<=1e-10',int((abs(d)<=1e-10).sum()),'#worse',int((d>1e-9).sum()))
idx=np.argsort(d)[:15]
print('best neighbours:', [(mv[k][0],mv[k][1],mv[k][2],float(d[k])) for k in idx])
# tie move type counts
for typ in ('swap','ins','rev'):
    dd=np.array([vals[k]-base for k,(tag,i,j,o) in enumerate(mv) if tag==typ])
    print(typ,'count',len(dd),'ties<=1e-12',int((abs(dd)<=1e-12).sum()),'min',dd.min())

# 3-cycles and double transpositions counts
t0=time.time(); n_3c=0; n_dt=0; best3=(1e9,None); ties3=0
for a,b,c in itertools.combinations(range(21),3):
    # two 3-cycles: a->b->c, a->c->b
    for cyc in ((a,b,c),(a,c,b)):
        o=o0[:]
        # permute values at positions a,b,c: element at a moves to b etc.
        o[a],o[b],o[c]=o0[cyc[0]],o0[cyc[1]],o0[cyc[2]]
        v=fe(o); n_3c+=1
        if v-base < best3[0]: best3=(v-base,(cyc,o))
        if abs(v-base)<=1e-12: ties3+=1
print('3-cycles',n_3c,'min delta',best3[0],'ties',ties3,'time',round(time.time()-t0,2))
print('best3',best3[1][0])
out={
 'generated': time.strftime('%Y-%m-%d %H:%M:%S'),
 'space': 'n21 D7721',
 'baseline_fast_cpp': float(base),
 'single_moves': {'n': len(mv), 'min_delta': float(d.min()), 'max_delta': float(d.max()),
   'n_strict_improved_lt_-1e-9': int((d < -1e-9).sum()),
   'n_ties_le_1e-12': int((np.abs(d) <= 1e-12).sum()),
   'n_ties_le_1e-10': int((np.abs(d) <= 1e-10).sum()),
   'n_worse_gt_1e-9': int((d > 1e-9).sum()),
   'by_type': {typ: {'n': int(len(dd)), 'ties_le_1e-12': int((np.abs(dd) <= 1e-12).sum()), 'min_delta': float(dd.min())}
               for typ in ('swap','ins','rev')
               for dd in [np.array([vals[k]-base for k,(tag,i,j,o) in enumerate(mv) if tag==typ])]}},
 'three_cycles': {'n': int(n_3c), 'min_delta': float(best3[0]), 'n_ties_le_1e-12': int(ties3),
   'n_improved_lt_-1e-9': int(best3[0] < -1e-9)},
 'best_neighbour_delta': float(d.min()),
}
json.dump(out, open('outputs/04_diag.json','w'), indent=1)
