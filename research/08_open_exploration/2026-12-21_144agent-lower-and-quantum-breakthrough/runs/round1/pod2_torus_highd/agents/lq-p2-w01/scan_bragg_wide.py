#!/usr/bin/env python3
"""Wider circulant / negacyclic (Bragg) scan: all a0 in {2,3,4}, a1..a4 in {-3..3}.
Also records best exact rmin7 for det in [368,525]."""
import sys, time, json, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fast_lattice2 import eval5

def build_circ(a):
    d=5; return [[a[(j-i)%d] for j in range(d)] for i in range(d)]

S=[[0]*5 for _ in range(5)]
for i in range(4): S[i+1][i]=1
S[0][4]=-1
def mm(A,B):
    return [[sum(A[i][t]*B[t][j] for t in range(5)) for j in range(5)] for i in range(5)]
I=[[1 if i==j else 0 for j in range(5)] for i in range(5)]
Sp=[I]
for k in range(1,5): Sp.append(mm(Sp[-1],S))
def build_nega(a):
    return [[sum(a[k]*Sp[k][i][j] for k in range(5)) for j in range(5)] for i in range(5)]

if __name__=='__main__':
    name=sys.argv[1]
    vals=(-3,-2,-1,0,1,2,3)
    best=[]; n=0; nok=0; t0=time.time()
    for a0 in (2,3,4):
        for coeffs in itertools.product(vals,repeat=4):
            a=[a0]+list(coeffs)
            B=build_circ(a) if name=='circ' else build_nega(a)
            r=eval5(B)
            if r is None or r['t'] is None: continue
            n+=1
            if r['ok'] and 368<=r['M']<=525:
                nok+=1; print('FEASIBLE',name,r['M'],r['t'],a,flush=True)
            if r['M']>=360:
                best.append((r['rmin7'],r['M'],r['t'],r['ok'],a,B))
                if len(best)>800:
                    best.sort(key=lambda x:-x[0]); best=best[:400]
    best.sort(key=lambda x:-x[0])
    out={'name':name,'n_eval':n,'n_ok_in_range':nok,'seconds':time.time()-t0,
         'top':[{'rmin7':a,'M':b,'t':c,'ok':d,'a':e,'B':f} for a,b,c,d,e,f in best[:30]]}
    for x in out['top'][:10]: print(name,round(x['rmin7'],4),x['M'],x['t'],x['ok'],x['a'],flush=True)
    (Path(__file__).resolve().parent/f'scan_{name}_wide.json').write_text(json.dumps(out,indent=1)+'\n')
