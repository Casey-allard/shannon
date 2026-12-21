import math, itertools, numpy as np, time
import gutil as gl
r=1/math.sqrt(5)
C5=gl.cycle(5); C5sq=gl.strong_product(C5,C5)
cons=[]; rhs=[]
# STAB(C5)^circ: independent pairs distance2
for i in range(5):
    row=np.zeros(5); row[i]=1; row[(i+2)%5]=1; cons.append(row); rhs.append(1.0)
# maximal cliques (edges) RHS 2r
for i in range(5):
    row=np.zeros(5); row[i]=1; row[(i+1)%5]=1; cons.append(row); rhs.append(2*r)
# odd hole C5 RHS 5r
cons.append(np.ones(5)); rhs.append(5*r)
cons=np.array(cons); rhs=np.array(rhs); m=len(cons)
V=[]
for comb in itertools.combinations(range(m+5),5):
    M=np.zeros((5,5)); b=np.zeros(5)
    for rowi,c in enumerate(comb):
        if c<m: M[rowi]=cons[c]; b[rowi]=rhs[c]
        else: M[rowi,c-m]=-1
    try: x=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: continue
    if np.any(x<-1e-9): continue
    if np.any(cons@x>rhs+1e-8): continue
    if not any(np.allclose(x,y,atol=1e-8) for y in V): V.append(x)
V=np.array(V)
print('vertices',len(V))
for x in V: print(np.round(x,6), 'sum',round(float(x.sum()),6))
MIS=[tuple(c) for c in gl.maximal_cliques(gl.complement(C5sq))]
print('MIS C5sq',len(MIS))
worst=(-1,None,None,None)
for I in MIS:
    idx=np.array(I); ii=idx//5; jj=idx%5
    for v in V:
        for w in V:
            s=float(np.sum(v[ii]*w[jj]))
            if s>worst[0]: worst=(s,v.copy(),w.copy(),I)
print('worst',worst[0]); print('v',worst[1]); print('w',worst[2]); print('I',worst[3])
