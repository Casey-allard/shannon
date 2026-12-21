import numpy as np, itertools, math, sys
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl

def w_of(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)); c5=np.diag(np.linalg.matrix_power(N,5))
    return (c4**3)*(c5**(-2.23))
C5=gl.cycle(5); w=w_of(C5)[0]; beta=2*w
cons=[]; rhs=[]
for i in range(5):
    r=np.zeros(5); r[i]=1; r[(i+2)%5]=1; cons.append(r); rhs.append(1.0)
cons.append(np.ones(5)); rhs.append(beta)
cons=np.array(cons); rhs=np.array(rhs); m=len(cons)
V=[]
for comb in itertools.combinations(range(m+5),5):
    M=np.zeros((5,5)); b=np.zeros(5)
    for rowi,c in enumerate(comb):
        if c<m: M[rowi]=cons[c]; b[rowi]=rhs[c]
        else: M[rowi,c-m]=-1
    try: x=np.linalg.solve(M,b)
    except np.linalg.LinAlgError: continue
    if np.any(x<-1e-9) or np.any(cons@x>rhs+1e-8): continue
    if not any(np.allclose(x,y,atol=1e-8) for y in V): V.append(x)
V=np.array(V)
print('beta',beta,'num verts',len(V))
for x in V: print(np.round(x,8),'sum',round(float(x.sum()),8))
C5sq=gl.strong_product(C5,C5)
# enumerate all independent 5-sets
isets=[]
def rec(cand,cur):
    if len(cur)==5: isets.append(tuple(cur)); return
    if len(cur)+len(cand)<5: return
    for idx,v in enumerate(cand):
        rec([u for u in cand[idx+1:] if not C5sq[v,u]],cur+[v])
rec(list(range(25)),[])
print('indep 5sets',len(isets))
worst=0; best=None
for I in isets:
    for a in V:
        for b in V:
            s=sum(a[v//5]*b[v%5] for v in I)
            if s>worst: worst=s; best=(a,b,I)
print('worst C5xC5 product weight',worst)
print('best a',best[0],'b',best[1],'I',best[2])
