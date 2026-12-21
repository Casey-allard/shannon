import numpy as np, itertools, sys
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl
def w_of(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)); c5=np.diag(np.linalg.matrix_power(N,5))
    return (c4**3)*(c5**(-2.23))
C5=gl.cycle(5); w=float(w_of(C5)[0]); print('w',w)
# edges u_i = e_i+e_{i+1}
U=[]
for i in range(5):
    u=np.zeros(5); u[i]=1; u[(i+1)%5]=1; U.append(u)
U=np.array(U); print('rank',np.linalg.matrix_rank(U))
facets=[]
# facet opposite 0: sum q <=2 (all u_i sum2)
facets.append((np.ones(5),2.0))
for i in range(5):
    # a . u_j = 0 for j != i, a . u_i = 1
    A=np.zeros((5,5)); b=np.zeros(5)
    for r,j in enumerate([j for j in range(5) if j!=i]):
        A[r]=U[j]
    A[4]=U[i]; b[4]=1.0
    a=np.linalg.solve(A,b)
    # verify other values 0, a.u_i=1. inequality a.q<=0 on simplex? all u_j j!=i give0, u_i gives1, 0 gives0; so <=0 is facet through 0 others, excludes u_i.
    facets.append((-a,0.0))
# D_w QSTAB(C5)^circ = {b: b/w in simplex} => a.b <= w*rhs
cons=[]; rhs=[]
for a,c in facets:
    cons.append(a); rhs.append(w*c)
# STAB(C5)^circ: independent pairs i,i+2
for i in range(5):
    r=np.zeros(5); r[i]=1; r[(i+2)%5]=1; cons.append(r); rhs.append(1.0)
cons=np.array(cons); rhs=np.array(rhs); m=len(cons)
print('constraints',m)
# feasibility check of uniform b=t1: D_w facets sum:5t<=2w -> t<=0.4w=0.3919; other facets a.1? alternating sums maybe? compute
ones=np.ones(5)
print('facet vals at ones',cons@ones,'rhs',rhs)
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
print('num vertices',len(V))
for x in V: print(np.round(x,7),'sum',round(float(x.sum()),7))
C5sq=gl.strong_product(C5,C5)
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
