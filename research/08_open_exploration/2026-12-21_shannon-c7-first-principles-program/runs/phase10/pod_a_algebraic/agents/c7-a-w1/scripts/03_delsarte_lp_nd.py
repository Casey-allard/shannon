import itertools, json, math, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
out={}
for n in (2,3):
    N=7**n
    B={0,1,2,5,6}
    def inB(k): return all(x in B for x in k)
    coords=list(itertools.product(range(7),repeat=n))
    idx={c:i for i,c in enumerate(coords)}
    outside=[k for k in coords if not inB(k)]
    xs=list(range(1,N))  # variables g_x
    rows=[]; cols=[]; vals=[]; b=[]
    # g0=1 contributes e^{-2pi i k.0}=1 to each Fourier equation; require sum_{x!=0} g_x exp(...) = -1
    # use all outside k, real and imag equations (some redundant)
    for ri,k in enumerate(outside):
        dot=np.array([sum(k[t]*coords[x][t] for t in range(n)) for x in xs])
        # dot mod7
        th=2*math.pi*dot/7.0
        for kind,vec in ((0,np.cos(th)),(1,np.sin(th))):
            row=len(b)
            for j,x in enumerate(xs):
                rows.append(row); cols.append(j); vals.append(vec[j])
            b.append(-1.0 if kind==0 else 0.0)
    A=csr_matrix((vals,(rows,cols)),shape=(len(b),len(xs)))
    c=np.ones(len(xs))
    print('n',n,'vars',len(xs),'eqs',len(b),flush=True)
    res=linprog(c,A_eq=A,b_eq=np.array(b),bounds=[(0,None)]*len(xs),method='highs')
    print(n,res.message,'Smin',None if not res.success else 1+res.fun,flush=True)
    if res.success:
        S=1+res.fun
        bound=S/N
        out[str(n)]={'status':res.message,'S_min':float(S),'bound_norm2':float(bound),
                     'floor_norm2':float(7**(-2*n/3)),'passes_floor':bool(bound<=7**(-2*n/3)+1e-12),
                     'entropy_bound':float(-math.log(bound))}
        print('bound norm2',bound,'floor',7**(-2*n/3),'H2 bound',-math.log(bound),'floorH',n*(2/3)*math.log(7),flush=True)
        if n==2:
            g=np.zeros(N); g[0]=1; g[1:]=np.maximum(res.x,0)
            out[str(n)]['g']=g.tolist()
open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase10/pod_a_algebraic/agents/c7-a-w1/outputs/03_delsarte_lp_nd.json','w').write(json.dumps(out,indent=2))
