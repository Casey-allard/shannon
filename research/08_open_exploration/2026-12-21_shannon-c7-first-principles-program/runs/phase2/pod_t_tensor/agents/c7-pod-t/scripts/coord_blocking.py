import sys, itertools, json, os
sys.dont_write_bytecode=True
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
N=7
def adj(u,v): return u==v or (u-v)%N in (1,N-1)
def P3(t): return adj(t[0],t[1]) and adj(t[0],t[2])
def F(t): return adj(t[0],t[1]) and (adj(t[0],t[2]) or adj(t[1],t[2]))
HERE=os.path.dirname(os.path.abspath(__file__))
CAMP=os.path.abspath(os.path.join(HERE,'..','..','..','..','..','..'))
OFF=[t for t in itertools.product(range(N),repeat=3) if P3(t) and not(t[0]==t[1]==t[2])]
Ws=list(itertools.combinations(range(N),4))
hyperedges=[]
for W in Ws:
    S=set(W); hyperedges.append([t for t in OFF if t[0] in S and t[1] in S and t[2] in S])
print('P3 offdiag',len(OFF),'W count',len(Ws),'edge sizes',min(map(len,hyperedges)),max(map(len,hyperedges)))
idx={t:i for i,t in enumerate(OFF)}; m=len(hyperedges); n=len(OFF)
A=lil_matrix((m,n))
for r,e in enumerate(hyperedges):
    for t in e: A[r,idx[t]]=1
A=A.tocsr()
res=milp(np.ones(n),constraints=LinearConstraint(A,np.ones(m),np.inf*np.ones(m)),integrality=np.ones(n),bounds=Bounds(0,1))
print('min hitting set size (block all 35 coordinate W):',res.fun)
O=[OFF[i] for i in range(n) if res.x[i]>0.5]; Oset=set(O)
print('example O size',len(O))
D=json.load(open(os.path.join(CAMP,'runs','phase0','pod_t_tensor','agents','c7-t-w4','outputs','p3_degeneration_matchings.json')))
diag=set((v,v,v) for v in range(N))
Es=[frozenset(t for t in map(tuple,Dt) if t not in diag) for Dt in D['D']]
Es=[e for e in Es if e]
contained=any(e<=Oset for e in Es)
print('contains a monomial E_D (sealed, not escape)?',contained)
print('is escape support (no E_D subset)?',not contained)
json.dump({'O':[list(t) for t in O],'min_size':float(res.fun),'contains_E_D':contained},
          open(os.path.join(HERE,'..','outputs','coord_blocking_P3.json'),'w'),indent=1)
# Also solve combined: hit all W's AND avoid all E_D? To find a support blocking coordinate projections while escape:
# search for escape O of size <=20 blocking all W: minimize |O| subject to W-hitting and for every E_D: sum_{t in E_D} z_t <= |E_D|-1 (not all chosen).
# Formulate jointly.
rows=[]; lows=[]; highs=[]
for e in hyperedges:
    r={idx[t]:1 for t in e}  # sum >=1
    rows.append(r); lows.append(1.0); highs.append(np.inf)
for e in Es:
    r={idx[t]:1 for t in e}
    rows.append(r); lows.append(-np.inf); highs.append(len(e)-1.0)
B=lil_matrix((len(rows),n))
for i,r in enumerate(rows):
    for j,v in r.items(): B[i,j]=v
B=B.tocsr()
res2=milp(np.ones(n),constraints=LinearConstraint(B,np.array(lows),np.array(highs)),integrality=np.ones(n),bounds=Bounds(0,1))
print('joint (block all coordinate W + escape) status',res2.status,res2.message)
if res2.x is not None:
    O2=[OFF[i] for i in range(n) if res2.x[i]>0.5]
    print('joint min size',res2.fun,'O2',len(O2))
    json.dump({'O':[list(t) for t in O2],'min_size':float(res2.fun)},
              open(os.path.join(HERE,'..','outputs','coord_blocking_escape_P3.json'),'w'),indent=1)
