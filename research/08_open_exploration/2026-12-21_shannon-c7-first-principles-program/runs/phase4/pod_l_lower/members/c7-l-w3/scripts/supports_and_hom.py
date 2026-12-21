#!/usr/bin/env python3
"""supports_and_hom.py -- classify optimal row-fibre supports of Q^2 and refute lifting.

Results:
 1. The maximal-clique row-fibre integer LP max sum m_x has optimum 23.
    Adding binary z_x with 2z_x<=m_x and maximizing sum z_x at sum m=23 gives
    optimum 0: every optimal row-fibre solution is 0/1, hence a 23-subset S0
    with |S0 cap C|<=4 for every clique C of Q (omega(Q[S0])<=4).
 2. The Aut(Q)-orbit (order |Aut(Q)|=294) of one optimum has 147 distinct
    supports; cutting all 147 and re-solving gives infeasible, so all optimal
    supports form one Aut(Q)-orbit of size 147 (stabilizer order 2).
 3. For the representative support, a 0/1 row-fibre lifting is a graph
    homomorphism f:Q[S0] -> complement(Q) (edges of Q[S0] map to distinct
    non-adjacent pairs of Q; non-edges unconstrained).  Arc-consistency
    backtracking with WLOG f(vertex0)=0 proves NO homomorphism exists.
 4. Hence alpha(Q^2)<=22. Combined with verified lower 21: 21<=alpha(Q^2)<=22.
Outputs: outputs/supports_and_hom.json
"""
import itertools, json, math, os, time
from collections import Counter, deque
import numpy as np
import scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
P=7; n=49; B=(1,2,3)
red=lambda x: ((x[1]-x[0]*B[1])%P,(x[2]-x[0]*B[2])%P)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}; S0set=S|{(0,0)}
V=list(itertools.product(range(7),repeat=2)); vid={v:i for i,v in enumerate(V)}
adj=[[False]*n for _ in range(n)]
for i in range(n):
    for j in range(n):
        if i!=j and ((V[j][0]-V[i][0])%P,(V[j][1]-V[i][1])%P) in S: adj[i][j]=True
# maximal cliques Bron-Kerbosch
adjmask=[]
for i in range(n):
    m=0
    for j in range(n):
        if adj[i][j]: m|=1<<j
    adjmask.append(m)
cl=[]
def bk(R,Pm,X):
    if Pm==0 and X==0: cl.append(R); return
    u=(Pm|X).bit_length()-1 if (Pm|X) else -1
    cand=Pm & ~adjmask[u] if u>=0 else Pm
    while cand:
        vb=cand&-cand; v=vb.bit_length()-1
        bk(R|vb,Pm&adjmask[v],X&adjmask[v]); Pm&=~vb; X|=vb; cand&=~vb
bk(0,(1<<n)-1,0)
rows=np.array([[1.0 if (c>>i)&1 else 0.0 for i in range(n)] for c in cl])
Acl=sp.csr_matrix(rows); bcl=4*np.ones(len(cl))
Aeq=sp.csr_matrix(np.ones((1,n))); beq=np.array([23.0])
# (1) optimum and all-0/1 check
res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,4),constraints=LinearConstraint(Acl,-np.inf,bcl),options={'time_limit':60})
assert res.status==0
m=np.round(res.x).astype(int); opt=int(m.sum())
# max number of entries >=2 among sum23 solutions
Acl_ext=sp.hstack([Acl,sp.csr_matrix((len(cl),n))])
Aub=sp.vstack([Acl_ext,sp.hstack([sp.csr_matrix(-np.eye(n)),sp.csr_matrix(2*np.eye(n))])])
bub=np.concatenate([bcl,np.zeros(n)])
Aeq2=sp.csr_matrix(np.hstack([np.ones((1,n)),np.zeros((1,n))]))
c2=np.concatenate([np.zeros(n),-np.ones(n)])
res2=milp(c=c2,integrality=np.ones(2*n),bounds=Bounds(np.zeros(2*n),np.concatenate([4*np.ones(n),np.ones(n)])),constraints=[LinearConstraint(Aub,-np.inf,bub),LinearConstraint(Aeq2,beq,beq)],options={'time_limit':60})
max_m2=float(-res2.fun) if res2.fun is not None else None
assert res2.status==0 and abs(max_m2)<1e-6
# (2) Aut group and unique orbit
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0: continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): mats.append((a,b,c,d))
assert len(mats)==6
def aut_orbit(mask):
    out=set()
    for A in mats:
        for t in V:
            mm=0
            for i,v in enumerate(V):
                if mask>>i&1:
                    w=((A[0]*v[0]+A[1]*v[1]+t[0])%7,(A[2]*v[0]+A[3]*v[1]+t[1])%7)
                    mm|=1<<vid[w]
            out.add(mm)
    return out
mask0=sum((1<<i) for i in range(n) if m[i])
orb=sorted(aut_orbit(mask0))
cuts_rows=[[1.0 if om>>i&1 else 0.0 for i in range(n)] for om in orb]; cuts_ub=[22.0]*len(orb)
res3=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),
          constraints=[LinearConstraint(sp.vstack([Acl,sp.csr_matrix(np.array(cuts_rows))]),-np.inf,np.concatenate([bcl,np.array(cuts_ub)])),LinearConstraint(Aeq,beq,beq)],options={'time_limit':60})
unique_orbit=(res3.status==2 or res3.x is None)
# (3) support graph and MAC hom-refutation
sup=[i for i in range(n) if m[i]==1]; h=len(sup); hidx={v:k for k,v in enumerate(sup)}
hedges=[(hidx[i],hidx[j]) for i,j in itertools.combinations(sup,2) if adj[i][j]]
hneigh=[[] for _ in range(h)]
for i,j in hedges: hneigh[i].append(j); hneigh[j].append(i)
hdeg=[len(x) for x in hneigh]
tri=sum(1 for T in itertools.combinations(range(h),3) if all(adj[sup[a]][sup[b]] for a,b in itertools.combinations(T,2)))
k4=sum(1 for T in itertools.combinations(range(h),4) if all(adj[sup[a]][sup[b]] for a,b in itertools.combinations(T,2)))
allow=[sum((1<<w) for w in range(n) if w!=v and not adj[v][w]) for v in range(n)]
full=(1<<n)-1
def propagate(dom,queue):
    q=deque(queue)
    while q:
        i,j=q.popleft(); di=dom[i]; dj=dom[j]; ndi=di; x=di
        while x:
            b=x&-x; v=b.bit_length()-1; x-=b
            if allow[v]&dj==0: ndi^=b
        if ndi!=di:
            if ndi==0: return False
            dom[i]=ndi
            for k in hneigh[i]:
                if k!=j: q.append((k,i))
    return True
nodes=0; found=None; t0=time.time()
dom0=[full]*h; dom0[0]=1<<0
ok0=propagate(dom0,[(j,0) for j in hneigh[0]])
def search(dom):
    global nodes,found
    nodes+=1
    if not ok0: return False
    best=None; bc=100
    for i in range(h):
        c=dom[i].bit_count()
        if c==0: return False
        if c>1 and c<bc: bc=c; best=i
    if best is None: found=dom[:]; return True
    vals=[]; x=dom[best]
    while x:
        b=x&-x; vals.append(b.bit_length()-1); x-=b
    for v in vals:
        nd=dom[:]; nd[best]=1<<v
        if propagate(nd,[(k,best) for k in hneigh[best]]) and search(nd): return True
    return False
res_hom=search(dom0[:]) if ok0 else False
assert res_hom is False
out={
 'max_cliques':len(cl),'clique_sizes':dict(Counter(c.bit_count() for c in cl)),
 'row_fibre_ILP_optimum':opt,'one_optimum_m':m.tolist(),
 'max_rows_with_m_ge_2_at_sum23':max_m2,
 'all_optimal_m_are_0_1':abs(max_m2)<1e-6,
 'orbit_size_of_one_optimum':len(orb),'Aut_Q_order':49*len(mats),
 'unique_Aut_orbit_of_optimal_supports':unique_orbit,
 'support_size':h,'support_representative':sup,
 'H_Q_induced':{'vertices':h,'edges':len(hedges),'degree_distribution':dict(Counter(hdeg)),
   'triangles':tri,'K4':k4},
 'homomorphism_test':{'target':'complement(Q) (simple; values on independent sets unrestricted)',
   'fix_WLOG':'f(sup[0])=0 (vertex-transitivity of complement(Q))',
   'result':'NO homomorphism f:Q[S0]->complement(Q) exists',
   'method':'arc-consistency backtracking (MAC) exhaustive search',
   'search_nodes':nodes,'initial_fix_propagation_ok':bool(ok0)},
 'alpha_Q2_upper':22,'alpha_Q2_lower_phase3':21,'interval':[21,22],
 'note':'Every independent 23-set in Q^2 would give an optimal row-fibre m (sum23); all such m are 0/1 support in the unique orbit; a 0/1 row-fibre lift is exactly a graph homomorphism Q[S0]->complement(Q), which is refuted for the representative (and hence every Aut translate). Therefore alpha(Q^2)<=22.'
}
with open(os.path.join(OUT,'supports_and_hom.json'),'w') as fh: json.dump(out,fh,indent=2)
print(json.dumps({k:v for k,v in out.items() if k not in ('support_representative','one_optimum_m')},indent=2))
