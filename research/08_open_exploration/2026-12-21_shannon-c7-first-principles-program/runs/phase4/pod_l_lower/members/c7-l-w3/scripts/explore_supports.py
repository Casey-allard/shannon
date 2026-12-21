import itertools, numpy as np, time, json
from scipy.optimize import milp, LinearConstraint, Bounds
import scipy.sparse as sp
p=7;n=49;B=(1,2,3);red=lambda x:((x[1]-x[0]*B[1])%7,(x[2]-x[0]*B[2])%7)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}; S0set=S|{(0,0)}
V=list(itertools.product(range(7),repeat=2)); vid={v:i for i,v in enumerate(V)}
adjmask=[]
for i,v in enumerate(V):
    m=0
    for j,w in enumerate(V):
        if i!=j and ((w[0]-v[0])%7,(w[1]-v[1])%7) in S: m|=1<<j
    adjmask.append(m)
cl=[]
def bk(R,P,X):
    if P==0 and X==0: cl.append(R); return
    u=(P|X).bit_length()-1 if (P|X) else -1
    cand=P & ~adjmask[u] if u>=0 else P
    while cand:
        vb=cand&-cand;v=vb.bit_length()-1
        bk(R|vb,P&adjmask[v],X&adjmask[v]); P&=~vb;X|=vb;cand&=~vb
bk(0,(1<<n)-1,0)
rows=np.array([[1.0 if (c>>i)&1 else 0.0 for i in range(n)] for c in cl])
A_ub=sp.csr_matrix(rows); b_ub=4*np.ones(len(cl))
A_eq=sp.csr_matrix(np.ones((1,n))); b_eq=np.array([23.0])
# mats H linear
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0: continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S): mats.append((a,b,c,d))
assert len(mats)==6
def aut_orbit(sol_mask):
    out=set()
    for A in mats:
        for t in V:
            m=0
            for i,v in enumerate(V):
                if sol_mask>>i&1:
                    w=((A[0]*v[0]+A[1]*v[1]+t[0])%7,(A[2]*v[0]+A[3]*v[1]+t[1])%7)
                    m|=1<<vid[w]
            out.add(m)
    return out
# m from Pod V
mstr=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase3/pod_v_verify/c7-v-w5/outputs/qh_fibre_ilp.json'))['ilp_all_maximal']['m']
mask=sum((1<<i) for i,x in enumerate(mstr) if x)
orb=aut_orbit(mask)
print('initial orbit size',len(orb),flush=True)
seen=set(orb); cuts_rows=[]; cuts_ub=[]
for om in sorted(orb): cuts_rows.append([1.0 if om>>i&1 else 0.0 for i in range(n)]); cuts_ub.append(22.0)
t0=time.time(); norb=1
while True:
    Aall=sp.vstack([A_ub,sp.csr_matrix(np.array(cuts_rows))])
    ball=np.concatenate([b_ub,np.array(cuts_ub)])
    res=milp(c=-np.ones(n),integrality=np.ones(n),bounds=Bounds(0,1),constraints=[LinearConstraint(Aall,-np.inf,ball),LinearConstraint(A_eq,b_eq,b_eq)],options={'time_limit':30})
    if res.status!=0 or res.x is None:
        print('stop status',res.status,res.message,'time',time.time()-t0,flush=True); break
    nm=sum((1<<i) for i,x in enumerate(np.round(res.x).astype(int)) if x)
    no=aut_orbit(nm); new=no-seen; seen|=no
    for om in new: cuts_rows.append([1.0 if om>>i&1 else 0.0 for i in range(n)]); cuts_ub.append(22.0)
    norb+=1
    print('orbit',norb,'new',len(new),'size',len(no),'total distinct',len(seen),'time',time.time()-t0,flush=True)
    if norb>=50: print('cap'); break
