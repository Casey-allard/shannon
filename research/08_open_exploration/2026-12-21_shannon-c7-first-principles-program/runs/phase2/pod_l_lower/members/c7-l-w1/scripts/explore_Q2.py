import itertools, math, json, random, time, numpy as np
from qh_common import *
B=B_LINES[0]
S0=set(S0(B)) if False else S0(B)
verts=verts2(); idx={v:i for i,v in enumerate(verts)}
# spectrum of closed neighborhood operator C = I + A_Q
A=np.zeros((49,49),dtype=float)
for i,u in enumerate(verts):
    for j,v in enumerate(verts):
        d=((v[0]-u[0])%7,(v[1]-u[1])%7)
        if d in S0: A[i,j]=1.0  # includes diagonal d=0
ev=np.linalg.eigvalsh(A)
print("closed-neighborhood eigenvalues (rounded):")
vals,counts=np.unique(np.round(ev,8),return_counts=True)
for v,c in zip(vals,counts): print(" ",v,"mult",c)
print("min/max",ev.min(),ev.max())
# clique number of Q via MILP brute
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
# max clique = max independent in complement; just brute all 4/5-subsets? use MILP on complement edges
comp_edges=[(i,j) for i in range(49) for j in range(i+1,49) if not A[i,j]]
M=lil_matrix((len(comp_edges),49))
for t,(i,j) in enumerate(comp_edges): M[t,i]=1; M[t,j]=1
res=milp(c=-np.ones(49),integrality=np.ones(49),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsr(),-np.inf,1),options={'mip_rel_gap':0.0})
print("omega(Q)=",-res.fun)
# closed neighborhoods
nbr=[]  # list of bitsets (int) of vertices adjacent-or-equal in Q^2: difference in S0 x S0 (nonzero)
# index pairs (a,b) with a,b in 0..48 -> flat a*49+b
for a in range(49):
    for b in range(49):
        mask=0
        for da in S0:
            for db in S0:
                if da==(0,0) and db==(0,0): continue
                na=((verts[a][0]+da[0])%7,(verts[a][1]+da[1])%7)
                nb=((verts[b][0]+db[0])%7,(verts[b][1]+db[1])%7)
                mask |= 1 << (idx[na]*49+idx[nb])
        nbr.append(mask)
print("built neighbor bitsets, size",len(nbr),"avg bits",sum(x.bit_count() for x in nbr)/len(nbr))
ALL=(1<<2401)-1
def random_greedy(rng, mode='uniform', size_cap=None):
    allowed=ALL; chosen=[]
    while allowed:
        if size_cap is not None and len(chosen)>=size_cap: break
        if mode=='uniform':
            # pick random set bit
            cnt=allowed.bit_count()
            r=rng.randrange(cnt)
            # locate r-th bit
            x=allowed
            for _ in range(r): x &= x-1
            v=(x & -x).bit_length()-1
        elif mode=='mindeg':
            # sample up to 200 candidates, choose one with min popcount of allowed & nbr
            bits=[]; tmp=allowed; 
            for _ in range(min(200,allowed.bit_count())):
                if not tmp: break
                x=tmp & -tmp; v=x.bit_length()-1; bits.append(v); tmp^=x
            v=min(bits,key=lambda v:(allowed & nbr[v]).bit_count()+rng.random())
        chosen.append(v)
        allowed &= ~nbr[v] & ~(1<<v)
    return chosen
rng=random.Random(12345)
best=[]; t0=time.time()
for trial in range(60):
    mode='uniform' if trial<30 else 'mindeg'
    ch=random_greedy(rng,mode)
    if len(ch)>len(best):
        best=ch; print("trial",trial,mode,"best",len(best),"t",round(time.time()-t0,2),flush=True)
print("greedy best",len(best))
# verify best independence
def indep_check(ch):
    S=set(ch)
    for i,x in enumerate(ch):
        if nbr[x] & (1<<x): return False
        for y in ch[i+1:]:
            if ((nbr[x]>>y)&1): return False
    return True
print("best verified",indep_check(best))
pts=[(verts[v//49],verts[v%49]) for v in best]
print("points",pts[:20])
with open('outputs/q2_greedy.json','w') as f: json.dump({'B':B,'size':len(best),'indices':best,'verified':indep_check(best)},f)
