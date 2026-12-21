"""Independent exhaustive enumeration of Aut(Q)-orbits of size-22 integer patterns with
m_x in {0,1,2} and with at least one m_x=1 (wlog translate a 1-valued row to vertex0,
fix q0=1,r0=0).  Binary q_i=[m_i>=1], r_i=[m_i>=2], m_i=q_i+r_i; r_i<=q_i.
No-good cuts under full Aut(Q)-orbit images with m0=1. Objective 0 feasibility.
"""
import json,time,sys,itertools,numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix,csr_matrix
from qh_common import *
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    base=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[base[i]][0]+t[0])%7,(verts[base[i]][1]+t[1])%7)] for i in range(49)])
# action: image of pattern m: (g.m)_i = m_{g^{-1}(i)}; we only need set of images under perms (permutation list p where new[i]=old[p[i]]? define img[i]=m[p[i]] and also inverse set same group so okay)
def images(m):
    out=set()
    for p in perms:
        im=tuple(m[p[i]] for i in range(49))
        out.add(im)
    return out
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
nvar=98
rows=[];cols=[];vals=[];ub=[];r=0
def addrow(entries,b):
    global r
    for c,v in entries: rows.append(r);cols.append(c);vals.append(v)
    ub.append(b); r+=1
# r_i - q_i <=0 (vars q_i=i,r_i=49+i)
for i in range(49): addrow([(i,-1.0),(49+i,1.0)],0.0)
# clique constraints
for C in cl:
    ent=[]
    for i in C: ent += [(i,1.0),(49+i,1.0)]
    addrow(ent,4.0)
# sum m =22
ent=[(i,1.0) for i in range(49)]+[(49+i,1.0) for i in range(49)]
addrow(ent,22.0); eq_ub_idx=r-1
# q0=1,r0=0 via bounds
lb=np.zeros(nvar); ubnd=np.ones(nvar); lb[0]=1.0; lb[49]=0.0; ubnd[49]=0.0; ubnd[0]=1.0
lb[49]=0.0; ubnd[49]=0.0
# Build base sparse once, add cuts as dense appended each iteration (matrix 1678 x 98 -> dense okay)
A_base=csr_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,nvar)); ub_base=np.array(ub,dtype=float)
# equality row is included as ub=22; need lower bound -inf for inequality rows, eq lower=22
lb_base=np.full(r,-np.inf); lb_base[eq_ub_idx]=22.0
cutrows=[]; cutub=[]
def solve():
    if cutrows:
        A=csr_matrix(np.vstack([A_base.toarray(),np.array(cutrows)]))
        lbv=np.r_[lb_base,np.full(len(cutrows),-np.inf)]
        ubv=np.r_[ub_base,np.array(cutub)]
    else:
        A=A_base; lbv=lb_base; ubv=ub_base
    return milp(c=np.zeros(nvar),integrality=np.ones(nvar),bounds=Bounds(lb,ubnd),constraints=LinearConstraint(A,lbv,ubv),options={'mip_rel_gap':0.0,'time_limit':60.0})
orbits=[]; t0=time.time(); TL=float(sys.argv[1]) if len(sys.argv)>1 else 600.0
while True:
    if time.time()-t0>TL: print("TIME LIMIT orbits",len(orbits),"time",round(time.time()-t0,1),flush=True); break
    res=solve()
    if res.status!=0:
        print("STOP status",res.status,res.message,"orbits",len(orbits),"time",round(time.time()-t0,1),flush=True); break
    q=[int(round(res.x[i])) for i in range(49)]; rr=[int(round(res.x[49+i])) for i in range(49)]
    m=[q[i]+rr[i] for i in range(49)]
    assert sum(m)==22 and m[0]==1 and all(v in (0,1,2) for v in m)
    orbits.append(m)
    # exclude all full-orbit images with image[0]==1 (valid for further canonical reps m0=1)
    imgs=images(m)
    ncuts=0
    for im in imgs:
        if im[0]!=1: continue
        # bits y: q_i=1 iff im_i>=1; r_i=1 iff im_i>=2
        y=[1 if im[i]>=1 else 0 for i in range(49)]+[1 if im[i]>=2 else 0 for i in range(49)]
        # no-good: sum_{y=1}(1-y_j)+sum_{y=0} y_j >=1  <=> -sum_{y=1} y_j + sum_{y=0} y_j >= 1 - #ones
        ones=sum(y); row=[0.0]*nvar
        for j,v in enumerate(y):
            row[j]= -1.0 if v==1 else 1.0
        cutrows.append(row); cutub.append(-(1-ones))  # row <= -(1-ones) equivalent >= 1-ones
        # Wait: -sum_ones y + sum_zeros y >= 1-ones  => sum_ones y - sum_zeros y <= ones-1 -> use row y coefficient (1 for ones, -1 for zeros) <= ones-1
        row2=[1.0 if v==1 else -1.0 for v in y]
        cutrows[-1]=row2; cutub[-1]=ones-1.0
        ncuts+=1
    print("orbit",len(orbits),"m",m,"cuts_added",ncuts,"total_cuts",len(cutrows),"time",round(time.time()-t0,1),flush=True)
with open('outputs/size22_orbits_m012.json','w') as f: json.dump({'completed':res.status!=0 and time.time()-t0<=TL,'orbits':orbits,'time':time.time()-t0},f)
