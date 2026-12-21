import json,itertools,time,numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack
from qh_common import *
base='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase7/pod_l_lower/members'
verts=verts2(); idx={v:i for i,v in enumerate(verts)}; S0set=S0(B_LINES[0])
def gl2():
    for a,b,c,d in itertools.product(range(7),repeat=4):
        if (a*d-b*c)%7!=0: yield (a,b,c,d)
def applyM(M,x):
    a,b,c,d=M; return ((a*x[0]+b*x[1])%7,(c*x[0]+d*x[1])%7)
stabs=[M for M in gl2() if {applyM(M,x) for x in S0set if x!=(0,0)}=={x for x in S0set if x!=(0,0)}]
perms=[]
for M in stabs:
    bv=[idx[applyM(M,v)] for v in verts]
    for t in itertools.product(range(7),repeat=2):
        perms.append([idx[((verts[bv[i]][0]+t[0])%7,(verts[bv[i]][1]+t[1])%7)] for i in range(49)])
def orbit_images(m): return {tuple(m[p[i]] for i in range(49)) for p in perms}
with open(base+'/c7-pod-l/outputs/known_union_all.json') as f: reps=json.load(f)['reps']
with open('outputs/qh_max_cliques.json') as f: cl=json.load(f)['cliques']
nvar=98; rows=[];cols=[];vals=[];ub=[];r=0
def addrow(entries,b):
    global r
    for c,v in entries: rows.append(r);cols.append(c);vals.append(v)
    ub.append(b);r+=1
for i in range(49): addrow([(i,-1.0),(49+i,1.0)],0.0)
for C in cl:
    ent=[]
    for i in C: ent += [(i,1.0),(49+i,1.0)]
    addrow(ent,4.0)
# base ub; no sum equality needed; maximize sum(q+r) implicitly via objective
A_base=csr_matrix((np.array(vals),(np.array(rows),np.array(cols))),shape=(r,nvar))
ub_base=np.array(ub)
# cuts for all known orbit images with m0=1 (y ones sum<=ones-1)
cr=[];cc=[];cv=[];crhs=[];ci=0;count=0
for m in reps:
    for im in orbit_images(m):
        if im[0]!=1: continue
        y=[1 if im[i]>=1 else 0 for i in range(49)]+[1 if im[i]>=2 else 0 for i in range(49)]
        ones=sum(y)
        for j,v in enumerate(y):
            if v: cr.append(ci);cc.append(j);cv.append(1.0)
        crhs.append(ones-1.0); ci+=1; count+=1
print("cuts",count,flush=True)
Acut=csr_matrix((np.array(cv),(np.array(cr),np.array(cc))),shape=(count,nvar))
A=vstack([A_base,Acut],format='csr'); b=np.r_[ub_base,np.array(crhs)]
# objective maximize sum(q+r), bounds: q0=1,r0=0? q0=1, r0∈[0?] m0=1 => q0=1,r0=0
bounds=[(0,1)]*nvar; bounds[0]=(1,1); bounds[49]=(0,0)
c=-np.concatenate([np.ones(49),np.ones(49)])
t=time.time(); res=linprog(c,A_ub=A,b_ub=b,bounds=bounds,method='highs'); dt=time.time()-t
print("LP status",res.status,res.message,"time",round(dt,2),"max sum=",None if res.fun is None else -res.fun,flush=True)
if res.x is not None:
    m=[res.x[i]+res.x[49+i] for i in range(49)]
    print("m",np.round(m,3))
with open('outputs/lp_with_cuts.json','w') as f: json.dump({'cuts':count,'status':int(res.status),'message':res.message,'time':dt,'max_sum':None if res.fun is None else float(-res.fun)},f,indent=1)
