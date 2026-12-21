"""Exact structural MILP/LP for alpha(Q^2), fixing 0 in S.

Free vertices: 1672 non-neighbours of 0 in Q^2.
Valid constraints:
  (E) all pairwise conflict edges among free vertices (exact independence);
  (R) row clique inequalities: for every maximal clique C of Q,
      sum_{x in C} |S_x| <= 4 (equivalently sum free z_{xy}, x in C <= 4-[0 in C]);
  (C) column clique inequalities (same);
  (P) product clique inequalities: for orbit 8-cliques C,D,
      sum_{x in C,y in D} z_{xy} <= 1 - [0 in C and 0 in D].
All are valid for any code containing 0; the objective is exact max |S|-1.
"""
import json, numpy as np, itertools, time, sys
from scipy.optimize import milp, linprog, LinearConstraint, Bounds
from scipy.sparse import csr_matrix
p=7
B3=[(x,y,z) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
def qrep(v):
    v0=v[0]%7; return ((v[1]-v0*2)%7,(v[2]-v0*3)%7)
S=set(qrep(x) for x in B3); S0=S|{(0,0)}
V=[(a,b) for a in range(7) for b in range(7)]; idx={g:i for i,g in enumerate(V)}
S0idx=set(idx[g] for g in S0); Sidx=set(idx[g] for g in S)
# adjacency (edges of Q, excluding loops): differences in S
adj=[0]*49
for i,g in enumerate(V):
    for s in S: adj[i]|=1<<idx[((g[0]+s[0])%7,(g[1]+s[1])%7)]
maxc=[]
def bk(R,P,X):
    if not P and not X: maxc.append(R); return
    PX=P|X; best=-1;u=None;t=PX
    while t:
        v=(t&-t).bit_length()-1;t&=t-1;c=(P&adj[v]).bit_count()
        if c>best: best=c;u=v
    cand=P&~adj[u] if u is not None else P
    while cand:
        v=(cand&-cand).bit_length()-1;cand&=cand-1
        bk(R|(1<<v),P&adj[v],X&adj[v]);P&=~(1<<v);X|=1<<v
bk(0,(1<<49)-1,0)
cliques=[[i for i in range(49) if (c>>i)&1] for c in maxc]
# free vertices: v = x*49+y, x index, y index; 0=(0,0) is excluded; neighbor of 0 iff x in S0idx and y in S0idx
free=[v for v in range(2401) if not (v//49 in S0idx and v%49 in S0idx)]
assert len(free)==1672 and 0 not in free
fidx={v:i for i,v in enumerate(free)}; nf=len(free)
print("free",nf,"maximal cliques",len(maxc),flush=True)
rows=[];cols=[];data=[];ub=[];r=0
def addrow(entries, b):
    global r
    for c,val in entries:
        rows.append(r);cols.append(c);data.append(val)
    ub.append(b); r+=1
# R: row clique
for C in cliques:
    Cset=set(C); entries=[(fidx[v],1.0) for v in free if (v//49) in Cset]
    addrow(entries, 4.0-(1.0 if 0 in Cset else 0.0))
# C: column clique
for C in cliques:
    Cset=set(C); entries=[(fidx[v],1.0) for v in free if (v%49) in Cset]
    addrow(entries, 4.0-(1.0 if 0 in Cset else 0.0))
# P: product clique for orbit 8-cliques
big=[C for C in cliques if len(C)==8]
for C in big:
    for D in big:
        Cset=set(C); Dset=set(D)
        entries=[(fidx[v],1.0) for v in free if (v//49) in Cset and (v%49) in Dset]
        addrow(entries, 1.0-(1.0 if (0 in Cset and 0 in Dset) else 0.0))
print("clique rows",r,"nnz",len(data),flush=True)
# E: conflict edges among free vertices (ordered difference in S0 x S0, nonzero)
edges=[]; edge_entries=0
for ii,v in enumerate(free):
    x=v//49; y=v%49; gx,gy=V[x],V[y]
    for sx in S0idx:
        xp=idx[((gx[0]+V[sx][0])%7,(gx[1]+V[sx][1])%7)]
        for sy in S0idx:
            yp=idx[((gy[0]+V[sy][0])%7,(gy[1]+V[sy][1])%7)]
            vp=xp*49+yp
            j=fidx.get(vp)
            if j is not None and j>ii:
                edges.append((ii,j))
print("edge constraints",len(edges),flush=True)
er0=r
for (i,j) in edges:
    rows += [r,r]; cols += [i,j]; data += [1.0,1.0]; ub.append(1.0); r+=1
R=data; A=csr_matrix((R,(rows,cols)),shape=(r,nf)); ubarr=np.array(ub)
print("total rows",r,"nnz",A.nnz,flush=True)
t=time.time(); reslp=linprog(-np.ones(nf),A_ub=A,b_ub=ubarr,bounds=[(0,1)]*nf,method='highs')
print("LP time",round(time.time()-t,2),"status",reslp.status,"LP bound",None if reslp.fun is None else 1-reslp.fun,flush=True)
out={"lp_status":int(reslp.status),"lp_bound":None if reslp.fun is None else float(1-reslp.fun),"nf":nf,"rows":r,"edges":len(edges)}
with open('outputs/structural_milp_q2.json','w') as f: json.dump(out,f,indent=1)
t=time.time(); res=milp(c=-np.ones(nf),integrality=np.ones(nf),bounds=Bounds(0,1),constraints=LinearConstraint(A,-np.inf,ubarr),options={"time_limit":int(sys.argv[1]) if len(sys.argv)>1 else 240,"mip_rel_gap":0.0})
dt=time.time()-t; obj=None if res.fun is None else int(round(-res.fun))
out.update({"milp_status":int(res.status),"message":str(res.message),"time":dt,"obj_free":obj,"total":None if obj is None else obj+1})
print("MILP",json.dumps(out),flush=True)
with open('outputs/structural_milp_q2.json','w') as f: json.dump(out,f,indent=1)
if res.x is not None:
    out["S"]=[[free[i]//49,free[i]%49] for i in range(nf) if res.x[i]>0.5]
    out["S"].insert(0,[0,0])
    with open('outputs/structural_milp_q2.json','w') as f: json.dump(out,f,indent=1)
