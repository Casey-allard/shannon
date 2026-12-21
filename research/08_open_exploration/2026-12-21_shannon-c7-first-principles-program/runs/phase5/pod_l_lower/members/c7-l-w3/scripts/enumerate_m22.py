#!/usr/bin/env python3
"""Enumerate Aut(Q)-orbits of integer row-fibre solutions m of sum22 (entries0..2 on max cliques) and test each for a homomorphic lift H_m -> complement(Q)."""
import itertools, json, math, os, time
from collections import Counter, deque
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp, LinearConstraint, Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); os.makedirs(OUT,exist_ok=True)
p=7;n=49;B=(1,2,3);red=lambda x:((x[1]-x[0]*B[1])%p,(x[2]-x[0]*B[2])%p)
S={red(x) for x in itertools.product((-1,0,1),repeat=3) if any(x)}
V=list(itertools.product(range(p),repeat=2));vid={v:i for i,v in enumerate(V)}
adj=[[False]*n for _ in range(n)];adjmask=[]
for i in range(n):
 m=0
 for j in range(n):
  if i!=j and ((V[j][0]-V[i][0])%p,(V[j][1]-V[i][1])%p) in S:adj[i][j]=True;m|=1<<j
 adjmask.append(m)
cl=[]
def bk(R,Pm,X):
 if Pm==0 and X==0:cl.append(R);return
 u=(Pm|X).bit_length()-1 if (Pm|X) else -1
 cand=Pm&~adjmask[u] if u>=0 else Pm
 while cand:
  vb=cand&-cand;v=vb.bit_length()-1
  bk(R|vb,Pm&adjmask[v],X&adjmask[v]);Pm&=~vb;X|=vb;cand&=~vb
bk(0,(1<<n)-1,0)
Acl=np.array([[1.0 if c>>i&1 else 0.0 for i in range(n)] for c in cl])
# variables z=[u(49),w(49)]; m=u+w, w<=u, u0=1
M=np.hstack([Acl,Acl]); Acl2=sp.hstack([sp.csr_matrix(Acl),sp.csr_matrix(Acl)])
# w-u<=0
A_le=sp.hstack([sp.csr_matrix(-np.eye(n)),sp.csr_matrix(np.eye(n))])
A_ub0=sp.vstack([Acl2,A_le]); b_ub0=np.concatenate([4*np.ones(len(cl)),np.zeros(n)])
Aeq=sp.csr_matrix(np.hstack([np.ones((1,n)),np.ones((1,n))])); beq=np.array([22.0])
# aut
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%p==0:continue
    if all(((a*x+b*y)%p,(c*x+d*y)%p) in S for x,y in S):mats.append((a,b,c,d))
assert len(mats)==6
# precompute aut images of indices: for A,t map i->j
perms=[]
for A in mats:
 for t in V:
  perms.append([vid[((A[0]*V[i][0]+A[1]*V[i][1]+t[0])%7,(A[2]*V[i][0]+A[3]*V[i][1]+t[1])%7)] for i in range(n)])
allow=[sum((1<<w) for w in range(n) if w!=v and not adj[v][w]) for v in range(n)]
def lift_test(m):
 rows=[]
 for x,c in enumerate(m):
  for _ in range(c):rows.append(x)
 h=len(rows)
 hneigh=[[] for _ in range(h)]
 for i,j in itertools.combinations(range(h),2):
  if rows[i]==rows[j] or adj[rows[i]][rows[j]]:hneigh[i].append(j);hneigh[j].append(i)
 full=(1<<n)-1
 def propagate(dom,queue):
  q=deque(queue)
  while q:
   i,j=q.popleft();di=dom[i];dj=dom[j];ndi=di;x=di
   while x:
    b=x&-x;v=b.bit_length()-1;x-=b
    if allow[v]&dj==0:ndi^=b
   if ndi!=di:
    if ndi==0:return False
    dom[i]=ndi
    for k in hneigh[i]:
     if k!=j:q.append((k,i))
  return True
 nodes=[0];found=[None];LIMIT=200000
 def search(dom):
  nodes[0]+=1
  if nodes[0]>LIMIT:raise RuntimeError('limit')
  best=None;bc=100
  for i in range(h):
   c=dom[i].bit_count()
   if c==0:return False
   if c>1 and c<bc:bc=c;best=i
  if best is None:found[0]=dom[:];return True
  x=dom[best]
  while x:
   b=x&-x;v=b.bit_length()-1;x-=b
   nd=dom[:];nd[best]=1<<v
   if propagate(nd,[(k,best) for k in hneigh[best]]) and search(nd):return True
  return False
 dom0=[full]*h;dom0[0]=1<<0
 if not propagate(dom0,[(j,0) for j in hneigh[0]]):return {'sat':False,'nodes':nodes[0]}
 try:ok=search(dom0)
 except RuntimeError:return {'sat':None,'nodes':nodes[0]}
 if not ok:return {'sat':False,'nodes':nodes[0]}
 mapping=[(V[rows[i]],V[found[0][i].bit_length()-1]) for i in range(h)]
 return {'sat':True,'nodes':nodes[0],'mapping':[[list(a),list(b)] for a,b in mapping]}
def orbit_members(m):
 um=tuple(1 if x>=1 else 0 for x in m); wm=tuple(1 if x>=2 else 0 for x in m)
 out=set()
 for perm in perms:
  uu=[0]*n;ww=[0]*n
  for i in range(n):
   if um[i]:uu[perm[i]]=1
   if wm[i]:ww[perm[i]]=1
  out.add((tuple(uu),tuple(ww)))
 return out
seen=set();rows_cuts=[];ubs=[];orbs=[];t0=time.time();max_orbits=5000
while len(orbs)<max_orbits:
 if rows_cuts:
  Aall=sp.vstack([A_ub0,sp.csr_matrix(np.array(rows_cuts))]); ball=np.concatenate([b_ub0,np.array(ubs)])
 else:
  Aall=A_ub0;ball=b_ub0
 lb=np.zeros(2*n);ub=np.ones(2*n);lb[0]=1;ub[0]=1  # u0=1
 res=milp(c=np.zeros(2*n),integrality=np.ones(2*n),bounds=Bounds(lb,ub),constraints=[LinearConstraint(Aall,-np.inf,ball),LinearConstraint(Aeq,beq,beq)],options={'time_limit':30,'mip_rel_gap':0.0})
 if res.status!=0 or res.x is None:
  print('stop status',res.status,res.message,'orbits',len(orbs),'time',time.time()-t0,flush=True);break
 z=np.round(res.x).astype(int); m=[int(z[i]+z[n+i]) for i in range(n)]
 om=orbit_members(m); new=om-seen; seen|=om
 for (uu,ww) in new:
  # no-good cut on (u,w): sum_{ones}(1-var)+sum_{zeros}var >=1
  # <=> -sum_{ones}var + sum_{zeros}var >= 1 - (#ones)
  ones_u=[i for i in range(n) if uu[i]]; ones_w=[i for i in range(n) if ww[i]]
  zeros_u=[i for i in range(n) if not uu[i]]; zeros_w=[i for i in range(n) if not ww[i]]
  row=np.zeros(2*n)
  for i in ones_u:row[i]=1
  for i in zeros_u:row[i]=-1
  for i in ones_w:row[n+i]=1
  for i in zeros_w:row[n+i]=-1
  rows_cuts.append(row.tolist()); ubs.append(len(ones_u)+len(ones_w)-1)
 allm=sum(1 for i in range(n) if m[i]>0)
 reslift=lift_test(m)
 rec={'orbit_index':len(orbs),'m':m,'pattern':dict(Counter(m)),'orbit_size':len(om),'rows_with_2':m.count(2),'rows_with_1':m.count(1),'support':allm,'lift':reslift}
 orbs.append(rec)
 print('orbit',len(orbs),'m',m,'lift',reslift.get('sat'),'nodes',reslift.get('nodes'),'orbit_size',len(om),'time',time.time()-t0,flush=True)
 if reslift.get('sat') is True:
  with open(os.path.join(OUT,'M22_FOUND.json'),'w') as fh: json.dump(rec,fh,indent=2)
  break
out={'num_orbits_found':len(orbs),'completed':res.status!=0 if 'res' in locals() else None,'orbits':orbs,'found_22_set':any(x['lift'].get('sat') is True for x in orbs),'time_sec':time.time()-t0}
with open(os.path.join(OUT,'m22_enumerate.json'),'w') as fh: json.dump(out,fh,indent=2)
