#!/usr/bin/env python3
"""Continue orbit enumeration using randomized MILP objectives (finds feasible new orbits faster than zero objective); adds full-orbit cuts and lift-tests each new orbit; saves progress incrementally."""
import itertools,json,os,time
import numpy as np, scipy.sparse as sp
from scipy.optimize import milp,LinearConstraint,Bounds
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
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
Acl=np.array([[1.0 if c>>i&1 else 0.0 for i in range(n)] for c in cl]); Acl2=sp.csr_matrix(np.hstack([Acl,Acl]))
A_le=sp.hstack([sp.csr_matrix(-np.eye(n)),sp.csr_matrix(np.eye(n))])
A_ub0=sp.vstack([Acl2,A_le]); b_ub0=np.concatenate([4*np.ones(len(cl)),np.zeros(n)])
Aeq=sp.csr_matrix(np.hstack([np.ones((1,n)),np.ones((1,n))])); beq=np.array([22.0])
mats=[]
for a in range(7):
 for b in range(7):
  for c in range(7):
   for d in range(7):
    if (a*d-b*c)%7==0:continue
    if all(((a*x+b*y)%7,(c*x+d*y)%7) in S for x,y in S):mats.append((a,b,c,d))
perms=[]
for A in mats:
 for t in V:
  perms.append([vid[((A[0]*V[i][0]+A[1]*V[i][1]+t[0])%7,(A[2]*V[i][0]+A[3]*V[i][1]+t[1])%7)] for i in range(n)])
def orbit_members(m):
 um=[1 if x>=1 else 0 for x in m];wm=[1 if x>=2 else 0 for x in m];out=set()
 for perm in perms:
  uu=[0]*n;ww=[0]*n
  for i in range(n):
   if um[i]:uu[perm[i]]=1
   if wm[i]:ww[perm[i]]=1
  out.add((tuple(uu),tuple(ww)))
 return out
allow=[sum((1<<w) for w in range(n) if w!=v and not adj[v][w]) for v in range(n)]
def lift_test(m):
 from collections import deque
 rows=[]
 for x,c in enumerate(m):
  for _ in range(int(c)): rows.append(x)
 h=len(rows);hneigh=[[] for _ in range(h)]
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
 except RuntimeError:return {'sat':None,'nodes':nodes[0],'limit':True}
 if not ok:return {'sat':False,'nodes':nodes[0]}
 return {'sat':True,'nodes':nodes[0],'mapping':[[list(V[rows[i]]),list(V[found[0][i].bit_length()-1])] for i in range(h)]}
prog=json.load(open(os.path.join(OUT,'m22_resume_progress.json')))
orbits=prog['orbits']; seen=set()
for o in orbits: seen |= orbit_members(o['m'])
def addcuts(om):
 rows=[];ubs=[]
 for (uu,ww) in om:
  if uu[0]==0:continue
  ones=[i for i in range(n) if uu[i]]+[n+i for i in range(n) if ww[i]]
  zeros=[i for i in range(n) if not uu[i]]+[n+i for i in range(n) if not ww[i]]
  row=np.zeros(2*n)
  for i in ones:row[i]=1
  for i in zeros:row[i]=-1
  rows.append(row);ubs.append(len(ones)-1)
 return rows,ubs
cutrows=[];cutubs=[]
for o in orbits:
 r,u=addcuts(orbit_members(o['m']));cutrows+=r;cutubs+=u
print('start orbits',len(orbits),'cuts',len(cutrows),flush=True)
lb=np.zeros(2*n);ub=np.ones(2*n);lb[0]=1;ub[0]=1
rng=np.random.default_rng(12345);t0=time.time();miss=0;trial=0
while True:
 trial+=1
 Aall=sp.vstack([A_ub0,sp.csr_matrix(np.array(cutrows))]);ball=np.concatenate([b_ub0,np.array(cutubs)])
 c=rng.normal(size=2*n)
 res=milp(c=c,integrality=np.ones(2*n),bounds=Bounds(lb,ub),constraints=[LinearConstraint(Aall,-np.inf,ball),LinearConstraint(Aeq,beq,beq)],options={'time_limit':25,'mip_rel_gap':0.0})
 if res.status==2:
  print('INFEASIBLE status2 at trial',trial,'orbits',len(orbits),'time',time.time()-t0,flush=True); break
 if res.x is None:
  miss+=1; print('trial',trial,'no x status',res.status,'miss',miss,'time',round(time.time()-t0,1),flush=True); continue
 z=np.round(res.x).astype(int);m=[int(z[i]+z[n+i]) for i in range(n)]
 om=orbit_members(m)
 if any(k in seen for k in om):
  print('trial',trial,'returned seen orbit (cut issue?) m',m,flush=True); 
  # add cuts anyway for this orbit
  r,u=addcuts(om);cutrows+=r;cutubs+=u;continue
 seen|=om; lr=lift_test(m); norb=len(orbits)+1
 orbits.append({'m':m,'pattern':{'rows_with_2':m.count(2),'rows_with_1':m.count(1),'support':sum(1 for x in m if x>0)},'orbit_size':len(om),'lift':lr})
 r,u=addcuts(om);cutrows+=r;cutubs+=u
 print('orbit',norb,'m',m,'lift',lr.get('sat'),'nodes',lr.get('nodes'),'orbit_size',len(om),'cuts',len(cutrows),'time',round(time.time()-t0,1),flush=True)
 json.dump({'completed':False,'num_orbits':len(orbits),'orbits':orbits},open(os.path.join(OUT,'m22_resume_progress.json'),'w'),indent=2)
 if lr.get('sat') is True:
  json.dump(orbits[-1],open(os.path.join(OUT,'M22_FOUND.json'),'w'),indent=2); print('FOUND22'); break
out={'completed':(res.status==2),'num_orbits':len(orbits),'orbits':orbits,'all_lifts_false':all(o['lift'].get('sat') is False for o in orbits),'any_limit_hit':any(o['lift'].get('nodes',0)>=200000 for o in orbits),'last_status':int(res.status),'time_sec':time.time()-t0}
json.dump(out,open(os.path.join(OUT,'m22_resume_final.json'),'w'),indent=2)
print('END completed',out['completed'],'orbits',len(orbits),'allfalse',out['all_lifts_false'],'time',out['time_sec'],flush=True)
