import numpy as np, itertools, time, json, sys
import cvxpy as cp
from scipy.sparse import csr_matrix
def lee(a): return min(a,7-a)
def get_group(k):
 elems=[(p,s) for p in itertools.permutations(range(k)) for s in itertools.product((1,-1),repeat=k)]
 idx={g:i for i,g in enumerate(elems)}
 def mul(g,h):
  p,s=g; q,t=h; return (tuple(p[q[i]] for i in range(k)),tuple(s[q[i]]*t[i] for i in range(k)))
 def inv(g):
  p,s=g; ip=[0]*k
  for i,x in enumerate(p): ip[x]=i
  return (tuple(ip),tuple(s[ip[i]] for i in range(k)))
 unseen=set(range(len(elems))); classes=[]
 for h in range(len(elems)):
  if h in unseen:
   c={h}
   for gg in range(len(elems)): c.add(idx[mul(mul(elems[gg],elems[h]),inv(elems[gg]))])
   classes.append(sorted(c)); unseen-=c
 class_of=[0]*len(elems)
 for ci,c in enumerate(classes):
  for g in c: class_of[g]=ci
 return elems,class_of,classes,mul
def get_chars(k,elems,class_of,classes,mul):
 ne=len(elems); nc=len(classes)
 L=[]
 for c in classes:
  M=np.zeros((ne,ne))
  for a in range(ne):
   for b in c: M[a,next(i for i,g in enumerate(elems) if g==mul(elems[b],elems[a]))]+=1
  L.append(M)
 rng=np.random.default_rng(1); tot=rng.normal(size=nc); Z=sum(tot[i]*L[i] for i in range(nc))
 ev,V=np.linalg.eigh(Z); clusters=[]; used=np.zeros(ne,bool)
 for i in range(ne):
  if not used[i]:
   js=np.where(abs(ev-ev[i])<1e-4)[0]; clusters.append(js); used[js]=True
 chars=[]; dims=[]
 for js in clusters:
  d=int(round(np.sqrt(len(js)))); Q=V[:,js]; om=[np.trace(Q.T@L[C]@Q)/len(js) for C in range(nc)]
  chi=np.array([d*om[i]/len(classes[i]) for i in range(nc)]); chars.append(np.rint(chi).astype(int)); dims.append(d)
 return chars,dims,class_of
def solve(k):
 n=7**k; coords=list(itertools.product(range(7),repeat=k)); idxc={c:i for i,c in enumerate(coords)}
 adj=np.zeros((n,n),bool)
 for i in range(n):
  for j in range(i+1,n):
   if max(lee((coords[i][t]-coords[j][t])%7) for t in range(k))<=1: adj[i,j]=adj[j,i]=1
 vlist=[0]+[i for i in range(1,n) if not adj[0,i]]; nl=len(vlist); loc={v:i for i,v in enumerate(vlist)}
 elems,class_of,classes,mul=get_group(k); chars=[]; dims=[]
 chars,dims,_=get_chars(k,elems,class_of,classes,mul)
 maps=[]
 for p,s in elems: maps.append(np.array([loc[idxc[tuple((s[t]*coords[v][p[t]])%7 for t in range(k))]] for v in vlist]))
 # isotypic projectors, converted to orthonormal-block bases
 Us=[]
 for chi,d in zip(chars,dims):
  Pm=np.zeros((nl,nl))
  for g in range(len(elems)):
   if chi[class_of[g]]: Pm[maps[g],np.arange(nl)] += chi[class_of[g]]
  Pm *= d/len(elems); Pm=(Pm+Pm.T)/2
  ev=np.linalg.eigvalsh(Pm); ids=np.where(ev>0.5)[0]; U=np.linalg.eigh(Pm)[1][:,ids]
  if len(ids)!=d*int(round(np.trace(Pm)/d)): print('dim warning',d,len(ids))
  Us.append(U); print('isotypic block',d,'dim',len(ids),flush=True)
 assert sum(u.shape[1] for u in Us)==nl
 # pair orbits
 pair=np.full((nl,nl),-1,dtype=int); no=0
 for i in range(nl):
  for j in range(i,nl):
   if pair[i,j]>=0: continue
   orb=set()
   for mp in maps:
    a,b=int(mp[i]),int(mp[j]); orb.add((min(a,b),max(a,b)))
   for a,b in orb: pair[a,b]=pair[b,a]=no
   no+=1
 parent=list(range(no))
 def find(x):
  while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
  return x
 def union(a,b):
  ra,rb=find(a),find(b)
  if ra!=rb: parent[ra]=rb
 for i in range(1,nl):
  u=coords[vlist[i]]; neg=tuple((-c)%7 for c in u); ineg=loc[idxc[neg]]
  if i<ineg: union(pair[0,i],pair[0,ineg])
  for j in range(i+1,nl):
   if adj[vlist[i],vlist[j]]: continue
   v=coords[vlist[j]]; vm=tuple((v[t]-u[t])%7 for t in range(k)); j2=loc[idxc[vm]]
   a1,b1=min(i,j),max(i,j); a2,b2=min(ineg,j2),max(ineg,j2)
   if (a1,b1)!=(a2,b2): union(pair[a1,b1],pair[a2,b2])
 roots={find(i) for i in range(no)}; cmap={r:i for i,r in enumerate(roots)}; C=len(roots)
 comp=np.array([[cmap[find(pair[i,j])] for j in range(nl)] for i in range(nl)],dtype=int)
 print('k',k,'nl',nl,'vars',C,flush=True)
 rows=np.arange(nl*nl); cols=comp.ravel(); Lmat=csr_matrix((np.ones(nl*nl),(rows,cols)),shape=(nl*nl,C))
 z=cp.Variable(C,nonneg=True); M=cp.reshape(Lmat@z,(nl,nl),order='C')
 cons=[]
 for U in Us: cons.append(U.T@M@U >> 0)
 cons.append(z[comp[0,0]]==1)
 eq=set()
 for i in range(nl):
  t=tuple(sorted((comp[i,i],comp[0,i])))
  if t not in eq: eq.add(t); cons.append(z[t[0]]==z[t[1]])
 edge=set(); ineq=set()
 for i in range(nl):
  for j in range(i+1,nl):
   if adj[vlist[i],vlist[j]]: edge.add(comp[i,j])
   else: ineq.add((comp[i,j],comp[0,i],comp[0,j]))
 for c in edge: cons.append(z[c]==0)
 for c,ai,aj in ineq:
  cons.append(z[c]<=z[ai]); cons.append(z[c]<=z[aj]); cons.append(1.0-z[ai]-z[aj]+z[c]>=0)
 cvec=np.zeros(C)
 for i in range(1,nl): cvec[comp[0,i]]+=1
 print('constraints',len(cons),'ineqraw',len(ineq),flush=True)
 prob=cp.Problem(cp.Maximize(1.0+cvec@z),cons); t=time.time()
 prob.solve(solver=cp.CLARABEL,max_iter=15000,tol_gap_abs=1e-8,tol_feas=1e-8)
 print('status',prob.status,'value',prob.value,'wall',time.time()-t,flush=True)
 print('STATS',getattr(prob.solver_stats,'num_iters',None),getattr(prob.solver_stats,'extra_stats',None),flush=True)
 if prob.status not in (cp.OPTIMAL,cp.OPTIMAL_INACCURATE):
  prob.solve(solver=cp.SCS,max_iters=10000,eps=1e-6); print('SCS',prob.status,prob.value,flush=True)
 out={'k':k,'vars':C,'value':float(prob.value),'rate':float(prob.value)**(1/k),'status':str(prob.status)}; print('DONE',out)
 json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/orbit3point_block_'+str(k)+'.json','w'))
if __name__=='__main__': solve(int(sys.argv[1]))