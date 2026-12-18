import numpy as np, itertools, time, json, sys
import cvxpy as cp
from scipy.sparse import csr_matrix
def lee(a): return min(a,7-a)
def solve(k):
 n=7**k; coords=list(itertools.product(range(7),repeat=k)); assert len(coords)==n
 idxc={c:i for i,c in enumerate(coords)}
 adj=np.zeros((n,n),dtype=bool)
 for i in range(n):
  for j in range(i+1,n):
   if max(lee((coords[i][t]-coords[j][t])%7) for t in range(k))<=1: adj[i,j]=adj[j,i]=1
 vlist=[0]+[i for i in range(1,n) if not adj[0,i]]; nl=len(vlist); loc={v:i for i,v in enumerate(vlist)}
 print('k',k,'nl',nl,flush=True)
 elems=[(p,s) for p in itertools.permutations(range(k)) for s in itertools.product((1,-1),repeat=k)]
 maps=[]
 for p,s in elems:
  maps.append(np.array([loc[idxc[tuple((s[t]*coords[v][p[t]])%7 for t in range(k))]] for v in vlist]))
 pair=np.full((nl,nl),-1,dtype=int); no=0
 for i in range(nl):
  for j in range(i,nl):
   if pair[i,j]>=0: continue
   orb=set()
   for mp in maps:
    a,b=int(mp[i]),int(mp[j]); orb.add((min(a,b),max(a,b)))
   for a,b in orb: pair[a,b]=pair[b,a]=no
   no+=1
 print('pair orbits before shift',no,flush=True)
 # shift equalities exactly as Cycle37
 parent=list(range(no))
 def find(x):
  while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
  return x
 def union(a,b):
  ra,rb=find(a),find(b)
  if ra!=rb: parent[ra]=rb
 cnt=0
 for i in range(1,nl):
  u=coords[vlist[i]]; neg=tuple((-c)%7 for c in u); ineg=loc[idxc[neg]]
  if i<ineg: union(pair[0,i],pair[0,ineg]); cnt+=1
  for j in range(i+1,nl):
   if adj[vlist[i],vlist[j]]: continue
   v=coords[vlist[j]]; vm=tuple((v[t]-u[t])%7 for t in range(k)); j2=loc[idxc[vm]]
   a1,b1=min(i,j),max(i,j); a2,b2=min(ineg,j2),max(ineg,j2)
   if (a1,b1)!=(a2,b2):
    # we must avoid duplicate from both orders? just union; count raw
    union(pair[a1,b1],pair[a2,b2]); cnt+=1
 roots={find(i) for i in range(no)}; cmap={r:i for i,r in enumerate(roots)}; C=len(roots)
 print('shift unions attempted',cnt,'component vars',C,flush=True)
 comp=np.array([[cmap[find(pair[i,j])] for j in range(nl)] for i in range(nl)],dtype=int)
 rows=np.repeat(np.arange(nl*nl),1); cols=comp.ravel(); L=csr_matrix((np.ones(nl*nl),(rows,cols)),shape=(nl*nl,C))
 z=cp.Variable(C, nonneg=True)
 M=cp.reshape(L@z,(nl,nl),order='C')
 Ms=(M+M.T)/2
 cons=[Ms>>0]
 cons.append(z[comp[0,0]]==1)
 # diagonal = row 0
 eqset=set()
 for i in range(nl):
  t=tuple(sorted((comp[i,i],comp[0,i])))
  if t not in eqset: eqset.add(t); cons.append(z[t[0]]==z[t[1]])
 # pair constraints deduped by (c,ai,aj)
 edge=set(); ineq=set()
 for i in range(nl):
  for j in range(i+1,nl):
   if adj[vlist[i],vlist[j]]: edge.add(comp[i,j])
   else: ineq.add((comp[i,j],comp[0,i],comp[0,j],i,j))
 for c in edge: cons.append(z[c]==0)
 ineq2={}
 for c,ai,aj,i,j in ineq:
  key=(c,min(ai,aj),max(ai,aj))
  ineq2[key]=(c,ai,aj)
 for c,ai,aj in ineq2.values():
  cons.append(z[c]<=z[ai]); cons.append(z[c]<=z[aj]); cons.append(1.0-z[ai]-z[aj]+z[c]>=0)
 print('constraints',len(cons),'edgecomp',len(edge),'inеq',len(ineq2),flush=True)
 cvec=np.zeros(C)
 for i in range(1,nl): cvec[comp[0,i]]+=1
 obj=cp.Maximize(1.0+cvec@z)
 prob=cp.Problem(obj,cons); t=time.time(); prob.solve(solver=cp.CLARABEL,max_iter=15000,tol_gap_abs=1e-8,tol_feas=1e-8)
 print('status',prob.status,'value',prob.value,'wall',time.time()-t,flush=True)
 if prob.status not in (cp.OPTIMAL,cp.OPTIMAL_INACCURATE):
  prob.solve(solver=cp.SCS,max_iters=10000,eps=1e-6); print('SCS',prob.status,prob.value,flush=True)
 out={'k':k,'nl':nl,'vars':C,'value':float(prob.value),'rate':float(prob.value)**(1/k),'status':str(prob.status)}
 print('DONE',out); json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/orbit3point_'+str(k)+'.json','w'))
if __name__=='__main__': solve(int(sys.argv[1]))