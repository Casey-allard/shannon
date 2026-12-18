import sys,numpy as np,itertools,time,json,cvxpy as cp
def c7_prod_adj(k):
 coords=np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int32)
 diff=np.abs(coords[:,None,:]-coords[None,:,:]); lee=np.minimum(diff,7-diff); mx=np.max(lee,axis=2)
 return (mx<=1)&(np.any(lee>0,axis=2)),coords
def shift_eqs(k,adj,coords,nc):
 m=len(nc); idx={v:i+1 for i,v in enumerate(nc)}; coord_to_v={tuple(int(c) for c in coords[v]):v for v in range(7**k)}
 def mod_diff(a,b): return tuple((int(a[j])-int(b[j]))%7 for j in range(k))
 added=set(); eq=[]
 for i in range(m):
  u=nc[i]; cu=tuple(int(c) for c in coords[u]); neg=tuple((-c)%7 for c in cu); ineg=idx[coord_to_v[neg]]
  if i+1<ineg: eq.append((0,i+1,0,ineg))
  for j in range(i+1,m):
   v=nc[j]
   if adj[u,v]: continue
   cv=tuple(int(c) for c in coords[v]); vm=coord_to_v[mod_diff(cv,cu)]; j2=idx[vm]
   a1,b1=min(i+1,j+1),max(i+1,j+1); a2,b2=min(ineg,j2),max(ineg,j2)
   if (a1,b1)!=(a2,b2):
    key=tuple(sorted([(a1,b1),(a2,b2)]))
    if key not in added: added.add(key); eq.append((a1,b1,a2,b2))
 return eq
def solve(k):
 adj,coords=c7_prod_adj(k); n=7**k; nc=[v for v in range(1,n) if not adj[0,v]]; m=len(nc); print('k',k,'m',m,flush=True)
 M=cp.Variable((m+1,m+1),symmetric=True)
 cons=[M>>0,M>=0,M[0,0]==1.0]
 cons.append(cp.diag(M)[1:]==M[0,1:])
 ii,jj=np.triu_indices(m,1); U=np.array(nc)[ii]; V=np.array(nc)[jj]; A=adj[U,V]
 cons.append(M[1+ii[A],1+jj[A]]==0)
 i2=ii[~A]; j2=jj[~A]
 cons.append(M[1+i2,1+j2] <= M[0,1+i2])
 cons.append(M[1+i2,1+j2] <= M[0,1+j2])
 cons.append(1.0 - M[0,1+i2] - M[0,1+j2] + M[1+i2,1+j2] >= 0.0)
 eq=shift_eqs(k,adj,coords,nc); print('shift eqs',len(eq),flush=True)
 for a,b,c,d in eq: cons.append(M[a,b]==M[c,d])
 prob=cp.Problem(cp.Maximize(1.0+cp.sum(M[0,1:])),cons); t=time.time()
 prob.solve(solver=cp.CLARABEL,max_iter=15000,tol_gap_abs=1e-8,tol_feas=1e-8)
 print('status',prob.status,'val',prob.value,'wall',time.time()-t,flush=True)
 if prob.status not in (cp.OPTIMAL,cp.OPTIMAL_INACCURATE):
  prob.solve(solver=cp.SCS,max_iters=10000,eps=1e-6); print('SCS',prob.status,prob.value,flush=True)
 out={'k':k,'m':m,'sdp':float(prob.value),'rate':float(prob.value)**(1.0/k),'status':str(prob.status),'shift_eqs':len(eq)}
 json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/three_point_shiftonly_'+str(k)+'.json','w'),indent=1)
 print('DONE',out,flush=True)
if __name__=='__main__': solve(int(sys.argv[1]))