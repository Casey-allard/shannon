import numpy as np,itertools,time,json,cvxpy as cp
def c7_prod_adj(k):
 coords=np.array(list(itertools.product(range(7),repeat=k)),dtype=np.int32)
 diff=np.abs(coords[:,None,:]-coords[None,:,:]); lee=np.minimum(diff,7-diff); mx=np.max(lee,axis=2)
 return (mx<=1)&(np.any(lee>0,axis=2)),coords
def three_point_no_sym(name,k,alpha_known):
 adj,coords=c7_prod_adj(k); n=7**k; nc=[v for v in range(1,n) if not adj[0,v]]; m=len(nc); print(name,'m',m,flush=True)
 M=cp.Variable((m+1,m+1),symmetric=True)
 cons=[M>>0,M>=0,M[0,0]==1.0]
 # use numpy slices? build CVXPY constraints in bulk via vectorization
 idx=np.array(nc)
 # diagonal equal row0
 cons.append(cp.diag(M)[1:]==M[0,1:])
 # pair constraints via upper triangle matrix operations (avoid Python loops maybe)
 # Build row/col index arrays of i<j in 1..m
 ii,jj=np.triu_indices(m,1)
 U=idx[ii]; V=idx[jj]; A=adj[U,V]
 # edges: M=0; nonedges: inequalities
 cons.append(M[1+ii[A],1+jj[A]]==0)
 i2=ii[~A]; j2=jj[~A];
 cons.append(M[1+i2,1+j2] <= M[0,1+i2])
 cons.append(M[1+i2,1+j2] <= M[0,1+j2])
 cons.append(1.0 - M[0,1+i2] - M[0,1+j2] + M[1+i2,1+j2] >= 0.0)
 obj=cp.Maximize(1.0+cp.sum(M[0,1:]))
 prob=cp.Problem(obj,cons); t=time.time()
 prob.solve(solver=cp.CLARABEL, max_iter=15000, tol_gap_abs=1e-8, tol_feas=1e-8)
 print(name,'status',prob.status,'val',prob.value,'time',time.time()-t,flush=True)
 if prob.status not in (cp.OPTIMAL,cp.OPTIMAL_INACCURATE):
  prob.solve(solver=cp.SCS,max_iters=10000,eps=1e-6); print(name,'SCS',prob.status,prob.value,flush=True)
 out={'name':name,'k':k,'alpha':alpha_known,'sdp':float(prob.value),'rate':float(prob.value)**(1.0/k),'status':str(prob.status),'m':m}
 json.dump(out,open('/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks/three_point_no_sym_'+str(k)+'.json','w'),indent=1)
 print('DONE',out,flush=True); return out
# first validate n2 reproduces 10.259448 without symmetry constraints? it may be much weaker; test it.
three_point_no_sym('C7^2_nosym',2,10)
three_point_no_sym('C7^3_nosym',3,33)