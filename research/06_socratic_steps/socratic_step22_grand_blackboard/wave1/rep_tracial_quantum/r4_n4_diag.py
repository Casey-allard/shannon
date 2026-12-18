
"""Round 4 diagnostic: time the n=4 CLARABEL setup and 1-2 iterations (verbose)."""
import numpy as np, sys, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from scipy import sparse
import clarabel

n=4
t0=time.time()
od=S.orbit_data(n); print('orbit %.1f'%(time.time()-t0), flush=True)
blocks=S.build_blocks(n,od,verbose=False); print('blocks %.1f'%(time.time()-t0), flush=True)
nt=od['nvar']; nr2=od['nr2']
A_rows=[]; b_rows=[]
ne=len(od['eqs']); E=np.zeros((ne,nt))
for k,(v,t) in enumerate(od['eqs']): E[k,v]+=1; E[k,t]-=1
A_rows.append(E); b_rows.append(np.zeros(ne))
Nn=np.zeros((nr2,nt)); Nn[np.arange(nr2),1+np.arange(nr2)]=-1.0
A_rows.append(Nn); b_rows.append(np.zeros(nr2))
for bl in blocks: A_rows.append(-bl['B']); b_rows.append(bl['bconst'])
print('rows built %.1f'%(time.time()-t0), flush=True)
A=np.vstack(A_rows); b=np.concatenate(b_rows)
print('vstack %.1f shape %s'%(time.time()-t0, A.shape), flush=True)
Acsc=sparse.csc_matrix(A)
print('csc %.1f nnz %d'%(time.time()-t0,Acsc.nnz), flush=True)
q=np.zeros(nt); q[0]=-float(7**n); P=sparse.csc_matrix((nt,nt))
cones=[clarabel.ZeroConeT(ne), clarabel.NonnegativeConeT(nr2)]+[clarabel.PSDTriangleConeT(bl['m']) for bl in blocks]
st=clarabel.DefaultSettings(); st.verbose=True; st.max_iter=2
solver=clarabel.DefaultSolver(P,q,Acsc,b,cones,st)
print('solver created %.1f'%(time.time()-t0), flush=True)
t1=time.time(); sol=solver.solve(); print('solve %.1f'%(time.time()-t1), flush=True)
print('status',sol.status,'obj',-sol.obj_val if hasattr(sol,'obj_val') else '', flush=True)
print('x0',sol.x[0] if sol.x is not None else None, 'val',7**n*sol.x[0] if sol.x is not None else None, flush=True)
