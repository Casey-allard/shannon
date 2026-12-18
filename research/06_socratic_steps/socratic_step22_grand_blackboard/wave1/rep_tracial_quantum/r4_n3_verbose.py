
import numpy as np, sys, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
import clarabel
n=3
t0=time.time(); od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); print('blocks %.1fs'%(time.time()-t0))
# build sparse directly (same as solve_sdp) and run verbose
nt=od['nvar']; nr2=od['nr2']
A_rows=[]; b_rows=[]
if od['eqs']:
    ne=len(od['eqs']); E=np.zeros((ne,nt))
    for k,(v,t) in enumerate(od['eqs']): E[k,v]+=1; E[k,t]-=1
    A_rows.append(E); b_rows.append(np.zeros(ne))
if nr2:
    Nn=np.zeros((nr2,nt)); Nn[np.arange(nr2),1+np.arange(nr2)]=-1.0
    A_rows.append(Nn); b_rows.append(np.zeros(nr2))
for bl in blocks: A_rows.append(-bl['B']); b_rows.append(bl['bconst'])
A=np.vstack(A_rows); b=np.concatenate(b_rows)
from scipy import sparse
Acsc=sparse.csc_matrix(A)
print('A shape',A.shape,'nnz',Acsc.nnz,'%.1fs'%(time.time()-t0))
q=np.zeros(nt); q[0]=-float(7**n); P=sparse.csc_matrix((nt,nt))
cones=[clarabel.ZeroConeT(len(od['eqs'])), clarabel.NonnegativeConeT(nr2)]+[clarabel.PSDTriangleConeT(bl['m']) for bl in blocks]
st=clarabel.DefaultSettings(); st.verbose=True; st.max_iter=500
solver=clarabel.DefaultSolver(P,q,Acsc,b,cones,st)
t1=time.time(); sol=solver.solve(); print('solve %.1fs'%(time.time()-t1)); print('val',7**n*sol.x[0],sol.status)
