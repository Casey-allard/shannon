
"""Round 4: SCS fallback for the n=4 reduced Tracial_NC SDP (row-major svec permutation)."""
import numpy as np, sys, time, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
import scipy.sparse as sp, scs

def scs_order_perm(m):
    ours=[]
    for j in range(m):
        for i in range(j+1): ours.append((i,j))
    sc=[]
    for i in range(m):
        for j in range(i,m): sc.append((i,j))
    pos={p:k for k,p in enumerate(ours)}
    return np.array([pos[p] for p in sc])

n=4
t0=time.time(); od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); print('blocks %.1f'%(time.time()-t0),flush=True)
nt=od['nvar']; ne=len(od['eqs']); nr2=od['nr2']
E=np.zeros((ne,nt))
for k,(v,t) in enumerate(od['eqs']): E[k,v]+=1; E[k,t]-=1
Nn=np.zeros((nr2,nt)); Nn[np.arange(nr2),1+np.arange(nr2)]=-1.0
Bscs=np.vstack([(-bl['B'])[scs_order_perm(bl['m'])] for bl in blocks])
bconst_scs=np.concatenate([bl['bconst'][scs_order_perm(bl['m'])] for bl in blocks])
b=np.concatenate([np.zeros(ne),np.zeros(nr2),bconst_scs])
A_all=np.vstack([E,Nn,Bscs])
print('assembled %.1f shape %s nnz %d'%(time.time()-t0,A_all.shape,np.count_nonzero(A_all)),flush=True)
q=np.zeros(nt); q[0]=-float(7**n)
data={'A':sp.csc_matrix(A_all),'b':b,'c':q}
cone={'z':ne,'l':nr2,'s':[bl['m'] for bl in blocks]}
f=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4.log','w')
def log(*a): 
    print(*a,file=f); f.flush()
log('start scs', time.time())
t1=time.time()
sol=scs.solve(data,cone,verbose=False,eps_abs=1e-4,eps_rel=1e-4,max_iters=30000)
dt=time.time()-t1
log('time %.1f'%dt,'status',sol['info']['status'],'pobj',sol['info'].get('pobj'),'iter',sol['info'].get('iter'))
log('val',7**n*sol['x'][0])
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4_x.npy',sol['x'])
json.dump({'status':str(sol['info']['status']),'pobj':float(sol['info'].get('pobj',np.nan)),'iter':int(sol['info'].get('iter',-1)),'time':dt,'val':float(7**n*sol['x'][0])},
          open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4_result.json','w'))
