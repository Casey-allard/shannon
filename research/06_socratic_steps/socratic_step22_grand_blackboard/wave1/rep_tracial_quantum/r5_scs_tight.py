
"""Round 5: SCS tighter rerun (warm start from the eps=1e-4 x) + dual info."""
import numpy as np, sys, time, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
import scipy.sparse as sp, scs

def scs_order_perm(m):
    ours=[]; 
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
print('assembled %.1f'%(time.time()-t0),flush=True)
q=np.zeros(nt); q[0]=-float(7**n)
data={'A':sp.csc_matrix(A_all),'b':b,'c':q}
cone={'z':ne,'l':nr2,'s':[bl['m'] for bl in blocks]}
x0=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4_x.npy')
solver=scs.SCS(data,cone,eps_abs=1e-5,eps_rel=1e-5,max_iters=40000,verbose=False)
t1=time.time()
sol=solver.solve(warm_start=True, x=x0)
dt=time.time()-t1
info=sol['info']
print('TIME %.1f'%dt,'status',info['status'],'pobj',info.get('pobj'),'dobj',info.get('dobj'),'iter',info.get('iter'),flush=True)
print('INFO',json.dumps({k:(float(v) if isinstance(v,(int,float,np.floating)) else str(v)) for k,v in info.items()})[:1000],flush=True)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_x.npy',sol['x'])
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_y.npy',sol['y'])
json.dump({'status':str(info['status']),'pobj':float(info.get('pobj',np.nan)),'dobj':float(info.get('dobj',np.nan)),
           'iter':int(info.get('iter',-1)),'time':dt,'val':float(7**n*sol['x'][0])},
          open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_result.json','w'))
print('val',7**n*sol['x'][0])
# quick feasibility of sol['x'] in our clarabel-order blocks (rebuild from blocks)
xx=sol['x']; mine=1e9; arg=None
for k,bl in enumerate(blocks):
    val=bl['bconst']+bl['B']@xx; m=bl['m']; Bm=np.zeros((m,m))
    for kk,(i,j) in enumerate(S.svec_pairs(m)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Bm).min()
    if ev<mine: mine=ev; arg=(k,bl['kind'],bl['lam'],m)
print('block min eig',mine,arg,'eqres',max(abs(xx[a]-xx[b]) for a,b in od['eqs']),'minrho2',xx[1:1+nr2].min())
