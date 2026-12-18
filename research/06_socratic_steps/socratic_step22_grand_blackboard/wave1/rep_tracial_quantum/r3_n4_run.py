
"""Round 3: run n=4 symmetry-reduced Tracial_NC SDP, verify with full matrices."""
import numpy as np, itertools, sys, time, json, os
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S

n=4
t0=time.time()
od=S.orbit_data(n)
print('orbit data: ntri %d nr2 %d nvar %d neq %d  %.1fs'%(od['ntri'],od['nr2'],od['nvar'],len(od['eqs']),time.time()-t0), flush=True)
blocks=S.build_blocks(n,od,verbose=True)
print('blocks built %.1fs'%(time.time()-t0), flush=True)
t1=time.time()
res=S.solve_sdp(n,od,blocks,verbose=False)
sol=res['sol']; x=np.array(sol.x)
print('SOLVE status',sol.status,'val',7**n*x[0],'time %.1fs'%(time.time()-t1),'total %.1fs'%(time.time()-t0), flush=True)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_n4_solution_x.npy', x)
json.dump({'n':n,'status':str(sol.status),'value':float(7**n*x[0]),'rho1':float(x[0]),'time':float(time.time()-t1)},
          open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_n4_result.json','w'))
# ---- direct verification: rebuild full M (A x A) and L (344? no: 2401+1) and check PSD
V=od['V']; A=od['A']; idx={v:i for i,v in enumerate(V)}; apos={v:i for i,v in enumerate(A)}; m=len(A); zero=(0,)*n
N=7**n
orb=np.full(m*m,-1,dtype=np.int64); orb[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
Mfull=np.zeros((m,m))
nf=0
for i in range(m):
    for j in range(m):
        o=orb[i*m+j]
        if o>=0: Mfull[i,j]=x[1+od['nr2']+o]
rho2=np.zeros(N)
for i in range(N):
    vv=od['dvars'][i]; rho2[i]=0.0 if vv<0 else x[vv]
L=np.zeros((N+1,N+1)); L[0,0]=1-x[0]
for i,v in enumerate(V): L[0,1+i]=x[0]-rho2[i]; L[1+i,0]=L[0,1+i]
# fill via difference: build rho2(d) lookup indexed by tuple -> use idx dict
for i,v in enumerate(V):
    for j,w in enumerate(V):
        dd=((v[0]-w[0])%7,(v[1]-w[1])%7,(v[2]-w[2])%7,(v[3]-w[3])%7)
        L[1+i,1+j]=rho2[idx[dd]]
for i,a in enumerate(A):
    for j,b in enumerate(A): L[1+idx[a],1+idx[b]]-=Mfull[i,j]
print('FULL CHECK M eigmin',np.linalg.eigvalsh(Mfull).min(),'L eigmin',np.linalg.eigvalsh(L).min(), flush=True)
json.dump({'M_eigmin':float(np.linalg.eigvalsh(Mfull).min()),'L_eigmin':float(np.linalg.eigvalsh(L).min())},
          open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_n4_fullcheck.json','w'))
