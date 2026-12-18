
import numpy as np, itertools, sys, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=3
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
t0=time.time(); res=S.solve_sdp(n,od,blocks,verbose=False); sol=res['sol']; x=np.array(sol.x)
print('status',sol.status,'val',7**n*x[0],'time',res['dt'])
V=od['V']; A=od['A']; idx={v:i for i,v in enumerate(V)}; apos={v:i for i,v in enumerate(A)}; m=len(A); zero=(0,)*n
# full M from triple orbits
orb=np.full(m*m,-1,dtype=int); orb[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
Mfull=np.zeros((m,m))
for i in range(m):
    for j in range(m):
        o=orb[i*m+j]
        if o>=0: Mfull[i,j]=x[1+od['nr2']+o]
# rho2 array
rho2=np.zeros(7**n)
for i,d in enumerate(V):
    vv=od['dvars'][i]
    rho2[i]=0.0 if vv<0 else x[vv]
# build L
N=7**n; L=np.zeros((N+1,N+1)); L[0,0]=1-x[0]
for i,v in enumerate(V): L[0,1+i]=x[0]-rho2[i]; L[1+i,0]=L[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V):
        dd=tuple((v[k]-w[k])%7 for k in range(n)); L[1+i,1+j]=rho2[idx[dd]]
for i,a in enumerate(A):
    for j,b in enumerate(A): L[1+idx[a],1+idx[b]]-=Mfull[i,j]
print('M eig min',np.linalg.eigvalsh(Mfull).min(),'L eig min',np.linalg.eigvalsh(L).min())
print('M diag check',np.max(np.abs(np.diag(Mfull)-np.array([rho2[idx[a]] for a in A]))))
print('L sym',np.max(np.abs(L-L.T)))
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r3_n3_solution_x.npy', x)
