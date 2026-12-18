
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4
od=S.orbit_data(n); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
x=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r4_scs_n4_x.npy')
# rho2 array
rho2=np.zeros(2401)
for i in range(2401):
    vv=od['dvars'][i]; rho2[i]=0.0 if vv<0 else x[vv]
rho1=x[0]
# Gamma = [[1, rho1 1^T],[rho1 1, R2]]  (2402 x 2402)
N=2401
G=np.empty((N+1,N+1)); G[0,0]=1.0; G[0,1:]=rho1; G[1:,0]=rho1
# build R2 via differences: vectorized: code of difference
Vv=np.array(V,dtype=np.int64)
# use code: d=(v-w)%7
for i in range(N):
    dd=(Vv[i][None,:]-Vv)%7
    c=dd[:,0]*343+dd[:,1]*49+dd[:,2]*7+dd[:,3]
    G[1+i,1:]=rho2[c]
ev=np.linalg.eigvalsh(G)
print('Gamma eigmin (SCS eps1e-4 x):',ev[0], 'num neg', (ev<-1e-8).sum())
print('Gamma top eig',ev[-1])
