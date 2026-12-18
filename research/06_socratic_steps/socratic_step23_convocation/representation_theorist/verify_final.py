import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
from r3_sdp_min import svec_pairs
n=4; N=7**4
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
x=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/representation_theorist/r4_homotopy_x.npy')
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
print('val',N*x[0],'root',(N*x[0])**0.25,'theta',3.3176672073940954,'theta4',3.3176672073940954**4)
print('eq max',np.abs(E@x).max(),'minrho2',x[1:1+nr2].min(),'rho1',x[0])
mn=1e9; arg=None
for bi,bl in enumerate(blocks):
    v=bl['bconst']+bl['B']@x; m=bl['m']; Bm=np.empty((m,m)); prs=svec_pairs(m)
    for kk,(i,j) in enumerate(prs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2.0)
    ev=float(np.linalg.eigvalsh(Bm).min())
    if ev<mn: mn=ev; arg=(bi,bl['kind'],bl['lam'],bl['m'])
print('block mineig',mn,arg)
print('rel deficit to theta4',(3.3176672073940954**4-N*x[0])/(3.3176672073940954**4))
print('theta-a4',3.3176672073940954-(N*x[0])**0.25)
