
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); isoX,_=S.load_iso(n,'X0')
d,mm,E=isoX[3]; bl=[b for b in blocks if b['kind']=='L' and b['lam']==3][0]
pairs=S.svec_pairs(mm)
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(pairs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
a0=E[0]; Fv=E[1:]; s=Fv.sum(0)
Cold=-np.outer(a0,a0)+np.outer(a0,s)+np.outer(s,a0)+Fv.T@Fv
Cnew=Cold.copy(); Cnew[0,1]-=1; Cnew[1,0]-=1
print('col0 == old?',np.linalg.norm(tomat(bl['B'][:,0])-Cold), '== new?',np.linalg.norm(tomat(bl['B'][:,0])-Cnew))
print('norms',np.linalg.norm(tomat(bl['B'][:,0])), np.linalg.norm(Cold), np.linalg.norm(Cnew))
print('B col0 first entries',np.round(tomat(bl['B'][:,0])[0,:3],4), 'new',Cnew[0,:3],'old',Cold[0,:3])
