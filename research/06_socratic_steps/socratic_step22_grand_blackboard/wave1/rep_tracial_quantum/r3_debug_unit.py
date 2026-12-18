
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); isoX,_=S.load_iso(n,'X0')
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; m=od['m']
lam=3; d,mm,E=isoX[lam]; bl=[b for b in blocks if b['kind']=='L' and b['lam']==lam][0]
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
def D_from_x(x):
    rho2=np.zeros(49)
    for i,dv in enumerate(V):
        var=od['dvars'][i]
        rho2[i]= 0.0 if var<0 else x[var]
    # Mfull via orb ids: use orbit map for allowed pairs
    orb=np.full(m*m,-1,dtype=int); orb[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
    Mfull=np.zeros((49,49))
    for i in range(m):
        for j in range(m):
            o=orb[i*m+j]
            if o>=0: Mfull[idx[A[i]],idx[A[j]]]=x[1+od['nr2']+o]
    L=np.zeros((50,50)); L[0,0]=1-x[0]
    for i,v in enumerate(V): L[0,1+i]=x[0]-rho2[i]; L[1+i,0]=L[0,1+i]
    for i,v in enumerate(V):
        for j,w in enumerate(V):
            dd=tuple((v[k]-w[k])%7 for k in range(n)); L[1+i,1+j]=rho2[od['dvars'][idx[dd]]] if od['dvars'][idx[dd]]>=0 else 0.0
    L[1:,1:]-=Mfull
    return E.T@L@E
for vtest in [0,1,8,20]:
    x=np.zeros(od['nvar']); x[vtest]=1.0
    D=D_from_x(x)
    col=tomat(bl['B'][:,vtest]) + (tomat(bl['bconst']) if vtest==0 else 0*D)
    print('var',vtest,'norm D-col',np.linalg.norm(D-col),'norm D',np.linalg.norm(D),'col',np.linalg.norm(col))
