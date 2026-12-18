
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0')
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
lam=3; d,mm,E=isoX[lam]
bl=[b for b in blocks if b['kind']=='L' and b['lam']==lam][0]
pairs=S.svec_pairs(mm)
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(pairs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
# build brute part matrices for first few variables
# K_rho1
K=np.zeros((50,50)); K[0,0]-=1
for i in range(1,50): K[0,i]+=1; K[i,0]+=1; K[i,i]+=1
Bd=E.T@K@E
print('rho1 part diff',np.linalg.norm(tomat(bl['B'][:,0])-Bd))
for var in [1,2,3]:
    dl=od['ds_of_var'][var]
    K=np.zeros((50,50))
    for j in dl:
        x=V[j]; i0=1+j
        K[0,i0]-=1; K[i0,0]-=1
    for j in dl:
        x=V[j]
        for k,y in enumerate(V):
            dd=tuple((x[q]-y[q])%7 for q in range(n))
            if dd==V[j]: pass
    # do R2: pairs (x,y): x-y in orbit (=
    # simpler: for each x in dl (as difference value d), add all pairs
    # iterate all pairs in V
    for ia,a in enumerate(V):
        for ib,b in enumerate(V):
            dd=tuple((a[q]-b[q])%7 for q in range(n))
            if dd in [V[j] for j in dl]:
                K[1+ia,1+ib]+=1
    Bd=E.T@K@E
    print('rho2 var',var,'diff',np.linalg.norm(tomat(bl['B'][:,var])-Bd))
# M part for first few triple orbits
for v in range(3):
    K=np.zeros((50,50))
    ii=int(od['rx'][v]); jj=int(od['ry'][v])
    # use the orbit members list; need flat map: od['flat_sorted'],starts,ends ; m=len(A)
    m=od['m']; fl=od['flat_sorted'][od['starts'][v]:od['ends'][v]]
    for t in fl:
        i=int(t)//m; j=int(t)%m
        a=od['A'][i]; b=od['A'][j]
        K[1+idx[a],1+idx[b]]-=1
    Bd=E.T@K@E
    print('M var',v,'diff',np.linalg.norm(tomat(bl['B'][:,1+od['nr2']+v])-Bd))
print('bconst diff',np.linalg.norm(tomat(bl['bconst'])-E.T@np.outer(E[0],E[0])@E))
