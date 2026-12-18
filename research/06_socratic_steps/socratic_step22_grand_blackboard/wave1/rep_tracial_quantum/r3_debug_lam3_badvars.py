
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0'); V=od['V']; N=len(V); idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
lam=3; d,mm,E=isoX[lam]; bl=[b for b in blocks if b['kind']=='L' and b['lam']==lam][0]
pairs=S.svec_pairs(mm)
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(pairs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
bad=[]
# rho2 vars
for var in range(1,1+od['nr2']):
    dl=od['ds_of_var'][var]; dset=set(V[j] for j in dl)
    K=np.zeros((N+1,N+1))
    for j in dl:
        i0=1+j; K[0,i0]-=1; K[i0,0]-=1
    for ia,a in enumerate(V):
        for ib,b in enumerate(V):
            dd=tuple((a[q]-b[q])%7 for q in range(n))
            if dd in dset: K[1+ia,1+ib]+=1
    diff=np.linalg.norm(tomat(bl['B'][:,var])-E.T@K@E)
    if diff>1e-8: bad.append(('rho2',var,diff,dl[:5], [V[j] for j in dl[:5]]))
# triple vars
m=od['m']
for v in range(od['ntri']):
    K=np.zeros((N+1,N+1))
    fl=od['flat_sorted'][od['starts'][v]:od['ends'][v]]
    for t in fl:
        i=int(t)//m; j=int(t)%m
        K[1+idx[od['A'][i]],1+idx[od['A'][j]]]-=1
    diff=np.linalg.norm(tomat(bl['B'][:,1+od['nr2']+v])-E.T@K@E)
    if diff>1e-8: bad.append(('triple',v,diff))
print('bad count',len(bad)); print(bad[:20])
# also check rank/consistency of rho2 dl lists vs dsets: are all d in orbit?
print('ntri',od['ntri'],'nr2',od['nr2'])
