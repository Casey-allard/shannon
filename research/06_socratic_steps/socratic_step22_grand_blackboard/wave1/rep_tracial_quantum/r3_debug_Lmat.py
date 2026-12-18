
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; m=od['m']
code=set(int(t) for t in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split())
pts=set((i//7,i%7) for i in code)
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
def rho2avg(d): return sum(sum(1 for x in pts if tuple((x[i]+act(g,d)[i])%7 for i in range(n)) in pts) for g in els)/(len(els)*49.0)
def Mavg(x,y):
    return sum(sum(1 for t in pts if tuple((t[i]+act(g,x)[i])%7 for i in range(n)) in pts and tuple((t[i]+act(g,y)[i])%7 for i in range(n)) in pts) for g in els)/(len(els)*49.0)
x=np.zeros(od['nvar']); x[0]=len(pts)/49.0
for v in range(1,1+od['nr2']): x[v]=rho2avg(V[od['ds_of_var'][v][0]])
for v in range(od['ntri']): x[1+od['nr2']+v]=Mavg(A[int(od['rx'][v])], A[int(od['ry'][v])])
# La from moments
Lm=np.zeros((50,50)); Lm[0,0]=1-rho2avg(zero)
for i,v in enumerate(V): Lm[0,1+i]=rho2avg(zero)-rho2avg(v); Lm[1+i,0]=Lm[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V): Lm[1+i,1+j]=rho2avg(tuple((v[k]-w[k])%7 for k in range(n)))
for i,xx in enumerate(A):
    for j,yy in enumerate(A): Lm[1+idx[xx],1+idx[yy]]-=Mavg(xx,yy)
# La from block variables (brute K)
Lb=np.zeros((50,50))
K=np.zeros((50,50)); K[0,0]-=1
for i in range(1,50): K[0,i]+=1; K[i,0]+=1; K[i,i]+=1
K[0,1]-=1; K[1,0]-=1
Lb+=x[0]*K
for var in range(1,1+od['nr2']):
    dl=od['ds_of_var'][var]; dset=set(V[j] for j in dl)
    K=np.zeros((50,50))
    for j in dl: K[0,1+j]-=1; K[1+j,0]-=1
    for ia,a in enumerate(V):
        for ib,b in enumerate(V):
            dd=tuple((a[q]-b[q])%7 for q in range(n))
            if dd in dset: K[1+ia,1+ib]+=1
    Lb+=x[var]*K
for vv in range(od['ntri']):
    fl=od['flat_sorted'][od['starts'][vv]:od['ends'][vv]]
    K=np.zeros((50,50))
    for t in fl:
        i=int(t)//m; j=int(t)%m
        K[1+idx[A[i]],1+idx[A[j]]]-=1
    Lb+=x[1+od['nr2']+vv]*K
R=Lb-Lm
print('norm',np.linalg.norm(R))
idxmax=np.dstack(np.unravel_index(np.argsort(-np.abs(R).ravel())[:15], R.shape))[0]
for i,j in idxmax: print(i,j,round(R[i,j],4), round(Lb[i,j],4), round(Lm[i,j],4))
print('row0',np.round(R[0],3))
print('diag',np.round(np.diag(R),3))
