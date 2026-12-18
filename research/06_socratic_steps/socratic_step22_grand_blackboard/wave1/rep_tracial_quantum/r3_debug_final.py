
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False); isoX,_=S.load_iso(n,'X0')
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; m=od['m']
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
lam=3; d,mm,E=isoX[lam]; bl=[b for b in blocks if b['kind']=='L' and b['lam']==lam][0]
pairs=S.svec_pairs(mm)
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(pairs):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
block=tomat(bl['bconst']+bl['B']@x)
A1=tomat(bl['bconst'])+sum(x[v]*tomat(bl['B'][:,v]) for v in range(od['nvar']))
print('block-A1',np.linalg.norm(block-A1))
# brute K contributions
def contribution(var):
    K=np.zeros((50,50))
    if var==0:
        K[0,0]-=1
        for i in range(1,50): K[0,i]+=1; K[i,0]+=1; K[i,i]+=1
    elif var<=od['nr2']:
        dl=od['ds_of_var'][var]; dset=set(V[j] for j in dl)
        for j in dl: K[0,1+j]-=1; K[1+j,0]-=1
        for ia,a in enumerate(V):
            for ib,b in enumerate(V):
                dd=tuple((a[q]-b[q])%7 for q in range(n))
                if dd in dset: K[1+ia,1+ib]+=1
    else:
        vv=var-1-od['nr2']; fl=od['flat_sorted'][od['starts'][vv]:od['ends'][vv]]
        for t in fl:
            i=int(t)//m; j=int(t)%m
            K[1+idx[A[i]],1+idx[A[j]]]-=1
    return E.T@K@E
A2=tomat(bl['bconst'])+sum(x[v]*contribution(v) for v in range(od['nvar']))
print('block-A2',np.linalg.norm(block-A2),'A1-A2',np.linalg.norm(A1-A2))
# compare each var tomat(B[:,v]) to contribution
badv=[]
for v in range(od['nvar']):
    dd=np.linalg.norm(tomat(bl['B'][:,v])-contribution(v))
    if dd>1e-8: badv.append((v,dd))
print('bad vars (tomat B vs brute contribution):',badv[:10], len(badv))
# D
La=np.zeros((50,50)); La[0,0]=1-rho2avg(zero)
for i,v in enumerate(V): La[0,1+i]=rho2avg(zero)-rho2avg(v); La[1+i,0]=La[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V): La[1+i,1+j]=rho2avg(tuple((v[k]-w[k])%7 for k in range(n)))
for i,xx in enumerate(A):
    for j,yy in enumerate(A): La[1+idx[xx],1+idx[yy]]-=Mavg(xx,yy)
D=E.T@La@E
print('block-D',np.linalg.norm(block-D),'A2-D',np.linalg.norm(A2-D))

R = D-A2
idxmax = np.dstack(np.unravel_index(np.argsort(-np.abs(R).ravel())[:12], R.shape))[0]
print('top diff entries:')
for (i,j) in idxmax:
    print(i,j,round(R[i,j],4), round(D[i,j],4), round(A2[i,j],4))
print('row/col norms', np.round(np.linalg.norm(R,axis=0),3))
