
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=3
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0'); isoA,_=S.load_iso(n,'A')
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']
Sset=set((a,b,c) for a in (0,2,4) for b in (0,2,4) for c in (0,2,4))
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
ind=np.zeros((7,7,7),dtype=np.int8)
for p in Sset: ind[p]=1
def avg_rho2(d):
    tot=0
    for g in els:
        gd=act(g,d); i2=np.roll(ind,shift=tuple((-c)%7 for c in gd),axis=(0,1,2)); tot+=int((ind*i2).sum())
    return tot/(len(els)*343.0)
def avg_M(x,y):
    tot=0
    for g in els:
        gx=act(g,x); gy=act(g,y)
        i2=np.roll(ind,shift=tuple((-c)%7 for c in gx),axis=(0,1,2)); i3=np.roll(ind,shift=tuple((-c)%7 for c in gy),axis=(0,1,2))
        tot+=int((ind*i2*i3).sum())
    return tot/(len(els)*343.0)
x=np.zeros(od['nvar']); x[0]=len(Sset)/343.0
for v in range(1,1+od['nr2']): x[v]=avg_rho2(V[od['ds_of_var'][v][0]])
for v in range(od['ntri']): x[1+od['nr2']+v]=avg_M(A[int(od['rx'][v])], A[int(od['ry'][v])])
# build direct La (344 x 344) and Lm (for M block) 
N=343
La=np.zeros((N+1,N+1)); La[0,0]=1-x[0]
for i,v in enumerate(V): La[0,1+i]=x[0]-avg_rho2(v); La[1+i,0]=La[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V): La[1+i,1+j]=avg_rho2(tuple((v[k]-w[k])%7 for k in range(n)))
for i,xx in enumerate(A):
    for j,yy in enumerate(A): La[1+idx[xx],1+idx[yy]]-=avg_M(xx,yy)
# Mblock direct: M(x,y) on A x A
Ma=np.zeros((len(A),len(A)))
for i,xx in enumerate(A):
    for j,yy in enumerate(A): Ma[i,j]=avg_M(xx,yy)
# compare blocks to E^T La E / E^T Ma E using x
def tomat(v,mm):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
mx=0
for bl in blocks:
    mm=bl['m']; Bm=tomat(bl['bconst']+bl['B']@x,mm)
    if bl['kind']=='M':
        E=isoA[bl['lam']][2]; D=E.T@Ma@E
    else:
        E=isoX[bl['lam']][2]; D=E.T@La@E
    err=np.linalg.norm(Bm-D)
    mx=max(mx,err)
    if err>1e-8: print('MISMATCH',bl['kind'],bl['lam'],mm,err)
print('max block-vs-direct mismatch',mx)
