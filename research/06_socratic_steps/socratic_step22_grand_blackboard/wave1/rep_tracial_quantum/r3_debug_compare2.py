
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
isoX,_=S.load_iso(n,'X0'); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; m=od['m']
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
def tomat(v):
    Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=v[kk]
        else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
    return Bm
Bm=tomat(bl['bconst']+bl['B']@x); bc=tomat(bl['bconst'])
La=np.zeros((50,50)); La[0,0]=1-rho2avg(zero)
for i,v in enumerate(V): La[0,1+i]=rho2avg(zero)-rho2avg(v); La[1+i,0]=La[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V): La[1+i,1+j]=rho2avg(tuple((v[k]-w[k])%7 for k in range(n)))
for i,xx in enumerate(A):
    for j,yy in enumerate(A): La[1+idx[xx],1+idx[yy]]-=Mavg(xx,yy)
D=E.T@La@E
print('norm Bm-D',np.linalg.norm(Bm-D),'norm bc',np.linalg.norm(bc),'norm Bm-bc-D',np.linalg.norm(Bm-bc-D))
print('Bm eig',np.linalg.eigvalsh(Bm).min(),'D eig',np.linalg.eigvalsh(D).min(),'bc eig',np.linalg.eigvalsh(bc).min())
print('D-bc eig',np.linalg.eigvalsh(D-bc).min())
# check whether Bm-bc == D-bc? 
np.set_printoptions(precision=3,suppress=True,linewidth=200); print(np.round(Bm-D,3)); print(row0,np.round((Bm-D)[0],3)); print(diag,np.round(np.diag(Bm-D),3))
