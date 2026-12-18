
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
code=set(int(t) for t in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split())
pts=set((i//7,i%7) for i in code)
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
def rho2avg(d):
    tot=sum(sum(1 for x in pts if tuple((x[i]+act(g,d)[i])%7 for i in range(n)) in pts) for g in els)
    return tot/(len(els)*49.0)
def Mavg(x,y):
    tot=0
    for g in els:
        gx=act(g,x); gy=act(g,y)
        tot+=sum(1 for t in pts if tuple((t[i]+gx[i])%7 for i in range(n)) in pts and tuple((t[i]+gy[i])%7 for i in range(n)) in pts)
    return tot/(len(els)*49.0)
# check rho2avg constant on orbits
bad=0
for v in range(1,1+od['nr2']):
    dl=od['ds_of_var'][v]; vals=[rho2avg(V[j]) for j in dl]
    if max(vals)-min(vals)>1e-12: bad+=1; print('rho2 orbit nonconstant',v, vals[:3], len(dl))
print('rho2 nonconstant orbits',bad)
# check Mavg constant on triple orbits for a few
for v in range(min(od['ntri'],10)):
    fl=od['flat_sorted'][od['starts'][v]:od['ends'][v]]; m=od['m']
    vals=[Mavg(od['A'][int(t)//m], od['A'][int(t)%m]) for t in fl[:10]]
    if max(vals)-min(vals)>1e-12: print('M orbit nonconstant',v,vals[:5])
print('done const checks')
# build averaged L directly:
r2=lambda d: rho2avg(d)
L=np.zeros((50,50)); L[0,0]=1-rho2avg(zero)
for i,v in enumerate(V): L[0,1+i]=rho2avg(zero)-r2(v); L[1+i,0]=L[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V):
        d=tuple((v[k]-w[k])%7 for k in range(n)); L[1+i,1+j]=r2(d)
for i,x in enumerate(od['A']):
    for j,y in enumerate(od['A']):
        L[1+idx[x],1+idx[y]]-=Mavg(x,y)
print('averaged L eigmin',np.linalg.eigvalsh(L).min(), 'M avg check')
# check PSD via ... also check that average of L_g over g is PSD? each L_g PSD -> avg PSD. yes
