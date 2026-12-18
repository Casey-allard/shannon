
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); isoX,meta=S.load_iso(n,'X0')
# rebuild E from isoX[3]; compute L at classical point via brute from x (we have code? rebuild x via same script? reuse by importing? simpler recompute quickly)
# We'll read x from a saved npy if exists; not; recompute rho2/M from code quickly:
code=set(int(t) for t in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split())
pts=set((i//7,i%7) for i in code)
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
def rho2avg(d):
    tot=sum(sum(1 for x in pts if tuple((x[i]+act(g,d)[i])%7 for i in range(n)) in pts) for g in els)
    return tot/(len(els)*49.0)
def Mavg(x,y):
    tot=0
    for g in els:
        gx=act(g,x); gy=act(g,y)
        c=sum(1 for t in pts if tuple((t[i]+gx[i])%7 for i in range(n)) in pts and tuple((t[i]+gy[i])%7 for i in range(n)) in pts)
        tot+=c
    return tot/(len(els)*49.0)
x=np.zeros(od['nvar']); x[0]=len(pts)/49.0
for v in range(1,1+od['nr2']): x[v]=rho2avg(od['V'][od['ds_of_var'][v][0]])
for v in range(od['ntri']):
    x[1+od['nr2']+v]=Mavg(od['A'][int(od['rx'][v])], od['A'][int(od['ry'][v])])
# Build L full brute (50x50) as in earlier debug: reuse cheap method: use definitions
N=49; L=np.zeros((50,50)); L[0,0]=1-x[0]
def r2v(d):
    if d==zero: return x[0]
    if all(c in (0,1,6) for c in d) and d!=zero: return 0.0
    # var via dvars: use idx: dvars array indexed by V enumeration
    return x[od['dvars'][idx[d]]]
for i,v in enumerate(V): L[0,1+i]=x[0]-r2v(v); L[1+i,0]=L[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V):
        d=tuple((v[k]-w[k])%7 for k in range(n)); L[1+i,1+j]=r2v(d)
# subtract Mfull: need M values at V indices
Mfull=np.zeros((49,49))
for v in range(od['ntri']):
    a=od['A'][int(od['rx'][v])]; b=od['A'][int(od['ry'][v])]
    ia=idx[a]; ib=idx[b]; val=x[1+od['nr2']+v]
    Mfull[ia,ib]+=val
    if ia!=ib: Mfull[ib,ia]+=val
L[1:,1:]-=Mfull
print('L eigmin',np.linalg.eigvalsh(L).min())
d,mm,E=isoX[3]
print('E orth',np.linalg.norm(E.T@E-np.eye(mm)))
B=E.T@L@E
print('E^T L E eigmin',np.linalg.eigvalsh(B).min())
# check representation: for a few g, E^T rho(g) E should be scalar*I for d=1
def perm_of_g(g):
    # build perm: index of g X[i]
    code_map={tuple(v):i for i,v in enumerate(V)}
    out=[]
    for v in V: out.append(code_map[act(g,v)])
    return np.array(out)
for gi in [0,1,2,10]:
    P=np.zeros((50,50)); P[np.arange(50)[1:],1+perm_of_g(els[gi])]=1
    # X0 ordering [zero]+V ; zero fixed
    # build from action on V
# easier: rho(g) on X0:
def rho(g):
    # columns: maps basis e_v -> e_{g v}
    p=np.empty(50,dtype=int); p[0]=0
    cm={tuple(v):i for i,v in enumerate(V)}
    for i,v in enumerate(V): p[1+i]=1+cm[act(g,v)]
    M=np.zeros((50,50)); M[p,np.arange(50)]=1
    return M
for gi in [0,1,5,20]:
    Bg=E.T@rho(els[gi])@E
    print('gi',gi,'scalar?',np.linalg.norm(Bg-Bg[0,0]*np.eye(mm)), 'diag',np.diag(Bg)[:3])
