
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n
def adj(d): return d!=zero and all(c in (0,1,6) for c in d)
line=open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split()
code=set(int(t) for t in line); print('code',sorted(code))
pts=set((i//7,i%7) for i in code)
# group elems
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x): 
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
# avg moments
def rho2avg(d):
    tot=0
    for g in els:
        gd=act(g,d); c=0
        for x in pts:
            if tuple((x[i]+gd[i])%7 for i in range(n)) in pts: c+=1
        tot+=c
    return tot/(len(els)*49.0)
def Mavg(x,y):
    tot=0
    for g in els:
        gx=act(g,x); gy=act(g,y); c=0
        for t in pts:
            if tuple((t[i]+gx[i])%7 for i in range(n)) in pts and tuple((t[i]+gy[i])%7 for i in range(n)) in pts: c+=1
        tot+=c
    return tot/(len(els)*49.0)
x=np.zeros(od['nvar']); x[0]=len(pts)/49.0
for v in range(1,1+od['nr2']):
    rep=od['V'][od['ds_of_var'][v][0]]; x[v]=rho2avg(rep)
for v in range(od['ntri']):
    a=od['A'][int(od['rx'][v])]; b=od['A'][int(od['ry'][v])]; x[1+od['nr2']+v]=Mavg(a,b)
print('eq max',max(abs(x[a]-x[b]) for a,b in od['eqs']))
# blocks eig
for k,bl in enumerate(blocks):
    val=bl['bconst']+bl['B']@x
    mm=bl['m']; Bm=np.zeros((mm,mm))
    for kk,(i,j) in enumerate(S.svec_pairs(mm)):
        if i==j: Bm[i,i]=val[kk]
        else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
    ev=np.linalg.eigvalsh(Bm).min()
    print(k,bl['kind'],bl['lam'],'m',mm,'mineig %.3e'%ev)
print('objective',7**n*x[0])
