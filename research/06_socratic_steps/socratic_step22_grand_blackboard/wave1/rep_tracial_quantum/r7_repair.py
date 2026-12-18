
"""Round 7: try to extract a VALID feasible point from the tight-SCS x by convex combination
with a feasible moment (the 108-code B4-averaged moment), and evaluate the objective."""
import numpy as np, sys, json, time
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S

n=4; N=7**4
t0=time.time()
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
print('blocks %.1fs'%(time.time()-t0),flush=True)
x=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_x.npy')
def blockvals(xx):
    out=[]
    for bl in blocks:
        v=bl['bconst']+bl['B']@xx
        m=bl['m']; Bm=np.zeros((m,m))
        for kk,(i,j) in enumerate(S.svec_pairs(m)):
            if i==j: Bm[i,i]=v[kk]
            else: Bm[i,j]=Bm[j,i]=v[kk]/np.sqrt(2)
        out.append(Bm)
    return out
# project x onto the equality subspace exactly
eqs=od['eqs']; ne=len(eqs); nt=od['nvar']
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(eqs): E[k,a]+=1; E[k,b]-=1
ex=E@x
xp=x-E.T@np.linalg.solve(E@E.T, ex)
print('eq before',np.max(np.abs(ex)),'after',np.max(np.abs(E@xp)))

# ---- build y = B4-averaged moment of a C7^4 independent set of size 108 -------------
w=json.load(open('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_107_108v.json')) if False else json.load(open('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json'))
C=[tuple(v) for v in w['vertices']]; Cset=set(C); print('code size',len(C))
V=od['V']; idx={v:i for i,v in enumerate(V)}
Clist=C
masks=[]
for xv in V:
    mask=0
    for i,t in enumerate(Clist):
        if tuple((t[k]+xv[k])%7 for k in range(n)) in Cset: mask|=1<<i
    masks.append(mask)
print('masks %.1fs'%(time.time()-t0),flush=True)
vpos={v:i for i,v in enumerate(V)}
amasks=[masks[vpos[od['A'][i]]] for i in range(od['m'])]
y=np.zeros(nt); y[0]=len(C)/N
for var in range(1,1+od['nr2']):
    dl=od['ds_of_var'][var]
    y[var]=sum(masks[d].bit_count() for d in dl)/len(dl)/N
# triple values: sum T over orbit slice, mean/N
for v in range(od['ntri']):
    fl=od['flat_sorted'][od['starts'][v]:od['ends'][v]]
    tot=0
    for t in fl:
        i=int(t)//od['m']; j=int(t)%od['m']
        tot+=(amasks[i]&amasks[j]).bit_count()
    y[1+od['nr2']+v]=tot/len(fl)/N
print('y built %.1fs'%(time.time()-t0),flush=True)
# check eq for y
print('y eq max', np.max(np.abs(E@y)),'y rho1*N',N*y[0],'y min rho2',y[1:1+od['nr2']].min())
By=blockvals(y)
eigy=np.array([np.linalg.eigvalsh(B).min() for B in By])
print('y block eig min',eigy.min(),'num neg',(eigy<-1e-8).sum())
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_code108_moment_y.npy',y)

Bx=blockvals(xp)
eigx=np.array([np.linalg.eigvalsh(B).min() for B in Bx])
print('xp block eig min',eigx.min(),'num neg',(eigx<-1e-8).sum())
print('val x',N*xp[0],'val y',N*y[0])

def f(t):
    # min eig over blocks of (1-t) Bx + t By
    mn=1e9
    for Bx_,By_ in zip(Bx,By):
        ev=np.linalg.eigvalsh((1-t)*Bx_+t*By_).min()
        if ev<mn: mn=ev
    return mn

for t in [0.0,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.5,1.0]:
    print('t=%.3f f=%.3e obj=%.4f'%(t,f(t),(1-t)*N*xp[0]+t*N*y[0]),flush=True)
