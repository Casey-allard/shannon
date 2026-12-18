
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2; od=S.orbit_data(n); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; apos={v:i for i,v in enumerate(A)}
code=set(int(t) for t in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split())
pts=set((i//7,i%7) for i in code)
els=[(p,s) for p in itertools.permutations(range(n)) for s in itertools.product([1,-1], repeat=n)]
def act(g,x):
    p,s=g; return tuple((s[i]*x[p[i]])%7 for i in range(n))
def rho2avg(d):
    return sum(sum(1 for x in pts if tuple((x[i]+act(g,d)[i])%7 for i in range(n)) in pts) for g in els)/(len(els)*49.0)
def Mavg(x,y):
    return sum(sum(1 for t in pts if tuple((t[i]+act(g,x)[i])%7 for i in range(n)) in pts and tuple((t[i]+act(g,y)[i])%7 for i in range(n)) in pts) for g in els)/(len(els)*49.0)
x=np.zeros(od['nvar']); x[0]=len(pts)/49.0
for v in range(1,1+od['nr2']): x[v]=rho2avg(V[od['ds_of_var'][v][0]])
for v in range(od['ntri']): x[1+od['nr2']+v]=Mavg(A[int(od['rx'][v])], A[int(od['ry'][v])])
# Check rho2 by dvars
bad=0
for d in V:
    i=idx[d]
    xi = rho2avg(d) if not (d!=zero and all(c in (0,1,6) for c in d)) else 0.0
    if d==zero: xi=x[0]
    xv = x[od['dvars'][i]] if od['dvars'][i]>=0 else 0.0
    if abs(xi-xv)>1e-10:
        bad+=1
        if bad<10: print('rho2 mismatch',d,xi,xv,od['dvars'][i])
print('rho2 mismatches',bad)
# check M mapping: compare Mavg(x,y) with x[var] where var = orbit id of pair (x,y)
# Need map from pair to orbit id: build from flat_sorted: orb_of_flat flat index i*m+j -> orbit
m=od['m']; orb_of_flat=np.full(m*m,-1,dtype=int); orb_of_flat[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
bad=0
for i in range(m):
    for j in range(m):
        o=orb_of_flat[i*m+j]
        if o<0: continue
        if abs(Mavg(A[i],A[j]) - x[1+od['nr2']+o])>1e-10:
            bad+=1
            if bad<10: print('M mismatch',i,j,A[i],A[j],Mavg(A[i],A[j]),x[1+od['nr2']+o],o)
print('M mismatches',bad,'of', (orb_of_flat>=0).sum())
