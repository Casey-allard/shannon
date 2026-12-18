
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); V=od['V']; idx={v:i for i,v in enumerate(V)}; zero=(0,)*n; A=od['A']; apos={v:i for i,v in enumerate(A)}
code=set(int(t) for t in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt').readline().split())
pts=set((i//7,i%7) for i in code)
def inS(t): return t in pts
def Mval(x,y):
    return sum(1 for t in pts if tuple((t[i]+x[i])%7 for i in range(n)) in pts and tuple((t[i]+y[i])%7 for i in range(n)) in pts)/49.0
def r2val(d): return sum(1 for t in pts if tuple((t[i]+d[i])%7 for i in range(n)) in pts)/49.0
rho1=len(pts)/49.0
# build M (41x41) and L (50x50) at the original point
M=np.zeros((len(A),len(A)))
for i,x in enumerate(A):
    for j,y in enumerate(A): M[i,j]=Mval(x,y)
print('M eigmin',np.linalg.eigvalsh(M).min())
L=np.zeros((50,50)); L[0,0]=1-rho1
for i,v in enumerate(V): L[0,1+i]=rho1-r2val(v); L[1+i,0]=L[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V): L[1+i,1+j]=r2val(tuple((v[k]-w[k])%7 for k in range(n)))
for i,x in enumerate(A):
    for j,y in enumerate(A):
        L[1+idx[x],1+idx[y]]-=M[i,j]
print('L eigmin direct classical',np.linalg.eigvalsh(L).min())
# compare with sym point construction: x from orbit vars using sym avg; rebuild L via that x and same formula; see eigmin.
