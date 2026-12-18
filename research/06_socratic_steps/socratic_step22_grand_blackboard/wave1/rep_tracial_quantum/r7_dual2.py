
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4; N=7**4
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_y.npy')
yz=y[:ne]; yl=y[ne:ne+nr2]; ys=y[ne+nr2:]
def scs_order_perm(m):
    ours=[]; 
    for j in range(m):
        for i in range(j+1): ours.append((i,j))
    sc=[]
    for i in range(m):
        for j in range(i,m): sc.append((i,j))
    pos={p:k for k,p in enumerate(ours)}
    return np.array([pos[p] for p in sc])
E=np.zeros((ne,nt))
for k,(a,b) in enumerate(od['eqs']): E[k,a]+=1; E[k,b]-=1
conn=np.zeros(nt); conn[0]=-float(N)
g=E.T@yz
for i in range(nr2): g[1+i]-=yl[i]
off=0
for bl in blocks:
    m=bl['m']; ms=m*(m+1)//2
    yb=ys[off:off+ms]; off+=ms
    yo=np.empty(ms); yo[scs_order_perm(m)]=yb
    g += -bl['B'].T@yo
r=conn+g
print('||r||2',np.linalg.norm(r),'||r||1',np.abs(r).sum(),'r0',r[0],'max',np.abs(r).max())
print('r first',np.round(r[:5],3),'r last',np.round(r[-5:],3))
# bound: for feasible x: -c^T x = val <= b^T y - r^T x.  b^T y=121.234297
bb=0.0; off=0
for bl in blocks:
    m=bl['m']; ms=m*(m+1)//2; yb=ys[off:off+ms]; off+=ms
    yo=np.empty(ms); yo[scs_order_perm(m)]=yb
    bb+=float(yo@bl['bconst'])
print('b^T y',bb)
# crude bound |r^T x| <= ||r||_1 * max|x|.  What are valid bounds? x0<=1, rho2<=1, |M|<=1?
# sharper: use actual current feasible point to see r^T x
xf=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_penalty_x.npy')
print('r^T xf',r@xf)
# Also compute r^T x for the SCS x itself
xs=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_x.npy')
print('r^T xs',r@xs)
