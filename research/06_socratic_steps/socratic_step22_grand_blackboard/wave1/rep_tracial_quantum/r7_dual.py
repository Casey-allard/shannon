
import numpy as np, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4; N=7**4
od=S.orbit_data(n); blocks=S.build_blocks(n,od,verbose=False)
nt=od['nvar']; nr2=od['nr2']; ne=len(od['eqs'])
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r5_scs_tight_y.npy')
print('y shape',y.shape)
yz=y[:ne]; yl=y[ne:ne+nr2]; ys=y[ne+nr2:]
print('y_l min',yl.min())
# build A^T y: E^T yz + Nn^T yl + Bscs^T ys.  Need Bscs = blocks B with SCS row order (perm).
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
for i in range(nr2): g[1+i]+=(-1.0)*yl[i]
# block part: ys in scs row order; for block, rows r=ys[off:off+ms] correspond ls=perm (scs index -> our index)
off=0
for bl in blocks:
    m=bl['m']; ms=m*(m+1)//2
    yb=ys[off:off+ms]; off+=ms
    # yb is indexed in scs order; convert to our order: y_ours[perm]=yb
    y_ours=np.empty(ms); y_ours[scs_order_perm(m)]=yb
    g += bl['B'].T@y_ours
print('off',off,'len ys',len(ys))
r=conn+g
print('||r||_2',np.linalg.norm(r),'||r||_1',np.abs(r).sum(),'r0',r[0], 'max|r|',np.abs(r).max())
print('dual obj -b^T y =', -np.sum(np.concatenate([np.zeros(ne),np.zeros(nr2),np.array([bl['bconst'] for bl in blocks]).ravel() if False else np.zeros(0)])) if False else 'compute below')
bconst_all=np.concatenate([bl['bconst'] for bl in blocks])
# note b in SCS setup: bconst_scs = bconst[perm]; so b_s = yb order aligned: sum over scs rows of y_s = y_ours dot bconst
bb=0.0; off=0
for bl in blocks:
    m=bl['m']; ms=m*(m+1)//2
    yb=ys[off:off+ms]; off+=ms
    y_ours=np.empty(ms); y_ours[scs_order_perm(m)]=yb
    bb+=float(y_ours@bl['bconst'])
print('b^T y',bb,'-> -b^Ty',-bb)
# dual blocks eigmin (in scs order, build matrix with scs pairs)
def scs_pairs(m):
    return [(i,j) for i in range(m) for j in range(i,m)]
off=0; mins=[]
for bl in blocks:
    m=bl['m']; ms=m*(m+1)//2; yb=ys[off:off+ms]; off+=ms
    Bm=np.zeros((m,m))
    for kk,(i,j) in enumerate(scs_pairs(m)):
        if i==j: Bm[i,i]=yb[kk]
        else: Bm[i,j]=Bm[j,i]=yb[kk]/np.sqrt(2)
    mins.append(np.linalg.eigvalsh(Bm).min())
mins=np.array(mins); print('dual block eigmin',mins.min(),'num neg',(mins<0).sum())
