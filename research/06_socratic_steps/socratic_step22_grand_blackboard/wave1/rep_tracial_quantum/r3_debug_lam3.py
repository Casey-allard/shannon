
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); isoX,_=S.load_iso(n,'X0')
d,mm,E=isoX[3]
print('lam3',d,mm,E.shape)
print('EtE-I',np.linalg.norm(E.T@E-np.eye(mm)))
# rebuild E from scratch to check
# check whether E is in the lambda=3 isotypic: we need chars; skip: use saved.
# Compare direct formula for E^T (rho1 coeff matrix) E etc with our block columns.
# load blocks and x? We need x. Instead recompute L parts from od directly for a random x? 
# We'll evaluate both "direct-term" and "formula" on unit basis vectors:
blocks=S.build_blocks(n,od,verbose=False)
bl=[b for b in blocks if b['kind']=='L' and b['lam']==3][0]
# build direct E^T (K) E for a few coefficient matrices via od:
# Take x = unit e_rho1: our block column B[:,0] should equal svec(E^T K_rho1 E).
# Build K_rho1 brute: from formulas in build: K = -a0a0^T + a0 s^T + s a0^T + F^T F
a0=E[0]; Fv=E[1:]; s=Fv.sum(axis=0)
Crho1=-np.outer(a0,a0)+np.outer(a0,s)+np.outer(s,a0)+Fv.T@Fv
print('rho1 col diff',np.linalg.norm(bl['B'][:,0]-S.svec_of(Crho1,S.svec_pairs(mm))))
# Build L directly on a random x? Instead check per-part: 
# Let's brute build again: construct L_full matrix (50x50) via od? use formulas enumerated from x
# use x from a random vector and compare: use x with random entries
rng=np.random.default_rng(0); x=rng.normal(size=od['nvar'])
# brute L from x using the definitions:
N=49; V=od['V']; zero=(0,)*n; idx={v:i for i,v in enumerate(V)}
def adj(dd): return dd!=zero and all(c in (0,1,6) for c in dd)
Lb=np.zeros((50,50)); Lb[0,0]=1-x[0]
for i,v in enumerate(V):
    # rho2(v)
    def r2v(v): 
        if v==zero: return x[0]
        if adj(v): return 0.0
        cd=tuple(sorted(abs(c) for c in v)); # find orbit var
        # use od ds_of_var map via dvars (order V enumeration index)
        return x[od['dvars'][idx[v]]]
    Lb[0,1+i]=x[0]-r2v(v); Lb[1+i,0]=Lb[0,1+i]
for i,v in enumerate(V):
    for j,w in enumerate(V):
        dd=tuple((v[k]-w[k])%7 for k in range(n))
        Lb[1+i,1+j]=r2v(dd)
# subtract M part
for v in range(od['ntri']):
    ii=int(od['rx'][v]); jj=int(od['ry'][v])
    xs=x[1+od['nr2']+v]
    # M(x,y) at A indices ii,jj -> V index via A list
# build Mfull 49x49 from x
Am=od['A']; apos=od['apos']
Mfull=np.zeros((49,49))
for v in range(od['ntri']):
    ii=int(od['rx'][v]); jj=int(od['ry'][v])
    xa=Am[ii]; ya=Am[jj]; ia=idx[xa]; ja=idx[ya]
    Mfull[ia,ja]+=x[1+od['nr2']+v]
    if ia!=ja: Mfull[ja,ia]+=x[1+od['nr2']+v]
Lb[1:,1:]-=Mfull
direct=E.T@Lb@E
val=bl['bconst']+bl['B']@x
Bm=np.zeros((mm,mm))
for kk,(i,j) in enumerate(S.svec_pairs(mm)):
    if i==j: Bm[i,i]=val[kk]
    else: Bm[i,j]=Bm[j,i]=val[kk]/np.sqrt(2)
print('random x difference',np.linalg.norm(Bm-direct), 'direct eig min',np.linalg.eigvalsh(direct).min())
