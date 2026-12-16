import numpy as np, itertools, json
from collections import Counter

verts=[(a,b) for a in range(7) for b in range(7)]
idx={v:i for i,v in enumerate(verts)}
def d7(a,b):
    x=(a-b)%7; return min(x,7-x)
def typ(xi,xj):
    # type of difference between vertex indices xi,xj: tuple counts distances 0..3
    a=verts[xi]; b=verts[xj]; c=[0,0,0,0]
    c[d7(a[0],b[0])]+=1; c[d7(a[1],b[1])]+=1
    return tuple(c)
types=sorted(set(typ(i,j) for i in range(49) for j in range(49)))
print('num types', len(types))
for t in types: print(' ',t, 'mult', sum(1 for i in range(49) for j in range(49) if typ(i,j)==t))
tid={t:i for i,t in enumerate(types)}

sets=[]
for line in open('980_optima.txt'):
    vs=[int(x) for x in line.split()]; sets.append(vs)
print('sets',len(sets))

# type profile of a single code: ordered pairs within S
def tprof(S):
    v=np.zeros(len(types))
    for x in S:
        for y in S: v[tid[typ(x,y)]]+=1
    return v
TP=np.array([tprof(S) for S in sets])
print('type profile sample (code0):', TP[0].astype(int))
print('distinct type profiles across 980:', len(set(map(tuple,TP.astype(int)))))
u,inv=np.unique(TP.astype(int),axis=0,return_inverse=True)
print('num distinct profiles',len(u), 'counts', np.bincount(inv))

# full type-overlap histogram between pairs of codes (ordered, 100 pairs)
# too slow to do all 479710 *100? 48M ops fine in python? use precomputed type matrix
Tmat=np.zeros((49,49),dtype=int)
for i in range(49):
    for j in range(49): Tmat[i,j]=tid[typ(i,j)]
def cross(S1,S2):
    v=np.zeros(len(types),dtype=int)
    for x in S1:
        for y in S2: v[Tmat[x,y]]+=1
    return v
# vectorized: use indicator vectors and 49x49 one-hot
import numpy as np
OH=np.eye(49)[:,None,:]*0  # not used
# compute type-overlap histogram for all unordered pairs via count matrices
n=len(sets)
# For each code build indicator; count pairs via outer product over vertices and Tmat
v1=np.zeros((n,len(types)))  # cross histogram with first code as reference? do sampled
# do all pairs: 980^2/2 = 480k; each cross via precomputed one-hot contraction: h_a = sum_{xy} S_a[x] S_b[y] Tmat[x,y]=type
# one-hot: for each type t, C_t[x,y]=1[Tmat[x,y]=t]. Then h_t(a,b)=S_a^T C_t S_b.
Cs=[]
for t in range(len(types)): Cs.append((Tmat==t).astype(float))
Smat=np.zeros((n,49));
for i,S in enumerate(sets): Smat[i,S]=1
# h_all[i,j,t] for all pairs memory 980*980*10*8=77MB ok
h_all=np.einsum('ia,ab,ijb->ijt', Smat, np.stack(Cs), Smat) if False else None
# simpler: for each t: H_t = Smat @ C_t @ Smat.T
H=[Smat@Cs[t]@Smat.T for t in range(len(types))]
Hall=np.stack(H,axis=-1)   # (n,n,T)
print('Hall shape',Hall.shape)
# check: for S=S' it equals TP
print('diag check', np.allclose(Hall[np.arange(n),np.arange(n)], TP))

# 10x10 second moment kernel over types from all unordered pairs of distinct optima
mask=(np.triu(np.ones((n,n),dtype=bool),1))
Hpair=Hall[mask]  # (n(n-1)/2, T)
print('Hpair shape',Hpair.shape)
K2=Hpair.T@Hpair/Hpair.shape[0]
ev=np.linalg.eigvalsh(K2)
print('K2 = E[h h^T] eigenvalues:', np.array2string(ev, precision=4))
mu=Hpair.mean(0)
Kc=K2-np.outer(mu,mu)
print('centered type-overlap covariance eigenvalues:', np.array2string(np.linalg.eigvalsh(Kc), precision=4))
print('mean type histogram over pairs', mu.astype(int) if np.allclose(mu,np.round(mu)) else mu)

# Orbits: 20 translation orbits; orbit-averaged overlap matrix (20x20)
perm=[]
for da in range(7):
    for db in range(7): perm.append([idx[((a+da)%7,(b+db)%7)] for a,b in verts])
Sset=set(tuple(S) for S in sets)
seen=set(); orbits=[]
for i,S in enumerate(sets):
    key=tuple(S)
    if key in seen: continue
    orb=set()
    for mp in perm: orb.add(tuple(sorted(mp[v] for v in S)))
    orbits.append(orb); seen|=orb
print('orbits',len(orbits))
oid={}
for oi,o in enumerate(orbits):
    for S in o: oid[S]=oi
# overlap matrix O[i,j]= average |S cap S'| over S in orbit i, S' in orbit j
O=np.zeros((20,20))
for i in range(20):
    oi_list=sorted(orbits[i])
    for j in range(20):
        oj_list=sorted(orbits[j]); s=0; c=0
        for S in oi_list:
            for Sp in oj_list: s+=len(set(S)&set(Sp)); c+=1
        O[i,j]=s/c
print('orbit overlap matrix min',O.min(),'max',O.max())
evO=np.linalg.eigvalsh(O); print('eig O', np.array2string(evO,precision=3))
# check PSD and centered
Oc=O-O.mean(0)[None,:]-O.mean(1)[:,None]+O.mean()
print('eig centered O', np.array2string(np.linalg.eigvalsh(Oc),precision=3))

# ultrametricity of orbit overlap: fraction of triples violating q_ij >= min(q_ik,q_jk)
q=O.copy(); triples=0; viol=0
for i in range(20):
 for j in range(i+1,20):
  for k in range(j+1,20):
   triples+=1
   vals=[q[i,j],q[i,k],q[j,k]]
   if min(vals)==q[i,j] and q[j,k]<q[i,j]: viol+=1
   elif min(vals)==q[i,k] and q[j,k]<q[i,k]: viol+=1
   elif min(vals)==q[j,k] and q[i,k]<q[j,k]: viol+=1
print('ultrametric violations (orbit avg)',viol,'/',triples)

# single-code within-orbit variability of overlap
print('O diag mean',np.mean(np.diag(O)), 'offdiag mean', (O.sum()-np.trace(O))/20/19)
np.save('Hall.npy', Hall)
