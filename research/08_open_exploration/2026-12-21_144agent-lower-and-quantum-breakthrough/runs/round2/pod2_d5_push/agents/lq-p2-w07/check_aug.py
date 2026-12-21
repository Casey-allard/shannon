import sys, itertools, numpy as np, time
from pathlib import Path
HERE=Path(__file__).resolve().parent; ROOT=HERE.parents[4]
sys.path.insert(0,str(ROOT/'runs/round1/pod2_torus_highd/tools'))
import pod2_exact as pe
pts=pe.load_points_txt(str(ROOT/'seeds/d5_M367.txt'),5)
N=7**5
idx=np.array([sum(p[k]*7**k for k in range(5)) for p in pts],dtype=np.int64)
digits=np.empty((N,5),dtype=np.int8); x=np.arange(N)
for k in range(5): digits[:,k]=x%7; x//=7
offs=[o for o in np.ndindex(3,3,3,3,3) if o!=(1,1,1,1,1)]
adj=np.empty((N,242),dtype=np.int32); adj16=None
for t,o in enumerate(offs):
    d=np.array(o,dtype=np.int16)-1
    nd=(digits.astype(np.int16)+d)%7
    adj[:,t]=nd[:,0]+7*nd[:,1]+49*nd[:,2]+343*nd[:,3]+2401*nd[:,4]
def adj_pair(a,b):
    df=(digits[a].astype(np.int16)-digits[b])%7
    return bool(np.all((df<=1)|(df>=6)))
occ=np.zeros(N,dtype=bool); occ[idx]=True
conf=np.zeros(N,dtype=np.int16)
for u in idx: conf[adj[u]]+=1
un=~occ
# selected neighbor lists for unselected
def sel_neighbors(vs):
    out=[]
    for v in vs:
        ns=adj[v][occ[adj[v]]]
        out.append(tuple(int(x) for x in ns))
    return out
# r=1
C={}
for v in np.flatnonzero(un&(conf==1)):
    u=tuple(sel_neighbors([v])[0])[0]; C.setdefault(u,[]).append(int(v))
print('r=1 C sizes',sorted([len(v) for v in C.values()],reverse=True)[:10])
# r=2: map pair -> W
W2={}
# conf1
for v in np.flatnonzero(un&(conf==1)):
    u=sel_neighbors([v])[0][0]; W2.setdefault((u,),[]).append(int(v))
# Build W for claimed pairs later: consider all pairs of owners from conf1 and from conf2 neighbor pairs
pairs=set()
for u in C:
    for v in C:
        if u<v: pairs.add((u,v))
vs2=np.flatnonzero(un&(conf==2)); sn2=sel_neighbors(vs2)
D={}
for v,ne in zip(vs2.tolist(),sn2):
    a,b=ne
    if a>b: a,b=b,a
    D.setdefault((a,b),[]).append(v); pairs.add((a,b))
# also pairs u in C with arbitrary v? W=C_u∪C_v (size1+1=2) at most; plus D only if in D keys; if D key (u,v), covered. If C_u size>=2, adding any v with C_v gives >=3; pairs (u, owners) covered since both in C. Good.
print('pairs to check',len(pairs))
t0=time.time(); found=None; maxind=0
for (a,b) in pairs:
    W=set(C.get(a,[]))|set(C.get(b,[]))|set(D.get((a,b),[]))
    W=sorted(W)
    if len(W)<3: continue
    # check independent subset of size 3 in W (if any nonadjacent pair exists? need triple pairwise nonadjacent)
    k=len(W)
    for tri in itertools.combinations(W,3):
        if (not adj_pair(tri[0],tri[1])) and (not adj_pair(tri[0],tri[2])) and (not adj_pair(tri[1],tri[2])):
            found=((a,b),tri); break
    if found: break
print('r=2 check time',time.time()-t0,'found',found)
# Also r=3 quick? skip maybe check r=2 with any pair among selected including C nonempty and conf3
