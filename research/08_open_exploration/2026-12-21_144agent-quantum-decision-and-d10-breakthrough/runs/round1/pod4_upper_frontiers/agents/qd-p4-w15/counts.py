#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact combinatorial orbit counts for the k-point (Terwilliger) bounds on C7^3."""
import itertools, json, time
import numpy as np

m, d = 7, 3
V = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int16)
N = len(V)
Vcode = V[:,0]*49 + V[:,1]*7 + V[:,2]
# adjacency: diff in {0,1,6}^3 nonzero
adj = np.zeros((N,N), dtype=bool)
for s in itertools.product([0,1,6], repeat=d):
    if not any(s): continue
    idx = ((V + np.array(s)) % m)
    code = idx[:,0]*49 + idx[:,1]*7 + idx[:,2]
    adj[np.arange(N), code] = True
assert adj.sum() == 2*4459 and adj[0].sum()==26

# H0 = signed coordinate permutations (48), action on encoded vertices
H0_digit = []
for perm in itertools.permutations(range(d)):
    for signs in itertools.product([1,m-1], repeat=d):
        trans = np.empty(N, dtype=np.int16)
        for i in range(N):
            x = V[i]
            y = [(signs[j]*int(x[perm[j]])) % m for j in range(d)]
            trans[i] = y[0]*49+y[1]*7+y[2]
        H0_digit.append(trans)
print("|H0|", len(H0_digit))

# non-neighbours of 0 excluding 0
A = [int(x) for x in np.where(~adj[0])[0] if x != 0]
nA = len(A)
assert nA == 316
masks=[]
for v in A:
    mask=0
    row=adj[v]
    for j,w in enumerate(A):
        if not row[w]: mask |= (1<<j)
    masks.append(mask)

# independent triples {a,b,c} in A (unordered) -> anchored independent 4-sets {0,a,b,c}
trip=[]; a_list=[]; b_list=[]; c_list=[]
for i in range(nA):
    mi=masks[i]
    mm = mi >> (i+1)
    while mm:
        lsb = mm & -mm
        j = i+1+(lsb.bit_length()-1)
        mm ^= lsb
        common = (mi & masks[j]) >> (j+1)
        while common:
            l = common & -common
            k = j+1+(l.bit_length()-1)
            common ^= l
            a_list.append(A[i]); b_list.append(A[j]); c_list.append(A[k])
T = np.stack([np.array(a_list,dtype=np.int16),np.array(b_list,dtype=np.int16),
              np.array(c_list,dtype=np.int16)],axis=1)
nT = len(T)
print("anchored independent 4-sets:", nT)
del a_list,b_list,c_list,masks

def canon_set(T, origins=False):
    """T: (n,3) anchored points a,b,c (anchor 0 implicit).
    Return min over H0 of sorted multiset codes; if origins, also shift anchors."""
    n=len(T)
    best=np.full(n, 10**9, dtype=np.int64)
    opts=[T]
    if origins:
        a,b,c = T[:,0].astype(np.int32),T[:,1].astype(np.int32),T[:,2].astype(np.int32)
        opts += [np.stack([(b-a)%m,(c-a)%m,(-a)%m],axis=1).astype(np.int16),
                 np.stack([(a-b)%m,(c-b)%m,(-b)%m],axis=1).astype(np.int16),
                 np.stack([(a-c)%m,(b-c)%m,(-c)%m],axis=1).astype(np.int16)]
    for O in opts:
        codes = np.stack([O[:,0].astype(np.int64)*49 + O[:,1].astype(np.int64)*7 + O[:,2].astype(np.int64),
                          O[:,0].astype(np.int64)*49 + O[:,1].astype(np.int64)*7 + O[:,2].astype(np.int64),
                          O[:,0].astype(np.int64)*49 + O[:,1].astype(np.int64)*7 + O[:,2].astype(np.int64)],axis=1)
        # transform each of the 3 vectors by h, then sort the 3 codes within each row
        for h in H0_digit:
            B = np.stack([h[T0] if False else h[O[:,j]].astype(np.int64) for j in range(3)],axis=1)
            Bs = np.sort(B,axis=1)
            key = Bs[:,0]*343*343 + Bs[:,1]*343 + Bs[:,2]
            np.minimum(best,key,out=best)
    return best

t0=time.time()
key3 = canon_set(T, origins=False)
u3 = np.unique(key3)
print("anchored 3-set H0-orbits (=n3 triple orbits:", len(u3), "time", round(time.time()-t0,1))
t0=time.time()
keyG = canon_set(T, origins=True)
uG = np.unique(keyG)
print("full Gamma orbits of independent 4-subsets:", len(uG), "time", round(time.time()-t0,1))
out={"m":m,"d":d,"N":N,"edges":int(adj.sum()//2),"n_pair_classes":20,
     "n_adjacent_pair_classes_nonzero":3,"n_free_pair_classes_nonzero":16,
     "n_nonadjacent_vertices":316,"n_anchored_indep_4sets":int(nT),
     "n3_anchored_triple_H0_orbits":int(len(u3)),
     "n4_full_Gamma_orbits_indep_4sets":int(len(uG)),
     "n4_anchored_H0_orbits":int(len(np.unique(key3)))}  # placeholder replaced below
# anchored 4-set H0 orbits: canon under H0 only of the 3 other points already = key3
out["n4_anchored_H0_orbits"]=int(len(u3))
print(json.dumps(out,indent=1))
json.dump(out,open("outputs/counts.json","w"),indent=1)
