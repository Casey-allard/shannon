"""Enumerate all collections of pairwise-disjoint nonempty independent sets in C7 (block systems at m=1)
and compute weighted theta theta_w(G_A); verify theta_w=theta only for the 7-singleton system."""
import sys, itertools, json, time
sys.path.insert(0,'scripts')
from weighted_theta import weighted_theta_basis
theta=3.3176672073940954
def rel(a,b): return (a-b)%7 in (0,1,6)
def indep(S): return all(not rel(S[i],S[j]) for i in range(len(S)) for j in range(i+1,len(S)))
inds=[tuple(S) for r in range(1,4) for S in itertools.combinations(range(7),r) if indep(S)]
# canonicalize family: sort subsets by (size, tuple)
fam=set()
def rec(i, used, cur):
    if i==len(inds):
        if cur: fam.add(tuple(sorted(cur, key=lambda S:(len(S),S))))
        return
    S=inds[i]
    if set(S)&used: rec(i+1,used,cur); return
    rec(i+1,used,cur)
    rec(i+1,used|set(S),cur+[S])
rec(0,set(),[])
print("num families",len(fam))
# group by canonical conflict graph on versions sorted by weights then adjacency bits (a cheap type)
def graph_of(A):
    s=len(A); sep=[[False]*s for _ in range(s)]
    for i in range(s):
        for j in range(i+1,s):
            sep[i][j]=sep[j][i]=not any(rel(x,y) for x in A[i] for y in A[j])
    edges=[(i,j) for i in range(s) for j in range(i+1,s) if not sep[i][j]]
    w=[len(x) for x in A]
    return edges,w
types={}
t0=time.time(); vals=[]
for A in fam:
    edges,w=graph_of(A)
    key=(tuple(sorted(w)), len(edges))
    # more precise type: canonical adjacency up to perm? just compute theta per family (small)
    r=weighted_theta_basis(len(A),edges,w)
    vals.append((r['value'],A,r['status']))
vals.sort(key=lambda z:z[0], reverse=True)
print("max theta_w",vals[0][0],"theta",theta,"n_at_max",sum(1 for v in vals if v[0]>theta-1e-6))
print("top 12:")
for v,A,st in vals[:12]:
    print(round(v,9),"weights",[len(x) for x in A],"status",st,"A",A)
# save top/bottom summary + exact family list with theta values
out={"theta":theta,"num_families":len(fam),"max":vals[0][0],
     "n_within_1e-6_of_theta":sum(1 for z in vals if z[0]>theta-1e-6),
     "top":[{"theta_w":v,"A":[list(x) for x in A],"status":st} for v,A,st in vals[:20]],
     "singleton_family_is_unique_max": len([z for z in vals if z[0]>theta-1e-6])==1 and len(vals[0][1])==7,
     "second_best":None if len(vals)<2 else vals[1][0]}
with open('outputs/m1_all_families.json','w') as f: json.dump(out,f,indent=1)
print("second best",out['second_best'],"time",round(time.time()-t0,1))
