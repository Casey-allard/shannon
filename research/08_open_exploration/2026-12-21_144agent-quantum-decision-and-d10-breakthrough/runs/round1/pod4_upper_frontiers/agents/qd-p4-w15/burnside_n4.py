#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact number of Gamma-orbits of independent 4-subsets of C7^3 via Burnside.
Gamma = Z7^3 rtimes H0 (16464 elements). An independent 4-subset is fixed by
g iff it is a union of cycles of g of total length 4 and pairwise non-adjacent.
"""
import itertools, json
import numpy as np
m,d=7,3
V=np.array(list(itertools.product(range(m),repeat=d)),dtype=np.int16)
N=len(V)
code=lambda y: int(y[0])*49+int(y[1])*7+int(y[2])
adj=np.zeros((N,N),dtype=bool)
for s in itertools.product([0,1,6],repeat=d):
    if not any(s): continue
    y=((V+np.array(s,dtype=np.int16))%m)
    c=y[:,0]*49+y[:,1]*7+y[:,2]
    adj[np.arange(N),c]=True
H0=[]
for perm in itertools.permutations(range(d)):
    for signs in itertools.product([1,m-1],repeat=d):
        M=np.empty((d,d),dtype=np.int16)
        for i in range(d): M[i,perm[i]]=signs[i]
        H0.append(M)

TOTAL_INDEP_4 = 4060876*343//4   # anchored count * N / 4
print("total independent 4-subsets:",TOTAL_INDEP_4)
# sanity: 4060876*343 divisible by 4
assert 4060876*343 % 4 == 0

def count_fixed_indep4_from_cycles(cycles):
    """cycles: list of lists of vertex codes."""
    c1=[c[0] for c in cycles if len(c)==1]
    c2=[c for c in cycles if len(c)==2]
    c3=[c for c in cycles if len(c)==3]
    c4=[c for c in cycles if len(c)==4]
    tot=0
    def ok4(pts):
        for i in range(4):
            for j in range(i+1,4):
                if adj[pts[i],pts[j]]: return False
        return True
    # 4-cycle
    for c in c4:
        if ok4(c): tot+=1
    # 3-cycle + 1-cycle
    for c in c3:
        for a in c1:
            if ok4(list(c)+[a]): tot+=1
    # 2+2
    for i in range(len(c2)):
        for j in range(i+1,len(c2)):
            if ok4(c2[i]+c2[j]): tot+=1
    # 2+1+1
    for c in c2:
        for i in range(len(c1)):
            for j in range(i+1,len(c1)):
                if ok4(c+[c1[i],c1[j]]): tot+=1
    # 1+1+1+1
    for i in range(len(c1)):
        for j in range(i+1,len(c1)):
            for k in range(j+1,len(c1)):
                for l in range(k+1,len(c1)):
                    if ok4([c1[i],c1[j],c1[k],c1[l]]): tot+=1
    return tot

total=0
n_g=0
ident=0
for M in H0:
    # precompute action on codes
    for t in V:
        # permutation on codes
        y=((V@M.T+t)%m)
        p=y[:,0]*49+y[:,1]*7+y[:,2]
        n_g+=1
        # cycle decomposition
        seen=np.zeros(N,dtype=bool)
        # quick identity check
        if np.all(p==np.arange(N)):
            ident+=1
            continue
        cycles=[]
        # only need cycles of length <=4; if any length >4 still fine (just ignore for subset sums)
        bad=False
        for s in range(N):
            if seen[s]: continue
            cyc=[]
            x=s
            while not seen[x]:
                seen[x]=True; cyc.append(int(x)); x=int(p[x])
            if len(cyc)<=4: cycles.append(cyc)
        total+=count_fixed_indep4_from_cycles(cycles)
        if n_g%2000==0: print("processed",n_g,"sum",total,flush=True)
print("identity count",ident,"non-ID fixed sum",total)
allsum=total+ident*TOTAL_INDEP_4
print("Burnside total fixed:",allsum,"/16464 =",allsum/16464)
assert allsum % 16464==0
n4=allsum//16464
out={"n4_orbits_indep_4sets_Gamma":int(n4),"total_indep_4sets":int(TOTAL_INDEP_4),
     "burnside_sum":int(allsum),"group_order":16464}
print(json.dumps(out,indent=1))
json.dump(out,open("outputs/n4_burnside.json","w"),indent=1)
