import json, itertools, os
with open("fibers.json") as f: d=json.load(f)
fib=[set(map(tuple,d["tB5"])), set(map(tuple,d["tPH5"])), set(map(tuple,d["tXV5"]))|set(map(tuple,d["tX05"])), set(map(tuple,d["tXH5"])), set(map(tuple,d["tPV5"]))]

def cyc(a,b):
    z=(a-b)%7; return z if z<=3 else 7-z
compat=[[False]*5 for _ in range(5)]
def cross(A,B): return sum(1 for a in A for b in B if all(cyc(x,y)<=1 for x,y in zip(a,b)))
for i in range(5):
    for j in range(5):
        if i!=j: compat[i][j]=cross(fib[i],fib[j])==0
print("compat",compat)
ALL5=set(itertools.product(range(7),repeat=5))
# neighborhood function
def neigh(U):
    N=set()
    for u in U:
        for d in itertools.product((-1,0,1),repeat=5):
            N.add(tuple((u[k]+d[k])%7 for k in range(5)))
    return N
for c in range(5):
    U=set(fib[c])
    for c2 in range(5):
        if c2!=c and compat[c][c2]: U|=fib[c2]
    N=neigh(U)
    cand=ALL5-N
    print("color",c,"|fib|",len(fib[c]),"|U|",len(U),"|N(U)|",len(N),"candidate new tails:",len(cand), sorted(cand)[:10])
