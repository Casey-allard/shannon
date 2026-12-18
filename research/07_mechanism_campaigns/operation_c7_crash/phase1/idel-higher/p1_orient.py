import itertools, numpy as np
V=[(2,0,0),(0,1,0),(0,0,1),(-1,-1,-1),(-1,-1,-1),(0,0,1),(0,1,0)]
def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1: yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])
def ev(nn):
    out=[0,0,0]
    for m in range(7):
        w=sum(nn[a]*nn[(a+m)%7] for a in range(7))
        for k in range(3): out[k]+=w*V[m][k]
    return tuple(out)
M=11
S_old=set(); S_new=set()
for nn in comps(M):
    S_old.add((ev(nn), ev(tuple(nn[(2*a)%7] for a in range(7))), ev(tuple(nn[(4*a)%7] for a in range(7)))))
    S_new.add((ev(nn), ev(tuple(nn[(4*a)%7] for a in range(7))), ev(tuple(nn[(2*a)%7] for a in range(7)))))
print(len(S_old),len(S_new), S_old==S_new)
# closure under cyclic rotation and transposition
for S,name in [(S_old,"old"),(S_new,"new")]:
    cyc=all((t[1],t[2],t[0]) in S for t in S); tr=all((t[0],t[2],t[1]) in S for t in S)
    print(name,"cyclic closed",cyc,"transposition closed",tr)
