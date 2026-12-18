import itertools, math, numpy as np
from collections import Counter
q=7
zeta=np.exp(2j*np.pi/7)
def comps(M,p=7):
    def rec(rem,k,pref):
        if k==1:
            yield tuple(pref+[rem]); return
        for a in range(rem+1): yield from rec(rem-a,k-1,pref+[a])
    yield from rec(M,p,[])
for M in (10,11):
    triples=Counter()
    for nn in comps(M):
        z=sum(nn[a]*zeta**a for a in range(7))
        vals=tuple(round(abs(sum(nn[a]*zeta**((k*a)%7) for a in range(7)))**2,8) for k in (1,2,4))
        triples[vals]+=1
    print("M=",M,"#comps",sum(triples.values()),"#distinct triples",len(triples))
    vals=np.array(list(triples))
    print("  ranges x",vals[:,0].min(),vals[:,0].max()," sum T range",vals.sum(1).min(),vals.sum(1).max())
    # check symmetric-function integrality
    e1=vals.sum(1); e2=vals[:,0]*vals[:,1]+vals[:,1]*vals[:,2]+vals[:,2]*vals[:,0]; e3=vals.prod(1)
    print("  e1 nonint",np.sum(abs(e1-np.round(e1))>1e-5),"e2 nonint",np.sum(abs(e2-np.round(e2))>1e-4),"e3 nonint",np.sum(abs(e3-np.round(e3))>1e-4))
    print("  e2 range",e2.min(),e2.max()," e3 range",e3.min(),e3.max())
    # count distinct (e1,e2,e3)
    E=Counter((int(round(a)),int(round(b)),int(round(c))) for a,b,c in zip(e1,e2,e3))
    print("  #distinct (e1,e2,e3)",len(E))
