import itertools, numpy as np
Q=7
allt=list(itertools.product(range(Q),repeat=3))
absv=lambda t: tuple(sorted(min(x,Q-x) for x in t))
from collections import defaultdict
members=defaultdict(list)
for t in allt: members[absv(t)].append(t)

f34={(0,0,0):34,(0,0,1):0,(0,0,2):12,(0,0,3):1,(0,1,1):0,(0,1,2):4,(0,1,3):3,(0,2,2):6,(0,2,3):2,(0,3,3):5,(1,1,1):0,(1,1,2):3,(1,1,3):3,(1,2,2):4,(1,2,3):4,(1,3,3):2,(2,2,2):4,(2,2,3):2,(2,3,3):5,(3,3,3):2}
f35={(0,0,0):35,(0,0,1):0,(0,0,2):11,(0,0,3):6,(0,1,1):0,(0,1,2):6,(0,1,3):1,(0,2,2):6,(0,2,3):3,(0,3,3):2,(1,1,1):0,(1,1,2):2,(1,1,3):3,(1,2,2):4,(1,2,3):5,(1,3,3):4,(2,2,2):6,(2,2,3):1,(2,3,3):4,(3,3,3):4}
zeta=np.exp(2j*np.pi/Q)
for name,f in [("f34",f34),("f35",f35)]:
    C=f[(0,0,0)]
    N={d:f[absv(d)] for d in allt}
    assert all(N[d]==N[tuple((-x)%Q for x in d)] for d in allt)
    print(name,"C",C,"sum",sum(N.values()),"C^2",C*C,"max",max(N.values()))
    print("  N on B\0:",[N[d] for d in allt if d!=(0,0,0) and all(x in (0,1,Q-1) for x in d)])
    nh=[sum(N[d]*zeta**(sum(xi[k]*d[k] for k in range(3))%Q) for d in allt) for xi in allt]
    nh=np.array(nh)
    print("  min Nhat",nh.real.min(),"imagmax",abs(nh.imag).max(),"max",nh.real.max())
    # Q of counts? N(d) integers yes
