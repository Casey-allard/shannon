import numpy as np, time
from probe_hom import cycle, comp, path, petersen
from probe_prod import strong, find_hom
G={'K2':np.array([[False,True],[True,False]]),'P6':path(6),'C5':cycle(5),'C7':cycle(7),'C9':cycle(9),'Pet':petersen()}
targets={'C9bar':comp(cycle(9)),'Petbar':comp(petersen())}
pairs=[('K2','C5'),('K2','C7'),('K2','Pet'),('K2','C9'),('P6','C5'),('P6','C7'),('P6','Pet'),('P6','C9'),
       ('C5','C7'),('C5','C9'),('C7','C9'),('C9','C9'),('C9','Pet'),('Pet','Pet'),
       ('K2','K2'),('K2','P6'),('P6','P6')]
for a,b in pairs:
    S=strong(G[a],G[b])
    for tn,T in targets.items():
        # skip C9bar if chi_f source >4.5 using known table
        skip=False
        cf={
         ('K2','C5'):5.0,('K2','C7'):14/3,('K2','Pet'):5.0,('K2','C9'):4.5,
         ('P6','C5'):5.0,('P6','C7'):14/3,('P6','Pet'):5.0,('P6','C9'):4.5,
         ('C5','C7'):5.0,('C5','C9'):5.0,('C7','C9'):63/13,('K2','K2'):4.0,('K2','P6'):4.0,('P6','P6'):4.0,
        }.get((a,b))
        if tn=='C9bar' and cf is not None and cf>4.5000001: skip=True
        if tn=='Petbar' and cf is not None and cf>5.0000001: skip=True
        if skip:
            print(f'{a}x{b:4s} n={S.shape[0]:3d} -> {tn}: SKIP(chi_f={cf:.3f})',flush=True); continue
        if S.shape[0]>65 and tn=='C9bar' and cf and cf>4.5: continue
        ok,t,nodes=find_hom(S,T,seconds=8)
        print(f'{a}x{b:4s} n={S.shape[0]:3d} -> {tn}: {ok} ({t:.2f}s,{nodes})',flush=True)
