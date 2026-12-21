import sys, numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,'.')
import find_degen3 as fd
rng=np.random.default_rng(7)
found=0; tested=0
for trial in range(20000):
    A=[int(x) for x in rng.integers(0,7,4)]; B=[int(x) for x in rng.integers(0,7,4)]; C=[int(x) for x in rng.integers(0,7,4)]
    tested+=1
    sol=fd.solve(A,B,C,'K3')
    if sol is not None:
        found+=1; print('K3 FOUND',A,B,C,sol); 
        if found>=2: break
print('tested',tested,'found',found)
