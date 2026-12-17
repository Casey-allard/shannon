import numpy as np
for M in (10,11,34,35,36,37):
    T=np.loadtxt(f"/tmp/triples_{M}.txt",dtype=np.int64)
    eq=(T[:,0:3]==T[:,3:6]).all(1)&(T[:,3:6]==T[:,6:9]).all(1)
    print(M,"equal-conjugate triples:",int(eq.sum()))
    if eq.sum(): print("  e.g.",T[eq][:3])