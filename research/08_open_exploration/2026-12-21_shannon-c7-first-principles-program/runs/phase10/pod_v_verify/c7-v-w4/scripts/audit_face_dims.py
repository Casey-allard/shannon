#!/usr/bin/env python3
"""Independent check of u1 face P_n={p in Delta: Fourier zeros on B^n minus zero}, B={0,1,2,5,6}.
Rank of the real cos/sin character constraints and kernel dims for n=2,3."""
import itertools, json, numpy as np
P=7; B=[0,1,2,5,6]
out={}
for n in (2,3):
    states=list(itertools.product(range(P),repeat=n))
    freqs=[f for f in itertools.product(B,repeat=n) if any(f)]
    # complex Fourier matrix rows: exp(2pi i <f,x>/7) for f in freqs; real rank via complex matrix
    F=np.array([[np.exp(2j*np.pi*sum(f[i]*x[i] for i in range(n))/P) for x in states] for f in freqs])
    # real constraint rank = rank of [Re;Im]
    M=np.vstack([F.real,F.imag])
    r=np.linalg.matrix_rank(M,tol=1e-8)
    sv=np.linalg.svd(F,compute_uv=False)
    # split real cos/sin rows count: f nonzero; pair f and -f; rank real should len(freqs) (each complex eq gives 2 reals but conjugate redundant)
    out[str(n)]={"states":len(states),"freqs_nonzero":len(freqs),"expected_rank_5n_minus1":len(freqs),
                 "real_rank_cos_sin":int(r),"complex_rank":int(np.linalg.matrix_rank(F,tol=1e-8)),
                 "linear_kernel_dim":len(states)-int(r),"expected_7n_minus_5n_plus1":len(states)-5**n+1,
                 "affine_dim":len(states)-int(r)-1,"expected_7n_minus_5n":len(states)-5**n}
print(json.dumps(out,indent=2))
