import sys, json, numpy as np
from pathlib import Path
R=Path(__file__).resolve().parents[5]
P95W1OUT=R/'phase95'/'pod_e_entropy'/'members'/'c7-e-w1'/'outputs'
for n in (12,21):
    A=np.load(P95W1OUT/f'spectrum_n{n}_Rphi.npy')
    R0=float(A[0]); print('n',n,'size',A.size,'R0',R0,'min',float(A.min()),'max',float(A.max()))
    below=np.flatnonzero(A<R0-1e-15)
    above=A[A>R0+1e-15]
    print(' below count',len(below),'min delta', R0-float(A.min()) if len(below) else 0,'min above loss',float(above.min())-R0)
    if len(below):
        order=below[np.argsort(A[below])]
        for code in order[:15]:
            print('   code',int(code),'R',repr(float(A[code])),'delta',repr(R0-float(A[code])))
    # histogram of deltas
    vals=np.sort(A[:])[:20]
    print(' smallest vals', [repr(float(x)) for x in vals[:8]])
