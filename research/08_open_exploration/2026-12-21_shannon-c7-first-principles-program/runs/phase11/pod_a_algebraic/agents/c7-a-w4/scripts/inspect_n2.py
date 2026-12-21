#!/usr/bin/env python3
"""Inspect stored n=2 minimizers: support, Fourier spectrum, symmetries."""
import json, math, sys
from pathlib import Path
import numpy as np

CAMPAIGN = None
HERE = Path(__file__).resolve().parent
for q in HERE.parents:
    if (q / 'runs').is_dir() and (q / 'runs/phase9').is_dir():
        CAMPAIGN = q; break
DATA = json.load(open(CAMPAIGN / 'runs/phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json'))
omega = np.exp(2j * np.pi / 7)

def fourier_matrix(n=2):
    # F[k,l] = omega^(k*l) for flat indices k=(a,b), l=(x,y); W^{tensor2} eigenvalues
    idx = [(a,b) for a in range(7) for b in range(7)]
    F = np.zeros((49,49), dtype=complex)
    for k,(a,b) in enumerate(idx):
        for l,(x,y) in enumerate(idx):
            F[k,l] = omega**(a*x+b*y)/7.0
    return F

F = fourier_matrix()
for o in DATA:
    if abs(o['s']-0.56)<1e-9 or abs(o['s']-0.58)<1e-9 or abs(o['s']-0.6)<1e-9:
        p = np.array(o['p']); p=p/p.sum()
        ph = F @ p
        mag = np.abs(ph)
        nz = np.where(mag>1e-9)[0]
        print(f"\ns={o['s']} m={o['m']:.12f} support={o['support_size']} orbit={o['orbit_size']}")
        print(" support:", o['support'])
        print(" Fourier nonzero count:", len(nz))
        for k in nz:
            a,b = divmod(k,7)
            print(f"   mode ({a},{b}): |ph|^2={mag[k]**2:.6f} phase={np.angle(ph[k]):.3f}")
        # eigenvalue decomposition of W and tensor eigenvalues
        s=o['s']
        W=np.eye(7); 
        for i in range(7): W[i,(i+1)%7]+=s; W[i,(i-1)%7]+=s
        lam=np.linalg.eigvalsh(W)
        # W circulant eigvals are 1+2s cos(2pi k/7)
        print(" Frob/H:", float((p*p).sum()), -sum(p[p>0]*np.log(p[p>0])))
