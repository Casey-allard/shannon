#!/usr/bin/env python3
import sys, json, math
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'shared'))
import graphlib as gl

G = gl.gate_graphs()
ALPHA = {"Kbar_2":2,"Kbar_3":3,"Kbar_4":4,"C5":2,"C7":3,"Cbar7":2,"C5_sq":5,"C7_sq":10,"C7_x_Cbar7":7}

def spectrum(A):
    return np.linalg.eigvalsh(A.astype(float))

def comp_spectrum(A):
    return spectrum(gl.complement(A))

for k,A in G.items():
    ev = spectrum(A)
    n = len(ev); d = ev[-1]; lmin = ev[0]
    npos = int(np.sum(ev>1e-9)); nneg = int(np.sum(ev<-1e-9)); n0 = n-npos-nneg
    print(f"{k:12s} n={n:2d} d={d:.4f} lmin={lmin:.4f} n+={npos} n-={nneg} n0={n0} alpha={ALPHA[k]}")
    print("   ev:", np.round(ev,6))
