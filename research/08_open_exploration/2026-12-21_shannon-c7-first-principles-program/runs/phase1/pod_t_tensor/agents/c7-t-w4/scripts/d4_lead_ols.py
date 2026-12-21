"""Numerical alternating least-squares attempt to find a D4 restriction
(A x B x C) T = <4> for the lead minimal O20 all-ones sparse P3 tensor.
Diagnostic only (not a proof unless rationalised and rechecked exactly)."""
import sys
sys.dont_write_bytecode = True
import os, json
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from lib77 import P

def lead_tensor():
    p = os.path.abspath(os.path.join(HERE, "..", "..", "..", "..", "..", "phase0",
                                     "pod_t_tensor", "agents", "c7-pod-t", "outputs", "minimal_hitting.json"))
    with open(p) as fh:
        d = json.load(fh)
    A = np.zeros((P, P, P), dtype=float)
    for v in range(P): A[v, v, v] = 1.0
    for t in d["O"]: A[tuple(t)] = 1.0
    return A

T = lead_tensor()
TARGET = np.zeros((4, 4, 4)); 
for i in range(4): TARGET[i, i, i] = 1.0

def residual(x, bounds_scale=1.0):
    A = x[:28].reshape(4, 7); B = x[28:56].reshape(4, 7); C = x[56:84].reshape(4, 7)
    R = np.einsum('ia,jb,kc,abc->ijk', A, B, C, T)
    return (R - TARGET).ravel()

rng = np.random.default_rng(20261221)
best = 1e9
for trial in range(40):
    x0 = rng.normal(size=84) * 0.5
    res = least_squares(residual, x0, method='trf', max_nfev=250, ftol=1e-15, xtol=1e-15, gtol=1e-15)
    val = float(np.sqrt(np.mean(res.fun ** 2)))
    if val < best:
        best = val
        print('trial', trial, 'rms residual', val, flush=True)
        if val < 1e-10:
            A = res.x[:28].reshape(4, 7); B = res.x[28:56].reshape(4, 7); C = res.x[56:84].reshape(4, 7)
            out = {"rms": val, "A": A.tolist(), "B": B.tolist(), "C": C.tolist(),
                   "note": "numerical D4 restriction diagnostic (not exact proof)"}
            with open(os.path.join(HERE, '..', 'outputs', 'd4_lead_numeric.json'), 'w') as fh:
                json.dump(out, fh, indent=1)
            break
print('best rms', best, flush=True)
