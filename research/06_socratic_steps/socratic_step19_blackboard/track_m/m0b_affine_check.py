#!/usr/bin/env python3
"""Is X_tandon an AGL_5(F_7)-image of I_tandon?  Necessary condition: equal multisets of |Fourier| over Z_7^5."""
import json
import numpy as np
B5 = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json"
with open(B5) as f:
    b5 = json.load(f)
def ind(idx):
    a = np.zeros(7 ** 5); a[np.array(idx, dtype=np.int64)] = 1
    return a.reshape((7,) * 5, order="F")  # axis j = digit j
for k in ["I_tandon", "X_tandon"]:
    F = np.abs(np.fft.fftn(ind(b5[k]))) ** 2
    v = np.sort(F.ravel())[::-1]
    print(k, "top |F|^2:", np.round(v[:12], 3), " sum4:", round(float(np.sum(F ** 2)), 3))
FI = np.sort((np.abs(np.fft.fftn(ind(b5["I_tandon"]))) ** 2).ravel())
FX = np.sort((np.abs(np.fft.fftn(ind(b5["X_tandon"]))) ** 2).ravel())
print("max |sorted spectra diff| =", float(np.max(np.abs(FI - FX))), "-> affine-equivalent possible:", bool(np.max(np.abs(FI - FX)) < 1e-6))
