#!/usr/bin/env python3
"""Independent recomputation of w3 Fourier-width counterexample quantities from saved p vector."""
import json, math, numpy as np
p="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase12/pod_a_algebraic/agents/c7-a-w3/outputs/phase12_counterexample.json"
with open(p) as fh: d=json.load(fh)
x=np.array(d["p"],dtype=float); print("len",len(x),"sum",x.sum(),"min",x.min(),"support",np.sum(x>1e-12))
# states are tuples product(range(7),repeat=3) lexicographic index likely a*49+b*7+c or a*49+b*7+c? script can use itertools; verify sum only
states=[(a,b,c) for a in range(7) for b in range(7) for c in range(7)]
# But p index ordering from script? check script order
# compute S2
S2=float(np.sum(x*x)); N=343
# autocorrelation c(h)=sum_x p_x p_{x+h}: need shift ordering; test both index conventions maybe
def R_for_shift(shift):
    # index map state tuple -> index via product order
    idx={s:i for i,s in enumerate(states)}
    c=np.zeros(N)
    for i,s in enumerate(states):
        t=tuple((s[j]+shift[j])%7 for j in range(3))
        c[i]+= x[i]*x[idx[t]]
    return float(np.sum(c*c)/(49*S2*S2))
# print R for a few shifts and shift=(0,0,0) c0=S2 => contribution S2^2/(49S2^2)=1/49
for sh in [(0,0,0),(1,0,0),(1,1,1),(0,1,0)]: print("R shift",sh,R_for_shift(sh))
# To be invariant sum over all h; mapping shift is bijection; sum c(h)^2 = sum_h (sum_x p_x p_{x+h})^2. Compute all 343 shifts directly via FFT/autocorr
# Use DFT: c(h) autocorrelation; sum c^2 = (1/N) sum |Fp|^4? compute direct DFT
F=np.fft.fftn(x.reshape(7,7,7)) if False else None
q=np.abs(np.fft.fftn(x.reshape(7,7,7)))**2/N**2  # normalized? FFT unnormalized: sum|Fp|^2=N sum p^2
# H2(q) = -ln sum q^2
sumF4=float(np.sum(np.abs(np.fft.fftn(x.reshape(7,7,7)))**4))
R=sumF4/(N*49*S2*S2)  # sumF4=N sum c^2 => sum c^2=sumF4/N; R=sumF4/(N*49*S2^2)
H2q=-math.log(sumF4/(N*N*S2*S2)); Hp=-math.log(S2); H2p=Hp
print({"S2":S2,"H2p":H2p,"H2q":H2q,"R_via_fft_sumF4/N/(49S2^2)":R,"H2p+H2q":H2p+H2q,"ln343":math.log(343),"R_stored":d.get("R"),"H2q_stored":d.get("H2q"),"H2p_stored":d.get("H2"),"raw_R_sumc2_over_49S2sq":sumF4/(N*49*S2*S2)})
