#!/usr/bin/env python3
"""a01: Verify Fourier idempotence identities and L4 energy constraint on actual codes.

Checks on exact witnesses 10/33/108/367:
  - Parseval: sum |S_hat|^2 = 7^d M
  - idempotence: S_hat * S_hat = 7^d S_hat (full group convolution)
  - additive energy E = sum_x r(x)^2 = 7^-d sum |S_hat|^4 = M^2 sum_t a_t^2/N_t
  - candidate identity sum|S_hat|^4 =? 7^d sum|S_hat|^2  (test)
  - Cauchy-Schwarz energy inequality sum_t a_t^2/N_t >= M^2/7^d  (test)
  - log ratios: M^4 / (7^d * sum|S_hat|^4)
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from qpsi_lib import build_K, types, edge_mask, pair_type_law_from_set

CERT = '/home/callard/shannon/external/c7_proof_bundle/certificates'
WIT = [('witness_k2_10.json', 2), ('witness_k3_33.json', 3),
       ('witness_k4_108.json', 4), ('witness_k5_367.json', 5)]

def fourier_table(d, q=7):
    """W[j,k]=exp(2 pi i j k / q) unnormalised DFT matrix."""
    j = np.arange(q)[:, None]; k = np.arange(q)[None, :]
    return np.exp(2j * np.pi * j * k / q)

def fhat(words, d, q=7):
    arr = np.zeros((q,) * d, dtype=np.float64)
    for w in words:
        arr[tuple(w)] += 1.0
    W = fourier_table(d, q)
    F = arr.astype(np.complex128)
    for ax in range(d):
        F = np.tensordot(F, W, axes=([ax], [0]))
        # after tensordot axis order: remaining axes then new axis last -> move to ax
        F = np.moveaxis(F, -1, ax)
    return F

def group_conv(f, g, q=7):
    """convolution (f*g)(x)=sum_y f(y) g(x-y) on Z_q^d."""
    return np.fft.ifftn(np.fft.fftn(f) * np.fft.fftn(g)) * (q ** f.ndim) / (q ** f.ndim)

def check(name, d):
    words = json.load(open(os.path.join(CERT, name)))['words']
    M = len(words)
    ty, a = pair_type_law_from_set(words)
    kd = build_K(d, exact=False)
    assert list(ty) == list(kd['types'])
    N = kd['N']; n = len(ty)
    S = fhat(words, d)
    abs2 = np.abs(S) ** 2
    sum2 = float(abs2.sum()); sum4 = float((abs2 ** 2).sum())
    R = float(np.abs(S).max())
    # full idempotence check: S*S vs 7^d S
    conv = group_conv(S, S)
    idem_err = float(np.abs(conv - (7 ** d) * S).max())
    idem_rel = idem_err / float(np.abs((7 ** d) * S).max())
    en = float((a ** 2 / N).sum())
    E = sum4 / (7 ** d)
    # brute additive energy
    # r(x) = # ordered pairs (u,v) with u-v = x; use direct via autocorrelation conv 1*1
    arr = np.zeros((7,) * d); 
    for w in words: arr[tuple(w)] = 1.0
    ac = group_conv(arr, arr[::-1].reshape((7,)*d) if False else arr, 7)  # placeholder
    rec = dict(name=name, d=d, M=M,
               sum_abs2=sum2, parseval_target=float(7 ** d * M),
               parseval_rel_err=abs(sum2 - 7 ** d * M) / (7 ** d * M),
               sum_abs4=sum4,
               sum_abs4_over_7d_sum_abs2=sum4 / (7 ** d * sum2),
               energy_from_sum4=E,
               energy_identity_target=float(M * M * en),
               energy_identity_rel_err=abs(E - M * M * en) / max(1.0, E),
               en=en, m2_over_7d=M * M / 7 ** d,
               en_over_m2_7d=en / (M * M / 7 ** d),
               cs_energy_slack=en - M * M / 7 ** d,
               max_abs_S=R, R_over_M=R / M,
               idem_abs_err=idem_err, idem_rel_err=idem_rel)
    # check ratio sum4 / (7^d sum2): "suggested identity"
    return rec

if __name__ == '__main__':
    out = []
    for name, d in WIT:
        r = check(name, d)
        out.append(r)
        print(json.dumps({k: (round(v, 8) if isinstance(v, float) else v) for k, v in r.items()}), flush=True)
    json.dump(out, open(os.path.join(HERE, 'results', 'a01_identity_check.json'), 'w'), indent=1)
