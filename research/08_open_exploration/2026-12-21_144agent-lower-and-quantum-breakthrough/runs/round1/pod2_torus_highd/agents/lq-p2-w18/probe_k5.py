#!/usr/bin/env python3
"""Probe valid k=5 H in F7^11: validity rate, |F|, greedy, FFT spectrum."""
import itertools, json, time
import numpy as np
import qcore as Q
from probe_spectrum import spectrum_from_Fc, valid_H

B = Q.gen_B()

if __name__ == "__main__":
    rng = np.random.default_rng(12345)
    k = 5; m = 6
    n_try = 0; n_valid = 0; recs = []
    while n_valid < 8:
        n_try += 1
        H = rng.integers(0, 7, size=(k, 11), dtype=np.int64)
        if Q.f7_rank(H) != k:
            continue
        if not valid_H(H):
            continue
        n_valid += 1
        R, piv = Q.rref_f7(H)
        Qm, free = Q.quotient_matrix(R, piv)
        Fc, Fenc = Q.image_F(Qm, B)
        S, avail = Q.greedy_independent(Fc, m, rng)
        Fset = set(Fenc.tolist())
        ok = Q.check_independent(S, Fset, m)
        spec = spectrum_from_Fc(Fc, m)
        rec = {"trial": n_try, "H": H.tolist(), "F_size": int(len(Fenc)),
               "greedy": int(len(S)), "exact_indep": bool(ok),
               "M_greedy": int(len(S) * 7 ** k),
               "lam_min": round(spec["lam_min"], 3), "lam_max": round(spec["lam_max"], 3),
               "hoffman": round(spec["hoffman"], 2)}
        recs.append(rec)
        print(json.dumps(rec), flush=True)
    print("valid rate", n_valid, "/", n_try)
