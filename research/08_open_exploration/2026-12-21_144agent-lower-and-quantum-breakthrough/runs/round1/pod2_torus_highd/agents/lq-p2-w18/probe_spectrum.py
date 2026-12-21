#!/usr/bin/env python3
"""Check greedy validity and compute true Cayley spectrum by FFT of 1_F on (Z/7)^m."""
import itertools, json, time
import numpy as np
import qcore as Q

B = Q.gen_B()

def spectrum_from_Fc(Fc, m):
    n = 7 ** m
    POWrev = (7 ** np.arange(m - 1, -1, -1, dtype=np.int64))
    encC = (Fc.astype(np.int64) @ POWrev)
    arr = np.zeros(n, dtype=np.float64)
    arr[encC] = 1.0
    A = arr.reshape((7,) * m)
    Fh = np.fft.fftn(A).real
    # flatten; index 0 = trivial
    flat = Fh.reshape(-1)
    lam_min = float(flat[1:].min())
    lam_max = float(flat[1:].max())
    triv = float(flat[0])
    return {"D": triv, "lam_min": lam_min, "lam_max": lam_max,
            "hoffman": n * (-lam_min) / (triv - lam_min) if lam_min < 0 else float(n)}

def valid_H(H):
    k = H.shape[0]
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    E = (coeffs @ H) % 7
    E = E[E.any(axis=1)]
    inB = np.isin(E, [0, 1, 6]).all(axis=1)
    return not bool(inB.any())

def run(H, tag, rng):
    k = H.shape[0]; m = 11 - k
    if not valid_H(H):
        return {"tag": tag, "valid": False}
    R, piv = Q.rref_f7(H)
    Qm, free = Q.quotient_matrix(R, piv)
    Fc, Fenc = Q.image_F(Qm, B)
    t0 = time.time()
    S, avail = Q.greedy_independent(Fc, m, rng)
    tg = time.time() - t0
    Fset = set(Fenc.tolist())
    ok = Q.check_independent(S, Fset, m)
    t0 = time.time()
    spec = spectrum_from_Fc(Fc, m)
    ts = time.time() - t0
    rec = {"tag": tag, "k": k, "valid": True, "F_size": int(len(Fenc)),
           "greedy": int(len(S)), "greedy_independent_exact": bool(ok),
           "M_greedy": int(len(S) * 7 ** k), "tg": round(tg, 2), "tspec": round(ts, 2)}
    rec.update({kk: (round(vv, 4) if isinstance(vv, float) else vv) for kk, vv in spec.items()})
    return rec

if __name__ == "__main__":
    rng = np.random.default_rng(202)
    # a random valid k=4 H
    while True:
        H = rng.integers(0, 7, size=(4, 11), dtype=np.int64)
        if Q.f7_rank(H) == 4 and valid_H(H):
            break
    print(json.dumps(run(H, "random_k4", rng)), flush=True)
    Hblock = np.zeros((4, 11), dtype=np.int64)
    for i in range(4):
        Hblock[i, 2*i] = 2; Hblock[i, 2*i+1] = 1
    print(json.dumps(run(Hblock, "block21_k4", rng)), flush=True)
