#!/usr/bin/env python3
"""Track M2 — K-frame unions U_K = F_0 u F_1 u ... u F_{K-1}, F_0 = I_tandon, F_1 = X_tandon,
further frames = images of I_tandon or X_tandon under Aut(C_7^5) = D_7 wr S_5 (signed coordinate
permutations + translations; every image is again a 367-independent set).

Facts established in m0_explore.py / m0b_affine_check.py (recorded in RESULTS.json):
  * X_tandon is NOT an Aut-image of I_tandon (|Stab(I)| = 1, |Stab(X)| = 5), and NOT even an AGL_5(F_7)-image
    (sorted |Fourier|^2 spectra differ by up to 880).  So there is no 'frame map' sending I to X.
  * The Dual-Bohr affine map phi(x) = Y_X^{-1}(Y_I x - s_I + s_X) sends I to a set with 347 internal edges.
Hence frames are taken from the Aut-orbits of I and X (exhaustive over all 3840 linear parts x 16807
translations, scored by FFT correlation).

Series:
  ovl : greedy, each new frame maximises |F n U| (then minimises #edges between F \\ U and U);
        new frames must add >= 1 new vertex.
  rand: null model, uniformly random Aut-images of I or X (seeded).
  lowe: greedy, each new frame minimises (#edges F\\U -> U) / |F \\ U| among frames adding >= 300 new vertices
        (the 'most independent' new frame: this is the theta-greedy direction).
Output: frames/U_<series>_K<k>.txt (vertex rows) + frames/frames_meta.json
"""
import itertools
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
KMAX = 8


def load(p):
    return np.loadtxt(p, dtype=np.int64)


def ind(P):
    a = np.zeros((7,) * 5)
    a[tuple(P.T % 7)] = 1.0
    return a


def box_kernel():
    k = np.zeros((7,) * 5)
    for o in itertools.product([-1, 0, 1], repeat=5):
        k[tuple(np.array(o) % 7)] = 1.0
    return k


KF = np.fft.fftn(box_kernel())


def score_all(bases, U):
    """For every base frame image L(B) (L signed perm) and translation t: overlap(t), new_edges(t)."""
    u = ind(U)
    Fu = np.fft.fftn(u)
    c = np.real(np.fft.ifftn(Fu * KF))  # c(y) = # u in U with y - u in {-1,0,1}^5 (incl. y itself)
    c = np.rint(c)
    w = c * (1.0 - u)  # only count contacts of vertices not already in U
    Fw = np.fft.fftn(w)
    for bname, B in bases.items():
        for perm in itertools.permutations(range(5)):
            for sg in itertools.product([1, -1], repeat=5):
                LB = (B[:, list(perm)] * np.array(sg)) % 7
                Ff = np.fft.fftn(ind(LB))
                # corr[t] = sum_x f(x) g(x + t)  ->  ifft(conj(F f) * F g)
                ov = np.rint(np.real(np.fft.ifftn(np.conj(Ff) * Fu)))
                ne = np.rint(np.real(np.fft.ifftn(np.conj(Ff) * Fw)))
                yield (bname, perm, sg, ov, ne)


def apply(B, perm, sg, t):
    return (B[:, list(perm)] * np.array(sg) + np.array(t)) % 7


def main():
    I = load(os.path.join(HERE, "data/I_tandon.txt"))
    X = load(os.path.join(HERE, "data/X_tandon.txt"))
    bases = {"I": I, "X": X}
    os.makedirs(os.path.join(HERE, "frames"), exist_ok=True)
    meta = {}
    for series in ["ovl", "lowe", "rand"]:
        U = np.unique(np.vstack([I, X]), axis=0)
        frames = [{"base": "I", "perm": list(range(5)), "sg": [1] * 5, "t": [0] * 5},
                  {"base": "X", "perm": list(range(5)), "sg": [1] * 5, "t": [0] * 5}]
        rng = np.random.default_rng(20261215)
        np.savetxt(os.path.join(HERE, f"frames/U_{series}_K2.txt"), U, fmt="%d")
        meta[f"{series}_K2"] = {"n": int(len(U)), "frames": frames[:]}
        for K in range(3, KMAX + 1):
            if series == "rand":
                bname = ["I", "X"][int(rng.integers(2))]
                perm = list(rng.permutation(5))
                sg = list(rng.choice([1, -1], size=5))
                t = list(rng.integers(0, 7, size=5))
                F = apply(bases[bname], perm, sg, t)
                info = {"base": bname, "perm": [int(v) for v in perm], "sg": [int(v) for v in sg], "t": [int(v) for v in t]}
            else:
                cand = score_all(bases, U)
                best = None
                for bname, perm, sg, ov, ne in cand:
                    newv = 367 - ov
                    if series == "ovl":
                        mask = newv >= 1
                        if not mask.any():
                            continue
                        key = np.where(mask, ov * 1e6 - ne, -np.inf)
                    else:
                        mask = newv >= 300
                        key = np.where(mask, -ne / np.maximum(newv, 1), -np.inf)
                    flat = int(np.argmax(key))
                    val = key.ravel()[flat]
                    if best is None or val > best[0]:
                        t = np.unravel_index(flat, (7,) * 5)
                        best = (val, bname, perm, sg, [int(v) for v in t], int(ov.ravel()[flat]), int(ne.ravel()[flat]))
                _, bname, perm, sg, t, ovv, nev = best
                F = apply(bases[bname], perm, sg, t)
                info = {"base": bname, "perm": list(perm), "sg": list(sg), "t": t, "overlap_pred": ovv, "new_edges_pred": nev}
            # sanity: F independent, size 367
            D = np.abs(F[:, None, :] - F[None, :, :])
            D = np.minimum(D, 7 - D)
            assert len(np.unique(F, axis=0)) == 367 and not np.any(np.all(D <= 1, axis=2) & ~np.eye(367, dtype=bool))
            Uset = set(map(tuple, U.tolist()))
            info["overlap"] = sum(1 for r in F.tolist() if tuple(r) in Uset)
            U = np.unique(np.vstack([U, F]), axis=0)
            frames.append(info)
            np.savetxt(os.path.join(HERE, f"frames/U_{series}_K{K}.txt"), U, fmt="%d")
            meta[f"{series}_K{K}"] = {"n": int(len(U)), "frames": [dict(f) for f in frames]}
            print(series, K, len(U), info, flush=True)
    with open(os.path.join(HERE, "frames/frames_meta.json"), "w") as f:
        json.dump(meta, f, indent=1, default=int)


if __name__ == "__main__":
    main()
