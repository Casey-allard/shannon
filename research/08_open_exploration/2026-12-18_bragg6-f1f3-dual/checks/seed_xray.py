#!/usr/bin/env python3
"""Correct d-dimensional Fourier X-ray of the four C7^d seed codes.

Not the Stage-4 lattice B5-xray; this script only reports the seed FFT:
top unpaired modes, block-local Fourier energy for d6/d7, and the B4/B5 matrix
determinants quoted in the task.
"""
import json, math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
SEEDS = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
OUT = HERE / "seed_xray_results.json"


def load_seed(d):
    pts = np.loadtxt(SEEDS / f"seed_d{d}_{ {4:108,5:367,6:1109,7:3686}[d] }.txt", dtype=int)
    N = 7 ** d
    a = np.zeros(N, dtype=float)
    idx = (pts * (7 ** np.arange(d)[::-1])).sum(1)
    a[idx] = 1.0
    F = np.fft.fftn(a.reshape((7,) * d))
    return pts, F, a.reshape((7,) * d)


def top_modes(F, k=30):
    mag = np.abs(F) ** 2
    flat = np.argsort(mag.ravel())[::-1]
    seen, out = set(), []
    for ii in flat:
        fr = np.array(np.unravel_index(ii, F.shape))
        fs = fr.copy(); fs[fs > 3] -= 7
        t = tuple(int(x) for x in fs)
        if t == (0,) * len(t) or tuple(-x for x in t) in seen:
            continue
        seen.add(t)
        out.append({"mode": list(t), "power": float(mag.ravel()[ii])})
        if len(out) >= k:
            break
    return out


def block_stats(d, F):
    mag = np.abs(F) ** 2
    zero = (0,) * d
    ac = float(mag.sum() - mag[zero])
    if d == 6:
        blocks = [list(range(5)), [5]]
    else:
        blocks = [list(range(5)), [5, 6]]
    mask = np.zeros(F.shape, dtype=bool)
    for ki in np.ndindex(*F.shape):
        supp = [i for i, x in enumerate(ki) if x != 0]
        if all(i in blocks[0] for i in supp) or all(i in blocks[1] for i in supp):
            mask[ki] = True
    top = top_modes(F, 40)
    first_mixed = None
    n_block = 0
    for j, t in enumerate(top, 1):
        supp = [i for i, x in enumerate(t["mode"]) if x != 0]
        inb = all(i in blocks[0] for i in supp) or all(i in blocks[1] for i in supp)
        if inb: n_block += 1
        elif first_mixed is None: first_mixed = j
    return {
        "blocks": blocks,
        "non_dc_power": ac,
        "block_non_dc_fraction": float(mag[mask].sum() / ac),
        "top40_in_block": n_block,
        "first_mixed_rank_in_unpaired_top40": first_mixed,
    }


def toeplitz_matrix(sub, sup, diag=3):
    n = len(sub) + 1
    B = diag * np.eye(n, dtype=int)
    for k in range(n - 1):
        for i in range(n - 1 - k):
            B[i + k + 1, i] = sub[k]
            B[i, i + k + 1] = sup[k]
    return B


def main():
    out = {"fft_dimension": "numpy fftn on reshaped (7,)*d array", "results": {}}
    for d in (4, 5, 6, 7):
        pts, F, a = load_seed(d)
        mag = np.abs(F) ** 2
        rec = {"M": int(len(pts)), "top_unpaired": top_modes(F, 30)}
        rec["dc_power"] = float(mag[(0,) * d])
        rec["ac_power"] = float(mag.sum() - mag[(0,) * d])
        if d in (6, 7):
            rec.update(block_stats(d, F))
        out["results"][str(d)] = rec
        print("d", d, "M", len(pts), "top", rec["top_unpaired"][:6], flush=True)

    # 4D Toeplitz matrix quoted in the task, from old Stage-4 log / mixed_bragg5d.cpp.
    B4toep = np.array([[3, 1, 0, 0], [-1, 3, 1, 0], [0, -1, 3, 1], [0, 0, -1, 3]], dtype=int)  # det109; source-comment matrix without the first -1 has det103

    # 5D negacyclic B5 = 3T + T^2 - T^3 - T^4, T^5 = -I.
    T5 = np.zeros((5, 5), dtype=int)
    for i in range(4): T5[i, i + 1] = 1
    T5[4, 0] = -1
    B5 = 3 * T5 + T5 @ T5 - T5 @ T5 @ T5 - T5 @ T5 @ T5 @ T5
    # Its T^{-1} multiple 3I+T-T^2-T^3 has same determinant and row pattern one 3, three +-1, one 0.
    B5_shift = T5.T @ B5
    out["matrices"] = {
        "B4_toep_109": {"matrix": B4toep.tolist(), "det": int(round(np.linalg.det(B4toep)))},
        "B5_382": {"matrix": B5.tolist(), "det": int(round(np.linalg.det(B5)))},
        "B5_3I_382": {"matrix": B5_shift.tolist(), "det": int(round(np.linalg.det(B5_shift)))},
    }
    print("det B4_toep", round(np.linalg.det(B4toep)), "det B5", round(np.linalg.det(B5)),
          "det 3I-shift", round(np.linalg.det(B5_shift)))

    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
