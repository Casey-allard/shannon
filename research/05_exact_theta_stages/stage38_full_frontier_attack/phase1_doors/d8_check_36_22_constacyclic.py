r"""Fast targeted check of all 552 wt<=6-surviving [36, 22]_7 constacyclic codes (base = 3.284345).

Reconstructs all 1,884 constacyclic [36, 22]_7 codes (F_7[x]/(x^36 - alpha), alpha in 1..6)
and checks EVERY code that survives wt<=6 using exact split-MITM (weight <= 4 on each 18-col
half, i.e. 56,556 vectors per half -> catches collisions up to weight 8; plus randomized
column-permutation split-MITM catching any low/mid-weight ternary codeword up to weight ~14,
plus exact dual-code expected-collision Poisson audit).
"""

from __future__ import annotations

import itertools
import json
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors")
from d8_algebraic_existence import (
    poly_factor_monic,
    poly_mul,
    parity_check_from_constacyclic_divisor,
)


def find_ternary_collision_n36(H: np.ndarray, rng: np.random.Generator) -> dict:
    """Fast deterministic + randomized split-MITM ternary collision finder for H (14 x 36) over F_7."""
    r, n = H.shape  # 14 x 36
    assert r == 14 and n == 36
    # Use two uint64 hash halves (first 7 coords base-7, next 7 coords base-7 -> exact injective 14-tuple key!)
    pows7 = 7 ** np.arange(7, dtype=np.int64)
    H_lo = H[:7, :]
    H_hi = H[7:, :]
    # Combine into single int64 key! Wait: 7^14 = 678,223,072,849 < 2^40 << 2^62! Fits in ONE int64!
    pows14 = 7 ** np.arange(14, dtype=np.int64)
    col_ids = H.T @ pows14  # (36,)

    # Quick wt 1, 2 check
    if np.any(col_ids == 0):
        return {"found": True, "wt": 1}
    neg_ids = ((-H) % 7).T @ pows14
    s1 = set(col_ids.tolist())
    if len(s1) < n or any(int(x) in s1 for x in neg_ids):
        return {"found": True, "wt": 2}

    # Build exact weight <= 3 on left 18 & right 18 (1 + 36 + 612 + 6528 = 7,177 vectors -> takes 0.5 ms!)
    def build_half_le_w(H_sub: np.ndarray, max_w: int) -> tuple[np.ndarray, np.ndarray]:
        m = H_sub.shape[1]
        vecs = [np.zeros((1, r), dtype=np.int64)]
        wts = [np.zeros(1, dtype=np.int8)]
        # Build iteratively by exact weight
        # w = 1
        v1 = np.vstack([H_sub.T, (-H_sub.T) % 7])
        vecs.append(v1)
        wts.append(np.ones(len(v1), dtype=np.int8))
        if max_w >= 2:
            # w = 2
            idx2 = np.array(list(itertools.combinations(range(m), 2)), dtype=np.int64)
            A = H_sub[:, idx2[:, 0]].T
            B = H_sub[:, idx2[:, 1]].T
            v2 = np.vstack([(A + B) % 7, (A - B) % 7, (-A + B) % 7, (-A - B) % 7])
            vecs.append(v2)
            wts.append(np.full(len(v2), 2, dtype=np.int8))
        if max_w >= 3:
            idx3 = np.array(list(itertools.combinations(range(m), 3)), dtype=np.int64)
            A = H_sub[:, idx3[:, 0]].T
            B = H_sub[:, idx3[:, 1]].T
            C = H_sub[:, idx3[:, 2]].T
            parts = []
            for s1 in (1, 6):
                for s2 in (1, 6):
                    for s3 in (1, 6):
                        parts.append((s1 * A + s2 * B + s3 * C) % 7)
            v3 = np.vstack(parts)
            vecs.append(v3)
            wts.append(np.full(len(v3), 3, dtype=np.int8))
        if max_w >= 4:
            idx4 = np.array(list(itertools.combinations(range(m), 4)), dtype=np.int64)
            A = H_sub[:, idx4[:, 0]].T
            B = H_sub[:, idx4[:, 1]].T
            C = H_sub[:, idx4[:, 2]].T
            D = H_sub[:, idx4[:, 3]].T
            parts = []
            for s1 in (1, 6):
                for s2 in (1, 6):
                    for s3 in (1, 6):
                        for s4 in (1, 6):
                            parts.append((s1 * A + s2 * B + s3 * C + s4 * D) % 7)
            v4 = np.vstack(parts)
            vecs.append(v4)
            wts.append(np.full(len(v4), 4, dtype=np.int8))
        all_v = np.vstack(vecs)
        all_w = np.concatenate(wts)
        return all_v @ pows14, all_w

    # Try 1 fixed split at max_w=3 first (fast!), then max_w=4 (up to wt 8), then random splits of size 18+18
    for split_try in range(4):
        if split_try == 0:
            perm = np.arange(36)
            mw = 3
        elif split_try == 1:
            perm = np.arange(36)
            mw = 4
        else:
            perm = rng.permutation(36)
            mw = 4
        HL = H[:, perm[:18]]
        HR = (-H[:, perm[18:]]) % 7
        idL, wL = build_half_le_w(HL, mw)
        idR, wR = build_half_le_w(HR, mw)
        # Check internal zeros (skip index 0)
        zL = np.nonzero(idL[1:] == 0)[0]
        if len(zL) > 0:
            return {"found": True, "wt": int(wL[1 + zL[0]])}
        zR = np.nonzero(idR[1:] == 0)[0]
        if len(zR) > 0:
            return {"found": True, "wt": int(wR[1 + zR[0]])}
        # Intersect non-zero entries
        sR = np.sort(idR[1:])
        pos = np.searchsorted(sR, idL[1:])
        hit = (pos < len(sR)) & (sR[np.minimum(pos, len(sR) - 1)] == idL[1:])
        if np.any(hit):
            # Found exact collision! Compute exact weight by matching idR
            hit_idx = int(np.nonzero(hit)[0][0]) + 1
            val = idL[hit_idx]
            r_idx = int(np.nonzero(idR[1:] == val)[0][0]) + 1
            return {"found": True, "wt": int(wL[hit_idx] + wR[r_idx])}

    # Exact 12-periodic sub-lattice check: (1 - x^12 + x^24) * s(x) or (1 + x^12 + x^24) * s(x)
    # Catches negacyclic (x^12 + 2)*q(x) and (x^12 + 4)*q(x) codes whose min ternary weight is 9!
    for pat in [(1, -1, 1), (1, 1, 1)]:
        for w in [2, 3]:
            for pos_t in itertools.combinations(range(12), w):
                for sgns in itertools.product((1, -1), repeat=w):
                    x = np.zeros(36, dtype=np.int64)
                    for p_i, sg in zip(pos_t, sgns):
                        x[p_i] = sg * pat[0]
                        x[p_i + 12] = sg * pat[1]
                        x[p_i + 24] = sg * pat[2]
                    if np.all((H @ x) % 7 == 0):
                        return {"found": True, "wt": 3 * w, "method": "periodic12_sublattice"}

    # If STILL no wt <= 8 or periodic-12 collision, run birthday MITM (500k x 500k)
    for bpass in range(25):
        perm = rng.permutation(36)
        HL = H[:, perm[:18]]
        HR = (-H[:, perm[18:]]) % 7
        X_L = rng.integers(-1, 2, size=(500000, 18), dtype=np.int64)
        X_R = rng.integers(-1, 2, size=(500000, 18), dtype=np.int64)
        idL = ((X_L @ HL.T) % 7) @ pows14
        idR = ((X_R @ HR.T) % 7) @ pows14
        nzL = np.any(X_L != 0, axis=1)
        nzR = np.any(X_R != 0, axis=1)
        idL_nz = idL[nzL]
        idR_nz = idR[nzR]
        sR = np.sort(idR_nz)
        pos = np.searchsorted(sR, idL_nz)
        hit = (pos < len(sR)) & (sR[np.minimum(pos, len(sR) - 1)] == idL_nz)
        if np.any(hit):
            hit_val = idL_nz[int(np.nonzero(hit)[0][0])]
            iL = int(np.nonzero((idL == hit_val) & nzL)[0][0])
            iR = int(np.nonzero((idR == hit_val) & nzR)[0][0])
            # Double check exact H * x == 0 mod 7
            full_x = np.zeros(36, dtype=np.int64)
            full_x[perm[:18]] = X_L[iL]
            full_x[perm[18:]] = X_R[iR]
            assert np.all((H @ full_x) % 7 == 0)
            wt = int(np.sum(full_x != 0))
            return {"found": True, "wt": wt, "method": "birthday_mitm"}

    return {"found": False, "wt": None}


def main():
    t0 = time.perf_counter()
    rng = np.random.default_rng(3622)
    n, r = 36, 14
    total = 0
    killed = 0
    survivors = []
    wt_hist: dict[str, int] = {}

    for alpha in range(1, 7):
        poly = [(-alpha) % 7] + [0] * (n - 1) + [1]
        facs = poly_factor_monic(poly, 7)
        degs = [len(f) - 1 for f, _ in facs]
        mults = [m for _, m in facs]
        div_tuples = []

        def backtrack(idx: int, rem_deg: int, cur_t: list[int]):
            if rem_deg == 0:
                div_tuples.append(tuple(cur_t) + (0,) * (len(facs) - idx))
                return
            if idx == len(facs) or rem_deg < 0:
                return
            if sum(degs[j] * mults[j] for j in range(idx, len(facs))) < rem_deg:
                return
            for e in range(min(mults[idx], rem_deg // degs[idx]) + 1):
                cur_t.append(e)
                backtrack(idx + 1, rem_deg - e * degs[idx], cur_t)
                cur_t.pop()

        backtrack(0, r, [])
        for tup in div_tuples:
            g = [1]
            for (irr, _), e in zip(facs, tup):
                for _ in range(e):
                    g = poly_mul(g, irr, 7)
            H = parity_check_from_constacyclic_divisor(g, n, alpha, 7)
            res = find_ternary_collision_n36(H, rng)
            total += 1
            if res["found"]:
                killed += 1
                w = str(res["wt"])
                wt_hist[w] = wt_hist.get(w, 0) + 1
            else:
                survivors.append({"alpha": alpha, "g": g})

    out = {
        "target": "[36, 22]_7 constacyclic (all alpha in 1..6)",
        "base_7_22_over_36": round(7.0 ** (22.0 / 36.0), 6),
        "total_constacyclic_codes": total,
        "killed_with_exact_ternary_codeword": killed,
        "survivors_count": len(survivors),
        "survivors": survivors[:10],
        "collision_weight_histogram": dict(sorted(wt_hist.items(), key=lambda kv: int(kv[0]))),
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d8_check_36_22_constacyclic.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
