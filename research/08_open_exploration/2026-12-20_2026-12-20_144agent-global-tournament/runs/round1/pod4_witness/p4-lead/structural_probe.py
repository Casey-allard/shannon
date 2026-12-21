#!/usr/bin/env python3
"""Lead-side structural probe: rank-deficient linear subgroup independent codes over F7.

A linear subspace H <= F7^d with H ∩ {-1,0,1}^d = {0} is an independent set in
C7^{boxtimes d} (size 7^dim H).  Its Fourier transform is constant |H|/7^d on the
annihilator H^perp (rank d - dim H) and 0 elsewhere, refuting universal full-rank /
non-flat heavy-mode claims for independent sets of those sizes.
"""
from __future__ import annotations
import itertools, json, random
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUTDIR = HERE / "witnesses"
OUTDIR.mkdir(exist_ok=True)
F = 7
_COEFFS = {}


def coeffs(k):
    if k not in _COEFFS:
        _COEFFS[k] = np.array(list(itertools.product(range(F), repeat=k)), dtype=np.int64)
    return _COEFFS[k]


def rref(rows, d):
    rows = [list(r) for r in rows]
    pivots, r = [], 0
    for c in range(d):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] % F), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, F)
        rows[r] = [(x * inv) % F for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % F:
                f = rows[i][c] % F
                rows[i] = [(rows[i][j] - f * rows[r][j]) % F for j in range(d)]
        pivots.append(c)
        r += 1
    return [row for row in rows if any(row)], pivots


def check_cw(cw):
    bad = np.all((cw == 0) | (cw == 1) | (cw == 6), axis=1)
    return int(bad.sum()) - 1  # exclude zero vector


def nullspace(G, d):
    rows = [list(r) for r in G]
    pivots, r = [], 0
    for c in range(d):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] % F), None)
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], -1, F)
        rows[r] = [(x * inv) % F for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % F:
                f = rows[i][c] % F
                rows[i] = [(rows[i][j] - f * rows[r][j]) % F for j in range(d)]
        pivots.append(c)
        r += 1
    free = [j for j in range(d) if j not in pivots]
    basis = []
    for f in free:
        y = [0] * d
        y[f] = 1
        for ri, pc in enumerate(pivots):
            y[pc] = (-rows[ri][f]) % F
        basis.append(tuple(y))
    return basis


def verify_zero_conflicts(pts, d):
    M = len(pts)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(pts):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    conf = 0
    for i, u in enumerate(pts):
        m = full
        for j in range(d):
            x = u[j]
            m &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        m &= ~(1 << i)
        conf += m.bit_count()
    return conf // 2


def search(d, k, tries, seed=12345):
    rng = random.Random(seed + 100 * d + k)
    C = coeffs(k)
    for t in range(tries):
        G = np.array([[rng.randrange(F) for _ in range(d)] for _ in range(k)], dtype=np.int64)
        # row-reduce over F7 (assert rank k)
        R = G.copy()
        r = 0
        for c in range(d):
            piv = next((i for i in range(r, k) if R[i, c] % F), None)
            if piv is None:
                continue
            R[[r, piv]] = R[[piv, r]]
            R[r] = (R[r] * pow(int(R[r, c]), -1, F)) % F
            for i in range(k):
                if i != r and R[i, c] % F:
                    R[i] = (R[i] - int(R[i, c]) * R[r]) % F
            r += 1
        if r != k:
            continue
        cw = (C @ R) % F
        if check_cw(cw) == 0:
            return [[int(x) for x in row] for row in R], cw, t + 1
    return None, None, tries


def main():
    plan = [(4, 2, 500), (5, 3, 3000), (6, 3, 3000), (7, 3, 2000), (7, 4, 5000),
            (8, 4, 3000)]
    results = []
    rec_size = {4: 108, 5: 367, 6: 1109, 7: 3686, 8: 12143}
    for d, k, tries in plan:
        G, cw, used = search(d, k, tries)
        if G is None:
            results.append({"d": d, "k": k, "found": False, "tries": used})
            print(f"d={d} k={k}: NOT FOUND in {used} tries", flush=True)
            continue
        pts = sorted(tuple(int(x) for x in row) for row in cw)
        M = len(pts)
        conf = verify_zero_conflicts(pts, d)
        ann = nullspace(G, d)
        assert conf == 0 and M == F ** k and len(ann) == d - k
        path = OUTDIR / f"linear_d{d}_k{k}_M{M}.txt"
        path.write_text(f"# linear subgroup code over F7, d={d}, k={k}, M={M}, generator rows={G}\n"
                        + "\n".join(" ".join(map(str, v)) for v in pts) + "\n")
        rec = {"d": d, "k": k, "found": True, "tries": used, "generator_matrix": G,
               "M": M, "rate": round(M ** (1.0 / d), 12), "zero_conflicts": conf,
               "annihilator_basis": [list(a) for a in ann],
               "fourier_support_size": F ** (d - k), "fourier_support_rank": d - k,
               "fourier_magnitude_on_support_unnormalized": F ** k,
               "fourier_magnitude_on_support_normalized": f"7^({k}-{d}) = {float(F**(k-d)):.12f}",
               "ratio_to_d_record": round(M / rec_size[d], 6)}
        # Numerical (float) cross-check of the exact linear-algebra claim: DFT support = H^perp.
        arr = np.zeros((F,) * d, dtype=np.float64)
        for v in pts:
            arr[v] = 1.0
        hat = np.fft.fftn(arr)
        mags = np.abs(hat)
        observed_support = int(np.sum(mags > 0.5 * mags.max()))
        support_mags = mags[mags > 0.5 * mags.max()]
        rec["dft_support_count_observed"] = observed_support
        rec["dft_support_expected_7pow_d_minus_k"] = F ** (d - k)
        rec["dft_support_max_rel_dev_from_7pow_k"] = float(np.max(np.abs(support_mags / (F ** k) - 1.0)))
        rec["dft_off_support_max_abs"] = float(np.max(mags[mags <= 0.5 * mags.max()])) if observed_support < mags.size else 0.0
        assert observed_support == F ** (d - k)
        results.append(rec)
        print(f"d={d} k={k}: FOUND M={M} rate={rec['rate']} conf={conf} tries={used} ann_rank={d-k} ratio={rec['ratio_to_d_record']}", flush=True)
    (HERE / "structural_probe_output.json").write_text(json.dumps({"linear_subgroup_codes": results}, indent=2) + "\n")
    print(json.dumps({"linear_subgroup_codes": results}, indent=2))


if __name__ == "__main__":
    main()
