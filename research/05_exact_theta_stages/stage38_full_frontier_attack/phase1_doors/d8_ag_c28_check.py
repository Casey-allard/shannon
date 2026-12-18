r"""Explicit 28-point fiber-product AG curve C_28 over F_7: {y_1^2 = x^6 + 1, y_2^2 = (x-1)^6 + 1}.

Evaluates genuine Riemann-Roch monomial AG Goppa parity-check matrices at BOTH:
  - [23, 14]_7 (r = 9, n = 23, base = 3.268944 > C23), 100% exact full MITM (3^11 + 3^12)
  - [28, 17]_7 (r = 11, n = 28, base = 3.259082 > C23), exact witness MITM + full 3^14 fallback
across untwisted + 100 Lee-phase diagonal twists lambda in {1, 2, 3}^n.
"""

from __future__ import annotations

import json
import sys
import time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors")
from d8_algebraic_existence import exact_mitm_distinct_check


def main():
    t0 = time.perf_counter()
    # Enumerate all affine F_7-rational points of C_28: y1^2 = x^6 + 1, y2^2 = (x-1)^6 + 1
    pts = []
    for x in range(7):
        rhs1 = (pow(x, 6, 7) + 1) % 7
        rhs2 = (pow((x - 1) % 7, 6, 7) + 1) % 7
        y1s = [y for y in range(7) if (y * y) % 7 == rhs1]
        y2s = [y for y in range(7) if (y * y) % 7 == rhs2]
        for y1 in y1s:
            for y2 in y2s:
                pts.append((x, y1, y2))
    assert len(pts) == 28, f"Expected 28 points, got {len(pts)}"

    # Coordinate-ring basis monomials x^a * y1^b * y2^c (b, c in {0, 1}, a in {0..6}) -> 28 functions spanning F_7^{28}!
    # Order by pole order / total degree: a + 3*b + 3*c
    monoms = [(a, b, c) for a in range(7) for b in (0, 1) for c in (0, 1)]
    monoms.sort(key=lambda t: (t[0] + 3 * t[1] + 3 * t[2], t[0], t[1], t[2]))

    def build_H(n: int, r: int, sub_pts) -> np.ndarray:
        M = np.zeros((len(monoms), n), dtype=np.int64)
        for mi, (a, b, c) in enumerate(monoms):
            for pi, (x, y1, y2) in enumerate(sub_pts):
                M[mi, pi] = (pow(x, a, 7) * pow(y1, b, 7) * pow(y2, c, 7)) % 7
        # Extract first r linearly independent rows
        rows = []
        for row in range(M.shape[0]):
            tmp = M[row].copy()
            for r_vec, piv in rows:
                if tmp[piv] != 0:
                    tmp = (tmp - tmp[piv] * r_vec) % 7
            nz = np.nonzero(tmp)[0]
            if len(nz) > 0:
                pcol = int(nz[0])
                inv = pow(int(tmp[pcol]), 5, 7)
                rows.append(((tmp * inv) % 7, pcol))
                if len(rows) == r:
                    break
        assert len(rows) == r
        return np.vstack([rv for rv, _ in rows])

    rng = np.random.default_rng(2823)
    res = {"curve": "y1^2 = x^6 + 1, y2^2 = (x-1)^6 + 1 over F_7", "n_affine_F7_points": len(pts)}

    for label, n, r in [("AG_C28_23_14", 23, 9), ("AG_C28_28_17", 28, 11)]:
        H0 = build_H(n, r, pts[:n])
        base_chk = exact_mitm_distinct_check(H0, p=7)
        hits = 0
        best_bad = None
        wt_hist: dict[str, int] = {}
        for t in range(100):
            # Vary point subset slightly for n=23 and apply Lee-phase diagonal twist lambda in {1, 2, 3}^n
            if n == 23 and t >= 50:
                idxs = sorted(rng.choice(28, size=23, replace=False).tolist())
                H_base = build_H(23, 9, [pts[i] for i in idxs])
            else:
                H_base = H0
            lam = rng.choice([1, 2, 3], size=n)
            Ht = (H_base * lam[None, :]) % 7
            chk = exact_mitm_distinct_check(Ht, p=7)
            if chk.get("is_distinct") is True:
                hits += 1
            w = str(chk.get("witness_wt", chk.get("method")))
            wt_hist[w] = wt_hist.get(w, 0) + 1
            if "n_bad_projective_pairs" in chk:
                nb = chk["n_bad_projective_pairs"]
                if best_bad is None or nb < best_bad:
                    best_bad = nb
        res[label] = {
            "n": n,
            "r": r,
            "base_7_k_over_n": round(7.0 ** ((n - r) / n), 6),
            "untwisted_check": base_chk,
            "lee_twists_tested": 100,
            "hits": hits,
            "best_exact_bad_pairs_among_wt_ge_5": best_bad,
            "witness_wt_hist": wt_hist,
        }

    res["elapsed_s"] = round(time.perf_counter() - t0, 2)
    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/d8_ag_c28_check.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
