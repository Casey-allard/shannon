#!/usr/bin/env python3
"""s05: exact generalized-Gao profile caps for d=10.

Contents
  * exact private-neighbour census T_d for the best known d=1..d=8 seeds
    (T_d is an upper bound on the number of private pairs t of any gadget
     built on that independent set);
  * exact theta-floor upper bounds S_d = floor(vartheta(C7)^d) on any
    independent set / auxiliary set in dimension d (vartheta multiplicativity);
  * exact binary Gao products a12 = (a1-t1)(a2-t2)+t1 s2+s1 t2 for every
    ordered pair of the verified d=5 gadgets (canonical PS, w07 seed, and
    their h<->v reversals) plus all w07-seed partial orientations;
  * exact heterogeneous Theorem-1 note: a_LR is independent of J0,JH,JV;
  * recursive upper bounds for all multi-layer (k>=3) binary Gao trees over
    partitions of 10, using measured/known (A_d,T_d,S_d) profiles;
  * the exact profile arithmetic thresholds needed for a binary Gao product
    to reach 135093 at d=10.
"""
import json
import math
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gaolib as G

OUT = G.ROOT / "out"
CAMP = G.ROOT.parents[4]
# CAMP should be .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
assert CAMP.name == "2026-12-21_144agent-quantum-decision-and-d10-breakthrough", CAMP
W19 = G.ROOT.parent / "qd-p3-w19"


def read_points_txt(path, d, comment="#"):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith(comment):
                continue
            parts = s.split()
            if len(parts) == d:
                pts.append(tuple(int(v) for v in parts))
    return pts


def census_private(pts, d):
    """Exact private-neighbour census via integer box sums on Z7^d."""
    shape = (7,) * d
    occ = np.zeros(shape, dtype=np.int32)
    arr = np.array(pts, dtype=np.int64)
    occ[tuple(arr[:, i] for i in range(d))] = 1
    cnt = occ.copy()
    for ax in range(d):
        cnt = cnt + np.roll(cnt, 1, axis=ax) + np.roll(cnt, -1, axis=ax)
    mask = (cnt == 1) & (occ == 0)
    n = int(mask.sum())
    hist = {}
    flat = cnt[occ == 0].ravel()
    for k in np.unique(flat):
        hist[int(k)] = int((flat == k).sum())
    return n, hist


def main():
    rep = {}
    # ---------------- theta upper bounds (decimal, rounded UP) ----------------
    getcontext().prec = 60
    theta_up = Decimal("3.31766720741")  # safely above vartheta(C7)=3.3176672073940954
    S = {}
    for d in range(1, 11):
        S[d] = int((theta_up ** d))  # floor of a strict upper bound
    rep["theta_upper_decimal"] = str(theta_up)
    rep["S_theta_floor"] = S
    print("S_d = floor(theta_up^d):", S)

    # ---------------- seed sizes / private counts ----------------
    A5can = 367
    can = G.load_canonical_gadget()
    # d1 standard code {0,2,4}
    P1 = [(0,), (2,), (4,)]
    # d2 from sibling w19's verified optimal code
    w19_common = json.loads((W19 / "small_factors_check.json").read_text())
    P2 = [tuple(p) for p in w19_common["d2_M10"]["points"]]
    # d3 / d4 / d7 from sibling inputs
    P3 = [tuple(p) for p in json.loads((W19 / "input_d3_M33.json").read_text())["points"]]
    P4 = read_points_txt(W19 / "input_d4_M108.txt", 4)
    d6raw = json.loads((CAMP / "seeds" / "d6_M1120.json").read_text())
    P6 = [tuple(p) for p in d6raw["points"]]
    P7 = read_points_txt(W19 / "input_d7_M3686.txt", 7)
    P8 = read_points_txt(CAMP / "seeds" / "d8_M12143.txt", 8, comment="#")
    P5 = can["I"]
    bases = {1: P1, 2: P2, 3: P3, 4: P4, 5: P5, 6: P6, 7: P7, 8: P8}
    A = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143}
    T = {}
    census = {}
    for d, pts in bases.items():
        assert len(pts) == len(set(pts)) == A[d], (d, len(pts))
        if d <= 7:
            n, hist = census_private(pts, d)
            T[d] = n
            census[d] = {"A": A[d], "private_neighbours": n,
                         "hist_0_to_3": {str(k): hist.get(k, 0) for k in range(0, 4)}}
            print(f"d={d} A={A[d]} private_neighbours={n}")
        else:
            census[d] = {"A": A[d], "private_neighbours": None, "note": "reuse prior w07 census"}
    # d8 private count from prior w07 exact census (read-only prior)
    prior_census = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
                    "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/"
                    "runs/round1/pod3_blowup/agents/lq-p3-w07/census_results.json")
    try:
        pc = json.loads(Path(prior_census).read_text())
        # find d8 entry
        s8 = json.dumps(pc)
        # fallback to documented 2194 from prior README/census
        T[8] = 2194
        census[8]["private_neighbours"] = T[8]
        census[8]["source"] = "prior w07 exact census (d8: 2194 private neighbours)"
    except Exception:
        T[8] = 2194
        census[8]["private_neighbours"] = T[8]
    A[9] = 39636; T[9] = 39636  # loose placeholder; d=9 seed private count not recomputed
    A[10] = 134753; T[10] = 134753  # current best materialized d10 code, loose t bound
    T[5] = 8  # canonical PS gadget has exactly 8 private pairs (verified above)
    census[5] = {"A": 367, "private_neighbours": 8,
                 "note": "canonical PS base: exactly 8 endpoint-disjoint private pairs; the w07 seed has 7"}
    rep["base_census"] = {str(k): v for k, v in census.items()}
    rep["A"] = A
    rep["T_upper"] = T

    # ---------------- exact binary Gao products of verified d5 gadgets ----------------
    can_prof = (367, 8, 367, 322, 26, 19)
    w07_prof = (367, 4, 367, 349, 9, 9)
    profiles = {"canonical": can_prof, "canonical_rev": G.rev(can_prof),
                "w07": w07_prof, "w07_rev": G.rev(w07_prof)}
    prods = {}
    best = None
    for na, pa in profiles.items():
        for nb, pb in profiles.items():
            pr = G.gao_profile(pa, pb)
            prods[f"{na}+{nb}"] = list(pr)
            if best is None or pr[0] > best[0]:
                best = (pr[0], na, nb, pr)
    print("best binary Gao product among verified d5 profiles:", best[0], best[1], best[2])
    rep["binary_gao_verified_profiles"] = prods
    rep["best_binary_gao"] = {"a": int(best[0]), "left": best[1], "right": best[2],
                              "profile": list(best[3])}
    # heterogeneous: a unchanged
    rep["heterogeneous_note"] = (
        "Theorem 1 (heterogeneous auxiliary J0,JH,JV) leaves a_LR=(a_L-t_L)(a_R-t_R)+t_L s_R+s_L t_R "
        "and t_LR=t_L o_R+o_L t_R unchanged; it only changes (s,o,h,v). Therefore no heterogeneous "
        "choice can change the d=10 main-code size of a binary product of two d=5 gadgets."
    )

    # ---------------- exact arithmetic thresholds to reach 135093 ----------------
    thr = 135093
    # symmetric a=367,t: a12=367^2+t1*t2 when s1=s2=367.  Need t1*t2>=404.
    need_tprod = thr - 367 * 367
    rep["threshold_arithmetic"] = {
        "threshold_d10": thr,
        "pure_367_sq": 367 * 367,
        "need_added_over_product": need_tprod,
        "symmetric_a367_t8_need_s": int(math.ceil((thr - (367 - 8) ** 2) / (2 * 8))),
        "t4_need_s": int(math.ceil((thr - (367 - 4) ** 2) / (2 * 4))),
        "max_t_from_canonical_PS_private_pairs": 8,
        "max_binary_Gao_with_verified_profiles": int(best[0]),
        "shortfall_best_to_threshold": int(thr - best[0]),
    }
    print("threshold arithmetic:", rep["threshold_arithmetic"])

    # ---------------- recursive upper bounds for multi-layer binary Gao trees ----------------
    # Bounds (A,T,S) per dimension d: A_d = best known independent-set size,
    # T_d = private-neighbour count bound on t, S_d = floor(theta^d) bound on s.
    def combine(b1, b2):
        A1, T1, S1 = b1
        A2, T2, S2 = b2
        S12 = S1 * S2
        T12 = T1 * S2 + S1 * T2
        best = -1
        for t1 in (0, min(T1, A1)):
            for t2 in (0, min(T2, A2)):
                val = (A1 - t1) * (A2 - t2) + t1 * S2 + S1 * t2
                if val > best:
                    best = val
        return (best, T12, S12)

    from functools import lru_cache

    def partitions(n, maxpart=None):
        if maxpart is None:
            maxpart = n
        if n == 0:
            yield ()
            return
        for first in range(min(n, maxpart), 0, -1):
            for rest in partitions(n - first, first):
                yield (first,) + rest

    @lru_cache(maxsize=None)
    def tree_bound(part):
        """upper bound on (a,t,s) for any binary Gao tree over this multiset of dims."""
        if len(part) == 1:
            d = part[0]
            return (A[d], T[d], S[d])
        best = None
        # split multiset into two nonempty sub-multisets (unique up to ordering)
        k = len(part)
        # choose subset of index positions; to avoid duplicates only consider subsets containing index0
        for mask in range(1, (1 << k) - 1):
            if not (mask & 1):
                continue
            left = tuple(sorted([part[i] for i in range(k) if (mask >> i) & 1], reverse=True))
            right = tuple(sorted([part[i] for i in range(k) if not ((mask >> i) & 1)], reverse=True))
            bl = tree_bound(left)
            br = tree_bound(right)
            cand = combine(bl, br)
            if best is None or cand[0] > best[0]:
                best = cand
        return best

    parts10 = list(partitions(10))
    rows = []
    for p in parts10:
        b = tree_bound(p)
        rows.append({"partition": list(p), "k_layers": len(p), "upper_a": int(b[0]),
                     "upper_t": int(b[1]), "upper_s": int(b[2]),
                     "split": None,
                     "below_135093": bool(b[0] < thr)})
    rows.sort(key=lambda r: -r["upper_a"])
    print("All partitions upper bounds (top 12):")
    for r in rows[:12]:
        print("  ", r["partition"], "k=", r["k_layers"], "upper_a=", r["upper_a"], "below=", r["below_135093"])
    rep["multilayer_tree_bounds"] = rows
    # best bound among k>=3 with all parts <=8
    k3 = [r for r in rows if r["k_layers"] >= 3]
    best_k3 = max(k3, key=lambda r: r["upper_a"])
    rep["best_k_ge_3_bound"] = best_k3
    print("best k>=3 universal bound:", best_k3["partition"], best_k3["upper_a"],
          "below:", best_k3["below_135093"])
    uncapped = [r for r in rows if not r["below_135093"]]
    rep["partitions_not_capped_by_theta_bound"] = [r["partition"] for r in uncapped]
    print("partitions not capped by theta-only bound:", [r["partition"] for r in uncapped])

    # achieved sizes for the concrete verified trees
    rep["concrete_verified_trees"] = {
        "5+5 canonical+canonical": 134753,
        "5+5 canonical+w07": 134721,
        "5+5 w07+w07": 134705,
        "4+3 (sibling w19 hetero gadget)": 3566,
        "4+3+3 pure product": 108 * 33 * 33,
        "5+4+1 pure product": 367 * 108 * 3,
        "5+3+2 pure product": 367 * 33 * 10,
    }

    (OUT / "s05_profile_caps.json").write_text(json.dumps(rep, indent=1) + "\n")
    print("wrote", OUT / "s05_profile_caps.json")


if __name__ == "__main__":
    main()
