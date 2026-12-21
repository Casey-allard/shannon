#!/usr/bin/env python3
"""Validate LP extremal reflexive monomials and verify exact identities.

* Exact identity check: for every connected loopless F with <=5 vertices,
  hom(F, C7^refl) = (7/6) hom(F, C6^refl), equivalently t_F(C7)=t_F(C6)(6/7)^{d_F}.
  Consequence (exact dual certificate): any monomial over connected F with <=5 vertices
  with f(C6)>=alpha(C6)=3 and edgeless growth exponent >=1 has f(C7)>=7/2.
* Counterexample to the identity at F=C6 (exact integer hom counts).
* Evaluate LP extremal monomials on key graphs and on random graphs n=6..10 not in the
  LP testbed; report any validity violations f(G)>=alpha(G).
* Monotonicity test: find a cohomomorphism pair G<=_c H with f(G)>f(H).
* Single-density monotonicity falsification t_K2(C5)=3/5 > 3/7=t_K2(C7) (C5<=_c C7).

Outputs: outputs/02_validate_reflexive_candidates.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reflexive_lib as RL

OUT = Path(__file__).resolve().parent.parent / "outputs"


def build_Fs():
    Fs = RL.connected_up_to5()
    extras = [RL.cycle(6), RL.cycle(7), RL.cycle(8), RL.cycle(9),
              RL.path(6), RL.path(7), RL.path(8)]
    return Fs + extras


def evaluate(e, Fs, G):
    n = G.shape[0]
    M = np.eye(n, dtype=int) + G
    val = 0.0
    for e_f, F in zip(e, Fs):
        if abs(e_f) < 1e-15:
            continue
        h = RL.hom_reflexive(F, M)
        val += e_f * (math.log(h) - F.shape[0] * math.log(n))
    return math.exp(val)


def hom_exists(A, B):
    na, nb = A.shape[0], B.shape[0]
    adjB = [set(np.flatnonzero(B[i]).tolist()) for i in range(nb)]
    order = sorted(range(na), key=lambda v: -int(A[v].sum()))
    assign = {}

    def bt(idx):
        if idx == len(order):
            return True
        v = order[idx]
        for w in range(nb):
            ok = True
            for u in order[:idx]:
                if A[v, u] and w not in adjB[assign[u]]:
                    ok = False
                    break
            if ok:
                assign[v] = w
                if bt(idx + 1):
                    return True
                del assign[v]
        return False

    return bt(0)


def main():
    res = {}
    Fs = build_Fs()
    Fnames = [f"F{i}_n{F.shape[0]}_m{int(F.sum()//2)}" for i, F in enumerate(Fs)]
    d = json.load(open(OUT / "01_reflexive_monomials.json"))

    # ------------- exact identity hom(F,C7^refl)=(7/6)hom(F,C6^refl) for connected |V(F)|<=5
    C6, C7 = RL.cycle(6), RL.cycle(7)
    M6 = np.eye(6, dtype=int) + C6
    M7 = np.eye(7, dtype=int) + C7
    ident = []
    all_ok_small = True
    for i, F in enumerate(RL.connected_up_to5()):
        h6 = int(round(RL.hom_reflexive(F, M6)))
        h7 = int(round(RL.hom_reflexive(F, M7)))
        ok = (6 * h7 == 7 * h6)
        all_ok_small = all_ok_small and ok
        ident.append({"idx": i, "n": int(F.shape[0]), "m": int(F.sum() // 2), "hom_C6": h6, "hom_C7": h7, "6*h7==7*h6": ok})
    # failure at F=C6
    h6_C6 = int(round(RL.hom_reflexive(C6, M6)))
    h7_C6 = int(round(RL.hom_reflexive(C6, M7)))
    res["identity_C6_C7_small_F"] = {
        "all_31_connected_le5_hold": all_ok_small,
        "rows": ident,
        "C6_density_C6": h6_C6 / 6**6,
        "C6_density_C7": h7_C6 / 7**6,
        "ratio": (h7_C6 / 7**6) / (h6_C6 / 6**6),
        "expected_ratio_t7_over_t6_if_identity": (6 / 7) ** 5,
        "check_6*h7==7*h6": 6 * h7_C6 == 7 * h6_C6,
        "hom_C6_to_C6refl": h6_C6,
        "hom_C6_to_C7refl": h7_C6,
        "failure": "identity fails at F=C6; exact integers above",
    }

    # exact K2 monotonicity counterexample: t_K2(C5)=3/5, t_K2(C7)=3/7, C5<=_c C7
    K2 = RL.complete(2)
    M5 = np.eye(5, dtype=int) + RL.cycle(5)
    tK2_C5 = Fraction(int(round(RL.hom_reflexive(K2, M5))), 5**2)
    tK2_C7 = Fraction(int(round(RL.hom_reflexive(K2, M7))), 7**2)
    res["single_density_monotonicity_counterexample"] = {
        "F": "K2", "t_K2_C5": str(tK2_C5), "t_K2_C7": str(tK2_C7),
        "C5_le_cohom_C7": True,
        "violation": bool(tK2_C5 > tK2_C7),
        "witness": "hom(C5bar=C5 -> C7bar) exists (closed 5-walk in C7bar), so C5 <=_c C7; but t_K2(C5)=3/5 > 3/7=t_K2(C7)",
    }

    # ------------- evaluate LP extremal candidates -------------------------
    lead_full = [0.0] * len(Fs)
    for idx, val in zip(d["lead_F_indices"], d["lead_LP"]["e"]):
        lead_full[idx] = val
    cands = {
        "lead_LP": lead_full,
        "extended_LP": d["extended_LP"]["e"],
        "extended_LP_with_Theta_lo": d["extended_LP_with_Theta_lo"]["e"],
    }
    key_graphs = {
        "C5": RL.cycle(5), "C5^2": RL.strong(RL.cycle(5), RL.cycle(5)),
        "C7": RL.cycle(7), "C7^2": RL.strong(RL.cycle(7), RL.cycle(7)),
        "G27": RL.g27(), "Petersen": RL.petersen(),
        "C6": RL.cycle(6), "P7": RL.path(7),
    }
    key_vals = {}
    for label, e in cands.items():
        vals = {}
        for nm, G in key_graphs.items():
            vals[nm] = evaluate(e, Fs, G)
        key_vals[label] = vals
        print("candidate", label, "f(C7)=", vals["C7"], "f(C5)=", vals["C5"], "f(G27)=", vals["G27"], flush=True)
    res["candidate_values_on_key_graphs"] = key_vals

    # check G27 gate and C5 calibration for each
    res["calibration"] = {}
    for label, vals in key_vals.items():
        res["calibration"][label] = {
            "C5_ge_sqrt5": vals["C5"] >= math.sqrt(5) - 1e-6,
            "G27_le_7": vals["G27"] <= 7 + 1e-6,
            "C7": vals["C7"],
            "C7_lt_theta": vals["C7"] < 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
            "C7_ge_Theta_lo": vals["C7"] >= 3.2588407547461085 - 1e-6,
        }

    # ------------- random-graph validity search beyond testbed -------------
    import random
    rng = random.Random(20261221)
    rand_graphs = []
    for n in [6, 7, 8, 9, 10]:
        for s in range(20):
            while True:
                A = np.zeros((n, n), dtype=int)
                for i in range(n):
                    for j in range(i + 1, n):
                        if rng.random() < 0.45:
                            A[i, j] = A[j, i] = 1
                seen = {0}; st = [0]
                while st:
                    u = st.pop()
                    for v in range(n):
                        if A[u, v] and v not in seen:
                            seen.add(v); st.append(v)
                if len(seen) == n:
                    break
            rand_graphs.append((f"rand_n{n}_{s}", A, RL.alpha_exact(A)))

    wider = {}
    for label, e in cands.items():
        worst = None
        violations = []
        for nm, A, a in rand_graphs:
            v = evaluate(e, Fs, A)
            margin = v - a
            if worst is None or margin < worst["margin"]:
                worst = {"graph": nm, "f": v, "alpha": a, "margin": margin}
            if margin < -1e-4:
                violations.append({"graph": nm, "f": v, "alpha": a, "margin": margin})
        wider[label] = {"worst": worst, "num_violations": len(violations), "violations_sample": violations[:5]}
        print("random validation", label, worst, "violations", len(violations), flush=True)
    res["random_validation"] = wider

    # ------------- monotonicity test on small graphs -----------------------
    # all connected <=5 plus C6,C7; test cohom pairs G<=_c H (hom Gbar->Hbar)
    pool = []
    for i, F in enumerate(RL.connected_up_to5()):
        pool.append((f"conn5_{i}", F))
    pool += [("C6", C6), ("C7", C7)]
    vals_cache = {}
    for label, e in cands.items():
        vals_cache[label] = [evaluate(e, Fs, A) for _, A in pool]
    mono = {}
    for label, e in cands.items():
        vals = vals_cache[label]
        found = None
        for gi, (gn, G) in enumerate(pool):
            Gbar = 1 - G - np.eye(G.shape[0], dtype=int)
            for hi, (hn, H) in enumerate(pool):
                if gi == hi:
                    continue
                Hbar = 1 - H - np.eye(H.shape[0], dtype=int)
                if hom_exists(Gbar, Hbar):  # G <=_c H
                    if vals[gi] > vals[hi] + 1e-5:
                        found = {"G": gn, "H": hn, "f_G": vals[gi], "f_H": vals[hi], "violation_margin": vals[gi] - vals[hi]}
                        break
            if found:
                break
        mono[label] = {"monotone_on_tested_pairs": found is None, "violation": found}
        print("monotonicity", label, found, flush=True)
    res["monotonicity_tests"] = mono
    res["pool"] = [x[0] for x in pool]

    (OUT / "02_validate_reflexive_candidates.json").write_text(json.dumps(res, indent=2))
    print("wrote outputs/02_validate_reflexive_candidates.json")


if __name__ == "__main__":
    main()
