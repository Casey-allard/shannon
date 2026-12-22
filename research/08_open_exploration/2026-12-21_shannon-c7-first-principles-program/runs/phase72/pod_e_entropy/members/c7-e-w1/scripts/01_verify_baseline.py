#!/usr/bin/env python3
r"""01_verify_baseline.py -- exact verification of the Phase-70 n21 baseline
K21 = block_diag(K18(D2069), [1,2,3]) (rank 7, D 6207, hitting bad 0/823542).

Independent checks:
  * canonical RREF rank 7, pivots [0,1,2,3,5,9,18].
  * full brute hitting over all 823542 nonzero coefficient vectors (int16),
    and staged hitting_bad cross-validated against brute on random matrices.
  * D(K21) enumerated by exact free-variable RREF enumeration over 3^14 free
    tuples, compared as a set with the 10+11 MITM D; D size 6207.
  * D(K21) == D(K18) x D(K_line) as exact Cartesian product (sets + weights).
  * trie stats from the fast evaluator vs tensor_lib.trie_stats_np and
    tensor_lib.trie_stats_ref (scalar dict trie) on the full product D.
  * additivity of R_phi, R2, R_J, R_full, E_a, target across factors.
No search here; this establishes the baseline record used by the search.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402

T0 = time.time()
CHECKS = []


def check(cid, ok, detail=""):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": detail})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)


K18 = [
    [1, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 3, 5, 2, 1, 0, 0],
    [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 3, 2, 0, 0, 6, 0, 0],
    [0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, 0, 0],
    [0, 0, 0, 1, 0, 0, 0, 5, 0, 0, 3, 0, 0, 0, 0, 0, 0, 5],
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 5, 3],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 3, 0, 0, 0, 5, 0, 0],
]
K_LINE = [[1, 2, 3]]
K21 = np.zeros((7, 21), dtype=np.int64)
K21[:6, :18] = K18
K21[6, 18:] = K_LINE[0]

BRIEF = {
    "n21": {
        "rank": 7, "pivots": [0, 1, 2, 3, 5, 9, 18], "D": 6207, "hit_bad": 0,
        "nonzero_total": 823542,
        "R_phi": 0.9726393666136968, "R2": 0.6022595675936300,
        "R_J": 0.4528014371602049, "R_full": -0.2848833361462852,
        "E_a": 7.1240913873057004, "target": 4.1951110180131739,
        "C_full": 0.0200359387223896, "Z": 7.8321922181610724,
    }
}


def rref_kernel_enum(K, chunk=400000):
    """Exact enumeration of {d in {-1,0,1}^n : K d^T = 0 mod 7} by free coords.

    Independent of the MITM buildD: over F7 the RREF expresses each pivot
    coordinate uniquely from the free coordinates.
    """
    rr = L.rref_mod7(K)
    assert rr is not None
    R, piv = rr
    rk, n = R.shape
    free = [c for c in range(n) if c not in piv]
    F = len(free)
    total = 3 ** F
    coef = R[:, free].astype(np.int64)
    rows = []
    for st in range(0, total, chunk):
        en = min(st + chunk, total)
        idx = np.arange(st, en, dtype=np.int64)
        Xf = np.empty((en - st, F), dtype=np.int64)
        t = idx.copy()
        for j in range(F):
            Xf[:, j] = (t % 3) - 1
            t //= 3
        pv = (-(Xf @ coef.T)) % 7
        ok = np.all((pv == 0) | (pv == 1) | (pv == 6), axis=1)
        if not ok.any():
            continue
        X = np.zeros((int(ok.sum()), n), dtype=np.int8)
        pv_ok = pv[ok]
        pv_signed = np.where(pv_ok == 6, -1, pv_ok).astype(np.int8)
        for i, c in enumerate(piv):
            X[:, c] = pv_signed[:, i]
        X[:, free] = Xf[ok].astype(np.int8)
        rows.append(X)
    D = np.vstack(rows) if rows else np.zeros((0, n), dtype=np.int8)
    # convert signed -1 to mod7 symbol 6 for comparison with lib buildD
    Dsym = np.where(D == -1, 6, D).astype(np.int8)
    return Dsym, R, tuple(piv)


def main():
    result = {"started": time.strftime("%Y-%m-%d %H:%M:%S"), "brief": BRIEF}
    rr = L.rref_mod7(K21)
    check("rref_rank7", rr is not None and rr[0].shape == (7, 21))
    R, piv = rr
    check("pivots", tuple(piv) == (0, 1, 2, 3, 5, 9, 18), str(piv))
    check("K21_already_canonical", np.array_equal(R, K21 % 7))

    # 1. staged hitting on baseline
    t = time.time()
    staged = L.hitting_bad(R)
    check("hitting_staged_baseline_zero", staged == 0, f"bad={staged} sec={time.time()-t:.3f}")

    # 2. independent exact brute hitting over all 823542 nonzero coefficients
    t = time.time()
    brute = L.full_hitting_bad_brute(R)
    check("hitting_brute_baseline_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542,
          json.dumps(brute) + f" sec={time.time()-t:.3f}")

    # 3. cross-validate staged hitting vs brute on 3 random rank-7 matrices
    rng = np.random.default_rng(20261222)
    cv = []
    for i in range(3):
        M = rng.integers(0, 7, size=(7, 21))
        Rr, _ = L.rref_mod7(M)
        br = L.full_hitting_bad_brute(Rr)
        stg = L.hitting_bad(Rr)
        cv.append({"i": i, "brute": br, "staged": int(stg),
                   "agree": bool(br["bad"] == stg and br["bad"] > 0)})
    check("staged_hitting_matches_brute_on_random",
          all(c["agree"] for c in cv),
          "; ".join(f"{c['brute']['bad']}=={c['staged']}" for c in cv))

    # 4. D via MITM and via exact free-variable enumeration
    t = time.time()
    D_mitm, wt_mitm = L.buildD(R)
    t_mitm = time.time() - t
    check("D_mitm_size6207", len(D_mitm) == 6207, f"D={len(D_mitm)} sec={t_mitm:.3f}")
    t = time.time()
    D_enum, _, _ = rref_kernel_enum(R)
    t_enum = time.time() - t
    check("D_enum_size6207", len(D_enum) == 6207, f"D={len(D_enum)} sec={t_enum:.3f}")
    set_m = set(map(tuple, D_mitm.tolist()))
    set_e = set(map(tuple, D_enum.tolist()))
    check("D_mitm_equals_D_enum_sets", set_m == set_e,
          f"|mitm|={len(set_m)} |enum|={len(set_e)} symdiff={len(set_m ^ set_e)}")
    wt_enum = (D_enum != 0).sum(axis=1).astype(np.int8)
    # weight comparison aligned by set membership
    wm = {tuple(d): int(w) for d, w in zip(D_mitm.tolist(), wt_mitm.tolist())}
    we = {tuple(d): int(w) for d, w in zip(D_enum.tolist(), wt_enum.tolist())}
    check("D_weights_match", wm == we)
    check("D_contains_zero", tuple([0] * 21) in set_m)

    # 5. factor Cartesian product D18 x D3
    D18, R18, piv18 = rref_kernel_enum(np.array(K18, dtype=np.int64))
    check("D18_size2069_rank6", len(D18) == 2069 and R18.shape == (6, 18), f"D18={len(D18)} piv={piv18}")
    D3, _, _ = rref_kernel_enum(np.array(K_LINE, dtype=np.int64))
    check("D3_line_size3", len(D3) == 3, f"D3={len(D3)}")
    prod = set()
    for a in D18.tolist():
        for b in D3.tolist():
            prod.add(tuple(a + b))
    check("D21_equals_D18_x_D3", prod == set_m,
          f"|prod|={len(prod)} |D|={len(set_m)} symdiff={len(prod ^ set_m)}")

    # 6. stats: fast evaluator vs tensor_lib numpy trie vs scalar dict trie
    t = time.time()
    st_fast = L.stats_from_D(D_mitm, wt_mitm)
    t_fast = time.time() - t
    Dsigned = np.where(D_mitm == 6, -1, D_mitm).astype(np.int8)
    t = time.time()
    st_np = TL.trie_stats_np(Dsigned, wt_mitm, 21)
    t_np = time.time() - t
    t = time.time()
    st_ref = TL.trie_stats_ref(Dsigned, wt_mitm, 21)
    t_ref = time.time() - t
    keys = ["D_size", "Z", "Ea", "target", "C_full", "R2", "R_phi", "R_J", "R_full"]
    map_fast = {"D_size": st_fast["D"], "Z": st_fast["Z"], "Ea": st_fast["E_a"],
                "target": st_fast["target"], "C_full": st_fast["C_full"]}
    map_fast.update({k: st_fast[k] for k in ["R2", "R_phi", "R_J", "R_full"]})
    map_fast["E_a"] = map_fast["Ea"]
    diffs = {k: {"fast": map_fast[k], "np": st_np[k], "ref": st_ref[k]}
             for k in keys}
    max_d_fast_np = max(abs(map_fast[k] - st_np[k]) for k in keys)
    max_d_np_ref = max(abs(st_np[k] - st_ref[k]) for k in keys)
    check("stats_fast_equals_tensorlib_np", max_d_fast_np < 1e-12, f"maxdiff={max_d_fast_np:.3e}")
    check("stats_np_equals_scalar_ref", max_d_np_ref < 1e-12, f"maxdiff={max_d_np_ref:.3e}")
    for k in ["R_phi", "R2", "R_J", "R_full"]:
        dv = abs(map_fast[k] - BRIEF["n21"][k])
        print(f"  {k}: computed={map_fast[k]!r} brief={BRIEF['n21'][k]!r} |diff|={dv:.3e}")
        check(f"brief_match_{k}", dv < 1e-12, f"|diff|={dv:.3e}")
    for k, bk in [("Ea", "E_a"), ("target", "target"), ("C_full", "C_full"), ("Z", "Z")]:
        dv = abs(map_fast[k] - BRIEF["n21"][bk])
        print(f"  {bk}: computed={map_fast[k]!r} brief={BRIEF['n21'][bk]!r} |diff|={dv:.3e}")
        check(f"brief_match_{bk}", dv < 1e-11, f"|diff|={dv:.3e}")

    # EC/EL/EP per level equality
    Ephi_fast = st_fast["Ephi"]
    check("Ephi_levels_equal", max(abs(a - b) for a, b in zip(Ephi_fast, st_np["EP"])) < 1e-12)
    check("Eneg_levels_equal", max(abs(a - b) for a, b in zip(st_fast["Eneg"], st_np["EL"])) < 1e-12)
    check("EC_levels_equal", max(abs(a - b) for a, b in zip(st_fast["EC"], st_np["EC"])) < 1e-12)

    # 6b. factor stats and additivity
    D18sym = np.where(D18 == 6, 6, D18)  # already symbols 0,1,6 from enum? D18 from enum uses 0,1,6
    # rref_kernel_enum returns 0,1,6 symbols; weights
    wt18 = (D18 != 0).sum(axis=1).astype(np.int8)
    wt3 = (D3 != 0).sum(axis=1).astype(np.int8)
    st18 = L.stats_from_D(D18, wt18)  # n inferred 18; note weight table: n!=21 uses U1**wt float
    st3 = L.stats_from_D(D3, wt3)
    # For exact consistency use n-specific weights formula (U1 ** wt) both; target ln1u*Ea
    add = {}
    for k in ["R_phi", "R2", "R_J", "R_full", "E_a", "target"]:
        fv = st18[k] + st3[k]
        add[k] = {"factors_sum": fv, "full": map_fast[k], "diff": fv - map_fast[k]}
    check("factor_additivity",
          all(abs(v["diff"]) < 1e-12 for v in add.values()),
          "; ".join(f"{k}:{v['diff']:.2e}" for k, v in add.items()))
    check("D18_factor_stats_Rphi_matches_brief",
          abs(st18["R_phi"] - 0.8201487036600299) < 1e-12, repr(st18["R_phi"]))
    check("line_factor_stats_Rphi_matches_brief",
          abs(st3["R_phi"] - 0.1524906629536505) < 1e-12, repr(st3["R_phi"]))

    detail = {
        "checks": CHECKS, "all_pass": all(c["pass"] for c in CHECKS),
        "n_checks": len(CHECKS), "n_pass": sum(c["pass"] for c in CHECKS),
        "timings": {"fast_stats": t_fast, "trie_np": t_np, "trie_ref": t_ref,
                    "D_mitm": t_mitm, "D_enum": t_enum},
        "baseline": {
            "K": [[int(x) for x in row] for row in R.tolist()],
            "pivots": list(piv), "rank": 7,
            "D": len(D_mitm), "hit_bad": staged, "nonzero_total": brute["nonzero_total"],
            **map_fast,
            "brief": BRIEF["n21"],
            "stats_fast_vs_brief_diffs": {k: map_fast[k] - BRIEF["n21"][k]
                                           for k in ["R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"]},
            "factor_stats": {
                "n18_D2069": {k: st18[k] for k in ["D", "Z", "E_a", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]},
                "line_123": {k: st3[k] for k in ["D", "Z", "E_a", "target", "C_full", "R_phi", "R2", "R_J", "R_full"]},
            },
            "additivity": add,
            "Ephi_levels": Ephi_fast, "Eneg_levels": st_fast["Eneg"], "EC_levels": st_fast["EC"],
        },
        "elapsed_sec": round(time.time() - T0, 2),
        "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    L.save_json(OUT / "01_baseline_verification.json", detail)
    print(f"DONE pass={detail['n_pass']}/{detail['n_checks']} elapsed={detail['elapsed_sec']}s", flush=True)
    return 0 if detail["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
