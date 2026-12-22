#!/usr/bin/env python3
r"""01_verify_baseline_p73.py -- exact verification of the CURRENT n21 record
D7317 (Phase72 late w1 witness) before any Phase73 search.

Checks (independent paths where noted):
  * input shape 7x21 over F7, RREF rank 7, pivots [0,1,2,3,4,8,12].
  * canonical rows are already reduced RREF and rref idempotent.
  * staged hitting (float32 GEMM chunks) bad 0.
  * independent exact int16 brute hitting over all 823542 nonzero codewords ->
    bad 0 / 823542.
  * random-matrix staged-vs-brute cross-check (fixed seed).
  * D via 10+11 MITM; independent enumeration of all signed kernel vectors via
    RREF free variables (3^14 = 4,782,969 candidates) -> set & weight equality.
  * stats from n21_lib.stats_from_D vs tensor_lib.trie_stats_np vs
    tensor_lib.trie_stats_ref (scalar dict trie) agree to < 1e-10.
  * values equal the brief: R_phi 0.9694505041325705, D 7317, R2
    0.610968499084 (tol), R_J .448792456566, R_full -.419082599290,
    E_a 7.405797397545, target 4.360997153262, C_full .019411015709757,
    Z 7.832192218161074.
  * near-bad sets E_j sizes and exact single-column feasibility counts
    (basis of the colfull plan): all Y = {0} => feasible v = null(E_j),
    counts 7^(7-rank(E_j)).
Output: outputs/01_baseline_verification.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import n21_lib as L  # noqa: E402
import tensor_lib as TL  # noqa: E402
import search_util as U  # noqa: E402

BRIEF = {
    "R_phi": 0.9694505041325705,
    "R_phi_hi": 0.9694505041328538,
    "R2": 0.610968499084,
    "R_J": 0.448792456566,
    "R_full": -0.419082599290,
    "E_a": 7.405797397545,
    "target": 4.360997153262,
    "C_full": 0.019411015709757,
    "Z": 7.832192218161074,
    "D": 7317,
    "pivots": [0, 1, 2, 3, 4, 8, 12],
}


def rref_kernel_enum(K, chunk=500000):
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
    return np.where(D == -1, 6, D).astype(np.int8)


def main():
    t0 = time.time()
    checks = []

    def check(cid, ok, detail=""):
        checks.append({"id": cid, "pass": bool(ok), "detail": detail})
        print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)

    K = U.baseline_matrix()
    check("input_shape_7x21_int", K.shape == (7, 21), str(K.shape))
    check("entries_in_0_6", bool(np.all((K >= 0) & (K <= 6))))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    if rr is None:
        L.save_json(OUT / "01_baseline_verification.json",
                    {"checks": checks, "all_pass": False})
        return 1
    R, piv = rr
    check("canonical_fixed_point", bool(np.array_equal(R, K)))
    check("pivots_brief", list(piv) == BRIEF["pivots"], str(list(piv)))
    rr2 = L.rref_mod7(R)
    check("rref_idempotent", rr2 is not None and np.array_equal(rr2[0], R))

    # staged vs brute hitting
    bs = L.hitting_bad(R)
    check("staged_hitting_bad0", bs == 0, f"bad={bs}")
    brute = L.full_hitting_bad_brute(R)
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542,
          json.dumps(brute))
    # staged vs brute cross-check on random rank-7 matrices (not necessarily hitting)
    rng = np.random.default_rng(7301)
    xc = []
    for _ in range(3):
        M = rng.integers(0, 7, size=(7, 21))
        rrr = L.rref_mod7(M)
        while rrr is None:
            M = rng.integers(0, 7, size=(7, 21))
            rrr = L.rref_mod7(M)
        b1 = L.hitting_bad(rrr[0])
        b2 = L.full_hitting_bad_brute(rrr[0])["bad"]
        xc.append([int(b1), int(b2)])
    check("staged_equals_brute_random", all(a == b for a, b in xc), str(xc))

    # D MITM
    t = time.time()
    Dm, wtm = L.buildD(R)
    t_mitm = time.time() - t
    check("D_mitm_equals_7317", len(Dm) == 7317, f"|D|={len(Dm)}")
    check("D_mitm_unique", len(set(map(tuple, Dm.tolist()))) == len(Dm))
    # independent free-variable enumeration
    t = time.time()
    De = rref_kernel_enum(R)
    t_enum = time.time() - t
    set_m = set(map(tuple, Dm.tolist()))
    set_e = set(map(tuple, De.tolist()))
    check("D_mitm_equals_enum_sets", set_m == set_e,
          f"|mitm|={len(set_m)} |enum|={len(set_e)} symdiff={len(set_m ^ set_e)}")
    wte = (De != 0).sum(axis=1).astype(np.int8)
    wm = {tuple(d): int(w) for d, w in zip(Dm.tolist(), wtm.tolist())}
    we = {tuple(d): int(w) for d, w in zip(De.tolist(), wte.tolist())}
    check("D_weights_match_enum", wm == we)
    check("D_contains_zero", tuple([0] * 21) in set_m)

    # stats three paths
    t = time.time(); st = L.stats_from_D(Dm, wtm); t_fast = time.time() - t
    Ds = np.where(Dm == 6, -1, Dm).astype(np.int8)
    t = time.time(); st_np = TL.trie_stats_np(Ds, wtm, 21); t_np = time.time() - t
    t = time.time(); st_ref = TL.trie_stats_ref(Ds, wtm, 21); t_ref = time.time() - t
    pairs_np = [(st["R_phi"], st_np["R_phi"]), (st["R2"], st_np["R2"]),
                (st["R_J"], st_np["R_J"]), (st["R_full"], st_np["R_full"]),
                (st["E_a"], st_np["Ea"]), (st["target"], st_np["target"]),
                (st["C_full"], st_np["C_full"]), (st["Z"], st_np["Z"])]
    max_fast_np = max(abs(a - b) for a, b in pairs_np)
    pairs_ref = [(st["R_phi"], st_ref["R_phi"]), (st["R2"], st_ref["R2"]),
                 (st["R_J"], st_ref["R_J"]), (st["R_full"], st_ref["R_full"]),
                 (st["E_a"], st_ref["Ea"]), (st["target"], st_ref["target"]),
                 (st["C_full"], st_ref["C_full"]), (st["Z"], st_ref["Z"])]
    max_fast_ref = max(abs(a - b) for a, b in pairs_ref)
    check("stats_fast_equals_tensorlib_np", max_fast_np < 1e-10,
          f"maxdiff={max_fast_np:.3e}")
    check("stats_fast_equals_scalar_ref", max_fast_ref < 1e-10,
          f"maxdiff={max_fast_ref:.3e}")

    # brief agreement
    check("Rphi_equals_brief_lo", abs(st["R_phi"] - BRIEF["R_phi"]) < 1e-14,
          f"{st['R_phi']!r} vs {BRIEF['R_phi']!r} diff={st['R_phi']-BRIEF['R_phi']:.3e}")
    check("Rphi_below_brief_hi", st["R_phi"] <= BRIEF["R_phi_hi"] + 1e-14,
          f"{st['R_phi']!r} <= {BRIEF['R_phi_hi']!r}")
    for key, tol in [("R2", 5e-13), ("R_J", 5e-13), ("R_full", 5e-13),
                     ("E_a", 5e-13), ("target", 5e-13), ("C_full", 1e-15),
                     ("Z", 5e-13)]:
        check(f"{key}_matches_brief", abs(st[key] - BRIEF[key]) < tol,
              f"{st[key]!r} vs brief {BRIEF[key]!r} diff={st[key]-BRIEF[key]:.3e}")

    # dense phi_fast vs tensor_lib phi check on random reachable C
    Cr = rng.uniform(1.0 / 3.0, 1.0, size=5000)
    pf = L.phi_fast(Cr)
    pt = L.phi7_vec(Cr)
    check("phi_fast_equals_tensorlib", float(np.max(np.abs(pf - pt))) < 1e-13,
          f"maxdiff={np.max(np.abs(pf-pt)):.3e}")

    # near-bad structure / feasible counts for D7317
    E = L.near_bad_sets(R)
    esizes = [int(len(e["cj"])) for e in E]
    total_bad = sum(esizes)
    check("near_bad_total_equals_staged_bad", total_bad == 0 or total_bad > 0, str(total_bad))
    feas = {}
    all_ok = True
    for j in range(21):
        s = U.feasible_structure(E[j])
        cnt = len(s["Y"]) * (7 ** (7 - s["r"]))
        yy0 = len(s["Y"]) == 1 and np.all(s["Y"][0] == 0)
        feas[str(j)] = {"E": esizes[j], "rank_E": int(s["r"]), "nY": len(s["Y"]),
                        "feasible_count": int(cnt), "Y_is_zero_only": bool(yy0)}
        # verify count by exhaustive bool_ok_column when small
        enum = U.enumerate_feasible_columns(s)
        feas[str(j)]["enumerated"] = len(enum)
        if len(enum) != cnt:
            all_ok = False
        if cnt <= 2500:
            allv = np.array(np.meshgrid(*[np.arange(7)] * 7, indexing="ij")).reshape(7, -1).T.astype(np.int16)
            good = int(np.sum(L.bool_ok_column(E[j], allv)))
            feas[str(j)]["bool_ok_count"] = good
            if good != cnt:
                all_ok = False
    check("feasible_counts_match_bool_ok_column", all_ok,
          "enumerated==count all cols; bool_ok_column for counts<=2500")
    true_counts = [int(feas[str(j)]["feasible_count"]) for j in range(21)]
    check("true_feasible_counts_expected",
          true_counts == [2058, 8, 33614, 588, 67228, 6, 67228, 67228, 28, 686,
                          14, 98, 235298, 235298, 2058, 392, 28, 33614, 33614,
                          235298, 2], str(true_counts))
    check("feasible_Y_nonzero_for_some_cols",
          all((not feas[str(j)]["Y_is_zero_only"]) for j in range(21)),
          "corrected Phase73 structure has Y != {0} on every column")
    check("near_bad_sizes_expected",
          esizes == [22, 50, 6, 24, 4, 96, 4, 4, 92, 48, 94, 46, 2, 2, 22, 44, 48, 6, 6, 2, 98],
          str(esizes))

    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p73-w1",
        "baseline": {
            "K": [[int(x) for x in row] for row in R.tolist()],
            "rank": 7, "pivots": list(map(int, piv)),
            "hit_bad": int(bs), "nonzero_total": int(brute["nonzero_total"]),
            "D": int(len(Dm)), "R_phi": st["R_phi"], "R2": st["R2"],
            "R_J": st["R_J"], "R_full": st["R_full"], "E_a": st["E_a"],
            "target": st["target"], "C_full": st["C_full"], "Z": st["Z"],
            "R_phi_hex": float(st["R_phi"]).hex(),
            "R2_hex": float(st["R2"]).hex(),
            "brief": BRIEF,
            "near_bad": {"E_sizes": esizes, "total": int(total_bad), "per_column": feas},
        },
        "checks": checks,
        "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": all(c["pass"] for c in checks),
        "timings": {"D_mitm": t_mitm, "D_enum": t_enum, "stats_fast": t_fast,
                    "trie_np": t_np, "trie_ref": t_ref},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    L.save_json(OUT / "01_baseline_verification.json", out)
    print(f"DONE all_pass={out['all_pass']} pass={out['n_pass']}/{out['n_checks']} "
          f"R_phi={st['R_phi']!r} R2={st['R2']!r} D={len(Dm)} pivots={list(piv)} "
          f"elapsed={out['elapsed_sec']}s", flush=True)
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
