#!/usr/bin/env python3
r"""01_verify_baseline.py -- Phase73 Pod E w2 independent exact verification of
the n21 D7317 rank-7 hitting baseline (late Phase72 w1 witness).

Checks (all computed from the printed canonical RREF rows, nothing trusted):
  1. shape 7x21 over F7, RREF rank 7, pivots [0,1,2,3,4,8,12], input already RREF.
  2. staged hitting bad == 0.
  3. independent full int16 brute over all 823542 nonzero coefficient vectors:
     bad == 0.
  4. exact signed kernel D via 10+11 meet-in-the-middle: |D| == 7317.
  5. independent free-variable enumeration over 3^(21-7)=3^14 tuples: D set
     and Hamming weights equal the MITM D.
  6. stats exact: n21_lib.stats_from_D vs tensor_lib.trie_stats_np vs
     tensor_lib.trie_stats_ref, agreement < 1e-10 on all reported metrics.
  7. range checks against the brief floats (.9694505041325705-.9694505041328538,
     R2 .610968499084, RJ .448792456566, Rfull -.419082599290,
     Ea 7.405797397545, target 4.360997153262,
     Cfull .019411015709757, Z 7.832192218161074).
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

# Canonical RREF identity rows of n21 D7317 (Phase73 brief / Phase72 synthesis)
BASE_K = [
    [1, 0, 0, 0, 0, 0, 0, 1, 0, 4, 0, 0, 0, 1, 2, 0, 0, 5, 3, 0, 0],
    [0, 1, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 3],
    [0, 0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 6, 0, 0, 0, 0, 2, 3, 0],
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 5, 5, 0, 0, 0, 0, 0],
    [0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 2, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 0, 0, 0, 4, 0, 0, 0, 0],
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 5, 0, 0, 0, 0, 0, 3, 0],
]
BRIEF = {
    "R_phi_lo": 0.9694505041325705,
    "R_phi_hi": 0.9694505041328538,
    "R2": 0.610968499084,
    "R_J": 0.448792456566,
    "R_full": -0.419082599290,
    "E_a": 7.405797397545,
    "target": 4.360997153262,
    "C_full": 0.019411015709757,
    "Z": 7.832192218161074,
}


def rref_kernel_enum(K, chunk=400000):
    """Independent enumeration of the signed kernel d in {0,1,6}^21 with
    K d^T = 0 mod 7, via the RREF free variables (3^14 tuples)."""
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

    K = np.array(BASE_K, dtype=np.int64) % 7
    check("input_shape_7x21", K.shape == (7, 21), str(K.shape))
    rr = L.rref_mod7(K)
    check("rref_rank7", rr is not None)
    R, piv = rr
    check("pivots_expected", tuple(piv) == (0, 1, 2, 3, 4, 8, 12), str(piv))
    check("input_is_canonical_rref", np.array_equal(R, K),
          f"max_abs_diff={int(np.abs(R - K).max())}")
    # identity block at pivots
    check("pivot_identity_block", np.array_equal(K[:, list(piv)], np.eye(7, dtype=np.int64)))
    # rank of K exactly 7 also by direct rank helper of search_util (independent elimination)
    import search_util as U
    check("rank_mod7_searchutil_7", U.rank_mod7(K) == 7, str(U.rank_mod7(K)))

    bad_staged = L.hitting_bad(R)
    check("staged_hitting_bad0", bad_staged == 0, f"bad={bad_staged}")
    t = time.time()
    brute = L.full_hitting_bad_brute(R)
    t_brute = time.time() - t
    check("brute_hitting_bad0_of_823542",
          brute["bad"] == 0 and brute["nonzero_total"] == 823542,
          json.dumps(brute) + f" ({t_brute:.1f}s)")

    t = time.time()
    Dm, wtm = L.buildD(R)
    t_mitm = time.time() - t
    check("D_mitm_len_7317", len(Dm) == 7317, f"|D|={len(Dm)} ({t_mitm:.1f}s)")
    check("D_contains_zero_weight0", int(wtm[0]) == 0 and int(np.all(Dm[0] == 0)),
          f"wt0={int(wtm[0])}")

    t = time.time()
    De = rref_kernel_enum(R)
    t_enum = time.time() - t
    set_m = set(map(tuple, Dm.tolist()))
    set_e = set(map(tuple, De.tolist()))
    check("D_mitm_equals_freevar_enum_sets", set_m == set_e,
          f"|mitm|={len(set_m)} |enum|={len(set_e)} symdiff={len(set_m ^ set_e)} ({t_enum:.1f}s)")
    wte = (De != 0).sum(axis=1).astype(np.int8)
    wm = {tuple(d): int(w) for d, w in zip(Dm.tolist(), wtm.tolist())}
    we = {tuple(d): int(w) for d, w in zip(De.tolist(), wte.tolist())}
    check("D_weights_match", wm == we)

    t = time.time()
    st = L.stats_from_D(Dm, wtm)
    t_fast = time.time() - t
    Ds = np.where(Dm == 6, -1, Dm).astype(np.int8)
    t = time.time(); st_np = TL.trie_stats_np(Ds, wtm, 21); t_np = time.time() - t
    t = time.time(); st_ref = TL.trie_stats_ref(Ds, wtm, 21); t_ref = time.time() - t
    pairs = [(st["R_phi"], st_np["R_phi"]), (st["R2"], st_np["R2"]),
             (st["R_J"], st_np["R_J"]), (st["R_full"], st_np["R_full"]),
             (st["E_a"], st_np["Ea"]), (st["target"], st_np["target"]),
             (st["C_full"], st_np["C_full"]), (st["Z"], st_np["Z"])]
    max_fast_np = max(abs(a - b) for a, b in pairs)
    pairs_ref = [(st["R_phi"], st_ref["R_phi"]), (st["R2"], st_ref["R2"]),
                 (st["R_J"], st_ref["R_J"]), (st["R_full"], st_ref["R_full"]),
                 (st["E_a"], st_ref["Ea"]), (st["target"], st_ref["target"]),
                 (st["C_full"], st_ref["C_full"]), (st["Z"], st_ref["Z"])]
    max_fast_ref = max(abs(a - b) for a, b in pairs_ref)
    max_np_ref = max(abs(a - b) for a, b in [(st_np["R_phi"], st_ref["R_phi"]),
                                             (st_np["R2"], st_ref["R2"]),
                                             (st_np["R_J"], st_ref["R_J"]),
                                             (st_np["R_full"], st_ref["R_full"])])
    check("stats_fast_equals_tensorlib_np", max_fast_np < 1e-10,
          f"maxdiff={max_fast_np:.3e} (tol 1e-10)")
    check("stats_fast_equals_scalar_ref", max_fast_ref < 1e-10,
          f"maxdiff={max_fast_ref:.3e} (tol 1e-10; summation order)")
    check("stats_np_equals_scalar_ref", max_np_ref < 1e-10,
          f"maxdiff={max_np_ref:.3e} (tol 1e-10)")

    # brief float range checks
    rphi = st["R_phi"]
    tol = 1e-9
    check("R_phi_in_brief_range", BRIEF["R_phi_lo"] - tol <= rphi <= BRIEF["R_phi_hi"] + tol,
          f"computed={rphi!r} brief=[{BRIEF['R_phi_lo']!r},{BRIEF['R_phi_hi']!r}] "
          f"delta_lo={rphi - BRIEF['R_phi_lo']:.3e}")
    for k, bk in [("R2", "R2"), ("R_J", "R_J"), ("R_full", "R_full"),
                  ("E_a", "E_a"), ("target", "target"), ("C_full", "C_full"),
                  ("Z", "Z")]:
        v = st[k]
        check(f"brief_match_{k}", abs(v - BRIEF[bk]) <= 1e-8,
              f"computed={v!r} brief={BRIEF[bk]!r} diff={v - BRIEF[bk]:.3e}")
    check("R_phi_positive", rphi > 0, f"R_phi={rphi!r}")
    check("R2_positive", st["R2"] > 0, f"R2={st['R2']!r}")
    check("D_not_baseline_6207", len(Dm) != 6207, f"|D|={len(Dm)}")

    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p73-w2",
        "baseline_label": "n21 D7317 rank7 pivots[0,1,2,3,4,8,12]",
        "K": [[int(x) for x in row] for row in R.tolist()],
        "checks": checks,
        "n_checks": len(checks),
        "n_pass": sum(1 for c in checks if c["pass"]),
        "all_pass": all(c["pass"] for c in checks),
        "D": int(len(Dm)),
        "rank": 7,
        "pivots": list(map(int, piv)),
        "hit_bad_staged": int(bad_staged),
        "brute": brute,
        "stats": {k: st[k] for k in ["D", "Z", "E_a", "target", "C_full",
                                     "R_phi", "R2", "R_J", "R_full"]},
        "stats_hex": {k: float(st[k]).hex() for k in ["R_phi", "R2", "R_J", "R_full", "Z"]},
        "tensorlib_np_stats": {k: st_np[k] for k in st_np},
        "tensorlib_ref_stats": {k: st_ref[k] for k in st_ref if not isinstance(st_ref[k], list)},
        "maxdiff_fast_np": max_fast_np,
        "maxdiff_fast_ref": max_fast_ref,
        "brief": BRIEF,
        "timings": {"brute": t_brute, "D_mitm": t_mitm, "D_enum": t_enum,
                    "stats_fast": t_fast, "trie_np": t_np, "trie_ref": t_ref},
        "elapsed_sec": round(time.time() - t0, 2),
    }
    # keep output lean: drop per-level arrays from stats copies
    L.save_json(OUT / "01_baseline_verification.json", out)
    print(f"DONE all_pass={out['all_pass']} pass={out['n_pass']}/{out['n_checks']} "
          f"R_phi={rphi!r} R2={st['R2']!r} D={len(Dm)} elapsed={out['elapsed_sec']}s")
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
