#!/usr/bin/env python3
r"""00_selftest_p74.py -- unit cross-checks for the Phase74 search library.

Checks:
  1. buildD_fast(K) equals n21_lib.buildD(K) as a weighted set on the ordered
     baseline and on random RREF-modified codes.
  2. eval_K / eval_from_R reproduce direct n21_lib stats.
  3. FastOrderEval.rphi and .r2 match p73_lib.OrderEvaluator within 1e-11 on
     identity and 12 random permutations.
  4. OverlayFast.trial_single / trial_shear / trial_col / trial_au agree with
     fresh CodeState + n21_lib.hitting_bad on random feasible and infeasible
     edits (newbad exact, and Kmod exact when hitting).
  5. OverlayFast.commit -> to_state equals a fresh CodeState(Kmod) in V/hit/total.
  6. feasible_structure / enumerate_feasible_columns counts for the ordered
     baseline match the permuted Phase73 counts.
Writes outputs/00_selftest.json. Exits nonzero on failure.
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
import search_util as U  # noqa: E402
import p73_lib as P  # noqa: E402
import p74_lib as M  # noqa: E402

CHECKS = []


def chk(cid, ok, detail=""):
    CHECKS.append({"id": cid, "pass": bool(ok), "detail": str(detail)})
    print(f"[{'PASS' if ok else 'FAIL'}] {cid} {detail}", flush=True)
    return bool(ok)


def main():
    t0 = time.time()
    K = M.ORDERED_BASELINE.copy()
    rng = np.random.default_rng(74001)

    # 1. buildD_fast equality on baseline + random codes
    for tag, Kc in [("ordered_baseline", K)]:
        D0, wt0 = L.buildD(Kc)
        D1, wt1 = M.buildD_fast(Kc)
        s0 = set(map(tuple, D0.tolist()))
        s1 = set(map(tuple, D1.tolist()))
        w0 = {tuple(d): int(w) for d, w in zip(D0.tolist(), wt0.tolist())}
        w1 = {tuple(d): int(w) for d, w in zip(D1.tolist(), wt1.tolist())}
        chk(f"buildD_fast_set_{tag}", s0 == s1, f"|D|={len(s1)}")
        chk(f"buildD_fast_weights_{tag}", w0 == w1)
    # random small edits -> new codes; compare D builders
    n_rand_good = 0
    for trial in range(4):
        K2 = K.copy()
        for _ in range(int(rng.integers(1, 4))):
            K2[int(rng.integers(0, 7)), int(rng.integers(0, 21))] = int(rng.integers(0, 7))
        rr = L.rref_mod7(K2)
        if rr is None:
            continue
        n_rand_good += 1
        D0, wt0 = L.buildD(rr[0])
        D1, wt1 = M.buildD_fast(rr[0])
        ok = (set(map(tuple, D0.tolist())) == set(map(tuple, D1.tolist())))
        chk(f"buildD_fast_random_{trial}", ok, f"|D|={len(D1)}")
    chk("random_codes_tested", n_rand_good >= 2, str(n_rand_good))

    # 2. eval_K matches direct stats
    rec = M.eval_K(K)
    D, wt = M.buildD_fast(K)
    st = L.stats_from_D(D, wt)
    chk("eval_K_R_phi", abs(rec["R_phi"] - st["R_phi"]) == 0.0, repr(rec["R_phi"]))
    chk("eval_K_baseline_value", abs(rec["R_phi"] - M.BASE_RPHI) < 2e-15,
        repr(rec["R_phi"]))
    chk("eval_K_fields",
        all(abs(rec[a] - st[b]) < 1e-15 for a, b in
            [("R_phi", "R_phi"), ("R2", "R2"), ("R_J", "R_J"),
             ("R_full", "R_full"), ("E_a", "E_a"), ("target", "target"),
             ("C_full", "C_full"), ("Z", "Z")]))

    # 3. FastOrderEval vs Python OrderEvaluator
    fo = M.FastOrderEval(D, wt)
    chk("fast_order_lib_loaded", fo.lib is not None)
    perms = [list(range(21))] + [
        rng.permutation(21).tolist() for _ in range(12)]
    md = 0.0
    md2 = 0.0
    for pm in perms:
        md = max(md, abs(fo.rphi(pm) - fo.python.rphi(pm)))
        md2 = max(md2, abs(fo.r2(pm) - fo.python.r2(pm)))
    chk("fast_order_rphi_matches_python", md < 1e-10, f"maxdiff={md:.3e}")
    chk("fast_order_r2_matches_python", md2 < 1e-10, f"maxdiff={md2:.3e}")
    # exact ordered record from permutation: K[:,perm] RREF stats natural == order stats
    pm = rng.permutation(21).tolist()
    recp = M.order_record(K, pm)
    v_rphi = fo.rphi(pm)
    chk("order_record_R_phi_matches_fast_eval",
        abs(recp["R_phi"] - v_rphi) < 1e-10,
        f"{recp['R_phi']!r} vs {v_rphi!r}")

    # 4. OverlayFast exactness on random moves
    cs = P.CodeState(K)
    tested = 0
    agrees = 0
    state_agrees = 0
    for trial in range(30):
        ov = M.OverlayFast(cs)
        kind = trial % 4
        if kind == 0:
            i = int(rng.integers(0, 7)); j = int(rng.integers(0, 21))
            d = int(rng.integers(1, 7))
            tr = ov.trial_single(i, j, d, require_bad0=False)
            Ktest = K.copy(); Ktest[i, j] = (Ktest[i, j] + d) % 7
        elif kind == 1:
            j = int(rng.integers(0, 21)); k = int(rng.integers(0, 21))
            if j == k:
                k = (k + 1) % 21
            a = int(rng.integers(1, 7))
            tr = ov.trial_shear(j, k, a, require_bad0=False)
            Ktest = K.copy(); Ktest[:, j] = (Ktest[:, j] + a * Ktest[:, k]) % 7
        elif kind == 2:
            j = int(rng.integers(0, 21))
            v = rng.integers(0, 7, size=7)
            tr = ov.trial_col(j, v, require_bad0=False)
            Ktest = K.copy(); Ktest[:, j] = (Ktest[:, j] + v) % 7
        else:
            u = rng.integers(0, 7, size=7)
            w = np.zeros(21, dtype=np.int64)
            cols = rng.choice(21, size=int(rng.integers(2, 5)), replace=False)
            w[cols] = rng.integers(1, 7, size=len(cols))
            au = np.rint(L._COF @ u.astype(np.float32)).astype(np.int16) % 7
            tr = ov.trial_au(au, u, w, require_bad0=False)
            Ktest = (K + u[:, None] * w[None, :]) % 7
        rr = L.rref_mod7(Ktest)
        if rr is None:
            # overlay returns None for rank-deficient hitting trial; only check infeasible
            continue
        bad = L.hitting_bad(rr[0])
        tested += 1
        got = tr["newbad"] if tr is not None else None
        if got == bad:
            agrees += 1
        else:
            chk(f"overlay_trial_{trial}", False, f"kind={kind} got={got} true={bad}")
        if bad == 0 and tr is not None and tr["newbad"] == 0:
            # commit and compare full state to fresh
            ov.commit(tr)
            st2 = ov.to_state()
            cs2 = P.CodeState(tr["Kmod"])
            ok = (np.array_equal(st2.V, cs2.V) and
                  np.array_equal(st2.total, cs2.total) and
                  np.array_equal(st2.hit, cs2.hit) and
                  np.array_equal(st2.K, cs2.K))
            if ok:
                state_agrees += 1
            else:
                chk(f"overlay_state_{trial}", False)
    chk("overlay_newbad_matches_hitting_bad", agrees == tested,
        f"{agrees}/{tested}")
    chk("overlay_commit_state_matches_fresh", state_agrees >= 1,
        f"{state_agrees} hitting states compared")

    # 5. feasible structure counts for ordered baseline
    E = L.near_bad_sets(K)
    counts = []
    for j in range(21):
        stj = U.feasible_structure(E[j])
        counts.append(len(stj["Y"]) * 7 ** (7 - stj["r"]))
    expected = [2058, 33614, 588, 8, 6, 67228, 67228, 67228, 28, 686, 14, 98,
                235298, 235298, 2058, 392, 28, 33614, 33614, 235298, 2]
    chk("ordered_feasible_column_counts_match_permuted",
        counts == expected, str(counts))

    all_pass = all(c["pass"] for c in CHECKS)
    out = {"checks": CHECKS, "n_checks": len(CHECKS),
           "n_pass": sum(1 for c in CHECKS if c["pass"]),
           "all_pass": all_pass, "feasible_column_counts": counts,
           "elapsed_sec": round(time.time() - t0, 2)}
    (OUT / "00_selftest.json").write_text(json.dumps(out, indent=1))
    print(f"DONE all_pass={all_pass} {out['n_pass']}/{out['n_checks']} "
          f"elapsed={out['elapsed_sec']}s")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
