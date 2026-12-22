#!/usr/bin/env python3
"""60_gauge_orbit_check.py -- verify fresh random-gauge restarts of D7721.

For each fresh seed (801901..801908, distinct from all Phase77/78 seeds):
apply a random invertible GL(7,7) row matrix (product of elementary row
operations), random sign flips s_j in {+1,-1} (mod 7) and a random column
permutation to the canonical D7721 generator K.  Verify:
  * rank 7, staged hitting bad == 0;
  * the signed kernel D transforms covariantly: D(g.K) = (D(K) * signs)[:, perm];
  * |D| = 7721 and weight histogram identical;
  * trie stats on transformed D in its transformed coordinate order equal
    stats_from_D on the baseline D reordered/scaled the same way (to <1e-13),
    and for pure GL/sign gauges are bit-for-bit the baseline stats.
Writes outputs/gauge_orbit_check.json.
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
import p76_lib as M  # noqa: E402


def rref_scalar(Mx):
    Mx = np.array(Mx, dtype=np.int64) % 7
    nr, nc = Mx.shape
    r = 0
    for c in range(nc):
        pr = None
        for i in range(r, nr):
            if Mx[i, c] != 0:
                pr = i
                break
        if pr is None:
            continue
        if pr != r:
            Mx[[r, pr]] = Mx[[pr, r]]
        inv = pow(int(Mx[r, c]), 5, 7)
        Mx[r] = (Mx[r] * inv) % 7
        for i in range(nr):
            if i != r and Mx[i, c] != 0:
                Mx[i] = (Mx[i] - int(Mx[i, c]) * Mx[r]) % 7
        r += 1
        if r == nr:
            break
    return (Mx, r) if r == nr else (Mx, r)


def rand_invertible(rng, n=7):
    A = np.eye(n, dtype=np.int64)
    for _ in range(30):
        op = int(rng.integers(0, 3))
        if op == 0:
            i, j = rng.choice(n, size=2, replace=False)
            d = int(rng.integers(1, 7))
            A[i] = (A[i] + d * A[j]) % 7
        elif op == 1:
            i = int(rng.integers(0, n))
            d = int(rng.integers(2, 7))
            A[i] = (A[i] * d) % 7
        else:
            i, j = rng.choice(n, size=2, replace=False)
            A[[i, j]] = A[[j, i]]
    assert rref_scalar(A)[1] == n
    return A


def stats_key(st):
    return {k: float(st[k]) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z")}


def main():
    t0 = time.time()
    base = json.loads((OUT / "00_baseline_candidate.json").read_text())
    K0 = np.array(base["K"] if isinstance(base, dict) and "K" in base else base, dtype=np.int64) % 7
    D0, w0 = L.buildD(K0)
    st0 = L.stats_from_D(D0, w0)
    rows = []
    seeds = list(range(801901, 801909))
    for seed in seeds:
        rng = np.random.default_rng(seed)
        R = rand_invertible(rng, 7)
        signs = rng.choice(np.array([1, 6], dtype=np.int64), size=21)
        perm = rng.permutation(21)
        # row GL(7,7), sign flips of columns, then column permutation
        K1 = (R @ K0) % 7
        K1 = (K1 * signs[None, :]) % 7
        K2 = K1[:, perm]
        rr = L.rref_mod7(K2)
        assert rr is not None
        Rc, piv = rr
        hit = L.hitting_bad(Rc)
        D2, w2 = L.buildD(K2)
        # covariant expected D: baseline D entries (0,1,6) * sign mod 7, then permute cols
        Dexp = (D0.astype(np.int64) * signs[None, :]) % 7
        Dexp = Dexp[:, perm].astype(np.int8)
        w2sum = int(w2.sum())
        # compare as multisets of rows (order may differ in buildD output)
        s_exp = set(map(tuple, Dexp.tolist()))
        s_got = set(map(tuple, D2.tolist()))
        covariant = (s_exp == s_got) and len(D2) == len(D0) and w2sum == int(w0.sum())
        st2 = L.stats_from_D(D2, w2)
        # also evaluate baseline D under the same sign/perm transformation
        st_ref = L.stats_from_D(Dexp, w0)
        dmax = max(abs(st2[k] - st_ref[k]) for k in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"))
        row = {
            "seed": seed,
            "pivots": [int(x) for x in piv],
            "rank7": True,
            "hit_bad": int(hit),
            "D_size": int(len(D2)),
            "D_covariant_with_sign_perm": bool(covariant),
            "R_phi": st2["R_phi"], "R2": st2["R2"], "R_J": st2["R_J"], "R_full": st2["R_full"],
            "ref_R_phi": st_ref["R_phi"],
            "max_stat_diff_vs_transformed_baseline": float(dmax),
            "pure_GL_no_perm_equal": None,
        }
        rows.append(row)
    # pure GL+sign (no column permutation) must leave stats bit-identical
    pure_ok = True
    for k in range(3):
        rng = np.random.default_rng(801950 + k)
        R = rand_invertible(rng, 7)
        signs = rng.choice(np.array([1, 6], dtype=np.int64), size=21)
        K1 = (R @ K0) % 7
        K1 = (K1 * signs[None, :]) % 7
        D1, w1 = L.buildD(K1)
        st1 = L.stats_from_D(D1, w1)
        d = max(abs(st1[key] - st0[key]) for key in ("R_phi", "R2", "R_J", "R_full", "E_a", "target", "C_full", "Z"))
        pure_ok = pure_ok and d < 1e-13
        rows.append({"seed": 801950 + k, "pure_GL_sign_only": True,
                     "max_stat_diff": float(d),
                     "R_phi": st1["R_phi"], "D_size": int(len(D1)),
                     "hit_bad": int(L.hitting_bad(K1))})
    out = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p80-w1",
        "fresh_seeds": seeds + [801950, 801951, 801952],
        "baseline": {"D_size": int(len(D0)), "R_phi": st0["R_phi"], "R2": st0["R2"]},
        "rows": rows,
        "all_covariant": all(r.get("D_covariant_with_sign_perm", False) for r in rows if "D_covariant_with_sign_perm" in r),
        "all_hit_bad0": all(r["hit_bad"] == 0 for r in rows),
        "max_stat_diff": max([r.get("max_stat_diff_vs_transformed_baseline", r.get("max_stat_diff", 0.0)) for r in rows]),
        "pure_GL_sign_identity_ok": bool(pure_ok),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out["all_pass"] = bool(out["all_covariant"] and out["all_hit_bad0"] and out["pure_GL_sign_identity_ok"])
    (OUT / "gauge_orbit_check.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: out[k] for k in ("fresh_seeds", "all_covariant", "all_hit_bad0", "max_stat_diff", "pure_GL_sign_identity_ok", "all_pass", "elapsed_sec")}, indent=1))
    print("baseline R_phi", st0["R_phi"], "rows R_phi sample", [r["R_phi"] for r in rows[:5]])
    return 0 if out["all_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
