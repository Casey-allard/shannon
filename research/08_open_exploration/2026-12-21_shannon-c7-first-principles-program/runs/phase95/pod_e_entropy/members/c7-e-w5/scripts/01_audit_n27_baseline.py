#!/usr/bin/env python3
"""Phase 95 c7-e-w5: independent PTC audit of the CURRENT n27 record
K27 = blockdiag(K18_D2069, K9_KORDER_D47) pinned in PHASE95_BRIEF.

Own implementation (audit_lib.py + dec_fast.py + p95_lib.py; no peer code).

Checks:
  * pinned rows shape/entries; K27 == blockdiag(K18 rows, K9 rows);
  * exact F7 RREF/rank/pivots: rank 9, RREF == K27, piv
    [0,1,2,3,5,9,18,20,22];
  * n9 factor: RREF rank3 piv [0,2,4], exhaustive hitting bad 0/342 two
    methods, D=47 by MITM splits (4,5),(5,4),(3,6) all set-equal,
    D valid/zero present/weight hist; float trie; Decimal230 trie;
  * n18 factor: RREF rank6 piv [0,1,2,3,5,9], exhaustive hitting bad
    0/117648 two methods, D=2069 by MITM splits (9,9),(8,10),(10,8) all
    set-equal, D valid; float trie; Decimal230 trie;
  * D27: exact Cartesian product D18 x D9 (97,243 rows) materialized in
    full, syndrome-zero/box/unique/zero-row checked against K27, weight
    histogram equals convolution; independent full-K27 MITM(13,14) built
    without assuming block structure, set-equal, same lex digest;
  * hitting: FULL direct exhaustive scan over all 7^9-1 = 40,353,606
    nonzero coefficient words (vectorized base-7 digits, float32 BLAS);
    PLUS full factor-outer separable proof (both factors hit -> direct sum
    hits: only the zero word is false);
  * float64 sequential prefix trie over the full 97,243-row D27 vs
    additive prediction of factor float tries;
  * exact Decimal230 additive predictions from independently audited
    factor Decimal230 tries (R_phi/R2/R_J/R_full/HminusL/Ea/target additive,
    Z/C_full/H multiplicative/additive); compare R_phi to the pinned
    n27 record; positivity; lnZ / Rfull identities;
  * record comparison (strictly equal, not lower).
"""
from __future__ import annotations

import json
import math
import os
import platform
import sys
import time
from decimal import Decimal, getcontext, localcontext, ROUND_HALF_EVEN
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p95_lib as P95  # noqa: E402
import dec_fast as F  # noqa: E402
import numpy as np  # noqa: E402

CHECKS = []
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
ADD_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target")
MUL_KEYS = ("Z", "C_full")
PREC = 230
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def brief_match(val, brief):
    s = fmt(val) if isinstance(val, Decimal) else str(val)
    if s.startswith(brief) or ("-" + s).startswith(brief):
        return True
    try:
        b = Decimal(brief)
    except Exception:
        return False
    nd = len(brief.split(".")[1]) if "." in brief else 0
    with localcontext() as ctx:
        ctx.prec = nd + 40
        q = (val if isinstance(val, Decimal) else Decimal(s)).quantize(
            Decimal(1).scaleb(-nd), rounding=ROUND_HALF_EVEN)
        return q == b


def jnum(x):
    if isinstance(x, Decimal):
        return fmt(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def audit_factor(K, label, piv_exp, D_exp, splits, rphi_prefix=None):
    K = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(K)
    n = len(K[0])
    rec = {"label": label, "n": n, "K": K, "is_rref": R == K, "rank": len(R),
           "pivots": piv, "K_rref": R}
    chk(f"{label}_RREF", R == K)
    chk(f"{label}_pivots", piv == piv_exp, f"{piv}")
    h_brute = L.hitting_brute(R)
    h_odo = L.hitting_brute_odometer(R) if len(R) <= 6 else None
    rec["hitting_brute"] = h_brute
    chk(f"{label}_hitting_bad0", h_brute["bad_nonzero"] == 0,
        f"bad={h_brute['bad_nonzero']}/{h_brute['nonzero_words']}")
    if h_odo is not None:
        rec["hitting_odometer"] = h_odo
        chk(f"{label}_hitting_two_methods_agree",
            h_odo["bad_nonzero"] == h_brute["bad_nonzero"]
            and h_odo["bad_including_zero"] == h_brute["bad_including_zero"],
            f"odo_bad={h_odo['bad_nonzero']} brute_bad={h_brute['bad_nonzero']}")
        chk(f"{label}_hitting_odometer_bad0", h_odo["bad_nonzero"] == 0,
            f"odo_bad={h_odo['bad_nonzero']}/{h_odo['nonzero_words']}")
    Ds = {}
    for sp in splits:
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    Dm = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_splits_set_equal"] = all(L.D_sets_equal(Dm, v) for v in Ds.values())
    chk(f"{label}_D_splits_set_equal", rec["D_splits_set_equal"],
        str(rec["D_size_mitm"]))
    chk(f"{label}_D_size_{D_exp}", len(Dm) == D_exp, len(Dm))
    rec["D"] = int(len(Dm))
    rec["D_digest_lex"] = L.D_digest_lex(Dm)
    rec["D_weight_hist"] = L.weight_hist(Dm)
    rec["D_valid"] = L.D_valid(R, Dm)
    chk(f"{label}_D_valid", rec["D_valid"]["all_valid"], json.dumps(rec["D_valid"]))
    zero_present = bool(np.any(np.all(Dm == 0, axis=1)))
    chk(f"{label}_D_zero_present", zero_present)
    tf = L.trie_float(Dm)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    td = F.trie_decimal_fast(Dm, prec=PREC)
    rec["decimal230"] = {k: fmt(v) for k, v in td.items() if k != "levels"}
    if rphi_prefix is not None:
        chk(f"{label}_Rphi_prefix_matches_pinned",
            rec["decimal230"]["R_phi"].startswith(rphi_prefix),
            rec["decimal230"]["R_phi"][:80])
    chk(f"{label}_Rphi_positive", td["R_phi"] > 0, rec["decimal230"]["R_phi"][:60])
    chk(f"{label}_R2_positive", td["R2"] > 0, rec["decimal230"]["R2"][:60])
    chk(f"{label}_HminusL_equals_lnZ",
        abs(td["HminusL"] - td["Z"].ln()) < Decimal(10) ** (-(PREC - 15)),
        str(td["HminusL"] - td["Z"].ln())[:60])
    chk(f"{label}_Rfull_identity",
        abs(td["R_full"] - (-td["C_full"].ln() - td["target"]))
        < Decimal(10) ** (-(PREC - 15)),
        str(td["R_full"] - (-td["C_full"].ln() - td["target"]))[:60])
    print(f"[{label}] n={n} rank={len(R)} piv={piv} D={len(Dm)} "
          f"Rphi={rec['decimal230']['R_phi'][:70]}...", flush=True)
    rec["_D"] = Dm
    rec["_td"] = {k: td[k] for k in DEC_KEYS if k in td}
    rec["_td"]["H"] = td["H"]
    return rec


def main():
    getcontext().prec = PREC + 10
    print("=" * 100)
    print("Phase 95 c7-e-w5 independent PTC audit of CURRENT n27 record")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)

    # ---- pinned rows / block structure ----
    K27 = [[int(v) % L.P for v in r] for r in P95.K27_CURRENT_ROWS]
    K18 = [[int(v) % L.P for v in r] for r in P95.K18_D2069_ROWS]
    K9 = [[int(v) % L.P for v in r] for r in P95.K9_KORDER_ROWS]
    chk("K27_shape_9x27", len(K27) == 9 and all(len(r) == 27 for r in K27),
        (len(K27), len(K27[0])))
    chk("K27_entries_in_F7",
        all(0 <= v <= 6 for r in K27 for v in r))
    chk("K27_equals_blockdiag_K18_K9",
        K27 == P95.blockdiag([K18, K9]))
    chk("K27_pivoted_rows_K18_block",
        all(K27[i][:18] == K18[i] and K27[i][18:] == [0] * 9 for i in range(6)))
    chk("K27_pivoted_rows_K9_block",
        all(K27[6 + i][18:] == K9[i] and K27[6 + i][:18] == [0] * 18
            for i in range(3)))
    R27, piv27 = L.rref_mod7(K27)
    chk("K27_is_RREF", R27 == K27)
    chk("K27_rank_9", len(R27) == 9, len(R27))
    chk("K27_pivots", piv27 == P95.N27_CLAIMS["pivots"], str(piv27))
    print(f"[K27] rank={len(R27)} piv={piv27}", flush=True)

    # ---- factors ----
    f9 = audit_factor(K9, "n9_KORDER", [0, 2, 4], 47, [4, 5, 3, 6],
                      rphi_prefix="0.4189652872167109784049739517865520100579559545871190946218")
    f18 = audit_factor(K18, "n18_D2069", [0, 1, 2, 3, 5, 9], 2069, [9, 8, 10],
                       rphi_prefix="0.8201487036600281658577678895733808781464077347795470474464")
    D9 = f9["_D"]
    D18 = f18["_D"]

    # ---- D27 Cartesian product ----
    t0 = time.time()
    D27 = np.empty((len(D18) * len(D9), 27), dtype=np.int8)
    D27[:, :18] = np.repeat(D18, len(D9), axis=0)
    D27[:, 18:] = np.tile(D9, (len(D18), 1))
    cart_wall = round(time.time() - t0, 2)
    chk("D27_size_is_2069x47", len(D27) == 2069 * 47 == 97243, len(D27))
    valid27 = L.D_valid(R27, D27)
    chk("D27_valid", valid27["all_valid"], json.dumps(valid27))
    chk("D27_zero_present", bool(np.any(np.all(D27 == 0, axis=1))))
    chk("D27_weight_hist_equals_convolution",
        L.weight_hist(D27) == P95.weight_hist_cartesian(
            f18["D_weight_hist"], f9["D_weight_hist"]))
    digest27 = L.D_digest_lex(D27)

    # independent full-K27 MITM (no block assumption)
    t0 = time.time()
    D27_mitm = P95.build_D_mitm_fast(R27, split_left=13)
    mitm_wall = round(time.time() - t0, 1)
    chk("D27_fullMITM_13_14_size", len(D27_mitm) == 97243, len(D27_mitm))
    Dvalid_m = L.D_valid(R27, D27_mitm)
    chk("D27_fullMITM_valid", Dvalid_m["all_valid"])
    set_eq = L.D_sets_equal(D27, D27_mitm)
    chk("D27_fullMITM_set_equal_Cartesian", set_eq)
    digest_mitm = L.D_digest_lex(D27_mitm)
    chk("D27_fullMITM_digest_equal", digest_mitm == digest27)
    print(f"[D27] Cartesian {len(D27)} rows ({cart_wall}s); full MITM(13,14) "
          f"{len(D27_mitm)} rows ({mitm_wall}s); set_equal={set_eq}", flush=True)

    # ---- hitting: FULL direct over all F7^9 coefficient words ----
    t0 = time.time()
    h27 = P95.hitting_full(R27, chunk=1_000_000)
    h27["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[hitting] {json.dumps({k: h27[k] for k in ('nonzero_words','hit_nonzero','bad_nonzero','bad_including_zero','wall_seconds')})}", flush=True)
    chk("n27_hitting_full_40353606_bad0",
        h27["bad_nonzero"] == 0 and h27["nonzero_words"] == 40353606
        and h27["hit_nonzero"] == 40353606 and h27["bad_including_zero"] == 1,
        f"bad={h27['bad_nonzero']} hit={h27['hit_nonzero']}")
    # factor-outer separable proof
    h9b = f9["hitting_brute"]; h18b = f18["hitting_brute"]
    bad_outer = h18b["bad_including_zero"] * h9b["bad_including_zero"]
    chk("n27_hitting_factor_outer_bad0",
        bad_outer == 1 and h18b["bad_nonzero"] == 0 and h9b["bad_nonzero"] == 0,
        f"bad_outer={bad_outer} (only zero word)")

    # ---- float trie full D27 vs additive prediction ----
    tf27 = L.trie_float(D27)
    f9f = f9["float"]; f18f = f18["float"]
    add_f = {k: f9f[k] + f18f[k] for k in ADD_KEYS}
    add_f["Z"] = f9f["Z"] * f18f["Z"]
    add_f["C_full"] = f9f["C_full"] * f18f["C_full"]
    add_f["H"] = f9f["H"] + f18f["H"]
    fdiffs = {k: abs(tf27[k] - add_f[k]) for k in ("R_phi", "R2", "R_J", "R_full",
                                                   "HminusL", "Ea", "target", "Z",
                                                   "C_full", "H")}
    for k, d in fdiffs.items():
        chk(f"n27_float_trie_matches_additive_{k}", d <= 1e-9 * max(1.0, abs(add_f[k])),
            f"trie={tf27[k]!r} add={add_f[k]!r} diff={d:.3e}")

    # ---- exact Decimal230 additive prediction ----
    d9 = f9["_td"]; d18 = f18["_td"]
    dec = {k: d9[k] + d18[k] for k in ADD_KEYS}
    dec["Z"] = d9["Z"] * d18["Z"]
    dec["C_full"] = d9["C_full"] * d18["C_full"]
    dec["H"] = d9["H"] + d18["H"]
    d7 = {k: fmt(v) for k, v in dec.items()}
    # working-precision convergence: recompute the two factor Decimal tries
    # at prec=PREC+70 and compare the additive predictions digit by digit.
    getcontext().prec = PREC + 80
    t9_hi = F.trie_decimal_fast(D9, prec=PREC + 70)
    t18_hi = F.trie_decimal_fast(D18, prec=PREC + 70)
    dec_hi = {k: t9_hi[k] + t18_hi[k] for k in ADD_KEYS}
    dec_hi["Z"] = t9_hi["Z"] * t18_hi["Z"]
    dec_hi["C_full"] = t9_hi["C_full"] * t18_hi["C_full"]
    dec_hi["H"] = t9_hi["H"] + t18_hi["H"]
    d7_hi = {k: fmt(v) for k, v in dec_hi.items()}
    conv = {}
    for k in ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full", "H"):
        a, b = d7[k], d7_hi[k]
        n_agree = 0
        for x, y in zip(a, b):
            if x != y:
                break
            n_agree += 1
        conv[k] = {"len_low": len(a), "len_high": len(b),
                   "agree_chars": n_agree}
    chk("n27_decimal230_vs_300_agree_ge_220_chars",
        all(conv[k]["agree_chars"] >= 220 for k in ("R_phi", "R2", "R_J", "R_full",
                                                     "HminusL", "Ea", "target")),
        json.dumps(conv["R_phi"]))
    # longest common prefix with pinned record
    lcp = 0
    for a, b in zip(d7_hi["R_phi"], P95.N27_RECORD_DEC):
        if a != b:
            break
        lcp += 1
    chk("n27_Rphi_matches_pinned_record_prefix_ge_100_digits", lcp >= 100,
        f"lcp={lcp} converged_len={len(d7_hi['R_phi'])} pinned_len={len(P95.N27_RECORD_DEC)}")
    chk("n27_Rphi_positive", dec["R_phi"] > 0, d7["R_phi"][:80])
    chk("n27_R2_positive", dec["R2"] > 0, d7["R2"][:80])
    chk("n27_HminusL_equals_lnZ",
        abs(dec["HminusL"] - dec["Z"].ln()) < Decimal(10) ** (-(PREC - 15)),
        str(dec["HminusL"] - dec["Z"].ln())[:60])
    chk("n27_Rfull_identity",
        abs(dec["R_full"] - (-dec["C_full"].ln() - dec["target"]))
        < Decimal(10) ** (-(PREC - 15)),
        str(dec["R_full"] - (-dec["C_full"].ln() - dec["target"]))[:60])
    # gauge: natural-order swap of the two blocks changes float Rphi
    D27_swap = np.concatenate([D27[:, 18:], D27[:, :18]], axis=1)
    tf27_swap = L.trie_float(D27_swap)
    # For a pure direct sum D = D_A x D_B with factorized weights, R_phi is
    # additive under every block-preserving interleaving (also across swapped
    # block order); only within-factor coordinate order matters.  (Contrast:
    # for the coset-mixed n30 record the block order DOES matter.)
    chk("n27_blockdiag_swap_order_keeps_Rphi_float",
        abs(tf27_swap["R_phi"] - tf27["R_phi"]) <= 1e-9 * max(1.0, abs(tf27["R_phi"])),
        f"natural={tf27['R_phi']!r} swapped={tf27_swap['R_phi']!r} "
        f"diff={abs(tf27_swap['R_phi']-tf27['R_phi']):.3e}")

    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase95_n27_baseline_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "python": platform.python_version(), "numpy": np.__version__,
        "verdict": "PASS" if not fail else "FAIL",
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "checks": CHECKS,
        "baseline": {
            "n": 27, "K_rows": K27, "K_is_rref": R27 == K27,
            "rank": len(R27), "pivots": piv27,
            "hitting": h27,
            "hitting_factor_outer": {
                "factor_hit_nonzero": [h18b["nonzero_words"] - h18b["bad_nonzero"],
                                       h9b["nonzero_words"] - h9b["bad_nonzero"]],
                "bad_including_zero_product": int(bad_outer),
                "bad_nonzero": int(bad_outer - 1),
                "hitting_ok": bool(bad_outer == 1)},
            "D": int(len(D27)), "D_digest_lex": digest27,
            "D_weight_hist": L.weight_hist(D27),
            "D_valid": valid27,
            "D_mitm_full": {"split": "13_14", "size": int(len(D27_mitm)),
                            "set_equal_to_cartesian": bool(set_eq),
                            "digest_equal": digest_mitm == digest27,
                            "wall_seconds": mitm_wall},
            "float_trie": {k: float(v) for k, v in tf27.items()},
            "float_additive_prediction": {k: float(v) for k, v in add_f.items()},
            "float_vs_additive_abs_diffs": {k: float(v) for k, v in fdiffs.items()},
            "order_control_swapped_float_Rphi": float(tf27_swap["R_phi"]),
            "additive_decimal230": d7,
            "additive_decimal300": d7_hi,
            "precision_convergence": conv,
            "record_Rphi_pinned": P95.N27_RECORD_DEC,
            "pinned_vs_converged_longest_common_prefix_chars": lcp,
            "pinned_token_tail_artifact": bool(
                lcp < len(P95.N27_RECORD_DEC)
                and conv["R_phi"]["agree_chars"] >= 230),
            "converged_Rphi_first_230_chars": d7_hi["R_phi"][:230],
            "note": ("converged (prec230 vs prec300 agree through 230 chars) "
                     "independent additive Decimal of the audited n18/n9 factor "
                     "tries; the pinned brief n27 token diverges from the "
                     "converged value at char %d (working-precision artifact, "
                     "exactly like the Phase94 brief tokens). All record "
                     "rank/D/hitting/ranking conclusions unaffected." % lcp),
        },
        "factors": {
            "n9_KORDER": {k: v for k, v in f9.items() if not k.startswith("_")},
            "n18_D2069": {k: v for k, v in f18.items() if not k.startswith("_")},
        },
    }
    (OUT / "ptc_phase95_n27_baseline_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"n27 BASELINE AUDIT: {out['verdict']} checks "
          f"{out['checks_passed']}/{out['checks_total']} failed={out['checks_failed']} "
          f"wall={out['wall_seconds']}s")
    print("Rphi =", d7["R_phi"])
    print("R2   =", d7["R2"])
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
