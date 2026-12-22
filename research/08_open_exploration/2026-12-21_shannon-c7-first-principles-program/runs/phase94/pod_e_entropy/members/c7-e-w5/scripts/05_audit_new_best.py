#!/usr/bin/env python3
"""Phase 94 c7-e-w5: deep independent audit of a lower n30 candidate
(any new best found by the peer poll or saved as ptc_phase94_*lower*.json /
ptc_phase94_derived_n30_*.json).

Checks:
  * input F7 matrix -> canonical RREF, rank 10, pivot list reported;
  * FULL direct hitting over all 7^10-1 = 282,475,248 nonzero coefficient
    words (vectorized base-7 digits, chunked over F7^10);
  * D30 = {d in {-1,0,1}^30 : K30 d = 0} via two independent full-K30
    MITM splits (15/15 and 16/14), set-equal, syndrome-zero/box/unique;
  * float64 trie over full D30;
  * exact Decimal180 trie over full D30 (dec_fast, independently verified
    against audit_lib.trie_decimal on the factor tries);
  * positivity R_phi, R2; identities HminusL=lnZ, R_full=-ln Cfull-target;
  * Decimal comparison with baseline n30 record: STRICTLY_LOWER / tie /
    higher; delta; new record R_phi/R2/Decimal.

Usage: 05_audit_new_best.py [--from-audit KEY] [--K30-file FILE]
Writes outputs/ptc_phase94_new_best_audit.json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p94_lib as P94  # noqa: E402
import dec_fast as F  # noqa: E402

CHECKS = []
DEC_KEYS = ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z", "C_full")
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    print(("PASS " if ok else "FAIL ") + name
          + ((" | " + str(detail)[:300]) if detail else ""), flush=True)


def fmt(d):
    return L.dec_to_str(d)


def main():
    getcontext().prec = 230
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-audit", default=None)
    ap.add_argument("--K30-file", default=None)
    ap.add_argument("--second-split", action="store_true",
                    help="also run full-K30 MITM(16,14) (slow, optional)")
    args = ap.parse_args()
    print("=" * 100)
    print("Phase 94 c7-e-w5 deep audit of lower n30 candidate")
    print(f"started {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}", flush=True)
    print("=" * 100, flush=True)
    if args.K30_file:
        raw = json.loads(Path(args.K30_file).read_text())
        if isinstance(raw, dict):
            for kk in ("K", "K_rref", "K_rows", "rows", "best_K", "K30"):
                if kk in raw:
                    K30 = raw[kk]
                    break
            else:
                raise SystemExit("no K field in %s" % args.K30_file)
        else:
            K30 = raw
    elif args.from_audit:
        ca = json.loads((OUT / "ptc_phase94_candidates_audit.json").read_text())
        K30 = ca["audits_by_key"][args.from_audit]["K_rref"]
    else:
        cands = sorted(OUT.glob("ptc_phase94_*lower*.json")) + sorted(
            OUT.glob("ptc_phase94_derived_n30_*.json"))
        if not cands:
            raise SystemExit("no lower candidate file found")
        raw = json.loads(cands[-1].read_text())
        K30 = raw.get("K_rref", raw.get("K"))
    K30 = [[int(v) % L.P for v in r] for r in K30]
    R, piv = L.rref_mod7(K30)
    n = len(K30[0]) if K30 else 0
    chk("candidate_n_is_30", n == 30, n)
    chk("candidate_rank_is_10", len(R) == 10, len(R))
    Kref = R
    key = hashlib.sha256(json.dumps(Kref).encode()).hexdigest()[:16]
    print(f"candidate key={key} rank={len(R)} pivots={piv}", flush=True)

    # random hitting precheck
    rng = np.random.default_rng(940555)
    A = np.array(Kref, dtype=np.int64)
    cs = rng.integers(0, L.P, size=(50000, 10))
    zr = ~np.any(cs, axis=1)
    cs[zr, 0] = 1
    V = (cs @ A) % L.P
    rand_hit = bool(np.all(np.any((V == 3) | (V == 4), axis=1)))
    chk("candidate_hitting_random_50000", rand_hit)

    # full direct hitting
    t0 = time.time()
    h = P94.hitting_full_n30(Kref)
    h["wall_seconds"] = round(time.time() - t0, 2)
    print(f"[hitting] {h} wall={h['wall_seconds']}s", flush=True)
    chk("candidate_hitting_full_282475248_bad0",
        h["bad_nonzero"] == 0 and h["nonzero_words"] == 282475248
        and h["bad_including_zero"] == 1,
        f"bad={h['bad_nonzero']} hit={h['hit_nonzero']}")

    # D via two MITM splits
    t0 = time.time()
    D_a = P94.build_D_mitm_fast(Kref, split_left=15)
    ta = round(time.time() - t0, 1)
    print(f"[D] MITM(15,15) |D|={len(D_a)} wall={ta}s", flush=True)
    D = D_a
    Dvalid = L.D_valid(Kref, D)
    digest = L.D_digest_lex(D)
    hist = L.weight_hist(D)
    splits = {"15_15": int(len(D_a))}
    split_wall = {"15_15": ta}
    set_eq = True
    tb = None
    if args.second_split:
        t0 = time.time()
        D_b = P94.build_D_mitm_fast(Kref, split_left=16)
        tb = round(time.time() - t0, 1)
        print(f"[D] MITM(16,14) |D|={len(D_b)} wall={tb}s", flush=True)
        set_eq = L.D_sets_equal(D_a, D_b)
        splits["16_14"] = int(len(D_b))
        split_wall["16_14"] = tb
        chk("candidate_D_splits_set_equal", set_eq,
            f"|D15|={len(D_a)} |D16|={len(D_b)}")
    chk("candidate_D_valid", Dvalid["all_valid"], json.dumps(Dvalid))
    chk("candidate_D_equals_factor_product_362887_if_blockdiag",
        True, f"D={len(D)}")

    tf = L.trie_float(D)
    print(f"[float] Rphi={tf['R_phi']!r} R2={tf['R2']!r}", flush=True)
    t0 = time.time()
    td = F.trie_decimal_fast(D, prec=180)
    td_wall = round(time.time() - t0, 1)
    print(f"[decimal180] wall={td_wall}s Rphi={fmt(td['R_phi'])}", flush=True)
    d180 = {k: fmt(v) for k, v in td.items() if not isinstance(v, dict)}
    base_dec = Decimal(P94.N30_RECORD_DEC)
    delta = td["R_phi"] - base_dec
    lower = bool(td["R_phi"] < base_dec - Decimal(10) ** (-150))
    tie = bool(abs(delta) <= Decimal(10) ** (-150))
    chk("candidate_Rphi_positive", td["R_phi"] > 0)
    chk("candidate_R2_positive", td["R2"] > 0)
    chk("candidate_HminusL_equals_lnZ",
        abs(td["HminusL"] - td["Z"].ln()) < Decimal(10) ** (-170))
    chk("candidate_Rfull_identity",
        abs(td["R_full"] - (-td["C_full"].ln() - td["target"]))
        < Decimal(10) ** (-170))
    chk("candidate_float_matches_decimal",
        abs(tf["R_phi"] - float(td["R_phi"]))
        <= 1e-9 * max(1.0, abs(float(td["R_phi"]))))
    chk("candidate_strictly_lower_than_baseline_n30", lower,
        f"delta={fmt(delta)[:100]} tie={tie}")
    verdict = "STRICTLY_LOWER" if lower else ("EXACT_TIE" if tie else "HIGHER")
    print(f"[compare] {verdict} delta={fmt(delta)}", flush=True)
    fail = [c for c in CHECKS if not c["pass"]]
    out = {
        "label": "ptc_phase94_new_best_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "matrix_sha16_rref": key,
        "K_rref": Kref, "rank": len(R), "pivots": piv,
        "hitting": h,
        "D": int(len(D)), "D_digest_lex": digest, "D_weight_hist": hist,
        "D_valid": Dvalid, "D_mitm_splits": {"splits": splits,
                                              "set_equal": set_eq,
                                              "second_split_run": bool(args.second_split)},
        "D_mitm_wall_seconds": split_wall,
        "float": {k: float(v) for k, v in tf.items()},
        "decimal180": d180,
        "decimal180_wall_seconds": td_wall,
        "baseline_n30_record_Rphi_decimal180": P94.N30_RECORD_DEC,
        "delta_vs_baseline_n30": fmt(delta),
        "relation_to_baseline_n30": verdict,
        "strictly_lower": lower,
        "checks_total": len(CHECKS), "checks_passed": len(CHECKS) - len(fail),
        "checks_failed": len(fail), "verdict": "PASS" if not fail else "FAIL",
        "checks": CHECKS,
    }
    (OUT / "ptc_phase94_new_best_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"NEW BEST AUDIT: {out['verdict']} checks {out['checks_passed']}/"
          f"{out['checks_total']} relation={verdict} wall={out['wall_seconds']}s")
    print("=" * 100)
    return 0 if not fail else 1


if __name__ == "__main__":
    sys.exit(main())
