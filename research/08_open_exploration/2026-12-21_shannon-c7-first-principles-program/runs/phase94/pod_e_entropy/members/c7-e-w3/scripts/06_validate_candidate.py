#!/usr/bin/env python3
"""Phase 94 c7-e-w3: standalone candidate validator for n30 records.

Given a candidate 10x30 generator/parity-check matrix K over F7 (rows of the
record), this script independently computes, without trusting any peer
output or structural shortcut:

  1. shape/entry validity; GF(7) rank and RREF pivot columns; RREF flag.
  2. hitting: direct exhaustive scan of ALL 7^10-1 = 282,475,248 nonzero
     coefficient vectors c in F7^10: word v = c K; bad = # with no
     coordinate in {3,4}.  Valid requires bad == 0.
  3. D = K^perp cap {0,+-1}^30: direct chunked meet-in-the-middle over the
     full 30 columns (split 15/15) with exact syndrome matching; every
     returned row is kernel-checked.  Reports |D|, weight histogram, lex
     digest, and whether |D|/digest equal the baseline record
     (|D| = 362,887; digest b804b2de...).
  4. exact Decimal sequential-trie metrics R_phi, R2, R_J, R_full,
     HminusL, Ea, target, Z, C_full at requested precision (default 120),
     plus float64 values.
  5. classification vs the baseline n30 record:
       - structurally valid <=> rank 10 and hitting bad == 0
       - LOWER_N30  <=> valid and R_phi < baseline R_phi - 1e-80
       - TIE        <=> valid and |R_phi - baseline| <= 1e-80
       - WORSE      <=> valid and R_phi > baseline + 1e-80
       - INVALID_STRUCTURE otherwise.
     R_phi <= 0 is separately flagged as NONPOSITIVE_RPHI.
  6. optional structural family: {"family":"F1","W":...} or
     {"family":"F2","U":...} builds the stated matrix; concrete checks
     2-4 are still run directly (no theorem shortcut is trusted).

Usage:
  python 06_validate_candidate.py --candidate cand.json [--label name] \
      [--prec 120] [--out result.json]
  python 06_validate_candidate.py --family F1 --params params.json
  python 06_validate_candidate.py --baseline --out outputs/06_baseline.json

Candidate JSON may be a plain 10x30 list, or a dict with one of
"K", "K_rows", "candidate_rows", "rows"; or a family dict with
"family":"F1"/"F2" and "W"/"U"/"params".
Exit code 0 iff structurally valid (rank10 + hitting bad0).
"""
import argparse
import hashlib
import json
import os
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import own_lib as L  # noqa: E402
import hit_lib as H  # noqa: E402
import mitm30_lib as MC  # noqa: E402
import baseline_data_94 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]


def baseline_rphi():
    """Exact baseline R_phi token (fresh Decimal220 additive, stored once)."""
    tok = getattr(A, "AUTH30_RPHI", None)
    if tok is not None:
        return Decimal(tok)
    return Decimal(A.BRIEF30["R_phi"])


def digest_lex(D):
    Ac = np.ascontiguousarray(np.asarray(D, dtype=np.int8))
    vv = Ac.view(np.dtype((np.void, Ac.dtype.itemsize * Ac.shape[1]))).ravel()
    v = Ac[np.argsort(vv, kind="stable")]
    h = hashlib.sha256()
    h.update(np.ascontiguousarray(v).tobytes())
    h.update(str(v.shape).encode())
    return h.hexdigest()


def build_family(family, params):
    B21 = np.array(A.K21, dtype=np.int64)
    B9 = np.array(A.K_ORDER, dtype=np.int64)
    params = np.asarray(params, dtype=np.int64)
    if family == "F1":
        assert params.shape == (3, 21), params.shape
        K = np.zeros((10, 30), dtype=np.int64)
        K[:7, :21] = B21
        K[7:, :21] = params % 7
        K[7:, 21:] = B9
        return K
    if family == "F2":
        assert params.shape == (7, 9), params.shape
        K = np.zeros((10, 30), dtype=np.int64)
        K[:7, :21] = B21
        K[:7, 21:] = params % 7
        K[7:, 21:] = B9
        return K
    raise ValueError("family must be F1 or F2")


def validate(K, label="candidate", prec=120, baseline=False,
             split=(15, 15), extra=None):
    t_all = time.time()
    K = np.asarray(K, dtype=np.int64)
    checks = []
    ok_checks = []

    def add(name, ok, detail=None):
        checks.append({"check": name, "ok": bool(ok), "detail": detail})
        ok_checks.append(bool(ok))
        if not ok:
            print("FAIL", name, detail, flush=True)
        return bool(ok)

    add("shape_10x30", K.shape == (10, 30), list(K.shape))
    entries_ok = bool(np.all((K >= 0) & (K <= 6)))
    add("entries_in_F7", entries_ok)
    Kmod = K % 7
    R, piv = L.rref_gf7(Kmod)
    rank = len(piv)
    is_rref = bool(np.array_equal(R, Kmod))
    add("rank_10", rank == 10, [int(x) for x in piv])

    t0 = time.time()
    hit = H.scan_hitting(Kmod, chunk=1 << 20, collect=False)
    t_hit = time.time() - t0
    hit_ok = int(hit["bad"]) == 0
    add("hitting_bad0_all_282475248",
        hit_ok and int(hit["nonzero"]) == 282475248,
        {"bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
         "min": int(hit["hit_min"]), "max": int(hit["hit_max"]),
         "seconds": round(t_hit, 2)})

    t0 = time.time()
    D, wt, minfo = MC.mitm_D_chunked(Kmod, split=split, chunk=1 << 20,
                                     progress=False)
    t_mitm = time.time() - t0
    rows_kernel_ok = bool(np.all((D.astype(np.int64) @ Kmod.T) % 7 == 0))
    add("D_MITM_rows_in_kernel", rows_kernel_ok, len(D))
    dig = digest_lex(D)
    wh = {str(i): int(c) for i, c in
          enumerate(np.bincount(wt, minlength=31)) if c}

    tf = L.trie_float(D)
    t0 = time.time()
    dec = L.trie_decimal(D, prec=prec)
    t_dec = time.time() - t0

    rphi = dec["R_phi"]
    base = baseline_rphi()
    delta = rphi - base
    tol = Decimal("1e-80")
    if not (rank == 10 and hit_ok):
        classification = "INVALID_STRUCTURE"
    elif rphi <= 0:
        classification = "NONPOSITIVE_RPHI"
    elif delta < -tol:
        classification = "LOWER_N30"
    elif abs(delta) <= tol:
        classification = "TIE"
    else:
        classification = "WORSE"
    add("Rphi_positive", rphi > 0, str(rphi)[:50])
    add("R2_positive", dec["R2"] > 0, str(dec["R2"])[:50])
    add("R_J_positive", dec["R_J"] > 0, str(dec["R_J"])[:50])
    add("R_full_negative", dec["R_full"] < 0, str(dec["R_full"])[:50])
    add("classification_matches_validity",
        (classification == "INVALID_STRUCTURE") ==
        (not (rank == 10 and hit_ok)), classification)

    out = {
        "phase": 94, "member": "c7-e-w3",
        "script": "06_validate_candidate.py",
        "label": label,
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "seconds": round(time.time() - t_all, 2),
        "K_rows": K.tolist(),
        "K_sha256_own": hashlib.sha256(
            "\n".join(",".join(map(str, r)) for r in K.tolist()).encode()
        ).hexdigest(),
        "rank": rank,
        "pivots": [int(x) for x in piv],
        "is_canonical_RREF": is_rref,
        "hitting": {
            "bad": int(hit["bad"]), "nonzero": int(hit["nonzero"]),
            "hit_min": int(hit["hit_min"]),
            "hit_max": int(hit["hit_max"]),
            "hit_hist": {str(i): int(c) for i, c in
                         enumerate(hit["hit_hist"]) if c},
            "seconds": round(t_hit, 2),
            "exhaustive_full_282475248": True,
        },
        "D": {
            "size": int(D.shape[0]),
            "MITM_split": list(split),
            "MITM_seconds": round(t_mitm, 2),
            "rows_in_kernel": rows_kernel_ok,
            "weight_hist": wh,
            "digest_lex": dig,
            "equals_baseline_size_362887": bool(len(D) == 362887),
            "equals_baseline_digest_b804b2de":
                dig == A.BRIEF30_D_DIGEST_W5,
        },
        "float": {k: float(tf[k]) for k in KEYS},
        "decimal_precision": prec,
        "decimal": {k: str(dec[k]) for k in KEYS},
        "decimal_seconds": round(t_dec, 2),
        "baseline_Rphi_decimal": str(base),
        "Rphi_minus_baseline": str(delta),
        "structurally_valid": bool(rank == 10 and hit_ok),
        "classification": classification,
        "is_lower_record": bool(classification == "LOWER_N30"),
        "nonpositive_Rphi": bool(rphi <= 0),
        "checks_total": len(checks),
        "checks_passed": int(sum(ok_checks)),
        "all_checks_ok": bool(all(ok_checks)),
        "checks": checks,
        "no_global_proof": True,
    }
    if extra:
        out["extra"] = extra
    return out


def load_candidate(path):
    with open(path, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    if isinstance(obj, list) and obj and isinstance(obj[0], list):
        return np.array(obj, dtype=np.int64), None, None
    if isinstance(obj, dict):
        for k in ("K", "K_rows", "candidate_rows", "rows"):
            if k in obj:
                return np.array(obj[k], dtype=np.int64), None, None
        if "family" in obj:
            fam = obj["family"]
            key = "W" if fam == "F1" else "U"
            p = obj.get(key, obj.get("params"))
            assert p is not None, "family dict needs W/U/params"
            return build_family(fam, p), fam, np.array(p, dtype=np.int64)
    raise ValueError("unrecognized candidate JSON format")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidate", default=None)
    ap.add_argument("--family", default=None, choices=["F1", "F2"])
    ap.add_argument("--params", default=None)
    ap.add_argument("--label", default=None)
    ap.add_argument("--prec", type=int, default=120)
    ap.add_argument("--split", type=int, nargs=2, default=[15, 15])
    ap.add_argument("--out", default=None)
    ap.add_argument("--baseline", action="store_true")
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)

    if args.baseline:
        K = A.K30.astype(np.int64)
        label = args.label or "baseline_n30"
        fam = None
    elif args.family:
        with open(args.params, "r", encoding="utf-8") as fh:
            p = json.load(fh)
        if isinstance(p, dict):
            key = "W" if args.family == "F1" else "U"
            p = p.get(key, p.get("params", p))
        K = build_family(args.family, p)
        label = args.label or ("%s_candidate" % args.family)
        fam = args.family
    elif args.candidate:
        K, fam, p = load_candidate(args.candidate)
        label = args.label or os.path.splitext(
            os.path.basename(args.candidate))[0]
    else:
        ap.error("one of --candidate/--family/--baseline required")

    extra = None
    if fam:
        extra = {"family": fam,
                 "family_theorem": (
                     "F1/F2 mixing preserves rank10 + hitting bad0 for all "
                     "W in F7^{3x21} / U in F7^{7x9}; direct checks above "
                     "do not rely on the theorem.  Formulae verified in "
                     "05_mixing_F1F2.py: F1 D={(x,y):K21 x=0,K9 y=-W x}; "
                     "F2 D={(x,y):K9 y=0,K21 x=-U y}.")}
    res = validate(K, label=label, prec=args.prec,
                   split=tuple(args.split), extra=extra)
    outp = args.out or os.path.join(OUT, "06_candidate_%s.json" % label)
    with open(outp, "w") as fh:
        json.dump(res, fh, indent=1)
    print("VALIDATOR %s: rank=%d bad=%d D=%d Rphi=%s class=%s checks=%d/%d "
          "seconds=%.1f -> %s" %
          (label, res["rank"], res["hitting"]["bad"], res["D"]["size"],
           str(res["decimal"]["R_phi"])[:45], res["classification"],
           res["checks_passed"], res["checks_total"], res["seconds"], outp),
          flush=True)
    raise SystemExit(0 if res["structurally_valid"] else 2)


if __name__ == "__main__":
    main()
