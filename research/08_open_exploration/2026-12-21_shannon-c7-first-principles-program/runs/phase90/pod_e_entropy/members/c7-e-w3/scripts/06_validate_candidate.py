#!/usr/bin/env python3
"""Phase 90 c7-e-w3: independent validation and additive propagation of any
candidate n9 K (e.g. a lower R_phi candidate found by peers).

Usage:
  python 06_validate_candidate.py --K '[[...],[...],[...]]' [--label NAME]
  python 06_validate_candidate.py --file path/to/K.json [--label NAME]

Checks candidate: 3x9 entries 0..6, canonical RREF rank3, hitting bad0/342
(two implementations), kernel D via two MITM implementations, weight hist,
D digest, kernel exactness, Decimal180 Rphi/R2/RJ/Rfull etc.
Then combines its exact factor metrics with fixed verified n21 D7721 and
n18 D2069 factors to report propagated n30=n21(+)K9, n48=n21(+)n18(+)K9,
n51=n21^2(+)K9 records and R_phi deltas vs current K_ORDER records.
Does not materialize huge D sets; uses direct-sum additive identities.
Finite candidate verification only; no global proof.
"""
import argparse
import glob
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
import mitm_lib as M  # noqa: E402
import baseline_data_90 as A  # noqa: E402

OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target", "Z",
        "C_full"]
ADD_KEYS = ["R_phi", "R2", "R_J", "R_full", "HminusL", "Ea", "target"]


def hash_rows(D):
    D = np.asarray(D, dtype=np.int64)
    o = np.argsort(L.row_keys_int(D), kind="stable")
    text = "\n".join(" ".join(str(int(x)) for x in row) for row in D[o])
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def parse_candidate(args):
    if args.K:
        raw = json.loads(args.K)
    elif args.file:
        with open(args.file, "r") as fh:
            raw = json.load(fh)
        if isinstance(raw, dict):
            for key in ["K", "K9", "K_candidate", "K_ORDER"]:
                if key in raw:
                    raw = raw[key]
                    break
            else:
                for key, val in raw.items():
                    if isinstance(val, list) and len(val) == 3:
                        raw = val
                        break
    else:
        raise SystemExit("provide --K or --file")
    K = np.asarray(raw, dtype=np.int64)
    if K.ndim != 2 or K.shape[1] != 9:
        raise SystemExit("candidate must be r x 9, got %s" % (K.shape,))
    if K.size and (K.min() < 0 or K.max() > 6):
        raise SystemExit("entries must be in 0..6")
    return K


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--K", default=None)
    ap.add_argument("--file", default=None)
    ap.add_argument("--label", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--baseline-out", default=None,
                    help="outputs/04_propagation.json path (default own outputs)")
    args = ap.parse_args()
    t0 = time.time()
    getcontext().prec = 240
    K_given = parse_candidate(args)
    R, piv = L.rref_gf7(K_given)
    isr, _ = L.is_rref(R)
    r = len(R)
    # Hitting: rank3 must cover all 342 nonzero coefficient words.
    coeffs = L.coefficient_vectors(r).astype(np.int64)
    words = (coeffs @ R) % 7
    hitmask = (words == 3) | (words == 4)
    hits = hitmask.sum(axis=1)
    bad = int((hits == 0).sum())
    hb = L.hitting_brute(R)
    hs = H.scan_hitting(R, chunk=100000, collect=False)
    hist = {int(k): int(v) for k, v in enumerate(np.bincount(hits)) if v}
    # Kernel D via two independent MITM paths.
    D, wt = L.mitm_D(R, split=(4, 5), return_weights=True)
    Df, wtf = M.mitm_D_fast(R, split=(5, 4))
    D_second_equal = bool(L.set_equal_rows(D, Df) and
                          np.array_equal(wt, wtf))
    kernel_ok = bool(np.all((D.astype(np.int64) @ R.T) % 7 == 0))
    w_hist = {str(k): int(v) for k, v in L.weight_hist(wt, 9).items()}
    # Exact Decimal180 metrics of candidate n9.
    getcontext().prec = 180
    td = L.trie_decimal(D, prec=180)
    getcontext().prec = 240
    cand = {k: Decimal(td[k]) for k in KEYS}
    tf = L.trie_float(D, want_levels=True)
    # Fixed verified factor Decimal180 stats from 04_propagation.json.
    base_path = args.baseline_out or os.path.join(OUT, "04_propagation.json")
    with open(base_path, "r") as fh:
        prop = json.load(fh)
    fac = {lab: {k: Decimal(v) for k, v in
                 prop["factors"][lab]["decimal180"].items()}
           for lab in ["n21", "n18", "n9"]}
    base_rphi = fac["n9"]["R_phi"]
    delta = base_rphi - cand["R_phi"]
    strictly_lower = bool(delta > 0)
    # Propagated additive records (rank3 candidate assumed in formulas).
    combos = {
        "n30": (["n21"], ["n9"], "n30 = n21 D7721 (+) K9_new", 7 + r, 362887 if r == 3 else None),
        "n48": (["n21", "n18"], ["n9"], "n48 = n21 D7721 (+) n18 D2069 (+) K9_new", 13 + r, 7721 * 2069 * len(D)),
        "n51": (["n21", "n21"], ["n9"], "n51 = n21^2 (+) K9_new = n30_new (+) n21", 14 + r, 7721 * 7721 * len(D)),
    }
    propagated = {}
    for name, (fixed_labs, cand_labs, formula, rank, Dpred) in combos.items():
        metrics = {}
        for k in KEYS:
            if k in ("Z", "C_full"):
                v = Decimal(1)
                for lab in fixed_labs:
                    v *= fac[lab][k]
                v *= cand[k]
                metrics[k] = v
            else:
                v = Decimal(0)
                for lab in fixed_labs:
                    v += fac[lab][k]
                v += cand[k]
                metrics[k] = v
        current = prop[name]["decimal180_additive"]
        cur = {k: Decimal(v) for k, v in current.items()}
        propagated[name] = {
            "formula": formula, "rank": int(rank),
            "D": int(Dpred) if Dpred is not None else None,
            "R_phi_current": str(cur["R_phi"]),
            "R_phi_candidate": str(metrics["R_phi"]),
            "R_phi_delta_current_minus_candidate": str(cur["R_phi"] - metrics["R_phi"]),
            "improves_current_Rphi": bool(metrics["R_phi"] < cur["R_phi"]),
            "candidate_metrics": {k: str(metrics[k]) for k in KEYS},
            "Rphi_positive": bool(metrics["R_phi"] > 0),
            "R2_positive": bool(metrics["R2"] > 0),
            "RJ_positive": bool(metrics["R_J"] > 0),
            "Rfull_negative": bool(metrics["R_full"] < 0),
            "note": ("Additive direct-sum metrics; huge D not materialized. "
                     "Candidate rank3 required for rank/D formulas."),
        }
    out = {
        "phase": 90, "member": "c7-e-w3",
        "script": "06_validate_candidate.py",
        "label": args.label,
        "seconds": round(time.time() - t0, 2),
        "K_given": K_given.tolist(),
        "K_rref": R.tolist(),
        "rank": int(r), "pivots": [int(x) for x in piv],
        "is_RREF": bool(isr),
        "candidate_is_rank3": bool(r == 3),
        "candidate_bad": int(bad),
        "candidate_nonzero": int(len(coeffs)),
        "candidate_hitting_ok": bool(bad == 0 and (r != 3 or len(coeffs) == 342)),
        "candidate_hit_hist": hist,
        "hitting_brute_bad": int(hb["bad"]),
        "hitting_scan_bad": int(hs["bad"]),
        "hitting_impls_agree": bool(int(hb["bad"]) == int(hs["bad"]) == bad),
        "D": int(len(D)),
        "D_weight_hist": w_hist,
        "D_digest_rows_sha256_own": hash_rows(D),
        "D_two_impl_equal": D_second_equal,
        "D_kernel_exact": kernel_ok,
        "candidate_decimal180": {k: str(cand[k]) for k in KEYS},
        "candidate_float_trie": {k: float(tf[k]) for k in KEYS},
        "baseline_K_ORDER_R_phi": str(base_rphi),
        "delta_R_phi_vs_K_ORDER": str(delta),
        "strictly_lower_R_phi_than_K_ORDER": strictly_lower,
        "equal_R_phi_to_K_ORDER": bool(abs(delta) < Decimal("1e-150")),
        "candidate_positive_R2_RJ_Rfull_negative": bool(
            cand["R2"] > 0 and cand["R_J"] > 0 and cand["R_full"] < 0),
        "propagated_records_if_rank3": propagated,
        "note": ("Finite candidate validation and direct-sum propagation "
                 "only; no global proof, no all-n bound, no unconditional "
                 "Theta."),
    }
    if args.out:
        name = os.path.basename(args.out)
        if not name.endswith(".json"):
            name += ".json"
        outpath = os.path.join(OUT, name)
    else:
        key = hashlib.sha256(str(R.tolist()).encode()).hexdigest()[:12]
        os.makedirs(os.path.join(OUT, "candidates"), exist_ok=True)
        outpath = os.path.join(OUT, "candidates",
                               "candidate_%s.json" % key)
    with open(outpath, "w") as fh:
        json.dump(out, fh, indent=1)
    print("candidate rank=%d bad=%d D=%d Rphi=%s strictly_lower=%s delta=%s" %
          (r, bad, len(D), str(cand["R_phi"])[:40], strictly_lower,
           str(delta)[:40]))
    for name in ["n30", "n48", "n51"]:
        pr = propagated[name]
        print("  %s candidate Rphi=%s improves=%s delta=%s" %
              (name, pr["R_phi_candidate"][:34],
               pr["improves_current_Rphi"],
               pr["R_phi_delta_current_minus_candidate"][:34]))
    print("wrote", outpath)


if __name__ == "__main__":
    main()
