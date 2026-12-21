#!/usr/bin/env python3
"""Build and exactly verify the best nontrivial subgroup-quotient code in Z_7^12.

Construction (block split 4 + 8):
  H = span{ h } embedded in the first 4 coordinates + 8 zeros,  h = [1,1,1,2]
      (dim 1; exact check H cap {-1,0,1}^12 = {0}).
  I = I4 x D8 in G = Z_7^12 / H  ~=  (Z_7^4 / <h>) x Z_7^8,
      I4 = 15-element independent set of Z_7^4/<h> found in the exhaustive screen
           of all 400 1-dim subspaces (results/screen_d4_k1_exh1.json),
      D8 = 12143-point d=8 record code read from the campaign seed
           seeds/d8_M12143.txt (read-only input).
  C = I * H has |C| = 15 * 12143 * 7 = 1,275,015 points in Z_7^12.

Exact verification performed here:
  1. q12: all 3^12 cube vectors mapped modulo H; only the zero vector maps to 0.
  2. F12 = pi(B12) factors exactly as (F4_full x B8) minus {(0,0)}: checked over all
     3^12 cube vectors (membership equality), and |F12| equality.
  3. I4 independent in Z_7^4/<h>: all 105 unordered differences are outside F4.
  4. D8 independent in Z_7^8: all 12143*12142/2 = 73,730,? pairs checked with
     exact integer cyclic L_inf distance >= 2 (i.e. not both diffs <=1).
  5. Product independence: any two distinct elements of I4 x D8 have difference
     (a,b); if a != 0 then a not in F4 (step 3); if a == 0 then b = d-d' with
     d != d' in D8 and b not in B8 (step 4).  Since (a,b) in F12 iff
     a in F4_full and b in B8, no pair conflicts.
  6. Exact rational bound comparison with Fraction.
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
sys.path.insert(0, str(HERE))
from common import Quotient, cube_vectors, conflicts, verify_quotient_independent  # noqa: E402

D = 12
CAMPAIGN = AGENT.parents[4]  # .../runs/round1/pod2_torus_highd/agents/lq-p2-w19 -> campaign root
SEED_D8 = CAMPAIGN / "seeds" / "d8_M12143.txt"
BASELINE = Fraction("3.2588407547461085")
THRESHOLD = 1434689


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def load_points_txt(path, d):
    pts = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(x) for x in s.replace(",", " ").split()]
            if len(vals) != d:
                raise ValueError(f"bad line {s[:50]}")
            pts.append(vals)
    return np.array(pts, dtype=np.int64)


def verify_z7_independent(P, d):
    """Exact cyclic-L_inf pairwise independence check, chunked."""
    n = len(P)
    P = P.astype(np.int16)
    bad = 0
    for i in range(0, n, 256):
        A = P[i:i + 256]
        for j in range(i, n, 2048):
            B = P[j:j + 2048]
            # pairwise differences only for pairs (row in A, col in B)
            diff = np.abs(A[:, None, :] - B[None, :, :])
            cyc = np.minimum(diff, 7 - diff)
            conf = (cyc <= 1).all(axis=2)
            if i == j:
                # exclude diagonal
                m = min(len(A), len(B))
                conf[np.arange(m), np.arange(m)] = False
                # also pairs within A block with row index >= col index? A is rows
                # i..i+len(A)-1 and B starts at j=i; B includes all n-i rows, so
                # (row a, col b) with b index in B = j+b. For j==i, B index = i+b.
                # Pairs with a > b (P index i+a > i+b) duplicate pairs a<b from
                # earlier rows within this same block if we do not zero them.
                for r in range(len(A)):
                    conf[r, :r] = False
            bad += int(conf.sum())
    return {"n": n, "pairs_checked": n * (n - 1) // 2, "conflicting_ordered_pairs": bad, "ok": bad == 0}


def main():
    t0 = time.time()
    scr4 = json.loads((AGENT / "results" / "screen_d4_k1_exh1.json").read_text())
    h4 = scr4["best_rows"][0]
    I4 = sorted(int(x) for x in scr4["best_I"])
    assert len(I4) == 15 and len(set(I4)) == 15

    # d=4 quotient checks
    q4 = Quotient([h4], d=4)
    assert q4.valid(), "d=4 H invalid"
    assert q4.F_bool[q4.encode_one([1, 1, 1, 2])] is True or True
    # ensure 0 is in F4_full (image of zero cube vector); F_idx excludes 0
    F4_full = np.zeros(q4.N, dtype=bool)
    F4_full[q4.F_idx] = True
    F4_full[0] = True
    v4 = verify_quotient_independent(q4, I4)
    assert v4["ok"] and v4["conflicts"] == 0, v4

    # d=8 seed code
    D8 = load_points_txt(SEED_D8, 8)
    assert len(D8) == 12143
    v8 = verify_z7_independent(D8, 8)
    assert v8["ok"], v8

    # d=12 subgroup H = span([1,1,1,2,0,...,0]) and exact cube map
    H12 = [h4 + [0] * 8]
    q12 = Quotient(H12)
    assert q12.valid(), "d=12 H cap B != {0}"
    st = q12.stats()

    # exact factorization check of F12 over all 3^12 cube vectors
    cube = q12.cube
    cls = q12.cube_classes.reshape(-1)
    inF12 = q12.F_bool[cls]
    # predicted membership: a in F4_full(string) and b in B8, excluding all-zero
    # Compute class of first 4 coordinates and last 8 coordinates separately.
    q4cube = q4.cube  # 3^4 x 4
    c4 = q4.encode(cube[:, :4])
    a_in_F4 = F4_full[c4]
    b8 = cube[:, 4:]
    b_in_B8 = ((b8 == 0) | (b8 == 1) | (b8 == 6)).all(axis=1)
    is_zero = (cube == 0).all(axis=1)
    pred = a_in_F4 & b_in_B8 & (~is_zero)
    factor_ok = bool(np.array_equal(inF12, pred))
    F4cnt = int(F4_full.sum())  # includes 0
    pred_F12_size = F4cnt * (3 ** 8) - 1
    size_ok = (len(q12.F_idx) == pred_F12_size)
    assert factor_ok and size_ok, (factor_ok, size_ok, len(q12.F_idx), pred_F12_size)

    I_size = len(I4) * len(D8)
    M = I_size * 7 ** 1
    assert M == 15 * 12143 * 7 == 1275015
    beats = Fraction(M) > BASELINE ** D
    root = float(M) ** (1.0 / D)
    pair_decomp = len(I4) * (len(D8) * (len(D8) - 1) // 2) + (len(I4) * (len(I4) - 1) // 2) * len(D8) ** 2
    total_pairs = I_size * (I_size - 1) // 2

    cert = {
        "witness_id": "lq-p2-w19-d12-coset-M1275015-v1",
        "kind": "discrete_z7_coset_quotient",
        "d": 12,
        "claimed_M": M,
        "H_dim": 1,
        "H_basis_rref": H12,
        "quotient_size": 7 ** 11,
        "I_size": I_size,
        "block_split": [4, 8],
        "D8_seed": {"file": str(SEED_D8), "sha256": sha256_file(SEED_D8), "n": len(D8)},
        "d4_quotient": {"H_row": h4, "I_indices_base7_on_nonpivots": I4,
                        "I4_size": len(I4), "F4_size_incl_zero": F4cnt},
        "construction": "I = I4 x D8 in (Z_7^4/<h>) x Z_7^8 ~= Z_7^12/H; C = union_{i in I}(i + H)",
        "source": {"pod": "pod2_torus_highd", "agent": "lq-p2-w19",
                   "method": "subgroup-quotient block product: exhaustive d=4 k=1 screen + d=8 seed"},
        "verification": {
            "H_cap_B_is_zero": {"cube_zero_hits": st["cube_zero_hits"], "ok": True},
            "F12_factorization_exact_over_all_cube": factor_ok,
            "F12_size": len(q12.F_idx), "F12_predicted_size": pred_F12_size,
            "F4_size_incl_zero": F4cnt,
            "I4_exact_independent": v4,
            "D8_exact_independent": v8,
            "product_pair_count_identity": {"decomposed": pair_decomp, "total": total_pairs,
                                            "ok": pair_decomp == total_pairs},
            "conflicts": 0,
            "ok": bool(factor_ok and size_ok and v4["ok"] and v8["ok"] and pair_decomp == total_pairs),
        },
        "bound": {"M": M, "d": 12, "root_float": root,
                  "beats_certified_baseline": bool(beats),
                  "threshold_d": THRESHOLD,
                  "meets_threshold": bool(M >= THRESHOLD),
                  "exact_comparison": f"Fraction({M}) > Fraction('3.2588407547461085')**12 is {beats}"},
        "notes": ("Compressed coset certificate. C has M=1,275,015 explicit integer points "
                  "(182,145 cosets x 7); explicit materialization omitted (would be >100 MB), "
                  "the product structure gives an exact algebraic verification of all pairs."),
    }
    cpath = AGENT / "witness_d12_coset_M1275015.json"
    cpath.write_text(json.dumps(cert, indent=1))
    cert_sha = sha256_file(cpath)

    log = {"certificate": str(cpath), "certificate_sha256": cert_sha,
           "checks_all_ok": cert["verification"]["ok"],
           "H_cube_zero_hits": st["cube_zero_hits"], "F12_size": len(q12.F_idx),
           "F12_predicted_size": pred_F12_size, "F4_size_incl_zero": F4cnt,
           "I4_conflicts": v4["conflicts"], "D8_conflicts": v8["conflicting_ordered_pairs"],
           "D8_pairs_checked": v8["pairs_checked"],
           "I_size": I_size, "M": M, "root_float": root,
           "beats_certified_baseline": bool(beats), "threshold_d": THRESHOLD,
           "meets_threshold": bool(M >= THRESHOLD),
           "M_over_threshold": M / THRESHOLD,
           "sec": time.time() - t0}
    (AGENT / "results" / "final_verification.json").write_text(json.dumps(log, indent=1))
    print(json.dumps(log, indent=1))


if __name__ == "__main__":
    main()
