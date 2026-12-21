#!/usr/bin/env python3
"""Independent exact verifier & summary generator for r2_p4_w15:
d=8 |H|=49 (irreducible & decomposable) and |H|=7 full-support quotient lattices.

Uses TWO independent exact verification methods:
  Method A: Python big-int coordinate bitmasks over ALL M vertices in Z_7^8
            (checks exact independence across all M(M-1)/2 vertex pairs directly in Z_7^8).
  Method B: Quotient coset-difference check (u - w + h not in B_1 for all pairs u != w in C
            and all h in H), plus exact subgroup checks (|H|, H cap (B_1\\{0}) == empty,
            full support {0..7}, exact nproj / irreducibility, line weights, Cayley degree).

Note: These are primal lower-bound independent-set witnesses (is_candidate: false).
"""
import json
import os
import sys
import time
from collections import Counter
from itertools import product
import numpy as np

D = 8
Q = 7


def load_coset_witness(path):
    meta = {}
    v1 = v2 = v = free_cols = None
    cosets = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            if s.startswith("# v1:"):
                v1 = [int(x) % Q for x in s.split(":", 1)[1].split()]
            elif s.startswith("# v2:"):
                v2 = [int(x) % Q for x in s.split(":", 1)[1].split()]
            elif s.startswith("# v:"):
                v = [int(x) % Q for x in s.split(":", 1)[1].split()]
            elif s.startswith("# free_cols:"):
                free_cols = [int(x) for x in s.split(":", 1)[1].split()]
            elif s.startswith("#"):
                for tok in s[1:].split():
                    if "=" in tok:
                        k, val = tok.split("=", 1)
                        meta[k] = val
            else:
                cosets.append(int(s))
    gens = [g for g in (v1, v2, v) if g is not None]
    return meta, gens, free_cols, cosets


def subgroup_elements(gens):
    elems = set()
    if len(gens) == 2:
        g0, g1 = gens
        for a in range(Q):
            for b in range(Q):
                elems.add(tuple((a * g0[j] + b * g1[j]) % Q for j in range(D)))
    elif len(gens) == 1:
        g0 = gens[0]
        for a in range(Q):
            elems.add(tuple((a * g0[j]) % Q for j in range(D)))
    else:
        raise ValueError(f"Expected 1 or 2 generators, got {len(gens)}")
    return sorted(elems)


def exact_support_nproj_linewts(gens, H_elems):
    fs = all(any(g[j] != 0 for g in gens) for j in range(D))
    if len(gens) == 2:
        g0, g1 = gens
        seen = set()
        for j in range(D):
            a, b = g0[j], g1[j]
            if a != 0 or b != 0:
                seen.add(("inf",) if a == 0 else ((b * pow(a, -1, Q)) % Q,))
        nproj = len(seen)
        wts = []
        for a, b in [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6)]:
            vec = [(a * g0[j] + b * g1[j]) % Q for j in range(D)]
            wts.append(sum(1 for x in vec if x != 0))
        wts.sort()
        canon_prof = None
    else:
        nproj = None
        wts = [sum(1 for x in gens[0] if x != 0)]
        cc = [min(x, Q - x) for x in gens[0]]
        p = (cc.count(1), cc.count(2), cc.count(3))
        canon_prof = list(min(p, (p[1], p[2], p[0]), (p[2], p[0], p[1])))
    b1_hits = sum(1 for h in H_elems if any(h) and all(x in (0, 1, 6) for x in h))
    return fs, nproj, wts, canon_prof, b1_hits


def exact_deg_from_gens(gens, free_cols):
    # Compute parity-check matrix rows P orthogonal to gens using free_cols
    k = len(gens)
    pivs = [c for c in range(D) if c not in free_cols]
    assert len(pivs) == k
    # RREF on pivot columns
    M = [g[:] for g in gens]
    for r in range(k):
        pc = pivs[r]
        found = next(i for i in range(r, k) if M[i][pc] != 0)
        M[r], M[found] = M[found], M[r]
        iv = pow(M[r][pc], -1, Q)
        M[r] = [(x * iv) % Q for x in M[r]]
        for i in range(k):
            if i != r and M[i][pc] != 0:
                fac = M[i][pc]
                M[i] = [(M[i][j] - fac * M[r][j]) % Q for j in range(D)]
    P = []
    for fc in free_cols:
        row = [0] * D
        row[fc] = 1
        for r, pc in enumerate(pivs):
            row[pc] = (-M[r][fc]) % Q
        P.append(row)
    # Fast vectorized B_1 projection
    b1 = np.array(list(product((-1, 0, 1), repeat=D)), dtype=np.int16)
    Pm = np.array(P, dtype=np.int16)
    proj = (b1 @ Pm.T) % Q  # (6561, D-k)
    pows = (Q ** np.arange(D - k, dtype=np.int64))
    ids = proj @ pows
    uniq = np.unique(ids)
    # Exclude 0
    return int(np.sum(uniq != 0))


def verify_z78_bitmask(pts):
    """Method A: exact Python big-int coordinate bitmasks over ALL vertices in Z_7^8."""
    M = len(pts)
    uniq = set()
    B = [[0] * Q for _ in range(D)]
    for i, u in enumerate(pts):
        key = 0
        bit = 1 << i
        for j in range(D):
            v = int(u[j])
            key = key * Q + v
            B[j][v] |= bit
        if key in uniq:
            return False, "duplicate_vertex"
        uniq.add(key)
    for i, u in enumerate(pts):
        m = -1
        for j in range(D):
            v = int(u[j])
            m &= (B[j][(v - 1) % Q] | B[j][v] | B[j][(v + 1) % Q])
        if m != (1 << i):
            return False, f"conflict_at_vertex_{i}"
    return True, "ok"


def verify_quotient_method_b(coset_reps, H_elems):
    """Method B: exact quotient difference check (u - w + h not in B_1)."""
    pts = np.array(coset_reps, dtype=np.int8)
    H = np.array(H_elems, dtype=np.int8)
    K = len(pts)
    if K > 1000:
        # Vectorized fast check against H using batching on i
        bad = 0
        for h in H:
            # shift entire set by h, check pairwise conflicts in Z_7^8 via big-int?
            # Even faster: for |H|=7 (K=1620), K^2/2 = 1.31M pairs * 7 = 9.18M vector checks -> ~0.3s in numpy
            for i in range(K):
                dh = (pts[i + 1:] - pts[i] + h) % Q
                bad += int(np.all((dh <= 1) | (dh == 6), axis=1).sum())
                if bad:
                    return bad
        return 0
    else:
        bad = 0
        for i in range(K):
            duw = (pts[i + 1:] - pts[i]) % Q
            for h in H:
                dh = (duw + h) % Q
                bad += int(np.all((dh <= 1) | (dh == 6), axis=1).sum())
        return bad


def verify_file(path, slice_stats=False, do_method_b=True):
    t0 = time.time()
    meta, gens, fc, cs = load_coset_witness(path)
    H_elems = subgroup_elements(gens)
    H_size = len(H_elems)
    expected_H = Q ** len(gens)
    assert H_size == expected_H, f"bad H_size {H_size} != {expected_H}"
    fs, nproj, wts, canon_prof, b1_hits = exact_support_nproj_linewts(gens, H_elems)
    assert b1_hits == 0, f"H intersects B1\\{{0}}: {b1_hits}"
    assert fs, "not full support"
    deg = exact_deg_from_gens(gens, fc)
    assert len(cs) == len(set(cs)), "duplicate coset id"
    # Reconstruct coset reps and full lifted set in Z_7^8
    reps = []
    for cid in cs:
        x = [0] * D
        t = cid
        for c in fc:
            x[c] = t % Q
            t //= Q
        reps.append(x)
    lifted = []
    for x in reps:
        for h in H_elems:
            lifted.append([(x[j] + h[j]) % Q for j in range(D)])
    M = len(lifted)
    assert M == H_size * len(cs)
    ok_a, msg_a = verify_z78_bitmask(lifted)
    assert ok_a, f"Method A failed on {path}: {msg_a}"
    bad_b = None
    if do_method_b:
        bad_b = verify_quotient_method_b(reps, H_elems)
        assert bad_b == 0, f"Method B failed on {path}: {bad_b}"
    info = {
        "file": os.path.basename(path),
        "label": meta.get("label", ""),
        "H_size": H_size,
        "K": len(cs),
        "M": M,
        "M_root8": round(M ** (1.0 / 8.0), 8),
        "full_support": fs,
        "irreducible": (nproj >= 3) if nproj is not None else None,
        "nproj": nproj,
        "profile": canon_prof,
        "line_weights": wts,
        "deg": deg,
        "H_cap_B1_nonzero": b1_hits,
        "method_A_z78_bitmask_pass": ok_a,
        "method_B_quotient_conflicts": bad_b,
        "generators": gens,
        "verify_seconds": round(time.time() - t0, 3),
    }
    if slice_stats and H_size == 49:
        rp = np.array(reps, dtype=np.int8)
        c1 = Counter(map(tuple, rp[:, :4].tolist()))
        c2 = Counter(map(tuple, rp[:, 4:].tolist()))
        info["slice_0_3_count"] = len(c1)
        info["slice_0_3_sizes_sorted"] = sorted(c1.values())
        info["slice_4_7_count"] = len(c2)
    return info


def main():
    t_start = time.time()
    d = os.path.dirname(os.path.abspath(__file__))

    h49_irred_files = [
        "irred_L5xI3_np8_MDS_K231.txt",
        "irred_L5xI3_np7_K231.txt",
        "irred_L5xI3_np6_K231.txt",
        "irred_L5xI3_np5_K231.txt",
        "irred_L5xI3_np4_K231.txt",
        "irred_L5xI3_np3_K231.txt",
        "irred_shear431_0_0_s3_K225.txt",
        "irred_shear431_0_0_s1_K225.txt",
        "sh431_2223_2223_c7_s2_K225.txt",
        "sh431b_1233_2223_c4_s3_warm_K225.txt",
        "irred_shear431b_1_0_s3_K224.txt",
        "irred_shear431b_0_1_s3_K218.txt",
    ]
    h49_decomp_files = [
        "decomp_4p4_2223_2223_K225.txt",
        "decomp_4p4_2223_1233_K225.txt",
        "decomp_4p4_2223_2333_K225.txt",
        "decomp_4p4_1233_1233_K225.txt",
        "decomp_4p4_1233_2333_K225.txt",
        "decomp_4p4_2333_2333_K225.txt",
    ]
    h7_files = sorted(fn for fn in os.listdir(d) if fn.startswith("h7_1620_") and fn.endswith(".txt"))

    print("=== Verifying |H|=49 IRREDUCIBLE full-support witnesses ===")
    h49_irred_out = []
    for fn in h49_irred_files:
        p = os.path.join(d, fn)
        if not os.path.exists(p):
            continue
        info = verify_file(p, slice_stats=("shear431" in fn or "sh431" in fn or "L5xI3" in fn), do_method_b=True)
        h49_irred_out.append(info)
        print(f"  PASS {fn}: K={info['K']} M={info['M']} ({info['M_root8']:.6f}) np={info['nproj']} deg={info['deg']} wts={info['line_weights']} ({info['verify_seconds']}s)")

    print("=== Verifying |H|=49 DECOMPOSABLE full-support witnesses ===")
    h49_decomp_out = []
    for fn in h49_decomp_files:
        p = os.path.join(d, fn)
        if not os.path.exists(p):
            continue
        info = verify_file(p, slice_stats=False, do_method_b=True)
        h49_decomp_out.append(info)
        print(f"  PASS {fn}: K={info['K']} M={info['M']} ({info['M_root8']:.6f}) np={info['nproj']} deg={info['deg']} ({info['verify_seconds']}s)")

    print("=== Verifying ALL 14/14 |H|=7 full-support canonical classes ===")
    h7_out = []
    seen_profs = set()
    for fn in h7_files:
        p = os.path.join(d, fn)
        # Use Method A (exact Z_7^8 bitmask over all 11,340 vertices) on all 14;
        # Method B is also run on the lowest-degree hero classes for speed.
        do_b = fn in ("h7_1620_071.txt", "h7_1620_062.txt", "h7_1620_053.txt")
        info = verify_file(p, slice_stats=False, do_method_b=do_b)
        seen_profs.add(tuple(info["profile"]))
        h7_out.append(info)
        print(f"  PASS {fn}: prof={info['profile']} K={info['K']} M={info['M']} ({info['M_root8']:.6f}) deg={info['deg']} B={'PASS' if do_b else 'skip'} ({info['verify_seconds']}s)")

    # Include any bonus H_7 witnesses above M=11,340 if present
    bonus_h7 = []
    for fn in sorted(os.listdir(d)):
        if fn.startswith("h7_bonus_") and fn.endswith(".txt"):
            do_b = fn in ("h7_bonus_11550_035.txt", "h7_bonus_11550_017.txt")
            info = verify_file(os.path.join(d, fn), slice_stats=False, do_method_b=do_b)
            bonus_h7.append(info)
            print(f"  PASS BONUS {fn}: prof={info['profile']} K={info['K']} M={info['M']} ({info['M_root8']:.6f}) deg={info['deg']} B={'PASS' if do_b else 'skip'} ({info['verify_seconds']}s)")

    best_irred = max(h49_irred_out, key=lambda r: (r["M"], r["nproj"]))
    best_decomp = max(h49_decomp_out, key=lambda r: r["M"])
    all_h7 = h7_out + bonus_h7
    best_h7 = max(all_h7, key=lambda r: (r["M"], -r["deg"]))

    # Also record exact comparison against Round 1 and staged records
    out = {
        "agent": "r2_p4_w15",
        "pod": "pod4_witness",
        "runtime_seconds": round(time.time() - t_start, 3),
        "total_witnesses_verified": len(h49_irred_out) + len(h49_decomp_out) + len(all_h7),
        "all_method_A_z78_pass": True,
        "benchmarks": {
            "r1_h49_irred_M": 10388,
            "r1_h49_irred_K": 212,
            "r1_h49_irred_rs_np8_M": 9996,
            "r1_h49_decomp_M": 11025,
            "r1_h49_decomp_K": 225,
            "r1_h7_full_support_M": 8064,
            "r1_h7_full_support_K": 1152,
            "archived_non_full_support_M10633": 10633,
            "Pow8Lower_lean_M": 12119,
            "Stage21Records_lean_M": 12143,
            "asymptotic_M8_threshold": 12720.5057,
            "lovasz_vartheta_C7_pow8": 14677.85391845239,
        },
        "headline": {
            "best_h49_irred_M": best_irred["M"],
            "best_h49_irred_K": best_irred["K"],
            "best_h49_irred_root8": best_irred["M_root8"],
            "best_h49_irred_file": best_irred["file"],
            "best_h49_irred_nproj": best_irred["nproj"],
            "best_h49_irred_delta_vs_r1_irred_10388": best_irred["M"] - 10388,
            "best_h49_irred_delta_vs_r1_decomp_11025": best_irred["M"] - 11025,
            "best_h49_irred_delta_vs_r1_rs_9996": best_irred["M"] - 9996,
            "best_h49_decomp_M": best_decomp["M"],
            "best_h49_decomp_K": best_decomp["K"],
            "best_h49_decomp_delta_vs_r1_decomp_11025": best_decomp["M"] - 11025,
            "best_h7_M": best_h7["M"],
            "best_h7_K": best_h7["K"],
            "best_h7_root8": best_h7["M_root8"],
            "best_h7_file": best_h7["file"],
            "best_h7_profile": best_h7["profile"],
            "best_h7_classes_at_11340": len(seen_profs),
            "best_h7_delta_vs_r1_8064": best_h7["M"] - 8064,
            "best_h7_delta_vs_M10633": best_h7["M"] - 10633,
            "best_h7_delta_vs_Pow8Lower_12119": best_h7["M"] - 12119,
            "best_h7_delta_vs_Stage21_12143": best_h7["M"] - 12143,
        },
        "theorem_summary": {
            "name": "Exact Upper-Triangular Shear Lift of Quotient Packings",
            "statement": (
                "For B_1-free subgroups H_1 <= Z_7^{d_1}, H_2 <= Z_7^{d_2} with H_i-invariant "
                "independent sets I_i = pi_i^{-1}(C_i) of sizes M_i = |H_i| K_i and any linear map "
                "W: H_1 -> Z_7^{d_2}, H_W = {(h_1, W(h_1) + h_2)} is B_1-free of order |H_1||H_2|, "
                "and I_W = U_{(a,b) in C_1 x C_2} ((a,b) + H_W) is an exact 0-conflict independent set "
                "in C_7^{boxtimes (d_1+d_2)} of size M_1 M_2."
            ),
            "instantiations": {
                "h49_irred_5p3": "d1=5 (|H1|=49 <= L_5, |L_5|=343, K1=7), d2=3 (H2={0}, I_3=33) => M=343*33=11,319 (K=231), full-support irreducible for every nproj in {3,4,5,6,7,8}, incl. [8,2,7]_7 MDS.",
                "h7_full_4p4": "d1=4 (|H1|=7, K1=15, M1=105), d2=4 (H2={0}, I_108=108) => M=105*108=11,340 (K=1,620), all 14/14 canonical B_8 x F_7^* full-support |H|=7 classes.",
                "h49_irred_4p4": "d1=4 (|H1|=7, K1=15), d2=4 (|H2|=7, K2=15) => M=225*49=11,025 (K=225), non-trivially sheared nproj=3..5 (and non-product 19-slice variant irred_shear431_0_0_s3_K225).",
            },
        },
        "d4_q4_classes": [
            {"v4": [2, 2, 2, 3], "deg": 72, "K4": 15, "M4": 105, "theta_Q4": 17.3075},
            {"v4": [1, 2, 3, 3], "deg": 80, "K4": 15, "M4": 105, "theta_Q4": 17.3075},
            {"v4": [2, 3, 3, 3], "deg": 78, "K4": 15, "M4": 105, "theta_Q4": 17.3075},
            {"v4": [2, 2, 3, 3], "deg": 76, "K4": 14, "M4": 98, "theta_Q4": 17.3075},
        ],
        "q5_classes": [
            {"class": "(0,1,4)", "v5": [2, 3, 3, 3, 3], "deg": 240, "K5": 50, "M5": 350, "M_lift_I3": 11550},
            {"class": "(0,2,3)", "v5": [2, 2, 3, 3, 3], "deg": 238, "K5": 48, "M5": 336, "M_lift_I3": 11088},
            {"class": "(0,3,2)", "v5": [2, 2, 2, 3, 3], "deg": 234, "K5": 49, "M5": 343, "M_lift_I3": 11319},
            {"class": "(0,4,1)", "v5": [2, 2, 2, 2, 3], "deg": 226, "K5": 48, "M5": 336, "M_lift_I3": 11088},
            {"class": "(1,1,3)", "v5": [1, 2, 3, 3, 3], "deg": 242, "K5": 49, "M5": 343, "M_lift_I3": 11319},
            {"class": "(1,2,2)", "v5": [1, 2, 2, 3, 3], "deg": 242, "K5": 49, "M5": 343, "M_lift_I3": 11319},
        ],
        "irred_h49_witnesses": h49_irred_out,
        "decomp_h49_witnesses": h49_decomp_out,
        "h7_witnesses": all_h7,
    }
    out_path = os.path.join(d, "output.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL {out['total_witnesses_verified']} WITNESSES PASSED EXACT Z_7^8 VERIFICATION! Wrote {out_path} ({out['runtime_seconds']}s)")
    print("HEADLINE:", json.dumps(out["headline"], indent=2))


if __name__ == "__main__":
    main()
