#!/usr/bin/env python3
"""qd-p3-w01: exact Gao binary-block decomposition of the d=10 M=134705 seed.

Loads the campaign seed and a local read-only copy of the extracted d=5 Gao
gadget (lq-p3-w07 gadget.json, sha256 d400153d...), re-checks the gadget
conditions independently, rebuilds the seven Gao blocks
  B1xB2, R1xX2^0, PH1xX2^H, PV1xX2^V, X1^0xR2, X1^HxP2^V, X1^VxP2^H
and proves set equality with the seed (disjoint union, exact counts).

Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_decomposition.py
"""
from pathlib import Path
import hashlib
import itertools
import json

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
SEED = CAMP / "seeds" / "d10_M134705.json"
GADGET = HERE / "gadget_copy.json"
GADGET_SHA_EXPECTED = "d400153de297f61d535ff5fbcd5cabd3ec65cf6d63a647ab375a750c1c98a3c1"


def enc7(p, d):
    return sum(int(p[j]) * (7 ** j) for j in range(d))


def cyc_adj(a, b):
    """True iff a and b are equal or cyclic-Chebyshev-adjacent in Z7^d."""
    return all(min((a[j] - b[j]) % 7, (b[j] - a[j]) % 7) <= 1 for j in range(len(a)))


def independent(points):
    pts = list(points)
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            if cyc_adj(pts[i], pts[j]):
                return False, (pts[i], pts[j])
    return True, None


def cross_independent(A, B):
    for a in A:
        for b in B:
            if cyc_adj(a, b):
                return False, (a, b)
    return True, None


def gao_profile_product(p, q):
    a, t, s, o, h, v = p
    A, Tt, S, O, H, V = q
    na = (a - t) * (A - Tt) + t * S + s * Tt
    nt = t * O + o * Tt
    ns = s * S
    no = o * O + (h + v) * (H + V)
    nh = h * O + o * V
    nv = v * O + o * H
    assert no + nh + nv == ns
    return (na, nt, ns, no, nh, nv)


def main():
    raw = SEED.read_bytes()
    seed_sha = hashlib.sha256(raw).hexdigest()
    seed_obj = json.loads(raw.decode())
    seed_points = [tuple(int(v) for v in p) for p in seed_obj["points"]]
    seed_set = set(seed_points)
    assert len(seed_set) == len(seed_points) == 134705

    grad = GADGET.read_bytes()
    gadget_sha = hashlib.sha256(grad).hexdigest()
    gadget = json.loads(grad.decode())

    T = lambda key: [tuple(int(v) for v in p) for p in gadget[key]]
    I = T("I")
    R = T("R")
    Q = T("Q")
    PH = T("P_H")
    PV = T("P_V")
    X = T("X")
    X0 = T("X0")
    XH = T("XH")
    XV = T("XV")
    B = [p for p in I if p not in set(R)]
    setR, setQ = set(R), set(Q)
    setB = set(B)

    # ---------------- independent re-check of gadget conditions ----------------
    gadget_checks = {}
    ok, pair = independent(I)
    gadget_checks["I_independent"] = ok
    gadget_checks["I_size_367"] = len(I) == 367
    gadget_checks["R_Q_sizes_4"] = len(R) == 4 and len(Q) == 4
    gadget_checks["R_Q_disjoint"] = len(setR & setQ) == 0
    okP, _ = independent(PH)
    okV, _ = independent(PV)
    gadget_checks["PH_independent"] = okP
    gadget_checks["PV_independent"] = okV
    gadget_checks["PH_PV_complementary_transversals"] = (
        len(PH) == len(PV) == 4
        and len(set(PH) & set(PV)) == 0
        and set(PH) | set(PV) == setR | setQ
        and len(setR | setQ) == 8
    )
    okX, _ = independent(X)
    gadget_checks["X_independent"] = okX
    gadget_checks["X_size_367"] = len(X) == 367
    gadget_checks["X0_XH_XV_partition_X"] = (
        len(X0) == 349 and len(XH) == 9 and len(XV) == 9
        and set(X0) | set(XH) | set(XV) == set(X)
        and len(set(X0) & set(XH)) == len(set(X0) & set(XV)) == len(set(XH) & set(XV)) == 0
    )
    # XH = X cap N(PH), XV = X cap N(PV), X0 = X \ (N(PH) cup N(PV))
    def near_any(p, S):
        return any(cyc_adj(p, s) for s in S)
    XH_calc = [p for p in X if near_any(p, PH)]
    XV_calc = [p for p in X if near_any(p, PV)]
    X0_calc = [p for p in X if not near_any(p, PH) and not near_any(p, PV)]
    gadget_checks["XH_equals_X_cap_N_PH"] = set(XH_calc) == set(XH)
    gadget_checks["XV_equals_X_cap_N_PV"] = set(XV_calc) == set(XV)
    gadget_checks["X0_equals_X_minus_N_PH_union_N_PV"] = set(X0_calc) == set(X0)
    gadget_checks["gadget_file_checks_all_true"] = all(gadget["checks"].values())
    gadget_checks["R_equals_PH_as_sets"] = setR == set(PH)
    gadget_checks["Q_equals_PV_as_sets"] = setQ == set(PV)
    # the seven private-pair centres are R subset I; Q disjoint from I; R has 7
    # private neighbours in the d5 seed (4 selected as gadget pairs)
    gadget_checks["R_subset_I"] = setR <= set(I)
    gadget_checks["Q_disjoint_I"] = len(setQ & set(I)) == 0
    gadget_checks["X_disjoint_I"] = len(set(X) & set(I)) == 0
    gadget_checks["B_size_363"] = len(B) == 363

    # ---------------- seven Gao blocks ----------------
    blocks = [
        ("B1xB2", B, B),
        ("R1xX2^0", R, X0),
        ("PH1xX2^H", PH, XH),
        ("PV1xX2^V", PV, XV),
        ("X1^0xR2", X0, R),
        ("X1^HxP2^V", XH, PV),
        ("X1^VxP2^H", XV, PH),
    ]
    block_records = []
    union = set()
    total = 0
    for name, A, C in blocks:
        blk = set(tuple(a) + tuple(c) for a in A for c in C)
        n = len(A) * len(C)
        rec = {
            "name": name,
            "first_factor_size": len(A),
            "second_factor_size": len(C),
            "expected_product_size": n,
            "distinct_points": len(blk),
            "points": len(blk),
            "prime_to_seed": blk <= seed_set,
            "overlap_with_previous_blocks": len(blk & union),
            "sorted_point_ids_sha256": hashlib.sha256(
                ("\n".join(str(v) for v in sorted(enc7(p, 10) for p in blk)) + "\n").encode()
            ).hexdigest(),
        }
        assert len(blk) == n and blk <= seed_set and len(blk & union) == 0
        union |= blk
        total += len(blk)
        block_records.append(rec)

    union_equals_seed = union == seed_set
    assert union_equals_seed and total == 134705

    # ---------------- independent factor/cross-block separation checks ----------------
    # Each block is a Cartesian product of independent sets; every pair of
    # blocks is separated in the first or in the second coordinate.
    factors = {}
    for name, A, C in blocks:
        okA, _ = independent(A)
        okC, _ = independent(C)
        factors[name] = {"first_independent": okA, "second_independent": okC}
    block_pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok_first, _ = cross_independent(Ai, Aj)
            ok_second = None
            if not ok_first:
                ok_second, _ = cross_independent(Ci, Cj)
            block_pair_checks.append({
                "block1": ni, "block2": nj,
                "cross_independent_first": bool(ok_first),
                "cross_independent_second": bool(ok_second) if ok_second is not None else None,
                "separated": bool(ok_first or ok_second),
            })
            assert ok_first or ok_second, (ni, nj)
    all_block_pairs_separated = all(r["separated"] for r in block_pair_checks)

    # ---------------- Gao profile arithmetic ----------------
    gprof = (367, 4, 367, 349, 9, 9)
    p10 = gao_profile_product(gprof, gprof)
    assert p10 == (134705, 2792, 134689, 122125, 6282, 6282)
    direct_block_sizes = {rec["name"]: rec["points"] for rec in block_records}

    result = {
        "agent": "qd-p3-w01",
        "inputs": {
            "seed_path": "seeds/d10_M134705.json",
            "seed_sha256": seed_sha,
            "gadget_copy": "gadget_copy.json",
            "gadget_sha256": gadget_sha,
            "gadget_sha256_expected_from_prior_w07": GADGET_SHA_EXPECTED,
            "gadget_sha256_matches": gadget_sha == GADGET_SHA_EXPECTED,
            "gadget_id": gadget.get("gadget_id"),
            "gadget_profile_tuple": gadget.get("profile_tuple"),
            "gadget_shift": gadget.get("shift"),
            "gadget_selected_pair_indices": gadget.get("selected_pair_indices"),
        },
        "gadget_independent_recheck": gadget_checks,
        "block_structure": {
            "block_order": [rec["name"] for rec in block_records],
            "blocks": block_records,
            "total_points_sum_of_blocks": total,
            "union_cardinality": len(union),
            "seed_cardinality": len(seed_set),
            "disjoint_union_equals_seed_set": bool(union_equals_seed),
            "symmetric_difference_size": len(union ^ seed_set),
            "block_count": len(block_records),
        },
        "block_factor_independence": factors,
        "cross_block_separation": {
            "num_block_pairs": len(block_pair_checks),
            "all_separated": all_block_pairs_separated,
            "pairs": block_pair_checks,
        },
        "profile_arithmetic": {
            "factor_profile_(a,t,s,o,h,v)": list(gprof),
            "lemma1_binary_product_profile": list(p10),
            "direct_block_sizes": direct_block_sizes,
            "note": "a=size of the d10 code; t=2792 selected private pairs; s=o+h+v=134689=|X1||X2|; the three partitions of X product are o=349^2+18^2, h=v=9*349+349*9.",
        },
        "verdict": {
            "exact_decomposition_confirmed": bool(
                union_equals_seed and all(block_records[i]["prime_to_seed"] for i in range(7))
            ),
            "gadget_recheck_all_true": bool(all(gadget_checks.values())),
            "all_block_pairs_separated": all_block_pairs_separated,
        },
    }
    out = HERE / "gao_decomposition.json"
    out.write_text(json.dumps(result, indent=1) + "\n")
    print("seed sha256", seed_sha)
    print("gadget sha256", gadget_sha, "matches", gadget_sha == GADGET_SHA_EXPECTED)
    print("gadget recheck all true", all(gadget_checks.values()))
    for rec in block_records:
        print(f"  {rec['name']:12s} {rec['first_factor_size']:4d} x {rec['second_factor_size']:4d} = {rec['points']:6d} "
              f"prime={rec['prime_to_seed']} overlap_prev={rec['overlap_with_previous_blocks']}")
    print("total", total, "union==seed", union_equals_seed, "symdiff", len(union ^ seed_set))
    print("profile d10", p10, "separated pairs", sum(r["separated"] for r in block_pair_checks), "/", len(block_pair_checks))
    print("wrote", out.name)


if __name__ == "__main__":
    main()
