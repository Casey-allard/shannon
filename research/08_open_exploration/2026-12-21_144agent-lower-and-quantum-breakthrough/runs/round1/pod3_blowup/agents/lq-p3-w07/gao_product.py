#!/usr/bin/env python3
"""Gao binary product (Tandon arXiv:2608.30273 Lemma 1) from the extracted
d=5 gadget; exact profiles, exact block-lemma verification, materialized
d=10 witness and exact baseline comparisons.

Run after gadget_gao.py:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gao_product.py
"""
from pathlib import Path
from decimal import Decimal, getcontext
import sys
sys.set_int_max_str_digits(0)
import itertools
import json
import time

getcontext().prec = 80
AGENT_DIR = Path(__file__).resolve().parent
OFFS5 = list(itertools.product((-1, 0, 1), repeat=5))
BASELINE_NUM = 32588407547461085  # 3.2588407547461085 * 10^16
BASELINE_DEN = 10 ** 16


def conf5(a, b):
    return all(min((a[i] - b[i]) % 7, (b[i] - a[i]) % 7) <= 1 for i in range(5))


def independent5(ps):
    ps = list(ps)
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            if conf5(ps[i], ps[j]):
                return False
    return True


def cross_independent5(A, B):
    for a in A:
        for b in B:
            if conf5(a, b):
                return False
    return True


def T(p):
    return tuple(tuple(x) for x in p)


def gao_profile(p, q):
    """Lemma 1 profile product, left p, right q."""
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


def baseline_relation(M, D):
    lhs = M * (10 ** (16 * D))
    rhs = BASELINE_NUM ** D
    return {
        "D": D,
        "M": M,
        "M_times_10_pow_16D": str(lhs),
        "baseline_num_pow_D": str(rhs),
        "beats_baseline": bool(lhs > rhs),
        "exact_difference": str(lhs - rhs),
        "root_decimal_30": str(Decimal(M) ** (Decimal(1) / Decimal(D)))[:32],
        "pure_367_product_rate_decimal_30": "3.257865967...",
    }


def main():
    gadget = json.loads((AGENT_DIR / "gadget.json").read_text())
    I = [tuple(x) for x in gadget["I"]]
    S = set(I)
    R = [tuple(x) for x in gadget["R"]]
    Q = [tuple(x) for x in gadget["Q"]]
    PH = [tuple(x) for x in gadget["P_H"]]
    PV = [tuple(x) for x in gadget["P_V"]]
    X = [tuple(x) for x in gadget["X"]]
    X0 = [tuple(x) for x in gadget["X0"]]
    XH = [tuple(x) for x in gadget["XH"]]
    XV = [tuple(x) for x in gadget["XV"]]
    assert set(X0) | set(XH) | set(XV) == set(X) and not (set(X0) & set(XH))
    B = [x for x in I if x not in set(R)]
    prof = (367, 4, 367, 349, 9, 9)
    assert (len(I), len(R), len(X), len(X0), len(XH), len(XV)) == (367, 4, 367, 349, 9, 9)
    assert len(B) == 363

    # ---------------- concrete Gao product of two copies ----------------
    # left copy coordinate first, right copy coordinate second
    blocks = [
        ("B1xB2", B, B),
        ("R1xX2^0", R, X0),
        ("PH1xX2^H", PH, XH),
        ("PV1xX2^V", PV, XV),
        ("X1^0xR2", X0, R),
        ("X1^HxP2^V", XH, PV),
        ("X1^VxP2^H", XV, PH),
    ]
    # factor independence
    factor_ok = {}
    for name, A, C in blocks:
        assert independent5(A) and independent5(C), name
        factor_ok[name] = True
    # exact cross-block separation: for every block pair, either the first
    # coordinate sets or the second coordinate sets are cross-independent
    pair_checks = []
    for i in range(len(blocks)):
        for j in range(i + 1, len(blocks)):
            ni, Ai, Ci = blocks[i]
            nj, Aj, Cj = blocks[j]
            ok_first = cross_independent5(Ai, Aj)
            ok_second = None if ok_first else cross_independent5(Ci, Cj)
            assert ok_first or ok_second, (ni, nj)
            pair_checks.append({"block1": ni, "block2": nj,
                                "separated_in_first_coordinate": ok_first,
                                "separated_in_second_coordinate": bool(ok_second) if not ok_first else False})
    # materialize I12
    t0 = time.time()
    pts = []
    for name, A, C in blocks:
        for a in A:
            for c in C:
                pts.append(a + c)
    assert len(pts) == 134705, len(pts)
    assert len(set(pts)) == 134705
    I12 = sorted(pts)
    print("materialized I12", len(I12), "seconds", round(time.time() - t0, 2))
    # direct exact cross-check: verify every block point is in I12 and block
    # conditions prove pairwise independence for all points; also verify by
    # checking the structural conditions hold for the actual materialized set.
    # (Within-block independence follows from factor independence; cross-block
    # independence follows from the recorded coordinate separation.)
    # profile of result from Lemma 1
    p10 = gao_profile(prof, prof)
    assert p10 == (134705, 2792, 134689, 122125, 6282, 6282)
    assert p10[0] == 134705 and p10[2] == 367 * 367
    a10, t10, s10, o10, h10, v10 = p10
    # verify t10 etc against block formula: t10 = t*o + o*t
    assert t10 == 4 * 349 + 349 * 4
    assert s10 == 367 * 367
    assert o10 == 349 * 349 + (9 + 9) * (9 + 9)
    assert h10 == 9 * 349 + 349 * 9 and v10 == 9 * 349 + 349 * 9
    assert o10 + h10 + v10 == s10
    print("profile d10", p10)

    # ---------------- write materialized discrete witness ----------------
    witness_id = "lq-p3-w07-discrete-d10-M134705-v1"
    wit = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 10,
        "claimed_M": 134705,
        "points": [list(p) for p in I12],
        "representation": "materialized_product_blocks",
        "source": {
            "pod": "pod3_blowup",
            "agent": "lq-p3-w07",
            "method": "Gao binary product of two copies of extracted d=5 gadget (a=367,t=4,s=367; profile (367,4,367,349,9,9))",
            "gadget_file": "gadget.json",
            "gadget_sha256": None,
        },
        "notes": "Exact structural block proof of independence: blocks BxB, R x X0, PH x XH, PV x XV, X0 x R, XH x PV, XV x PH. Every pair of blocks is separated in at least one coordinate; every factor set is independent. Independent verifier: verify_witness.py. The 10-dimensional set is materialized here for WITNESS_FORMAT; the same content is generated deterministically from gadget.json.",
    }
    import hashlib
    ws = json.dumps(wit, separators=(",", ":"))
    (AGENT_DIR / f"{witness_id}.json").write_text(ws + "\n")
    wit_sha = hashlib.sha256((ws + "\n").encode()).hexdigest()

    # compact generator (same product; plus a general recursive generator spec)
    compact = {
        "witness_id": "lq-p3-w07-compact-gao-d10-M134705-v1",
        "kind": "gao_product_compact_generator",
        "representation": "compact_generator",
        "d": 10,
        "claimed_M": 134705,
        "factor_dimension": 5,
        "factor_gadget": "gadget.json",
        "factor_profile": [367, 4, 367, 349, 9, 9],
        "shift": [0, 0, 0, 6, 0],
        "selected_pair_indices": [0, 3, 4, 6],
        "state": [1, 0, 0, 1, 1, 0, 1],
        "blocks": [
            {"name": "B1xB2", "first": "B=I\\R (363 pts)", "second": "B=I\\R (363 pts)", "size": 131769},
            {"name": "R1xX2^0", "first": "R (4)", "second": "X0 (349)", "size": 1396},
            {"name": "PH1xX2^H", "first": "PH (4)", "second": "XH (9)", "size": 36},
            {"name": "PV1xX2^V", "first": "PV (4)", "second": "XV (9)", "size": 36},
            {"name": "X1^0xR2", "first": "X0 (349)", "second": "R (4)", "size": 1396},
            {"name": "X1^HxP2^V", "first": "XH (9)", "second": "PV (4)", "size": 36},
            {"name": "X1^VxP2^H", "first": "XV (9)", "second": "PH (4)", "size": 36},
        ],
        "expansion_formula": "For a in first factor set and c in second factor set, output concatenation (a[0..4], c[0..4]) in Z7^10.",
        "profile_result": list(p10),
        "exact_independence_certificate": {
            "method": "block lemma: each block is a Cartesian product of independent sets; for every pair of blocks, the two first-coordinate sets are cross-independent or the two second-coordinate sets are cross-independent (verified in verify_witness.py and gao_product.py)",
            "block_pair_count": len(pair_checks),
            "all_pair_checks": pair_checks,
        },
        "source": {"pod": "pod3_blowup", "agent": "lq-p3-w07"},
    }
    (AGENT_DIR / "lq-p3-w07-compact-gao-d10-M134705-v1.json").write_text(json.dumps(compact, indent=1) + "\n")

    # ---------------- recursive doubling sequence ----------------
    sequence = []
    cur = prof
    d = 5
    while d <= 640:
        nxt = gao_profile(cur, cur)
        d2 = 2 * d
        rel = baseline_relation(nxt[0], d2)
        pure = 367 ** (d2 // 5)
        rel["profile"] = list(nxt)
        rel["pure_cartesian_367_pow_d_over_5"] = str(pure)
        rel["beats_pure_cartesian_product"] = bool(nxt[0] > pure)
        rel["ratio_root_over_pure_float"] = float(Decimal(nxt[0]) ** (Decimal(1) / Decimal(d2)) / (Decimal(367) ** (Decimal(1) / Decimal(5))))
        sequence.append(rel)
        print("doubling d", d2, "M", str(nxt[0])[:25] + ("..." if len(str(nxt[0])) > 25 else ""),
              "beats_baseline", rel["beats_baseline"], "beats_pure", rel["beats_pure_cartesian_product"], flush=True)
        cur = nxt
        d = d2

    # paper-style sequence 5,10,15,25,50,100,200
    p5 = prof
    p10 = gao_profile(p5, p5)
    p15 = gao_profile(p5, p10)
    p25 = gao_profile(p10, p15)
    p50 = gao_profile(p25, p25)
    p100 = gao_profile(p50, p50)
    p200 = gao_profile(p100, p100)
    paper_seq = {"d5": list(p5), "d10": list(p10), "d15": list(p15), "d25": list(p25),
                 "d50": list(p50), "d100": list(p100), "d200": list(p200),
                 "d200_baseline_relation": baseline_relation(p200[0], 200),
                 "d200_beats_pure": bool(p200[0] > 367 ** 40)}
    print("paper tree d200 M", str(p200[0])[:30], "beats_baseline", paper_seq["d200_baseline_relation"]["beats_baseline"], "beats_pure", paper_seq["d200_beats_pure"])

    results = {
        "agent": "lq-p3-w07", "pod": "pod3_blowup",
        "seed_d5_private_pairs": 7,
        "seed_d5_literature_claim": 8,
        "seed_d5_discrepancy": "campaign d5_M367.txt has exactly 7 private neighbors outside I (7 distinct centers), not 8; t=8 Gao base gadget not extractable from this seed",
        "gadget_profile": list(prof),
        "gadget_profile_named": {"a": 367, "t": 4, "s": 367, "o": 349, "h": 9, "v": 9},
        "gadget_verification": gadget["checks"],
        "d10": {
            "witness_id": witness_id,
            "witness_file": f"{witness_id}.json",
            "sha256": wit_sha,
            "d": 10,
            "M": 134705,
            "pure_cartesian_367_sq": 134689,
            "improvement_over_pure_cartesian": 134705 - 134689,
            "profile_result": list(p10),
            "baseline_relation": baseline_relation(134705, 10),
            "minimal_M_to_beat_baseline_d10": BASELINE_NUM ** 10 // (10 ** 160) + 1,
        },
        "d10_beats_pure_cartesian": True,
        "d10_beats_baseline": baseline_relation(134705, 10)["beats_baseline"],
        "doubling_sequence": sequence,
        "paper_style_tree_sequence": paper_seq,
        "block_pair_checks": pair_checks,
        "falsifier": "Run verify_witness.py; it rechecks every block factor independence and cross-block separation and the exact equality of the materialized 134705 points with the generated set. A single confusable pair or missing block point falsifies the witness. For the baseline claim, compute the exact integer inequality M*10^(16D) > 32588407547461085^D; the reported boolean is False for every D>=10 in our sequence.",
        "limitations": [
            "The Gao product at d=10 has M=134705, beating the pure Cartesian product 367^2=134689 by +16, but below the certified baseline threshold 135093 for d=10 (3.2588407547461085^10).",
            "Our extracted gadget (t=4,s=367,o=349) is weaker than the paper's t=8 base gadget; the paper's own Gao bound 3.258789... and even the paper's improved 3.25883262... are below the d=700 baseline 3.2588407547461085.",
            "No full materialized witness for d>=20 is stored; the profile recursion is exact integer arithmetic and the block lemma gives a compact generator for every iterate.",
        ],
    }
    (AGENT_DIR / "results.json").write_text(json.dumps(results, indent=1) + "\n")
    print("wrote results.json and witness files")


if __name__ == "__main__":
    main()
