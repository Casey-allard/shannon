#!/usr/bin/env python3
"""Independent exact verification of all finite claims for pod_l worker c7-l-w2.

Verifies:
  * small dissociated-set witnesses via full {-1,0,1}-relation check
    (meet-in-the-middle set intersection, no subset-sum counting assumptions);
  * the [5,3]_7 linear code H = ker M avoiding the box;
  * the dimension table / lower and upper bounds.
"""
import json, math, os, sys
from itertools import product

P = 7
MEMBER = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(MEMBER, "outputs")

# ---------- encoding helpers ----------
def decode(x, m):
    t = x
    v = []
    for _ in range(m):
        v.append(t % P)
        t //= P
    assert t == 0
    return tuple(v)

def encode(v):
    s = 0
    pw = 1
    for a in v:
        s += (a % P) * pw
        pw *= P
    return s

def vadd(a, b, m):
    return tuple((a[j] + b[j]) % P for j in range(m))

def vsign(a, s, m):
    return tuple((s * a[j]) % P for j in range(m))

# ---------- exact relation check ----------
def signed_sums(vecs, m):
    S = {(0,) * m}
    for v in vecs:
        new = set()
        for s in S:
            new.add(s)
            new.add(tuple((s[j] + v[j]) % P for j in range(m)))
            new.add(tuple((s[j] - v[j]) % P for j in range(m)))
        S = new
    return S

def is_dissociated(vecs, m):
    n = len(vecs)
    k = n // 2
    A = signed_sums(vecs[:k], m)
    B = signed_sums(vecs[k:], m)
    zero = (0,) * m
    # need A cap (-B) = {0}
    for a in A:
        if a == zero:
            continue
        na = tuple((-x) % P for x in a)
        if na in B:
            return False
    assert zero in A and zero in B
    return True

# ---------- witnesses ----------
W5 = [1, 7, 9, 11, 22]            # F_7^2, 5 elements
W3 = [1, 2, 7, 49, 63, 77, 154]   # F_7^3, 7 elements

def direct_sum_blocks(block_specs):
    """block_specs: list of (m_block, [encoded vectors in F_7^{m_block}]).
    Returns (total_m, list of encoded vectors in F_7^{total_m})."""
    pieces = []
    offset = 0
    total_m = sum(mb for mb, _ in block_specs)
    for mb, vecs in block_specs:
        for x in vecs:
            v = decode(x, mb)
            pieces.append(encode([0] * offset + list(v) + [0] * (total_m - offset - mb)))
        offset += mb
    return total_m, pieces

def main():
    results = {}

    # --- D_7(1)=2 ---
    S1 = [(1,), (2,)]
    assert is_dissociated(S1, 1)
    results["D1"] = {"lower": 2, "upper_count": 2, "exact": 2,
                     "witness": [list(v) for v in S1]}

    # --- D_7(2)=5 ---
    S2 = [decode(x, 2) for x in W5]
    assert is_dissociated(S2, 2)
    results["D2"] = {"lower": 5, "upper_count": 5, "exact": 5,
                     "witness_int": W5, "witness": [list(v) for v in S2]}

    # --- D_7(3)=7 ---
    S3 = [decode(x, 3) for x in W3]
    assert is_dissociated(S3, 3)
    results["D3"] = {"lower": 7, "upper_theta": 7, "exact_given_theta": 7,
                     "witness_int": W3, "witness": [list(v) for v in S3],
                     "upper_note": "floor(3/(1-log_7 theta))=7; counting alone gives 8 and was not closed by exhaustive search in time."}

    # --- direct sums ---
    # D_7(4) >= 10 = 5+5
    m4, S4int = direct_sum_blocks([(2, W5), (2, W5)])
    S4 = [decode(x, m4) for x in S4int]
    assert m4 == 4 and len(S4) == 10
    assert is_dissociated(S4, 4)
    results["D4"] = {"lower": 10, "upper_theta": 10, "exact_given_theta": 10,
                     "witness_int": S4int}

    # D_7(5) >= 12 = 5+5+2 ; and second independent witness from local search
    m5, S5int = direct_sum_blocks([(2, W5), (2, W5), (1, [1, 2])])
    S5 = [decode(x, m5) for x in S5int]
    assert m5 == 5 and len(S5) == 12 and is_dissociated(S5, 5)
    results["D5"] = {"lower": 12, "upper_theta": 13,
                     "bounds": [12, 13],
                     "witness12_int": S5int,
                     "local_subset_sum_search_best_colliding_pairs": 436,
                     "note": "13 unresolved: a 71s subset-sum local search over 5x13 matrices stalled at 436 colliding unordered subset pairs; relation-count SA reached degenerate collinear R=4 (c4=-c1, c7=-2c1) and trivial opposite-column R=2 minima. These are heuristics, not evidence for or against existence."}

    # D_7(6) >= 15 = 3*5 ; upper theta 15
    m6, S6int = direct_sum_blocks([(2, W5), (2, W5), (2, W5)])
    S6 = [decode(x, m6) for x in S6int]
    assert m6 == 6 and len(S6) == 15 and is_dissociated(S6, 6)
    results["D6"] = {"lower": 15, "upper_theta": 15, "exact_given_theta": 15,
                     "witness_int": S6int}

    # D_7(8) >= 20 = 4*5 ; upper theta 20
    m8, S8int = direct_sum_blocks([(2, W5)] * 4)
    S8 = [decode(x, m8) for x in S8int]
    assert m8 == 8 and len(S8) == 20 and is_dissociated(S8, 8)
    results["D8"] = {"lower": 20, "upper_theta": 20, "exact_given_theta": 20,
                     "witness_int": S8int}

    # --- linear code in F_7^5: H = ker M, M 2x5 columns W5 ---
    cols = [decode(x, 2) for x in W5]
    M = [[cols[i][j] for i in range(5)] for j in range(2)]  # 2 x 5
    # enumerate H
    H = []
    for x in product(range(P), repeat=5):
        y0 = sum(M[0][i] * x[i] for i in range(5)) % P
        y1 = sum(M[1][i] * x[i] for i in range(5)) % P
        if y0 == 0 and y1 == 0:
            H.append(x)
    assert len(H) == 343
    neg1 = {0, 1, P - 1}
    # no nonzero h in H has all coordinates in {-1,0,1}
    box_hits = [h for h in H if h != (0,) * 5 and all(c in neg1 for c in h)]
    assert box_hits == []
    # independent pairwise check: no difference of distinct codewords lies in box
    # (equivalent by linearity; verify directly as well)
    bad_pairs = 0
    for i in range(len(H)):
        for j in range(i + 1, len(H)):
            d = tuple((H[i][t] - H[j][t]) % P for t in range(5))
            if all(c in neg1 for c in d):
                bad_pairs += 1
    assert bad_pairs == 0
    results["linear_code_n5"] = {
        "M_rows": M,
        "columns": W5,
        "dim_H": 3,
        "size": 343,
        "rate": 7 ** (3 / 5),
        "box_hits_nonzero": len(box_hits),
        "bad_pairs": bad_pairs,
        "H_encoded": sorted(encode(h) for h in H),
    }

    # --- block powers ---
    # k copies of [5,3] code -> length 5k, dimension 3k, rate 7^{3/5}
    # direct-sum witness S5 repeated in separate coordinates gives dissociated
    # family D_7(2k) >= 5k; D_7(2k+1) >= 5k+2.
    results["asymptotic"] = {
        "block_rate": 7 ** (3 / 5),
        "block_dimension_formula": "D_7(2k) >= 5k, D_7(2k+1) >= 5k+2 => floor(5m/2)",
        "theta": 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7)),
        "log_7_theta": math.log(7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) / math.log(7),
        "linear_rate_upper_theta_exponent": math.log(7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))) / math.log(7),
        "counting_exponent_upper": 1 - 1 / math.log2(7),
        "conjecture": "D_7(m) = floor(5m/2)",
        "conjecture_implies_L_n": "n - ceil(2n/5)",
        "conjecture_implies_linear_rate": 7 ** (3 / 5),
    }

    # --- theta table ---
    theta = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    l7 = math.log(theta) / math.log(7)
    table = []
    for m in range(1, 17):
        lo = (5 * m) // 2
        up_theta = math.floor(m / (1 - l7) + 1e-12)
        up_count = math.floor(m * math.log2(7) + 1e-12)
        table.append({"m": m, "lower": lo, "upper_theta": up_theta,
                      "upper_counting": up_count,
                      "exact": lo if lo == up_theta else None})
    results["table"] = table

    # --- cyclic negative results read from outputs ---
    cyc = {}
    for fn in ["cyclic_m5_n12.json", "cyclic_m5_n13.json"]:
        path = os.path.join(OUT, fn)
        if os.path.exists(path):
            with open(path) as fh:
                d = json.load(fh)
            cyc[fn] = {"m": d["m"], "n": d["n"],
                       "irreducible_tested": d["irreducible_tested"],
                       "found": len(d["found"])}
    results["cyclic_negative"] = cyc

    path = os.path.join(OUT, "verification.json")
    with open(path, "w") as fh:
        json.dump(results, fh, indent=1)
    print("verification OK")
    print(json.dumps({k: v for k, v in results.items() if k != "linear_code_n5"}, indent=1)[:4000])

if __name__ == "__main__":
    main()
