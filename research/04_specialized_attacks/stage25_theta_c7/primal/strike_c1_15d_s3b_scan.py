#!/usr/bin/env python3
"""
Cycle 6 — STRIKE C1 (`#68`, `#70`):
  EXACT 4,747,561,509,943-Vertex (4.75 TRILLION!) Scan of C_7^{15} for Real Geometric Slack
  in S3b(baseR5), R15_AX, C21(baseR5), and Sigma-Flipped Variants!

Key Mathematical Method (Zero Approximation, 100% Exact over ALL 7^15 = 4,747,561,509,943 vertices):
  For any 5D realisation R on C_7^5 (|V_5| = 16,807), every vertex x in V_5 has:
    (1) 7-bit closed-neighborhood presence signature:
          sig_R(x) = sum_{l in 0..6} (1 << l) * [x in N[R.P(l)]]  in {0..127}
        Only ~20-40 distinct signatures occur! Grouping (u,v,w) by (s0,s1,s2) reduces
        ALL 4.75 TRILLION vertices of C_7^15 to <= 40^3 = 64,000 exact equivalence classes!
    (2) Capped-at-2 multiplicity signature deg_R(x) = tuple(min(2, |N[x] cap R.P(l)|) for l in 0..6)
        enabling exact 0-conflict AND 1-conflict enumeration across ALL 4.75 TRILLION vertices
        for every pairwise-separated 15D block-union (S3b letters, X_15, B_15 u H_15, C21_15, R15_AX)!

Also checks:
  - Exact 5D overlaps inside baseR5 (|H cap V|, |O cap H|, etc.)
  - ALL 8 sigma-flip combinations S3b(R0, R1, R2) with Ri in {baseR5, baseR5.sigma}
  - R15_AX = s2aProd(R10A, baseR5) and S2a^2(baseR5, baseR5, baseR5)
  - C21(R0, R1, R2) for all 8 sigma combinations AND exact count avoiding R15_AX.P .N!
  - Exact evaluation of any discovered free region (size, structure, explicit independent subset,
    and Wave26 / S3b / S2a / C2 rate vs certified record 3.258840066218353!).
"""
import itertools
import json
import re
import sys
import time
from collections import Counter, defaultdict
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

CERT_REC = 3.258840066218353
PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
SIGMA_MAP = [0, 1, 3, 2, 4, 6, 5]  # B, N, D, A, O, V, H

# Exact Letter.sep from ShannonC7/LayeredSubstLower.lean L395-403
SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "N"), ("A", "D"), ("A", "H"),
    ("D", "N"), ("D", "A"), ("D", "V"),
    ("O", "B"), ("O", "N"),
    ("H", "B"), ("H", "N"), ("H", "A"),
    ("V", "B"), ("V", "N"), ("V", "D"),
}
FORBID = {
    l: [l] + [l2 for l2 in LETTERS if (l, l2) in SEP_PAIRS]
    for l in LETTERS
}

# Exact BPZTables.T3bList from ShannonC7/LayeredSubstLower.lean L551-561
S3B_STR = {
    "B": [
        ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"),
        ("N", "V", "D"), ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"),
        ("D", "B", "V"), ("D", "V", "N"), ("D", "V", "D"), ("H", "N", "D"),
        ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"), ("V", "A", "B"),
        ("V", "D", "A"),
    ],
    "N": [
        ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"),
        ("A", "D", "H"), ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"),
        ("D", "H", "N"), ("H", "V", "D"),
    ],
    "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
    "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
    "O": [],
    "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
    "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
}

# Exact T2aList (s2aProd)
S2A_STR = {
    "B": [("B", "B"), ("H", "D"), ("V", "A"), ("D", "V"), ("A", "H")],
    "N": [("N", "N"), ("A", "A"), ("A", "D"), ("D", "A"), ("D", "D")],
    "A": [("A", "N"), ("N", "D")],
    "D": [("D", "N"), ("N", "A")],
    "O": [("O", "N"), ("N", "O")],
    "H": [("H", "N"), ("N", "V")],
    "V": [("V", "N"), ("N", "H")],
}

# Exact C21 from Wave26Lower.lean / verify_w26_exact.py
C21_STR = [
    ("B", "B", "B"), ("B", "A", "V"), ("B", "D", "H"),
    ("N", "N", "H"), ("N", "H", "N"), ("N", "H", "A"), ("N", "V", "D"),
    ("A", "N", "V"), ("A", "H", "A"), ("A", "V", "N"), ("A", "V", "D"),
    ("D", "N", "H"), ("D", "H", "B"),
    ("H", "B", "A"), ("H", "A", "N"), ("H", "A", "D"), ("H", "H", "V"),
    ("V", "N", "N"), ("V", "N", "D"), ("V", "D", "N"), ("V", "D", "D"),
]

# Compose s2a(s2a(R0, R1), R2) into triples
S2A3_STR = {l: [] for l in LETTERS}
for l, pairs2 in S2A_STR.items():
    for a12, c in pairs2:
        for a, b in S2A_STR[a12]:
            S2A3_STR[l].append((a, b, c))

N5 = 7 ** 5
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_C5 = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C5[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]


def ids5(coords):
    arr = np.asarray(coords, dtype=np.int64)
    if len(arr) == 0:
        return np.zeros(0, dtype=np.int64)
    return (arr * POW7[None, :]).sum(axis=1)


def parse_tandon_baseR5():
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()

    def parse_trie(name):
        m = re.search(rf"^def {name}\s*:\s*Trie7 5\s*:=\s*(.+)$", txt, re.M)
        assert m, f"Could not find def {name}"
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
        pos = [0]
        pts = []

        def rec(prefix):
            tok = tokens[pos[0]]
            if tok == "(":
                pos[0] += 1
                assert tokens[pos[0]] == ".node"
                pos[0] += 1
                for digit in range(7):
                    rec(prefix + (digit,))
                assert tokens[pos[0]] == ")"
                pos[0] += 1
            elif tok == ".empty":
                pos[0] += 1
            elif tok == ".leaf":
                pos[0] += 1
                pts.append(prefix)
            else:
                raise ValueError(tok)

        rec(())
        return np.array(pts, dtype=np.int8)

    R = {
        "B": parse_trie("tB5"),
        "N": parse_trie("tX05"),
        "A": parse_trie("tXV5"),
        "D": parse_trie("tXH5"),
        "O": parse_trie("tS5"),
        "H": parse_trie("tPH5"),
        "V": parse_trie("tPV5"),
    }
    assert tuple(len(R[l]) for l in LETTERS) == (359, 322, 19, 26, 8, 8, 8)
    return R


def apply_sigma(R):
    return {LETTERS[i]: R[LETTERS[SIGMA_MAP[i]]] for i in range(7)}


def compute_5d_nb_stats(R):
    """
    For a 5D realisation R:
      - nb_counts: (7, N5) uint8 array of |N[x] cap R.P(l)|
      - sig7: (N5,) uint8 7-bit presence signature
      - sig_classes: list of (sig_val, count, vertex_ids)
    """
    nb_counts = np.zeros((7, N5), dtype=np.uint8)
    for li, l in enumerate(LETTERS):
        vids = ids5(R[l])
        for v in vids:
            c = ALL_C5[int(v)]
            nb = (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
            nb_counts[li, nb] += 1
    sig7 = np.zeros(N5, dtype=np.uint8)
    for li in range(7):
        sig7 |= ((nb_counts[li] > 0).astype(np.uint8) << li)
    classes = []
    for s in sorted(np.unique(sig7).tolist()):
        idxs = np.flatnonzero(sig7 == s)
        classes.append((int(s), int(len(idxs)), idxs))
    return nb_counts, sig7, classes


def check_letter_sep_5d(R, name="R"):
    """Independently verify R is a valid H_6 realisation in C_7^5."""
    nb_counts, _, _ = compute_5d_nb_stats(R)
    for l in LETTERS:
        vids = ids5(R[l])
        # Independent set: each vertex in P(l) has nb_count[l] == 1 (only itself!)
        assert np.all(nb_counts[LIDX[l], vids] == 1), f"{name}.{l} not independent!"
        for l2 in LETTERS:
            if (l, l2) in SEP_PAIRS:
                assert np.all(nb_counts[LIDX[l2], vids] == 0), f"{name} fails sep({l},{l2})!"


def scan_15d_free(blocks_str, stats0, stats1, stats2):
    """
    EXACT scan over ALL 7^15 = 4,747,561,509,943 vertices!
    blocks_str: list of (a, b, c) letter triples defining forbidden blocks
      P0(a) x P1(b) x P2(c).
    A vertex (u, v, w) is BLOCKED iff exists (a,b,c) in blocks_str:
      u in N[P0(a)] and v in N[P1(b)] and w in N[P2(c)].
    Returns: (total_free, free_class_triples) where each triple is
      (s0, s1, s2, cnt0, cnt1, cnt2, product_cnt).
    """
    _, _, cls0 = stats0
    _, _, cls1 = stats1
    _, _, cls2 = stats2

    s0_arr = np.array([c[0] for c in cls0], dtype=np.uint8)
    s1_arr = np.array([c[0] for c in cls1], dtype=np.uint8)
    s2_arr = np.array([c[0] for c in cls2], dtype=np.uint8)
    c0_arr = np.array([c[1] for c in cls0], dtype=np.int64)
    c1_arr = np.array([c[1] for c in cls1], dtype=np.int64)
    c2_arr = np.array([c[1] for c in cls2], dtype=np.int64)

    n0, n1, n2 = len(cls0), len(cls1), len(cls2)
    blocked = np.zeros((n0, n1, n2), dtype=np.bool_)

    # Precompute presence per letter in each factor
    p0 = [(s0_arr & (1 << li)) != 0 for li in range(7)]
    p1 = [(s1_arr & (1 << li)) != 0 for li in range(7)]
    p2 = [(s2_arr & (1 << li)) != 0 for li in range(7)]

    for a, b, c in blocks_str:
        ia, ib, ic = LIDX[a], LIDX[b], LIDX[c]
        blocked |= (p0[ia][:, None, None] & p1[ib][None, :, None] & p2[ic][None, None, :])

    free_idx = np.argwhere(~blocked)
    total_free = 0
    free_details = []
    for i0, i1, i2 in free_idx:
        prod = int(c0_arr[i0]) * int(c1_arr[i1]) * int(c2_arr[i2])
        total_free += prod
        free_details.append((
            int(s0_arr[i0]), int(s1_arr[i1]), int(s2_arr[i2]),
            int(c0_arr[i0]), int(c1_arr[i1]), int(c2_arr[i2]),
            prod,
        ))
    return total_free, free_details


def scan_15d_exact_1conflict_disjoint(blocks_str, stats0, stats1, stats2):
    """
    EXACT 0-conflict and 1-conflict vertex count over ALL 7^15 vertices for a
    PAIRWISE-SEPARATED (hence strictly disjoint!) union of blocks (a,b,c).
    Uses capped-at-2 multiplicity tuples deg_R(x) in {0,1,2}^7.
    """
    def compress_deg(nb_counts):
        capped = np.minimum(nb_counts, 2).T  # (N5, 7)
        # Pack base-3 into integer key
        p3 = np.array([3**i for i in range(7)], dtype=np.int32)
        keys = (capped.astype(np.int32) * p3[None, :]).sum(axis=1)
        uniq, inv, cnts = np.unique(keys, return_inverse=True, return_counts=True)
        # Decode uniq back to (K, 7)
        vecs = np.zeros((len(uniq), 7), dtype=np.int16)
        rem = uniq.copy()
        for i in range(7):
            vecs[:, i] = rem % 3
            rem //= 3
        return vecs, cnts.astype(np.int64)

    v0, c0 = compress_deg(stats0[0])
    v1, c1 = compress_deg(stats1[0])
    v2, c2 = compress_deg(stats2[0])

    # Accumulate conflict count capped at 2 slice-by-slice over i0 for tiny RAM & speed!
    k0, k1, k2 = len(v0), len(v1), len(v2)
    w12 = c1[:, None] * c2[None, :]
    n_free = 0
    n_one = 0
    # Precompute pair matrices (k1, k2) grouped by letter ia in block 0
    by_a = defaultdict(list)
    for a, b, c in blocks_str:
        by_a[LIDX[a]].append((LIDX[b], LIDX[c]))
    mat_a = {}
    for ia, bc_list in by_a.items():
        m = np.zeros((k1, k2), dtype=np.int16)
        for ib, ic in bc_list:
            m += v1[:, ib][:, None] * v2[:, ic][None, :]
            np.minimum(m, 2, out=m)
        mat_a[ia] = m
    for i0 in range(k0):
        deg = np.zeros((k1, k2), dtype=np.int16)
        for ia, m in mat_a.items():
            d0 = int(v0[i0, ia])
            if d0:
                deg += d0 * m
                np.minimum(deg, 2, out=deg)
        c0i = int(c0[i0])
        z_cnt = int(w12[deg == 0].sum())
        o_cnt = int(w12[deg == 1].sum())
        n_free += c0i * z_cnt
        n_one += c0i * o_cnt
    return n_free, n_one, (k0, k1, k2)


def max_indep_5d_subset(vids):
    """Fast vectorized greedy/exact independent set inside a 5D vertex subset."""
    vids = np.asarray(vids, dtype=np.int64)
    n = len(vids)
    if n <= 1:
        return vids.tolist()
    coords = ALL_C5[vids]
    if n > 2000:
        # Fast O(n * 243) greedy via boolean mask on N5
        blocked = np.zeros(N5, dtype=np.bool_)
        chosen = []
        for v in vids:
            vi = int(v)
            if not blocked[vi]:
                chosen.append(vi)
                c = ALL_C5[vi]
                nb = (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
                blocked[nb] = True
        return chosen
    diff = np.abs(coords[:, None, :] - coords[None, :, :])
    cdist = np.minimum(diff, 7 - diff)
    adj = (cdist.max(axis=2) <= 1)
    np.fill_diagonal(adj, False)
    if not adj.any():
        return vids.tolist()
    # Fast vectorized min-degree greedy
    alive = np.ones(n, dtype=np.bool_)
    deg = adj.sum(axis=1).astype(np.int32)
    chosen = []
    while True:
        idx = np.flatnonzero(alive)
        if len(idx) == 0:
            break
        u = int(idx[np.argmin(deg[idx])])
        chosen.append(int(vids[u]))
        kill = alive & adj[u]
        kill[u] = True
        alive[kill] = False
        if alive.any():
            deg -= adj[:, kill].sum(axis=1)
    return chosen


def sig_str(s):
    return "".join(l for i, l in enumerate(LETTERS) if (s >> i) & 1) or "NONE"


def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("CYCLE 6 STRIKE C1 — EXACT 4,747,561,509,943-VERTEX (4.75T) 15D SCAN", flush=True)
    print("=" * 80, flush=True)

    R5 = parse_tandon_baseR5()
    R5s = apply_sigma(R5)
    check_letter_sep_5d(R5, "baseR5")
    check_letter_sep_5d(R5s, "baseR5.sigma")
    print(f"Verified baseR5 and baseR5.sigma in C_7^5 ({time.time()-t0:.2f}s)", flush=True)

    # Check overlaps inside baseR5
    sets5 = {l: set(ids5(R5[l]).tolist()) for l in LETTERS}
    print("\n5D baseR5 pairwise intersections (non-empty only):", flush=True)
    for i in range(7):
        for j in range(i + 1, 7):
            li, lj = LETTERS[i], LETTERS[j]
            ov = len(sets5[li] & sets5[lj])
            if ov > 0:
                print(f"  |{li} cap {lj}| = {ov}  (sep={ (li,lj) in SEP_PAIRS })", flush=True)

    stats_R5 = compute_5d_nb_stats(R5)
    stats_R5s = compute_5d_nb_stats(R5s)
    print(f"\nDistinct 7-bit N[P(l)] signatures on baseR5: {len(stats_R5[2])} classes (out of 128)", flush=True)
    for s, cnt, _ in stats_R5[2]:
        print(f"  sig={s:3d} ({sig_str(s):7s}): {cnt:5d} verts", flush=True)

    # Sanity check: 5D baseR5 free vertices per letter
    print("\n--- SANITY CHECK: 5D baseR5 FREE +1s per letter (over 16,807 verts) ---", flush=True)
    for l in LETTERS:
        forb_mask = np.zeros(N5, dtype=np.bool_)
        for l2 in FORBID[l]:
            forb_mask |= (stats_R5[0][LIDX[l2]] > 0)
        free5 = np.flatnonzero(~forb_mask)
        print(f"  5D baseR5.{l}: free = {len(free5)}", flush=True)

    out = {"baseR5_sig_classes": len(stats_R5[2]), "S3b_variants": {}, "R15_AX": {}, "C21_variants": {}}

    # ========================================================================
    # PART 1: ALL 8 SIGMA VARIANTS OF S3b(R0, R1, R2) OVER ALL 4.75T VERTICES!
    # ========================================================================
    print("\n" + "=" * 80, flush=True)
    print("PART 1: EXACT 4.75 TRILLION-VERTEX SCAN OF S3b(R0, R1, R2)", flush=True)
    print("=" * 80, flush=True)

    for bits in itertools.product((0, 1), repeat=3):
        tag = "".join("S" if b else "I" for b in bits)
        st = [stats_R5s if b else stats_R5 for b in bits]
        Rs = [R5s if b else R5 for b in bits]
        # Compute S3b weights
        w15 = {}
        for l in LETTERS:
            w15[l] = sum(len(Rs[0][a]) * len(Rs[1][b]) * len(Rs[2][c]) for a, b, c in S3B_STR[l])

        res_v = {"weights": w15, "free": {}}
        any_nonzero_nonO = False
        print(f"\n[S3b({tag})] weights = {[w15[l] for l in LETTERS]}", flush=True)
        for l in LETTERS:
            forb_triples = []
            for l2 in FORBID[l]:
                forb_triples.extend(S3B_STR[l2])
            n_free, details = scan_15d_free(forb_triples, st[0], st[1], st[2])
            res_v["free"][l] = {"count": n_free, "num_sig_triples": len(details)}
            if n_free > 0:
                if l != "O":
                    any_nonzero_nonO = True
                # Estimate/compute concrete independent subset inside FREE(l) from largest sig class!
                top_details = sorted(details, key=lambda x: -x[6])[:5]
                res_v["free"][l]["top_classes"] = [
                    {
                        "s0": sig_str(d[0]), "s1": sig_str(d[1]), "s2": sig_str(d[2]),
                        "c0": d[3], "c1": d[4], "c2": d[5], "prod": d[6]
                    }
                    for d in top_details
                ]
                # Compute exact independent set inside top class (Cartesian product of 5D indep sets!)
                cls_map0 = {c[0]: c[2] for c in st[0][2]}
                cls_map1 = {c[0]: c[2] for c in st[1][2]}
                cls_map2 = {c[0]: c[2] for c in st[2][2]}
                # Compute Cartesian product indep set for each top class
                best_indep = 0
                for d in top_details:
                    i0 = max_indep_5d_subset(cls_map0[d[0]])
                    i1 = max_indep_5d_subset(cls_map1[d[1]])
                    i2 = max_indep_5d_subset(cls_map2[d[2]])
                    best_indep = max(best_indep, len(i0) * len(i1) * len(i2))
                res_v["free"][l]["top_class_indep_lb"] = best_indep
                print(
                    f"  *** FREE HIT! S3b({tag}).{l}: {n_free:,} FREE vertices "
                    f"({len(details)} sig-triples, single-class indep LB >= {best_indep:,}) ***",
                    flush=True,
                )
                for d in top_details[:3]:
                    print(
                        f"      ({sig_str(d[0])}, {sig_str(d[1])}, {sig_str(d[2])}): "
                        f"{d[3]} x {d[4]} x {d[5]} = {d[6]:,}",
                        flush=True,
                    )
            else:
                print(f"  S3b({tag}).{l}: 0 free vertices", flush=True)

        # Also evaluate S3b({tag}) base rate AND augmented rate if any free hits!
        w6_base = [w15[l] for l in ("B", "N", "A", "D", "H", "V")]
        # Evaluate C2(S3b) at d=30
        C2 = [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]
        c2_base = sum(w15[a] * w15[b] for a, b in C2)
        r30_base = c2_base ** (1.0 / 30.0)
        s2a_proj = project_h6_s2a_concrete_lower_bound(w6_base, d_base=15)
        s2a_rate = max(v for k, v in s2a_proj.items() if isinstance(v, float) and "rate" in k)
        res_v["base_c2_d30"] = c2_base
        res_v["base_c2_d30_rate"] = r30_base
        res_v["base_s2a_proj"] = s2a_proj
        print(
            f"  Base S3b({tag}): C2(d=30)={c2_base:,} (rate={r30_base:.12f}), "
            f"s2a_proj={s2a_rate:.12f}",
            flush=True,
        )

        # If any free hits on non-O, check UPPER BOUND even if ALL free vertices were added simultaneously!
        if any_nonzero_nonO:
            w_optimistic = {l: w15[l] + res_v["free"][l]["count"] for l in LETTERS}
            c2_opt = sum(w_optimistic[a] * w_optimistic[b] for a, b in C2)
            r30_opt = c2_opt ** (1.0 / 30.0)
            s2a_opt = project_h6_s2a_concrete_lower_bound(
                [w_optimistic[l] for l in ("B", "N", "A", "D", "H", "V")], d_base=15
            )
            s2a_opt_r = max(v for k, v in s2a_opt.items() if isinstance(v, float) and "rate" in k)
            print(
                f"  OPTIMISTIC (all free added as if indep!) S3b({tag}): "
                f"C2(d=30) rate={r30_opt:.12f}, s2a_proj={s2a_opt_r:.12f} "
                f"(vs CERT {CERT_REC:.12f})",
                flush=True,
            )
            res_v["optimistic_c2_d30_rate"] = r30_opt
            res_v["optimistic_s2a_proj"] = s2a_opt

            # Also check with single-class concrete indep LB on each letter individually
            for l in LETTERS:
                lb = res_v["free"][l].get("top_class_indep_lb", 0)
                if lb > 0 and l != "O":
                    w_one = dict(w15)
                    w_one[l] += lb
                    p_one = project_h6_s2a_concrete_lower_bound(
                        [w_one[x] for x in ("B", "N", "A", "D", "H", "V")], d_base=15
                    )
                    r_one = max(v for k, v in p_one.items() if isinstance(v, float) and "rate" in k)
                    c2_one = sum(w_one[a] * w_one[b] for a, b in C2) ** (1.0 / 30.0)
                    print(
                        f"    Concrete +{lb:,} on {l} alone: C2(d=30)={c2_one:.12f}, s2a={r_one:.12f}",
                        flush=True,
                    )

        out["S3b_variants"][tag] = res_v

    # ========================================================================
    # PART 2: EXACT 4.75T SCAN OF R15_AX = s2a(s2a(baseR5.sigma, baseR5), baseR5)
    #         AND S2a^2(baseR5, baseR5, baseR5)!
    # ========================================================================
    print("\n" + "=" * 80, flush=True)
    print("PART 2: EXACT 4.75T SCAN OF R15_AX = s2a(R10A, baseR5) & S2a(S2a(R5,R5),R5)", flush=True)
    print("=" * 80, flush=True)

    for tag, bits in [("R15_AX (S,I,I)", (1, 0, 0)), ("S2a3 (I,I,I)", (0, 0, 0)), ("S2a3 (I,S,I)", (0, 1, 0))]:
        st = [stats_R5s if b else stats_R5 for b in bits]
        Rs = [R5s if b else R5 for b in bits]
        w15 = {l: sum(len(Rs[0][a]) * len(Rs[1][b]) * len(Rs[2][c]) for a, b, c in S2A3_STR[l]) for l in LETTERS}
        print(f"\n[{tag}] weights = {[w15[l] for l in LETTERS]}", flush=True)
        res_ax = {"weights": w15, "free": {}}
        for l in LETTERS:
            forb_triples = []
            for l2 in FORBID[l]:
                forb_triples.extend(S2A3_STR[l2])
            n_free, details = scan_15d_free(forb_triples, st[0], st[1], st[2])
            res_ax["free"][l] = {"count": n_free, "num_sig_triples": len(details)}
            print(f"  {tag}.{l}: free = {n_free:,} ({len(details)} sig-triples)", flush=True)
        # Also exact 1-conflict count for disjoint N u A u D (X_15), B u H, B u O!
        x15_triples = S2A3_STR["N"] + S2A3_STR["A"] + S2A3_STR["D"]
        bh15_triples = S2A3_STR["B"] + S2A3_STR["H"]
        bo15_triples = S2A3_STR["B"] + S2A3_STR["O"]
        for nm, trp in [("X15=NuAuD", x15_triples), ("BH15=BuH", bh15_triples), ("BO15=BuO", bo15_triples)]:
            nf, n1, ks = scan_15d_exact_1conflict_disjoint(trp, st[0], st[1], st[2])
            res_ax[nm] = {"free_0conf": nf, "one_conf": n1, "deg_classes": list(ks)}
            print(f"  {tag} {nm}: 0-conf={nf:,}, 1-conf={n1:,} (deg classes {ks})", flush=True)
        out["R15_AX"][tag] = res_ax

    # ========================================================================
    # PART 3: EXACT 4.75T SCAN OF C21(R0, R1, R2) (15D INDEPENDENT SET!)
    # ========================================================================
    print("\n" + "=" * 80, flush=True)
    print("PART 3: EXACT 4.75T SCAN OF C21(R0, R1, R2) (0-conf & 1-conf!)", flush=True)
    print("=" * 80, flush=True)

    for bits in itertools.product((0, 1), repeat=3):
        tag = "".join("S" if b else "I" for b in bits)
        st = [stats_R5s if b else stats_R5 for b in bits]
        Rs = [R5s if b else R5 for b in bits]
        card = sum(len(Rs[0][a]) * len(Rs[1][b]) * len(Rs[2][c]) for a, b, c in C21_STR)
        nf, n1, ks = scan_15d_exact_1conflict_disjoint(C21_STR, st[0], st[1], st[2])
        rate15 = card ** (1.0 / 15.0)
        print(
            f"  C21({tag}): |I|={card:,} (rate={rate15:.10f}), 0-conf={nf:,}, 1-conf={n1:,}",
            flush=True,
        )
        out["C21_variants"][tag] = {"card": card, "rate15": rate15, "free_0conf": nf, "one_conf": n1}

    # ========================================================================
    # PART 4: EXACT 1-CONFLICT SCAN ON S3b(I,I,I) INDIVIDUAL DISJOINT LETTERS!
    # ========================================================================
    print("\n" + "=" * 80, flush=True)
    print("PART 4: EXACT 1-CONFLICT MOBILITY ON S3b(I,I,I) DISJOINT SETS", flush=True)
    print("=" * 80, flush=True)
    out["S3b_III_1conf"] = {}
    for nm, trp in [
        ("B15", S3B_STR["B"]),
        ("N15", S3B_STR["N"]),
        ("X15=NuAuD", S3B_STR["N"] + S3B_STR["A"] + S3B_STR["D"]),
        ("BH15=BuH", S3B_STR["B"] + S3B_STR["H"]),
        ("BV15=BuV", S3B_STR["B"] + S3B_STR["V"]),
    ]:
        nf, n1, ks = scan_15d_exact_1conflict_disjoint(trp, stats_R5, stats_R5, stats_R5)
        print(f"  S3b(I,I,I) {nm}: 0-conf={nf:,}, 1-conf={n1:,}", flush=True)
        out["S3b_III_1conf"][nm] = {"free_0conf": nf, "one_conf": n1}

    out["elapsed_sec"] = round(time.time() - t0, 3)
    out_path = f"{PRIMAL_DIR}/strike_c1_15d_s3b_scan_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved exact results to {out_path} in {out['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
