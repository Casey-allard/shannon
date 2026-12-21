#!/usr/bin/env python3
"""Exact small-power calibration for C7 and the C5 control.

No floating point is used anywhere in this script.  A word is a tuple in
(Z/mZ)^n.  Two distinct words conflict for C_m^boxtimes n iff every cyclic
coordinate difference lies in {0,1,-1}.  A code is a pairwise non-conflicting
set.

Outputs:
  outputs/exact_small_powers.json
  outputs/exact_small_powers.txt

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/01_exact_small_powers.py
"""
import itertools
import json
import sys
import time
from pathlib import Path

sys.setrecursionlimit(100000)

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
REPO = HERE.parents[8]
BUNDLE = REPO / "external" / "c7_proof_bundle" / "certificates"


def conflict(a, b, m=7):
    """True iff distinct words a,b are related by ~ (all cyclic diffs 0,+-1)."""
    if a == b:
        return False
    for x, y in zip(a, b):
        d = (x - y) % m
        if d not in (0, 1, m - 1):
            return False
    return True


def verify_code(words, m=7):
    """Direct exact pairwise verifier over integer coordinates."""
    words = [tuple(int(x) for x in w) for w in words]
    n = len(words)
    dim = len(words[0]) if n else 0
    distinct = len(set(words)) == n
    in_range = all(0 <= x < m for w in words for x in w)
    pairs = n * (n - 1) // 2
    bad = []
    for i in range(n):
        for j in range(i + 1, n):
            if conflict(words[i], words[j], m):
                bad.append([i, j])
    return {
        "n_words": n,
        "dim": dim,
        "distinct": distinct,
        "in_range": in_range,
        "pairs_checked": pairs,
        "conflicts": len(bad),
        "first_conflicts": bad[:5],
        "is_code": distinct and in_range and len(bad) == 0,
        "words": [list(w) for w in words],
    }


def build_conflict_graph(n, m=7):
    verts = list(itertools.product(range(m), repeat=n))
    N = len(verts)
    conf = [0] * N       # conflict graph bit-neighbourhood (excluding self)
    comp = [0] * N       # complement / non-conflict graph
    for i in range(N):
        a = verts[i]
        for j in range(i + 1, N):
            if conflict(a, verts[j], m):
                conf[i] |= 1 << j
                conf[j] |= 1 << i
            else:
                comp[i] |= 1 << j
                comp[j] |= 1 << i
    return verts, conf, comp


def max_clique_bnb(adj, n):
    """Exact maximum clique of graph `adj` (bitmask adjacency), Tomita-style
    branch and bound with greedy sequential colouring of candidate sets."""
    best = [0]
    bestset = [0]
    nodes = [0]

    def color_sort(P):
        order = []
        bounds = []
        colour = 0
        un = P
        while un:
            colour += 1
            avail = un
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                un ^= lsb
                avail &= ~lsb
                avail &= ~adj[v] & un
        return order, bounds

    def expand(Rsize, Rset, P):
        nodes[0] += 1
        if not P:
            if Rsize > best[0]:
                best[0] = Rsize
                bestset[0] = Rset
            return
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if Rsize + bounds[i] <= best[0]:
                return
            v = order[i]
            bit = 1 << v
            newP = P & adj[v]
            if newP:
                expand(Rsize + 1, Rset | bit, newP)
            elif Rsize + 1 > best[0]:
                best[0] = Rsize + 1
                bestset[0] = Rset | bit
            P &= ~bit

    expand(0, 0, (1 << n) - 1)
    return best[0], bestset[0], nodes[0]


def enumerate_maximal_cliques(adj, n):
    """Exact Bron-Kerbosch with pivot on graph `adj`; returns
    (max_size, number_of_maximal_cliques, total_maximal_cliques, n_max_sets)."""
    best = [0]
    bestsets = []
    total = [0]

    def bk(R, P, X):
        if P == 0 and X == 0:
            total[0] += 1
            s = R.bit_count()
            if s > best[0]:
                best[0] = s
                bestsets.clear()
                bestsets.append(R)
            elif s == best[0]:
                bestsets.append(R)
            return
        U = P | X
        pivot = -1
        bestc = -1
        while U:
            lsb = U & -U
            u = lsb.bit_length() - 1
            U ^= lsb
            c = (P & adj[u]).bit_count()
            if c > bestc:
                bestc = c
                pivot = u
        cand = P & ~adj[pivot]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R | lsb, P & adj[v], X & adj[v])
            P ^= lsb
            X |= lsb

    bk(0, (1 << n) - 1, 0)
    return best[0], len(bestsets), total[0], bestsets


def brute_all_subsets_size(n, m, size):
    """Return all independent subsets of the given size (small n only)."""
    verts = list(itertools.product(range(m), repeat=n))
    out = []
    for comb in itertools.combinations(verts, size):
        if all(not conflict(comb[i], comb[j], m)
               for i in range(len(comb)) for j in range(i + 1, len(comb))):
            out.append([list(w) for w in comb])
    return out


def main():
    checks = []
    t0 = time.time()

    # ---------------- C7^1: exact, exhaustive
    r = brute_all_subsets_size(1, 7, 3)
    r4 = brute_all_subsets_size(1, 7, 4)
    verts, conf, comp = build_conflict_graph(1, 7)
    mc, mcs, nodes = max_clique_bnb(comp, 7)  # clique in non-conflict graph = code
    witness1 = [[0], [2], [4]]
    v1 = verify_code(witness1, 7)
    checks.append({
        "name": "alpha(C7)=3",
        "status": "EXACT (independently proved here by exhaustive integer search)",
        "value": 3,
        "witness": witness1,
        "witness_verification": v1,
        "independent_3_subsets": len(r),
        "independent_4_subsets": len(r4),
        "clique_number_conflict_graph": mc,
        "clique_nodes": nodes,
    })
    print(f"[C7^1] alpha=3: 3-subset count={len(r)}, 4-subset count={len(r4)}, "
          f"witness ok={v1['is_code']}")

    # ---------------- C7^2: exact by two independent exhaustive algorithms
    verts2, conf2, comp2 = build_conflict_graph(2, 7)
    t = time.time()
    mc2, mcs2, nodes2 = max_clique_bnb(comp2, 49)
    t_bnb = time.time() - t
    witness2 = [verts2[i] for i in range(49) if (mcs2 >> i) & 1]
    ext2 = json.loads((BUNDLE / "witness_k2_10.json").read_text())
    v2_ext = verify_code(ext2["words"], 7)
    v2_own = verify_code(witness2, 7)
    t = time.time()
    bk2_best, bk2_nmax, bk2_total, _ = enumerate_maximal_cliques(comp2, 49)
    t_bk = time.time() - t
    checks.append({
        "name": "alpha(C7^2)=10",
        "status": "EXACT (independently proved here: two exhaustive integer algorithms; matches Lean theorem alpha_c7_pow2 and Baumert et al. 1971)",
        "value": 10,
        "witness_external_bundle": v2_ext,
        "witness_own_bnb": v2_own,
        "method_1_max_clique_bnb": {"max_size": mc2, "nodes": nodes2, "seconds": str(round(t_bnb, 6))},
        "method_2_bron_kerbosch_maximal_cliques": {
            "max_size": bk2_best, "number_of_max_sets": bk2_nmax,
            "total_maximal_sets": bk2_total, "seconds": str(round(t_bk, 6))
        },
        "repo_lean_theorem": "ShannonC7/SmallPowers.lean:97 theorem alpha_c7_pow2 : indepNum = 10",
    })
    print(f"[C7^2] alpha=10: BnB={mc2} ({nodes2} nodes), BK={bk2_best} "
          f"({bk2_nmax}/{bk2_total} maximal), ext witness ok={v2_ext['is_code']}")
    assert mc2 == 10 and bk2_best == 10 and v2_ext["is_code"] and v2_own["is_code"]

    # ---------------- C7^3: exact 33-word witness verification; exact upper bound cited
    ext3 = json.loads((BUNDLE / "witness_k3_33.json").read_text())
    v3 = verify_code(ext3["words"], 7)
    checks.append({
        "name": "alpha(C7^3)=33",
        "status": "LOWER BOUND >=33 independently EXACT-VERIFIED here (33 words, all 528 pairs, 0 conflicts). UPPER BOUND <=33 is a pure-kernel Lean 4 theorem in this repo (ShannonC7/AlphaC7Cube.lean:5679 theorem alpha_c7_pow3) and literature (Baumert et al. 1971); it was NOT independently recomputed by this worker (a raw exact max-clique search did not finish within a short exploration run; HiGHS MILP found incumbent 33 and dual bound 37).",
        "value_lower_verified": 33,
        "witness_external_bundle": v3,
        "repo_lean_upper_theorem": "ShannonC7/AlphaC7Cube.lean:5679 theorem alpha_c7_pow3 : (strongPowPi (SimpleGraph.cycleGraph 7) 3).indepNum = 33",
        "repo_lean_upper_chain": "ShannonC7/AlphaC7Cube.lean:5632 theorem alpha_c7_pow3_le : ... <= 33",
        "external_reference": "Baumert, McEliece, Rodemich, Rumsey, Stanley, Taylor (1971)",
        "independent_upper_bound_recomputed_here": False,
    })
    print(f"[C7^3] 33-word witness ok={v3['is_code']} pairs={v3['pairs_checked']}; "
          f"upper bound cited Lean alpha_c7_pow3 (not recomputed here)")

    # ---------------- C5 control: alpha(C5)=2, alpha(C5^2)=5, pentagon code
    r_c5_2 = brute_all_subsets_size(1, 5, 2)
    r_c5_3 = brute_all_subsets_size(1, 5, 3)
    pent = [[i, (2 * i) % 5] for i in range(5)]
    vp = verify_code(pent, 5)
    assert vp["is_code"] and len(pent) == 5
    verts5, conf5, comp5 = build_conflict_graph(2, 5)
    mc5, mcs5, nodes5 = max_clique_bnb(comp5, 25)
    bk5_best, bk5_nmax, bk5_total, _ = enumerate_maximal_cliques(comp5, 25)
    checks.append({
        "name": "C5 control: alpha(C5)=2, alpha(C5^2)=5, Theta(C5)=sqrt(5)",
        "status": "EXACT (exhaustive integer search + explicit pentagon code)",
        "alpha_C5": 2,
        "independent_C5_2subsets": len(r_c5_2),
        "independent_C5_3subsets": len(r_c5_3),
        "alpha_C5_squared": mc5,
        "bron_kerbosch_max": bk5_best,
        "bron_kerbosch_max_sets": bk5_nmax,
        "bron_kerbosch_total": bk5_total,
        "pentagon_code_5_words": pent,
        "pentagon_code_verification": vp,
        "theta_C5": "sqrt(5) exactly (Lovasz 1979); lower bound 5^(1/2) from the 5-word code",
    })
    print(f"[C5] alpha(C5)=2, alpha(C5^2)=5 (BnB={mc5}, BK={bk5_best}), "
          f"pentagon code ok={vp['is_code']}")

    # ---------------- repo Lean theorem presence (read-only source check, not a replay)
    small = (REPO / "ShannonC7" / "SmallPowers.lean").read_text()
    cube = (REPO / "ShannonC7" / "AlphaC7Cube.lean").read_text()
    checks.append({
        "name": "repo_Lean_statements_present_readonly",
        "theorem_alpha_c7_pow1_present": "theorem alpha_c7_pow1 :" in small,
        "theorem_alpha_c7_pow2_present": "theorem alpha_c7_pow2 :" in small,
        "theorem_alpha_c7_pow3_present": "theorem alpha_c7_pow3 :" in cube,
        "theorem_alpha_c7_pow3_le_present": "theorem alpha_c7_pow3_le :" in cube,
        "note": "Presence in read-only Lean sources is recorded only; this worker did not replay Lean.",
    })

    payload = {
        "generated_by": "scripts/01_exact_small_powers.py",
        "arithmetic": "exact Python integers only; no floats",
        "convention": "C_m vertices Z/mZ, words x~y iff all cyclic diffs in {0,1,-1}; code = pairwise non-related (equality allowed only for same word)",
        "checks": checks,
        "elapsed_seconds": str(round(time.time() - t0, 6)),
    }
    (OUT / "exact_small_powers.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["EXACT SMALL-POWER CALIBRATION (integer arithmetic only)", "=" * 72]
    for c in checks:
        lines.append(f"* {c['name']}")
        lines.append(f"  status: {c.get('status', 'recorded')}")
    lines.append("")
    lines.append(f"alpha(C7^2) own witness: {v2_own['words']}")
    lines.append(f"alpha(C7^3) external witness: {v3['words']}")
    lines.append(f"C5 pentagon code: {pent}")
    lines.append("")
    lines.append("C7^3 status note: lower bound 33 verified exactly; upper bound <=33 is")
    lines.append("the read-only pure-kernel Lean theorem alpha_c7_pow3 (AlphaC7Cube.lean),")
    lines.append("matching Baumert et al. 1971; it was not recomputed independently here.")
    (OUT / "exact_small_powers.txt").write_text("\n".join(lines) + "\n")
    print("wrote", OUT / "exact_small_powers.json")


if __name__ == "__main__":
    main()
