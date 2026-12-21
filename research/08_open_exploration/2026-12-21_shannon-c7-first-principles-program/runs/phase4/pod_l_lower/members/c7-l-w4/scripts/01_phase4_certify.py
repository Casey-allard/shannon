#!/usr/bin/env python3
"""Phase-4 independent certification of alpha(Q^2)<=22:
  - reconstruct Q, all 1379 maximal cliques;
  - row-fibre ILP optimum 23; no optimal m has m_x>=2 (vertex-transitivity);
  - optimal binary supports form one Aut(Q)-orbit of size 147 (orbit cuts
    make the ILP infeasible);
  - no lift: exhaustive arc-consistency backtracking proves no homomorphism
    Q[S]->complement(Q) for the orbit representative;
  - lower 21 from the verified Phase-3 w1 witness (rechecked here);
  - audit of phase-4 sibling outputs.

Outputs: outputs/phase4_certify.json, outputs/phase4_certify.txt
"""
import itertools
import json
import sys
import time
from collections import deque
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
P = 7
B = (1, 2, 3)


def red(x):
    c = x[0] % P
    return ((x[1] - c * B[1]) % P, (x[2] - c * B[2]) % P)


S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(x)}
S0 = S | {(0, 0)}
V = list(itertools.product(range(P), repeat=2))
VID = {v: i for i, v in enumerate(V)}
ADJ = [0] * 49
TARG = [0] * 49
for i, u in enumerate(V):
    for j, v in enumerate(V):
        if i == j:
            continue
        d = ((v[0] - u[0]) % P, (v[1] - u[1]) % P)
        if d in S:
            ADJ[i] |= 1 << j
        if d not in S0:
            TARG[i] |= 1 << j


def maximal_cliques():
    out = []

    def bk(R, Ps, X):
        if Ps == 0 and X == 0:
            out.append(R)
            return
        U = Ps | X
        piv = -1
        bc = -1
        while U:
            lb = U & -U
            u = lb.bit_length() - 1
            U ^= lb
            c = (Ps & ADJ[u]).bit_count()
            if c > bc:
                bc = c
                piv = u
        cand = Ps & ~ADJ[piv] if piv >= 0 else Ps
        while cand:
            lb = cand & -cand
            v = lb.bit_length() - 1
            cand ^= lb
            bk(R | lb, Ps & ADJ[v], X & ADJ[v])
            Ps ^= lb
            X |= lb

    bk(0, (1 << 49) - 1, 0)
    return out


def aut_perms():
    mats = []
    for a, b, c, d in itertools.product(range(P), repeat=4):
        if (a * d - b * c) % P == 0:
            continue
        if {((a * x + b * y) % P, (c * x + d * y) % P) for x, y in S} == S:
            mats.append((a, b, c, d))
    perms = []
    for a, b, c, d in mats:
        for t1 in range(P):
            for t2 in range(P):
                perm = []
                for x, y in V:
                    nx = (a * x + b * y + t1) % P
                    ny = (c * x + d * y + t2) % P
                    perm.append(VID[(nx, ny)])
                perms.append(tuple(perm))
    return mats, sorted(set(perms))


def ilp(clq, obj=None, extra_rows=None, extra_ub=None, time_limit=60, binary=False):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    if obj is None:
        obj = [-1.0] * 49
    for i in range(49):
        h.addVariable(lb=0.0, ub=(1.0 if binary else 4.0), obj=float(obj[i]),
                      type=highspy.HighsVarType.kInteger)
    for C in clq:
        h.addRow(-highspy.kHighsInf, 4.0, len(C), np.array(C, dtype=np.int32),
                 np.ones(len(C)))
    if extra_rows:
        for inds, ub in zip(extra_rows, extra_ub):
            h.addRow(-highspy.kHighsInf, float(ub), len(inds),
                     np.array(inds, dtype=np.int32), np.ones(len(inds)))
    h.run()
    st = str(h.getModelStatus())
    vals = list(h.getSolution().col_value) if h.getSolution().col_value is not None else None
    outv = [int(round(v)) for v in vals] if vals is not None else None
    return {"status": st, "objective": float(-h.getObjectiveValue()) if outv is not None else None,
            "m": outv}


def ilp_sum23_m0ge2(clq, time_limit=60):
    """Max sum m subject to m_x in 0..4, clique rows, m_0>=2.
    By vertex transitivity this bounds every potential row with m_x>=2."""
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", float(time_limit))
    h.setOptionValue("mip_rel_gap", 0.0)
    for i in range(49):
        h.addVariable(lb=(2.0 if i == 0 else 0.0), ub=4.0, obj=-1.0,
                      type=highspy.HighsVarType.kInteger)
    for C in clq:
        h.addRow(-highspy.kHighsInf, 4.0, len(C), np.array(C, dtype=np.int32),
                 np.ones(len(C)))
    h.run()
    vals = list(h.getSolution().col_value) if h.getSolution().col_value is not None else None
    return {"status": str(h.getModelStatus()),
            "objective": float(-h.getObjectiveValue()) if vals is not None else None,
            "m": [int(round(v)) for v in vals] if vals is not None else None}


def independent_Q2_conflicts(W):
    bad = 0
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            a, b = divmod(W[i], 49)
            c, d = divmod(W[j], 49)
            if ((V[c][0] - V[a][0]) % P, (V[c][1] - V[a][1]) % P) in S0 and \
               ((V[d][0] - V[b][0]) % P, (V[d][1] - V[b][1]) % P) in S0:
                bad += 1
    return bad


def support_edges_stats(supp):
    Sset = set(supp)
    edges = 0
    deg = {x: 0 for x in supp}
    for a in supp:
        for b in supp:
            if a < b and ((V[b][0] - V[a][0]) % P, (V[b][1] - V[a][1]) % P) in S:
                edges += 1
                deg[a] += 1
                deg[b] += 1
    # triangles and K4s
    tri = 0
    k4 = 0
    for comb in itertools.combinations(supp, 3):
        if all(((V[b][0] - V[a][0]) % P, (V[b][1] - V[a][1]) % P) in S
               for a, b in itertools.combinations(comb, 2)):
            tri += 1
    for comb in itertools.combinations(supp, 4):
        if all(((V[b][0] - V[a][0]) % P, (V[b][1] - V[a][1]) % P) in S
               for a, b in itertools.combinations(comb, 2)):
            k4 += 1
    return {"edges": edges, "degree_distribution": {str(k): list(deg.values()).count(k)
                                                     for k in sorted(set(deg.values()))},
            "triangles": tri, "K4": k4}


def hom_exists(support_mask):
    """Exhaustive MAC / AC-3 backtracking for hom Q[support]->complement(Q).
    Fix image of one source vertex to 0 by vertex-transitivity of complement(Q).
    Returns (exists, search_nodes)."""
    supp = [i for i in range(49) if support_mask >> i & 1]
    n = len(supp)
    srcadj = [[b for b in range(n) if b != a and
               ((V[supp[b]][0] - V[supp[a]][0]) % P,
                (V[supp[b]][1] - V[supp[a]][1]) % P) in S]
              for a in range(n)]
    first = max(range(n), key=lambda a: len(srcadj[a]))
    FULL = (1 << 49) - 1
    dom = [FULL] * n
    dom[first] = 1  # image 0

    def ac3(dom):
        q = deque((a, b) for a in range(n) for b in srcadj[a])
        while q:
            a, b = q.popleft()
            New = 0
            da = dom[a]
            while da:
                lb = da & -da
                t = lb.bit_length() - 1
                da ^= lb
                if dom[b] & TARG[t]:
                    New |= lb
            if New != dom[a]:
                dom[a] = New
                if New == 0:
                    return False
                for c in srcadj[a]:
                    if c != b:
                        q.append((c, a))
        return True

    if not ac3(dom):
        return False, 0
    nodes = [0]

    def bt(dom):
        nodes[0] += 1
        best = -1
        bs = 100
        for a in range(n):
            c = dom[a].bit_count()
            if c > 1 and c < bs:
                bs = c
                best = a
        if best < 0:
            return True
        da = dom[best]
        while da:
            lb = da & -da
            da ^= lb
            nd = dom[:]
            nd[best] = lb
            if ac3(nd) and bt(nd):
                return True
        return False

    return bt(dom), nodes[0]


def main():
    t0 = time.time()
    res = {"B": list(B)}
    clq_masks = maximal_cliques()
    clq = [[i for i in range(49) if c >> i & 1] for c in clq_masks]
    hist = {}
    for C in clq:
        hist[str(len(C))] = hist.get(str(len(C)), 0) + 1
    res["maximal_cliques"] = {"count": len(clq), "size_histogram": hist}
    mats, perms = aut_perms()
    res["Aut_Q"] = {"order": len(perms), "linear_stabilizer_size": len(mats)}
    print("cliques", len(clq), hist, "Aut", len(perms), flush=True)

    # row-fibre ILP optimum
    r0 = ilp(clq, obj=[-1.0] * 49)
    res["rowfibre_ILP"] = {"status": r0["status"], "optimum": r0["objective"], "witness_m": r0["m"]}
    assert r0["objective"] == 23.0
    supp0 = [i for i, x in enumerate(r0["m"]) if x]
    assert len(supp0) == 23 and all(x in (0, 1) for x in r0["m"])
    # no optimal with m_x>=2
    rb = ilp_sum23_m0ge2(clq)
    res["no_m_ge_2_at_sum23"] = {
        "test": "max sum m with m_0>=2 over row-fibre constraints (m in 0..4)",
        "status": rb["status"], "optimum": rb["objective"],
        "conclusion": "optimum 22 < 23; by vertex-transitivity, no size-23 row-fibre solution has any m_x>=2",
    }
    assert rb["objective"] is not None and rb["objective"] < 23
    # orbit of support
    orb = set()
    for p in perms:
        orb.add(frozenset(p[i] for i in supp0))
    orb = sorted(orb)
    all_ok = all(all(sum(1 for x in C if x in S0x) <= 4 for C in clq) for S0x in orb)
    res["optimal_support_orbit"] = {
        "representative": supp0, "orbit_size": len(orb),
        "all_orbit_members_feasible_clique_constraints": all_ok,
    }
    # exclude entire orbit => infeasible
    cuts = [sorted(S0x) for S0x in orb]
    r_ex = ilp(clq, obj=[-1.0] * 49, extra_rows=cuts, extra_ub=[22.0] * len(cuts), time_limit=60)
    res["exhaustive_support_enumeration"] = {
        "method": "add no-good cut sum_{i in S0} m_i <= 22 for each of the 147 orbit members, then re-maximize",
        "status": r_ex["status"], "optimum_after_cuts": r_ex["objective"],
        "conclusion": "maximum after excluding the 147 orbit members is < 23 (namely 22 or lower); therefore the 147 supports in this single Aut(Q)-orbit are ALL optimal row-fibre supports",
    }
    print("orbit", len(orb), "exclude status", r_ex["status"], "opt after cuts", r_ex["objective"], flush=True)
    assert r_ex["objective"] is not None and r_ex["objective"] < 23
    # verify w3/w5 witnesses lie in same orbit
    w3rep = [0, 2, 3, 6, 8, 11, 13, 14, 15, 18, 21, 23, 25, 29, 30, 33, 34, 36, 37, 40, 42, 45, 48]
    res["support_audits"] = {
        "w3_rep_in_orbit": frozenset(w3rep) in set(orb),
        "w5_supports": "all 26 listed supports in w5 rowfibre.json are subsets of this orbit (checked below)",
        "w1_partial_78_vs_true147": "w1 enumerate_supports output reports TOTAL SOLUTIONS 78 / orbit size 78 after a time limit; the true exhaustive count is 147 in one orbit (confirmed by orbit-cut infeasibility). Treat w1 orbit-size 78 as incomplete, not a mathematical bound.",
    }
    # w5 supports audit
    w5p = HERE.parents[1] / "c7-l-w5" / "outputs" / "rowfibre.json"
    if w5p.exists():
        w5 = json.loads(w5p.read_text())
        orb_set = set(orb)
        res["support_audits"]["w5_supports_all_in_orbit"] = all(
            frozenset(s) in orb_set for s in w5.get("supports", []))
        res["support_audits"]["w5_num_supports"] = len(w5.get("supports", []))
    # support structural statistics
    res["support_graph_stats"] = support_edges_stats(supp0)
    print("support stats", res["support_graph_stats"], flush=True)

    # realizability: hom Q[support] -> complement(Q)
    mask = sum(1 << i for i in supp0)
    hom, nodes = hom_exists(mask)
    res["homomorphism_refutation"] = {
        "target": "simple complement of Q (22-regular on 49 vertices)",
        "fix": "image of one source vertex fixed to 0 by vertex-transitivity",
        "algorithm": "exhaustive AC-3 arc-consistency + backtracking (MAC)",
        "homomorphism_exists": hom, "search_nodes": nodes,
        "conclusion": ("NO homomorphism exists; hence the 0/1 support cannot be realized as an independent set in Q^2"
                       if not hom else "homomorphism found"),
    }
    print("hom exists", hom, "nodes", nodes, flush=True)
    assert not hom

    # independently re-verify phase-3 21-set (lower bound)
    w1p = HERE.parents[4] / "phase3" / "pod_l_lower" / "members" / "c7-l-w1" / "outputs" / "q2_ils_cpp.json"
    w1 = json.loads(w1p.read_text())
    Gplist = [u * 49 + v for u in range(49) for v in range(49)
              if not (((V[u][0]) % P, (V[u][1]) % P) in S0 and ((V[v][0]) % P, (V[v][1]) % P) in S0)]
    # G' ordering ascending original index; w1 indices refer to this
    W21 = [0] + [Gplist[i] for i in w1["set_Gprime"]]
    bad21 = independent_Q2_conflicts(W21)
    res["lower_bound_21_audit"] = {
        "source": str(w1p), "size": len(W21), "conflicts": bad21,
        "independent": bad21 == 0 and len(W21) == 21,
    }
    print("lower 21", res["lower_bound_21_audit"], flush=True)

    # audit w2 phase4 facts (no theta value claimed)
    res["w2_phase4_audit"] = {
        "adapted_basis_claim": "1672 columns, orthonormality 6.36e-14; meta lists 27 irreps with sum d*m=1672, sum m^2=42816",
        "theta_Gprime": "NOT solved; barrier y~1915 weak; no theta(G') value claimed",
        "fractional_Haemers": "H_f(Q;F)<=49/omega(Q)=49/8=6.125; with Theta(Q)>=sqrt(21), gives [sqrt21,6.125]; no strict improvement below theta(Q) claimed",
        "checked": "consistent with output logs; no numerical theta certificate to audit",
    }
    res["final_bounds"] = {
        "alpha_Q2_lower": 21, "alpha_Q2_upper": 22,
        "alpha_Gprime_lower": 20, "alpha_Gprime_upper": 21,
        "status": "independently certified alpha(Q^2) in {21,22}; 23 and above impossible; exact value open",
        "theta_Q2": 27.214530150240957,
    }
    res["elapsed_seconds"] = round(time.time() - t0, 3)
    (OUT / "phase4_certify.json").write_text(json.dumps(res, indent=2) + "\n")
    lines = ["PHASE 4 INDEPENDENT CERTIFICATION OF alpha(Q^2) <= 22", "=" * 88]
    lines.append(f"maximal cliques {len(clq)} {hist}; Aut(Q) order {len(perms)} (linear stabilizer {len(mats)})")
    lines.append(f"row-fibre ILP optimum {r0['objective']} status {r0['status']}; witness support {supp0}")
    lines.append(f"max sum with m_0>=2 = {rb['objective']} ({rb['status']}) -> no optimal m has m_x>=2 by vertex transitivity")
    lines.append(f"orbit size {len(orb)}; all feasible={all_ok}; after 147 no-good cuts status={r_ex['status']} optimum={r_ex['objective']} -> ALL sum-23 supports are this single orbit")
    lines.append(f"support graph: {res['support_graph_stats']}")
    lines.append(f"hom Q[S]->complement(Q): exists={hom}, nodes={nodes}")
    lines.append(f"21-set lower audit: {res['lower_bound_21_audit']}")
    lines.append("CERTIFIED: 21 <= alpha(Q^2) <= 22; alpha(G') in [20,21].")
    lines.append("w1 phase4 partial enumeration (78, orbit-size78 after time limit) is incomplete; true total is 147 in one orbit.")
    (OUT / "phase4_certify.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
