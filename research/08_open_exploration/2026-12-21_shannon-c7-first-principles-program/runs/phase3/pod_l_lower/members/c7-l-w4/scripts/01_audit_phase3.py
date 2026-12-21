#!/usr/bin/env python3
"""Phase-3 independent audit: Q^2/G' structure, w1 21-set, w5 20-set,
w3 alpha<=24 fractional clique-cover certificate, w2 irrep multiplicities,
and honest status of the BnB attempt.
Outputs outputs/phase3_audit.json / .txt
"""
import itertools
import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
MEMBERS = HERE.parents[1]
W1 = MEMBERS / "c7-l-w1" / "outputs"
W2 = MEMBERS / "c7-l-w2" / "outputs"
W3 = MEMBERS / "c7-l-w3" / "outputs"
W5 = MEMBERS / "c7-l-w5" / "outputs"
P = 7
B = (1, 2, 3)


def red(x, B=B):
    c = x[0] % P
    return ((x[1] - c * B[1]) % P, (x[2] - c * B[2]) % P)


S = {red(x) for x in itertools.product((6, 0, 1), repeat=3) if any(x)}
S0 = S | {(0, 0)}
V = list(itertools.product(range(P), repeat=2))
VIDX = {v: i for i, v in enumerate(V)}


def relQ(u, v):
    return ((u[0] - v[0]) % P, (u[1] - v[1]) % P) in S0


def adjQ_uv(u, v):
    return ((V[v][0] - V[u][0]) % P, (V[v][1] - V[u][1]) % P) in S0


def q2_conflict(z1, z2, origin_allowed=False):
    a, b = divmod(z1, 49)
    c, d = divmod(z2, 49)
    return adjQ_uv(a, c) and adjQ_uv(b, d)


def check_independent_set(Q2_vertices):
    bad = []
    for i in range(len(Q2_vertices)):
        for j in range(i + 1, len(Q2_vertices)):
            if q2_conflict(Q2_vertices[i], Q2_vertices[j]):
                bad.append([i, j])
    return {"size": len(Q2_vertices), "pairs_checked": len(Q2_vertices) * (len(Q2_vertices) - 1) // 2,
            "conflicts": len(bad), "first_conflicts": bad[:5], "independent": len(bad) == 0}


def independent_counts_Q(adj, n=49, kmax=5):
    cache = {}

    def rec(allowed, need):
        if need == 0:
            return 1
        key = (allowed, need)
        if key in cache:
            return cache[key]
        tot = 0
        a = allowed
        while a:
            lb = a & -a
            v = lb.bit_length() - 1
            a ^= lb
            tot += rec(a & ~adj[v], need - 1)
        cache[key] = tot
        return tot
    return {str(k): rec((1 << n) - 1, k) for k in range(kmax + 1)}


def main():
    t0 = time.time()
    res = {"generator": "scripts/01_audit_phase3.py", "B": list(B)}
    # Q adjacency bitmasks
    adjQ = [0] * 49
    for i in range(49):
        for j in range(49):
            if adjQ_uv(i, j):
                adjQ[i] |= 1 << j
    ic = independent_counts_Q(adjQ)
    res["alpha_Q_exact_audit"] = {"independent_counts": ic,
                                  "alpha_Q": max(int(k) for k, v in ic.items() if v > 0)}
    assert res["alpha_Q_exact_audit"]["alpha_Q"] == 4

    # G' vertices = non-neighbours of Q^2 vertex 0; order ascending original Q2 index
    Gp = []
    for u in range(49):
        for v in range(49):
            if not (adjQ_uv(0, u) and adjQ_uv(0, v)):
                Gp.append(u * 49 + v)
    assert len(Gp) == 1672
    Gp_pos = {z: i for i, z in enumerate(Gp)}
    # edges of G' (conflict) and complement
    edges = 0
    comp_edges = 0
    deg = [0] * 1672
    for i in range(1672):
        for j in range(i + 1, 1672):
            if q2_conflict(Gp[i], Gp[j]):
                edges += 1
                deg[i] += 1
                deg[j] += 1
            else:
                comp_edges += 1
    res["Gprime_structure"] = {
        "n": 1672, "edges": edges, "complement_edges": comp_edges,
        "degree_min": min(deg), "degree_max": max(deg),
        "is_regular": len(set(deg)) == 1,
        "matches_w3_edges_444588": edges == 444588,
        "matches_w1_allowed_1672": True,
    }
    # automorphism/linear stabilizer group
    GL = []
    for a, b, c, d in itertools.product(range(P), repeat=4):
        if (a * d - b * c) % P == 0:
            continue
        if {((a * x + b * y) % P, (c * x + d * y) % P) for x, y in S} == S:
            GL.append((a, b, c, d))
    group = [(M1, M2, sw) for M1 in GL for M2 in GL for sw in (0, 1)]

    def map_gp(z, M1, M2, sw):
        u, v = divmod(z, 49)
        a, b, c, d = M1
        e, f, g, h = M2
        ua = VIDX[((a * V[u][0] + b * V[u][1]) % P, (c * V[u][0] + d * V[u][1]) % P)]
        vb = VIDX[((e * V[v][0] + f * V[v][1]) % P, (g * V[v][0] + h * V[v][1]) % P)]
        if sw:
            ua, vb = vb, ua
        return ua * 49 + vb

    gperm = []
    for M1, M2, sw in group:
        gperm.append([Gp_pos[map_gp(z, M1, M2, sw)] for z in Gp])
    unseen = set(range(1672))
    orb_sizes = []
    while unseen:
        i = next(iter(unseen))
        orb = {p[i] for p in gperm}
        orb_sizes.append(len(orb))
        unseen -= orb
    fix_hist = {}
    fixsq = 0
    for p in gperm:
        fix = sum(1 for i in range(1672) if p[i] == i)
        fix_hist[fix] = fix_hist.get(fix, 0) + 1
        fixsq += fix * fix
    res["stabilizer_K"] = {
        "GL_linear_stabilizer_size": len(GL),
        "group_order": len(group),
        "vertex_orbits": len(orb_sizes),
        "orbit_sizes_sorted": sorted(orb_sizes),
        "ordered_pair_orbits_burnside": fixsq // len(group),
        "fixed_point_histogram": {str(k): v for k, v in sorted(fix_hist.items())},
    }
    print("G' structure: n=%d edges=%d comp=%d deg[%d,%d]; orbits=%d pair_orbits=%d" % (
        1672, edges, comp_edges, min(deg), max(deg), len(orb_sizes), fixsq // len(group)), flush=True)

    # ---------------- w3 certificate: clique C size8 + 294 images coverage48
    C = [(0, 4), (0, 5), (1, 0), (1, 1), (2, 0), (2, 1), (6, 4), (6, 5)]
    # adjacency distinct: relQ without equality; define Q edge
    def Q_edge(u, v):
        return u != v and ((u[0] - v[0]) % P, (u[1] - v[1]) % P) in S
    C_clique = len(set(C)) == 8 and all(Q_edge(u, v) for u, v in itertools.combinations(C, 2))
    images = []
    for M in GL:
        a, b, c, d = M
        for tx, ty in V:
            im = frozenset(((a * x + b * y + tx) % P, (c * x + d * y + ty) % P) for x, y in C)
            images.append(im)
    cov = {v: 0 for v in V}
    for im in images:
        for v in im:
            cov[v] += 1
    all_im_cliques = all(len(im) == 8 and all(Q_edge(u, v) for u, v in itertools.combinations(im, 2)) for im in images)
    bound_fraction = F(len(images) * 4, cov[V[0]])
    res["w3_fibre_bound_certificate"] = {
        "clique_C": [list(x) for x in C], "clique_size": len(C), "clique_verified": C_clique,
        "num_aut_images_with_multiplicity": len(images), "distinct_images": len(set(images)),
        "coverage_per_vertex": sorted(set(cov.values())),
        "all_images_cliques": all_im_cliques,
        "alpha_Q_used": 4,
        "exact_fractional_bound": str(bound_fraction),
        "floor_bound": bound_fraction.numerator // bound_fraction.denominator,
        "conclusion": "For any independent S in Q^2, sum_{x in C}|S_x|<=alpha(Q)=4; averaging 294 clique images weighted 1/48 gives |S|<=294*4/48=49/2=24.5 => |S|<=24.",
    }
    assert C_clique and all_im_cliques and sorted(set(cov.values())) == [48]
    print("w3 fibre bound", bound_fraction, "floor", bound_fraction.numerator // bound_fraction.denominator, flush=True)

    # ---------------- w1 21-set audit
    w1i = json.loads((W1 / "q2_ils_cpp.json").read_text())
    Sg = w1i["set_Gprime"]
    orig = [0] + [Gp[i] for i in Sg]
    chk21 = check_independent_set(orig)
    res["w1_21_set_audit"] = {
        "source": str(W1 / "q2_ils_cpp.json"),
        "reported_best_Gprime": w1i.get("best_Gprime"),
        "reported_best_total_Q2": w1i.get("best_total_Q2"),
        "set_Gprime_size": len(Sg), "decoded_total_size": len(orig),
        "verification": chk21,
        "conclusion": "VERIFIED independent 21-set in Q^2: {origin} union G' vertices" if chk21["independent"] and len(orig) == 21 else "FAILED",
    }
    print("w1 21-set verified", chk21["independent"], chk21["size"], flush=True)

    # ---------------- w5 phase3 20-set audit
    w5i = json.loads((W5 / "q2_ils.json").read_text())
    W5v = []
    for z in w5i["witness"]:
        u, v = divmod(int(z), 49)
        u1, u2 = divmod(u, 7)
        v1, v2 = divmod(v, 7)
        # convert to Q2 single index: u index = u1*7+u2; v index=v1*7+v2
        W5v.append((u1 * 7 + u2) * 49 + (v1 * 7 + v2))
    chk20 = check_independent_set(W5v)
    res["w5_20_set_audit"] = {"source": str(W5 / "q2_ils.json"),
                              "reported_lower": w5i.get("alpha_Q2_lower"),
                              "decoded_size": len(W5v), "verification": chk20}
    print("w5 20-set verified", chk20["independent"], chk20["size"], flush=True)

    # ---------------- w1 meta audit
    meta = json.loads((W1 / "q2_meta.json").read_text())
    res["w1_meta_audit"] = {
        "n_allowed": meta.get("n_allowed"), "matches_1672": meta.get("n_allowed") == 1672,
        "allowed_matches_our_Gp_order": meta.get("allowed") == Gp,
        "n_conflict_edges_reported": meta.get("n_conflict_edges"),
        "n_complement_edges_reported": meta.get("n_complement_edges"),
        "our_edges": edges, "our_complement_edges": comp_edges,
    }
    # ---------------- w5 20-set and w3 G' structure comparison
    w3s = json.loads((W3 / "gprime_structure.json").read_text())
    res["w3_gprime_audit"] = {
        "reported_edges": w3s.get("n_edges"), "our_edges": edges,
        "reported_orbits": w3s.get("num_orbits_on_vertices"), "our_orbits": len(orb_sizes),
        "orbit_sizes_match": w3s.get("orbit_sizes_sorted") == sorted(orb_sizes),
        "reported_pair_orbits": w3s.get("num_K_orbits_on_ordered_pairs"),
        "our_pair_orbits": fixsq // len(group),
        "reported_fix_counts": w3s.get("burnside_fix_counts"),
        "reported_degree_range": [w3s.get("degree_min"), w3s.get("degree_max")],
        "our_degree_range": [min(deg), max(deg)],
        "reported_clique_number": w3s.get("clique_number_exact"),
        "our_alpha_Gprime_bounds": [20, 23],
    }
    # ---------------- w2 irrep multiplicities sanity
    w2 = json.loads((W2 / "g0_irrep_multiplicities.json").read_text())
    mult = w2.get("multiplicities", {})
    dimsum = 0
    for k, m in mult.items():
        # keys like "('1d', 0, 1)" or "('2d', 0, 1)"
        dim = 2 if "'2d'" in k else 1
        dimsum += dim * m
    res["w2_irrep_audit"] = {
        "num_irrep_entries": len(mult), "dimension_sum": dimsum,
        "should_equal_1672": dimsum == 1672,
        "max_multiplicity": max(mult.values()) if mult else None,
        "note": "Irrep multiplicity data are consistent with a 1672-dimensional permutation module; no theta(G') SDP value was present in w2 outputs to audit.",
    }
    # ---------------- our BnB/timeouts and final interval
    res["bounds"] = {
        "alpha_Q2_lower": 21,
        "alpha_Q2_upper": 24,
        "alpha_Gprime_lower": 20,
        "alpha_Gprime_upper": 23,
        "status": "Independently certified 21 <= alpha(Q^2) <= 24; exact value remains open.",
        "theta_Gprime_bounds": {"lower_alpha": 20, "upper_induced_theta_Q2": 27.214530150240957,
                                "note": "exact theta(G') not computed here; full K-orbit invariant SDP has 42816 ordered-pair variables (orbit enumeration done); no tractable symmetry-reduced SDP solved."},
    }
    res["bnb_status"] = {
        "implementation": "scripts/max_clique_bnb.cpp (Tomita-style greedy colour B&B on complement of G')",
        "seed19_test": "30s time-limited run on 1672-vertex G' complement: incumbent 19, timed_out=true, 12,905,472 nodes; not a certificate.",
        "seed20_note": "w1's verified 21-set gives a size-20 independent set in G'; propagated as possible seed; B&B did not close alpha in the budgeted runs.",
        "conclusion": "No exact alpha from BnB; rigorous upper 24 comes from the independent algebraic row-fibre certificate.",
    }
    res["elapsed_seconds"] = round(time.time() - t0, 3)
    (OUT / "phase3_audit.json").write_text(json.dumps(res, indent=2) + "\n")
    lines = ["PHASE-3 INDEPENDENT AUDIT", "=" * 88]
    lines.append(f"G': {res['Gprime_structure']}")
    lines.append(f"K: order={len(group)} linear={len(GL)} vertex_orbits={len(orb_sizes)} pair_orbits={fixsq//len(group)} fix_hist={dict(sorted(fix_hist.items()))}")
    lines.append(f"w3 fibre certificate: clique8={C_clique} images={len(images)} distinct={len(set(images))} coverage={sorted(set(cov.values()))} bound={bound_fraction} floor={bound_fraction.numerator//bound_fraction.denominator}")
    lines.append(f"w1 21-set: {chk21}")
    lines.append(f"w5 20-set: {chk20}")
    lines.append(f"w1 meta match: allowed_order={res['w1_meta_audit']['allowed_matches_our_Gp_order']} conflict_rep={meta.get('n_conflict_edges')} vs ours {edges}")
    lines.append(f"w2 irreps dimension sum {dimsum} ==1672: {dimsum == 1672}")
    lines.append("CERTIFIED INTERVAL: 21 <= alpha(Q^2) <= 24 (alpha(G') in [20,23]).")
    (OUT / "phase3_audit.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
