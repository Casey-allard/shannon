#!/usr/bin/env python3
"""Canonical m=2 catalog, disjoint maximal-code families, exact R_2 lower bounds
and weighted-theta SDP screens.

Outputs:
  outputs/m2_catalog.json
  outputs/m2_catalog.txt
"""
import itertools
import json
import random
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import bs_engine as be


def conflict(a, b):
    return a != b and be.related(a, b)


def enumerate_maximal_codes_m2():
    """Bron-Kerbosch on non-conflict graph of Z7^2: returns all maximal code masks."""
    V = be.all_words(2)
    N = 49
    comp = [0] * N
    for i in range(N):
        for j in range(i + 1, N):
            if not conflict(V[i], V[j]):
                comp[i] |= 1 << j
                comp[j] |= 1 << i
    out = []

    def bk(R, P, X):
        if P == 0 and X == 0:
            out.append(R)
            return
        U = P | X
        piv = -1
        bc = -1
        while U:
            lsb = U & -U
            u = lsb.bit_length() - 1
            U ^= lsb
            c = (P & comp[u]).bit_count()
            if c > bc:
                bc = c
                piv = u
        cand = P & ~comp[piv]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(R | lsb, P & comp[v], X & comp[v])
            P ^= lsb
            X |= lsb

    bk(0, (1 << N) - 1, 0)
    return out


def main():
    t0 = time.time()
    codes_all = enumerate_maximal_codes_m2()
    hist = Counter(c.bit_count() for c in codes_all)
    maxcodes = [c for c in codes_all if c.bit_count() == 10]
    maxcodes.sort()
    idxmax = {c: i for i, c in enumerate(maxcodes)}
    res = {
        "catalog_summary": {
            "all_maximal_codes_count": len(codes_all),
            "size_histogram": {str(k): v for k, v in sorted(hist.items())},
            "maximum_size": 10,
            "maximum_codes_count": len(maxcodes),
        }
    }
    print("maximal codes:", len(codes_all), "hist", dict(hist), flush=True)

    # ---------------- orbits of maximum 10-codes under Aut(C7^2)
    maps2 = be.aut_group_maps(2)
    remaining = set(range(len(maxcodes)))
    orbit_reps = []
    code_orbit = {}
    while remaining:
        i = next(iter(remaining))
        # orbit of code maxcodes[i]
        orb = set()
        for mp in maps2:
            j = idxmax[be.transform_mask(maxcodes[i], mp)]
            orb.add(j)
        rep = min(orb)
        orbit_reps.append({"representative_index": rep, "orbit_size": len(orb),
                           "representative_masks": int(maxcodes[rep]),
                           "representative_words": [list(w) for w in be.words_from_mask(maxcodes[rep], 2)]})
        for j in orb:
            code_orbit[j] = len(orbit_reps) - 1
        remaining -= orb
    orbit_reps.sort(key=lambda x: x["representative_masks"])
    res["max_code_orbits"] = {
        "aut_group_order": len(maps2),
        "orbit_count": len(orbit_reps),
        "orbits": orbit_reps,
    }
    print("10-code orbits:", len(orbit_reps), [o["orbit_size"] for o in orbit_reps], flush=True)

    # ---------------- disjoint families: exact totals and Burnside orbit counts
    K = len(maxcodes)
    D = [0] * K
    for i in range(K):
        ci = maxcodes[i]
        for j in range(i + 1, K):
            if ci & maxcodes[j] == 0:
                D[i] |= 1 << j
                D[j] |= 1 << i
    pairs = sum(d.bit_count() for d in D) // 2
    triples = 0
    quads = 0
    for i in range(K):
        m = D[i] & ~((1 << (i + 1)) - 1)
        while m:
            lb = m & -m
            j = lb.bit_length() - 1
            m ^= lb
            common = D[i] & D[j] & ~((1 << (j + 1)) - 1)
            triples += common.bit_count()
            mm = common
            while mm:
                lc = mm & -mm
                k = lc.bit_length() - 1
                mm ^= lc
                common2 = common & D[k] & ~((1 << (k + 1)) - 1)
                quads += common2.bit_count()
    totals = {"2": pairs, "3": triples, "4": quads}
    res["disjoint_families_of_max_codes"] = {
        "maximal_disjoint_family_size": 4,
        "totals_by_family_size": totals,
    }
    print("disjoint family totals", totals, flush=True)

    # group permutations on the 980 codes
    perms_idx = []
    for mp in maps2:
        p = []
        for c in maxcodes:
            p.append(idxmax[be.transform_mask(c, mp)])
        perms_idx.append(p)

    def pairwise_disjoint_ids(ids):
        for a in range(len(ids)):
            for b in range(a + 1, len(ids)):
                if maxcodes[ids[a]] & maxcodes[ids[b]]:
                    return False
        return True

    fix_sums = {2: 0, 3: 0, 4: 0}
    n_identity = 0
    for p in perms_idx:
        is_id = all(p[i] == i for i in range(K))
        if is_id:
            n_identity += 1
            fix_sums[2] += pairs
            fix_sums[3] += triples
            fix_sums[4] += quads
            continue
        seen = [False] * K
        cyc = {1: [], 2: [], 3: [], 4: []}
        for i in range(K):
            if not seen[i]:
                cur = []
                j = i
                while not seen[j]:
                    seen[j] = True
                    cur.append(j)
                    j = p[j]
                L = len(cur)
                if L <= 4 and pairwise_disjoint_ids(cur):
                    cyc[L].append(tuple(cur))
        G1, G2, G3, G4 = cyc[1], cyc[2], cyc[3], cyc[4]
        # k=2: one 2-cycle, or two disjoint fixed codes
        f2 = len(G2)
        for a in range(len(G1)):
            for b in range(a + 1, len(G1)):
                if maxcodes[G1[a][0]] & maxcodes[G1[b][0]] == 0:
                    f2 += 1
        # k=3: one 3-cycle, 2-cycle+fixed, or three fixed
        f3 = len(G3)
        for c2 in G2:
            for g in G1:
                ids = list(c2) + [g[0]]
                if pairwise_disjoint_ids(ids):
                    f3 += 1
        for a in range(len(G1)):
            for b in range(a + 1, len(G1)):
                for c in range(b + 1, len(G1)):
                    ids = [G1[a][0], G1[b][0], G1[c][0]]
                    if pairwise_disjoint_ids(ids):
                        f3 += 1
        # k=4: 4-cycle, two 2-cycles, 2-cycle+two fixed, 3-cycle+fixed, four fixed
        f4 = len(G4)
        for a in range(len(G2)):
            for b in range(a + 1, len(G2)):
                ids = list(G2[a]) + list(G2[b])
                if pairwise_disjoint_ids(ids):
                    f4 += 1
        for c2 in G2:
            for a in range(len(G1)):
                for b in range(a + 1, len(G1)):
                    ids = list(c2) + [G1[a][0], G1[b][0]]
                    if pairwise_disjoint_ids(ids):
                        f4 += 1
        for c3 in G3:
            for g in G1:
                ids = list(c3) + [g[0]]
                if pairwise_disjoint_ids(ids):
                    f4 += 1
        for a in range(len(G1)):
            for b in range(a + 1, len(G1)):
                for c in range(b + 1, len(G1)):
                    for d in range(c + 1, len(G1)):
                        ids = [G1[a][0], G1[b][0], G1[c][0], G1[d][0]]
                        if pairwise_disjoint_ids(ids):
                            f4 += 1
        fix_sums[2] += f2
        fix_sums[3] += f3
        fix_sums[4] += f4
    assert n_identity == 1
    orbit_counts = {}
    for k in (2, 3, 4):
        assert fix_sums[k] % len(maps2) == 0, (k, fix_sums[k], len(maps2))
        orbit_counts[str(k)] = fix_sums[k] // len(maps2)
    res["disjoint_families_of_max_codes"]["burnside_orbit_counts"] = orbit_counts
    res["disjoint_families_of_max_codes"]["burnside_note"] = (
        "counts are orbits of unordered disjoint families under Aut(C7^2); "
        "computed by Burnside over the 392-element group")
    print("disjoint family orbit counts", orbit_counts, flush=True)

    # representative disjoint families (one per size) and their canonical index tuples
    def canonical_family(indices):
        best = None
        for p in perms_idx:
            t = tuple(sorted(p[i] for i in indices))
            if best is None or t < best:
                best = t
        return best

    reps = {}
    # pair
    for i in range(K):
        if D[i] & ~((1 << (i + 1)) - 1):
            j = (D[i] & ~((1 << (i + 1)) - 1)).bit_length() - 1
            # use lowest set bit instead
            m = D[i] & ~((1 << (i + 1)) - 1)
            j = (m & -m).bit_length() - 1
            reps["2"] = [i, j]
            break
    # triple, quad
    for i in range(K):
        if "3" not in reps:
            m = D[i] & ~((1 << (i + 1)) - 1)
            while m:
                lb = m & -m
                j = lb.bit_length() - 1
                m ^= lb
                common = D[i] & D[j] & ~((1 << (j + 1)) - 1)
                if common:
                    k = ((common & -common).bit_length() - 1)
                    reps["3"] = [i, j, k]
                    break
        if "4" not in reps:
            m = D[i] & ~((1 << (i + 1)) - 1)
            found = False
            while m and not found:
                lb = m & -m
                j = lb.bit_length() - 1
                m ^= lb
                common = D[i] & D[j] & ~((1 << (j + 1)) - 1)
                mm = common
                while mm and not found:
                    lc = mm & -mm
                    k = lc.bit_length() - 1
                    mm ^= lc
                    common2 = common & D[k] & ~((1 << (k + 1)) - 1)
                    if common2:
                        l = (common2 & -common2).bit_length() - 1
                        reps["4"] = [i, j, k, l]
                        found = True
        if "3" in reps and "4" in reps:
            break
    res["disjoint_family_representatives"] = {}
    for size_s, ids in reps.items():
        canon = canonical_family(ids)
        res["disjoint_family_representatives"][size_s] = {
            "family_code_indices": ids,
            "canonical_family_code_indices": list(canon),
            "families_are_disjoint": pairwise_disjoint_ids(ids),
            "union_size": sum(maxcodes[x].bit_count() for x in ids),
        }

    # ---------------- block-system computations for max-code families (s=1..4)
    family_results = []
    for size_s in ["1", "2", "3", "4"]:
        if size_s == "1":
            ids = [orbit_reps[0]["representative_index"]]
        else:
            ids = reps[size_s]
        masks = [maxcodes[x] for x in ids]
        H = be.verify_block_system(masks, 2)
        item = {
            "family_size": int(size_s),
            "family_code_indices": ids,
            "m": 2, "s": int(size_s), "sizes": H["sizes"],
            "all_independent": H["all_independent"],
            "pairwise_disjoint": H["pairwise_disjoint"],
            "valid_block_system": H["is_valid_block_system"],
            "H_edges": [list(e) for e in H["edges_H_offdiag"]],
            "H_is_complete_looped": len(H["edges_H_offdiag"]) == int(size_s) * (int(size_s) - 1) // 2,
        }
        for N in (1, 2, 3):
            r = be.mwis_milp(H, N)
            item.setdefault("N_lower", {})[str(N)] = {
                k: r[k] for k in ["N", "n_vertices", "n_edges", "solver_status",
                                  "solver_objective_max", "solver_mip_gap",
                                  "incumbent_exact_weight", "incumbent_independent_exact"]
            }
        item["theta_sdp"] = be.theta_sdp(H["s"], H["edges_H_offdiag"], H["sizes"])
        item["theta_rational_dual"] = be.rational_dual_certificate(H["s"], H["edges_H_offdiag"], H["sizes"])
        item["exact_theorem"] = ("Each version is a maximal code, so two disjoint nonempty versions cannot be "
                                 "separated (else a point of one could be adjoined to the other). Hence H_A is "
                                 "complete looped; max independent weight in H_A^{boxtimes N} is 10^N; "
                                 "R_2(A)=sqrt(10) exactly.")
        family_results.append(item)
        print("family size", size_s, "H complete", item["H_is_complete_looped"],
              "theta", item["theta_sdp"]["value_primal"],
              "rat", item.get("theta_rational_dual", {}).get("rational_upper_bound"), flush=True)
    res["max_code_family_results"] = family_results

    # ---------------- systematic singleton alphabets: small ones (full MILP N=1,2,3)
    canonical_Cs = [tuple(tuple(w) for w in o["representative_words"]) for o in orbit_reps]
    small_alphabets = []
    for oi, C in enumerate(canonical_Cs):
        Cset = set(C)
        ext = [x for x in be.all_words(2) if x not in Cset]
        # deterministic external points: first with 3 code-neighbors, then lexicographic
        def nbr_count(x):
            return sum(1 for c in C if be.related(x, c))
        pref = sorted(ext, key=lambda x: (abs(nbr_count(x) - 3), nbr_count(x), x))
        alphs = [
            (f"orbit{oi}_C_only", list(C)),
            (f"orbit{oi}_C_plus_1", list(C) + [pref[0]]),
            (f"orbit{oi}_C_plus_2", list(C) + pref[:2]),
        ]
        for name, S in alphs:
            masks = [be.mask_from_words([w]) for w in S]
            H = be.verify_block_system(masks, 2)
            assert H["is_valid_block_system"]
            item = {"name": name, "orbit": oi, "size": len(S), "points": [list(w) for w in S],
                    "H_edges": [list(e) for e in H["edges_H_offdiag"]],
                    "n_edges_H": len(H["edges_H_offdiag"])}
            # N=1,2,3 MILP with time limit only for the largest N=3
            for N in (1, 2, 3):
                r = be.mwis_milp(H, N, time_limit=(15 if N == 3 else None))
                item.setdefault("N_lower", {})[str(N)] = {
                    k: r[k] for k in ["N", "n_vertices", "n_edges", "solver_status",
                                      "solver_objective_max", "solver_mip_gap",
                                      "solver_mip_dual_bound", "solver_mip_node_count",
                                      "incumbent_exact_weight", "incumbent_independent_exact"]
                }
            item["theta_sdp"] = be.theta_sdp(H["s"], H["edges_H_offdiag"], [1] * H["s"])
            if H["s"] <= 12:
                item["theta_rational_dual"] = be.rational_dual_certificate(
                    H["s"], H["edges_H_offdiag"], [1] * H["s"])
            small_alphabets.append(item)
            print("small alphabet", name, "s", len(S), "theta", item["theta_sdp"]["value_primal"],
                  "Nw", [item["N_lower"][str(N)]["incumbent_exact_weight"] for N in (1, 2, 3)], flush=True)
    res["small_singleton_alphabets"] = small_alphabets

    # ---------------- dense nested alphabets from canonical C0, SDP screen only
    C0 = list(canonical_Cs[0])
    C0set = set(C0)
    ext = sorted(x for x in be.all_words(2) if x not in C0set)
    random.Random(20261221).shuffle(ext)
    dense = []
    for s in [15, 20, 25, 30, 35, 40, 45, 49]:
        S = list(C0) + ext[: max(0, s - len(C0))]
        assert len(S) == s
        masks = [be.mask_from_words([w]) for w in S]
        H = be.verify_block_system(masks, 2)
        assert H["is_valid_block_system"]
        th = be.theta_sdp(H["s"], H["edges_H_offdiag"], [1] * H["s"])
        dense.append({"size": s, "points": [list(w) for w in S],
                      "n_edges_H": len(H["edges_H_offdiag"]), "theta_sdp": th})
        print("dense", s, "theta", th["value_primal"], "min_eig", th["primal_min_eig_Z"],
              "dual", th["dual_y0"], flush=True)
    res["dense_singleton_alphabets_sdp"] = dense

    # exact rational lower bound on theta^2 for screen thresholds: theta > 3.3176
    # p(3.3176)<0<p(3.3177) certified by integer arithmetic
    def p_eval_frac(x):
        return x ** 3 + 7 * x ** 2 - 49 * x + 49
    xlo = Fraction(33176, 10000)
    xhi = Fraction(33177, 10000)
    assert p_eval_frac(xlo) < 0 < p_eval_frac(xhi)
    res["theta_screen_bounds"] = {
        "theta_gt": "33176/10000 = 3.3176",
        "theta_lt": "33177/10000 = 3.3177",
        "theta_p_at_lower_negative": str(p_eval_frac(xlo)),
        "theta_squared_gt": str(xlo * xlo),
        "theta_squared_gt_float": float(xlo * xlo),
    }
    res["elapsed_seconds"] = round(time.time() - t0, 6)
    payload = {"generated_by": "scripts/02_m2_catalog.py",
               "arithmetic": "exact integer/Fraction; SDP/MILP numerical as labelled",
               "results": res}
    (OUT / "m2_catalog.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["M=2 CATALOG, DISJOINT MAX-CODE FAMILIES, R2 LOWER BOUNDS, THETA SCREENS", "=" * 88]
    lines.append(f"maximal codes total={len(codes_all)} size histogram={dict(sorted(hist.items()))}")
    lines.append(f"10-code orbits under Aut(C7^2) (order 392): {len(orbit_reps)} with sizes {[o['orbit_size'] for o in orbit_reps]}")
    lines.append(f"disjoint families totals: {totals}; Burnside orbit counts: {orbit_counts}")
    lines.append("")
    lines.append("Max-code disjoint families (H_A complete looped; R2=sqrt(10)=10^(1/2); theta_w=10):")
    for it in family_results:
        lines.append(f"  size={it['family_size']}: H complete={it['H_is_complete_looped']} Nweights={[it['N_lower'][str(N)]['incumbent_exact_weight'] for N in (1,2,3)]} theta={it['theta_sdp']['value_primal']:.12f} rational_upper={it.get('theta_rational_dual',{}).get('rational_upper_bound_float')} psd={it.get('theta_rational_dual',{}).get('exact_PSD_verified_by_fraction_LDL')}")
    lines.append("")
    lines.append("Small singleton alphabets:")
    for it in small_alphabets:
        lines.append(f"  {it['name']} s={it['size']} edges={it['n_edges_H']} Nw={[it['N_lower'][str(N)]['incumbent_exact_weight'] for N in (1,2,3)]} status3={it['N_lower']['3']['solver_status']} theta={it['theta_sdp']['value_primal']:.12f} rat={it.get('theta_rational_dual',{}).get('rational_upper_bound_float')}")
    lines.append("")
    lines.append("Dense nested singleton alphabets (SDP screen; theta^2 lower bound 11.00646976):")
    for it in dense:
        th = it["theta_sdp"]
        lines.append(f"  s={it['size']}: theta={th['value_primal']:.12f} dual_y0={th['dual_y0']:.12f} min_eig_Z={th['primal_min_eig_Z']:.3e} min_eig_S={th['dual_slack_min_eig_numeric']:.3e} residuals={th['residual_Z00_minus_1']:.2e},{th['residual_max_Zii_minus_Z0i']:.2e},{th['residual_max_edge_Zij']:.2e}")
    lines.append("")
    lines.append(f"theta > 3.3176 certified, so theta^2 > {float(xlo*xlo):.10f}; any theta_w below this is not theta-tight.")
    (OUT / "m2_catalog.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
