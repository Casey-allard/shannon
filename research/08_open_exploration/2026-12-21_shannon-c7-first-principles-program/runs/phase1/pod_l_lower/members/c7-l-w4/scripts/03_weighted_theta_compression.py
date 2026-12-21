#!/usr/bin/env python3
"""Independent Phase-1 checks requested by the lead:
  (1) equivalence of the two weighted-theta SDP formulations;
  (2) exhaustive m=1 block-system family enumeration: 1317 families / 72 types,
      max theta_w = theta uniquely at the 7-singleton system, next best = 1+sqrt(5)?
  (3) m=2 block systems from merging one separated pair / one 10-code / one
      7-code line into a single version (weighted theta compression and
      construction Z = W X W^T for the theta(C7)^2 ceiling).

Outputs: outputs/weighted_theta_compression.json / .txt
"""
import itertools
import json
import sys
import time
from fractions import Fraction as F

import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import bs_engine as be


def theta_bracket_frac(D=40):
    B = 10 ** D

    def ps(n):
        return n ** 3 + 7 * n ** 2 * B - 49 * n * B ** 2 + 49 * B ** 3
    lo, hi = 3 * B, (7 * B) // 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ps(mid) < 0:
            lo = mid
        else:
            hi = mid
    return F(lo, B), F(hi, B)


def m1_enumeration():
    t = time.time()
    ind = []
    for r in range(1, 4):
        for S in itertools.combinations(range(7), r):
            if all(((a - b) % 7) not in (1, 6) for a, b in itertools.combinations(S, 2)):
                ind.append(frozenset(S))
    masks = [sum(1 << x for x in S) for S in ind]
    fams = []

    def rec(idx, used, chosen):
        if chosen:
            fams.append(tuple(chosen))
        for j in range(idx, len(ind)):
            if masks[j] & used == 0:
                rec(j + 1, used | masks[j], chosen + [masks[j]])

    rec(0, 0, [])
    assert len(fams) == 1317

    def canon_family(fam):
        H = be.verify_block_system(list(fam), 1)
        s = len(fam)
        w = tuple(H["sizes"])
        adj = [[False] * s for _ in range(s)]
        for a, b in H["edges_H_offdiag"]:
            adj[a][b] = adj[b][a] = True
        best = None
        for perm in itertools.permutations(range(s)):
            ws = tuple(w[perm[i]] for i in range(s))
            sig = (ws,) + tuple(tuple(adj[perm[i]][perm[j]] for j in range(s)) for i in range(s))
            if best is None or sig < best:
                best = sig
        return best

    types = {}
    for fam in fams:
        key = canon_family(fam)
        types.setdefault(key, 0)
        types[key] += 1
    assert len(types) == 72, len(types)
    results = []
    maxrec = None
    for ti, (key, mult) in enumerate(types.items()):
        ws = list(key[0])
        rows = key[1:]
        s = len(ws)
        edges = [(a, b) for a in range(s) for b in range(a + 1, s) if rows[a][b]]
        th1 = be.theta_sdp(s, edges, ws)
        th2 = be.theta_sdp_spectral(s, edges, ws)
        rec = {"type_index": ti, "s": s, "weights": ws, "n_edges": len(edges),
               "multiplicity": mult,
               "theta_sdp_TH_value": th1.get("value_primal"),
               "theta_sdp_spectral_value": th2.get("value_primal"),
               "formulation_abs_diff": abs(th1.get("value_primal", 0) - th2.get("value_primal", 0)),
               "TH_primal_min_eig": th1.get("primal_min_eig_Z"),
               "TH_dual_y0": th1.get("dual_y0"),
               "spectral_min_eig_X": th2.get("min_eig_X"),
               "spectral_trace_minus_1": th2.get("trace_minus_1"),
               "spectral_max_abs_edge_X": th2.get("max_abs_edge_X")}
        results.append(rec)
        if maxrec is None or rec["theta_sdp_TH_value"] > maxrec["theta_sdp_TH_value"]:
            maxrec = rec
    results_sorted = sorted(results, key=lambda r: -r["theta_sdp_TH_value"])
    # identify unique singleton-C7 type
    singleton_types = [r for r in results if r["s"] == 7 and r["weights"] == [1] * 7]
    second = results_sorted[1]
    return {
        "num_families": len(fams),
        "num_types": len(types),
        "families_with_multiblock_support": len(fams),
        "max_type": maxrec,
        "singleton_C7_types": singleton_types,
        "second_largest": second,
        "second_value_decimal": second["theta_sdp_TH_value"],
        "one_plus_sqrt5": 1.0 + 5.0 ** 0.5,
        "all_types_below_3.30_except_max": all(
            r["theta_sdp_TH_value"] < 3.30 for r in results if r is not maxrec),
        "max_formulation_diff": max(r["formulation_abs_diff"] for r in results),
        "types": results,
        "seconds": round(time.time() - t, 3),
    }


def make_merge_system(m, merged_blocks):
    """Block system at width m: each merged block is one version; every other
    point of (Z7)^m is a singleton version."""
    words = be.all_words(m)
    used = set()
    masks = []
    for block in merged_blocks:
        bl = [tuple(x) for x in block]
        assert len(set(bl)) == len(bl)
        masks.append(be.mask_from_words(bl))
        used |= set(bl)
    for w in words:
        if w not in used:
            masks.append(be.mask_from_words([w]))
    return masks


def ambient_conflict_edges(m):
    V = be.all_words(m)
    E = []
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if be.related(V[i], V[j]):
                E.append((i, j))
    return V, E


def main():
    t0 = time.time()
    lo, hi = theta_bracket_frac(40)
    th_lo = float(lo)
    th_hi = float(hi)
    th_mid = 0.5 * (th_lo + th_hi)
    res = {
        "theta_exact_bracket_D40": {
            "lo": str(lo), "hi": str(hi),
            "theta_lo_float": th_lo, "theta_hi_float": th_hi,
            "theta_squared_bracket": [float(lo * lo), float(hi * hi)],
        }
    }

    # ---------------- 1. exhaustive m=1 enumeration
    m1 = m1_enumeration()
    res["m1_exhaustive"] = m1
    print("m1 families", m1["num_families"], "types", m1["num_types"],
          "max", m1["max_type"]["theta_sdp_TH_value"],
          "second", m1["second_value_decimal"],
          "1+sqrt5", m1["one_plus_sqrt5"],
          "maxdiff", m1["max_formulation_diff"], flush=True)

    # ---------------- 2. m=2 merge systems
    V2, Eamb = ambient_conflict_edges(2)
    idx2 = {w: i for i, w in enumerate(V2)}
    C0 = [(0, 3), (0, 5), (1, 1), (2, 4), (2, 6), (3, 2), (4, 0), (4, 4), (5, 2), (6, 0)]
    C1 = [(0, 3), (0, 5), (1, 0), (2, 3), (2, 5), (3, 1), (4, 4), (4, 6), (5, 2), (6, 0)]
    C2 = [(0, 3), (0, 5), (1, 1), (2, 3), (2, 6), (3, 1), (4, 4), (4, 6), (5, 2), (6, 0)]
    line7 = [(t % 7, (2 * t) % 7) for t in range(7)]
    cases = [("baseline_singletons_49", 2, [])]
    for d in (2, 3, 4):
        cases.append((f"merge_separated_pair_diff_{d}", 2, [[(0, 0), (0, d)]]))
    cases += [("merge_10code_C0", 2, [C0]), ("merge_10code_C1", 2, [C1]),
              ("merge_10code_C2", 2, [C2]), ("merge_line7", 2, [line7])]
    merge_results = []
    for name, m, blocks in cases:
        masks = make_merge_system(m, blocks)
        H = be.verify_block_system(masks, m)
        assert H["is_valid_block_system"], name
        s = H["s"]
        thTH = be.theta_sdp(s, H["edges_H_offdiag"], H["sizes"])
        spec = be.theta_sdp_spectral(s, H["edges_H_offdiag"], H["sizes"], return_X=True)
        X = spec.pop("_X")
        # Build W (49 x s): W[v,a] = 1_{v in A_a}/sqrt(w_a)
        W = np.zeros((len(V2), s))
        for a, mk in enumerate(masks):
            ws = H["sizes"][a]
            for v in be.words_from_mask(mk, m):
                W[idx2[v], a] = 1.0 / (ws ** 0.5)
        Z = W @ X @ W.T
        Zsym = 0.5 * (Z + Z.T)
        eigZ = np.linalg.eigvalsh(Zsym)
        # ambient conflict-edge entries
        max_edge = max(abs(float(Z[i, j])) for i, j in Eamb)
        traceZ = float(np.trace(Z))
        objZ = float(np.sum(Z))
        item = {
            "name": name, "s": s, "weights": H["sizes"],
            "n_H_edges": len(H["edges_H_offdiag"]),
            "theta_TH": thTH, "theta_spectral": spec,
            "formulation_abs_diff": abs(thTH.get("value_primal", 0) - spec.get("value_primal", 0)),
            "Z_construction": {
                "trace_Z": traceZ, "trace_minus_1": traceZ - 1.0,
                "min_eig_Z": float(eigZ[0]), "max_eig_Z": float(eigZ[-1]),
                "max_abs_Z_on_ambient_conflict_edges": max_edge,
                "n_ambient_undirected_conflict_edges": len(Eamb),
                "sum_entries_Z": objZ,
                "sum_Z_minus_spectral": objZ - spec.get("value_primal", 0),
                "theta_squared_bracket_float": [float(lo * lo), float(hi * hi)],
                "excess_over_theta2_lo": objZ - float(lo * lo),
                "excess_over_theta2_hi": objZ - float(hi * hi),
            },
        }
        merge_results.append(item)
        print(name, "s", s, "w", H["sizes"][:4], "TH", thTH.get("value_primal"),
              "spec", spec.get("value_primal"), "objZ", objZ,
              "maxedge", max_edge, "min_eigZ", float(eigZ[0]), flush=True)
    res["m2_merge_systems"] = merge_results
    res["elapsed_seconds"] = round(time.time() - t0, 3)

    payload = {"generated_by": "scripts/03_weighted_theta_compression.py",
               "arithmetic": "exact integer/Fraction for structures and theta bracket; SDP values numerical CLARABEL",
               "results": res}
    (OUT / "weighted_theta_compression.json").write_text(json.dumps(payload, indent=2) + "\n")

    lines = ["WEIGHTED-THETA COMPRESSION AND m=1/m=2 ENUMERATION CHECKS", "=" * 88]
    lines.append(f"theta in [{th_lo:.12f}, {th_hi:.12f}], theta^2 in [{float(lo*lo):.12f}, {float(hi*hi):.12f}]")
    lines.append("")
    lines.append(f"m=1: families={m1['num_families']} types={m1['num_types']} (graph-isomorphism classes of (G_A,w)).")
    lines.append(f"  max unique singleton-C7 type: theta_w(TH)={m1['max_type']['theta_sdp_TH_value']:.12f}, spectral={m1['max_type']['theta_sdp_spectral_value']:.12f}")
    lines.append(f"  second largest: theta_w={m1['second_value_decimal']:.12f}  (1+sqrt5={m1['one_plus_sqrt5']:.12f}); weights={m1['second_largest']['weights']} s={m1['second_largest']['s']}")
    lines.append(f"  max |TH-spectral| across 72 types = {m1['max_formulation_diff']:.3e}")
    lines.append("  top 8 types:")
    for r in sorted(m1["types"], key=lambda r: -r["theta_sdp_TH_value"])[:8]:
        lines.append(f"    type {r['type_index']}: s={r['s']} w={r['weights']} edges={r['n_edges']} theta={r['theta_sdp_TH_value']:.12f} mult={r['multiplicity']}")
    lines.append("")
    lines.append("m=2 merge systems (theta_w; Z=W X W^T check):")
    for it in merge_results:
        zc = it["Z_construction"]
        lines.append(f"  {it['name']}: s={it['s']} w={it['weights'][:3]}... TH={it['theta_TH'].get('value_primal'):.12f} spec={it['theta_spectral'].get('value_primal'):.12f} diff={it['formulation_abs_diff']:.2e}")
        lines.append(f"      Z: trace-1={zc['trace_minus_1']:.2e} min_eig={zc['min_eig_Z']:.3e} max_edge={zc['max_abs_Z_on_ambient_conflict_edges']:.3e} sumZ={zc['sum_entries_Z']:.12f} excess_over_theta2_hi={zc['excess_over_theta2_hi']:.3e}")
    (OUT / "weighted_theta_compression.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t0, 3))


if __name__ == "__main__":
    main()
