#!/usr/bin/env python3
"""Phase-1 engine self-tests and exact small-width block-system examples.

Outputs outputs/engine_examples.json and outputs/engine_examples.txt.
Mirrors the calibration controls B1-B7 and applies the engine to weighted
block systems at m=1,2,3.  All lower weights are exact integers; MILP status
is reported separately and every incumbent is re-verified exactly.
"""
import itertools
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import bs_engine as be

REPO = HERE.parents[9] if False else None  # paths resolved from known campaign layout
# From scripts/: parents[0]=c7-l-w4, [1]=members, [2]=pod_l_lower, [3]=phase1,
# [4]=runs, [5]=campaign, [6]=08_open_exploration, [7]=research, [8]=shannon
ROOT = HERE.parents[8]


def row_code_mask(masks, W, m):
    """Explicit bitmask of C_W(A) in (Z7)^{mN}; exact."""
    N = len(W[0]) if W else 0
    total_w = m * N
    out = 0
    for word in W:
        factors = [be.words_from_mask(masks[a], m) for a in word]
        for prod in itertools.product(*factors):
            x = tuple(c for part in prod for c in part)
            out |= 1 << be.encode_word(x)
    return out


def add_system(results, name, m, masks, Ns=(1, 2, 3), do_theta=True,
               time_limit=None, time_limits=None, rational_theta=False, exact_row_check=False):
    t0 = time.time()
    H = be.verify_block_system(masks, m)
    assert H["is_valid_block_system"], (name, H)
    item = {
        "name": name, "m": m, "s": H["s"], "sizes": H["sizes"],
        "total_points": H["total_points"],
        "n_edges_H_offdiag": len(H["edges_H_offdiag"]),
        "H_edges": [list(e) for e in H["edges_H_offdiag"]],
        "H_looped_adjacency": H["looped_adjacency"],
        "valid_block_system": True,
    }
    canon = be.canonicalize_block_system(masks, m)
    item["canonical_masks_decimal"] = [str(c) for c in canon]
    item["canonicalization_group_size"] = len(be.aut_group_maps(m))
    # canonical tuple as word lists for readability
    item["canonical_versions"] = [be.words_from_mask(c, m) for c in canon]
    for N in Ns:
        tl = time_limit
        if time_limits and N in time_limits:
            tl = time_limits[N]
        r = be.mwis_milp(H, N, time_limit=tl)
        rr = {k: r[k] for k in ["N", "n_vertices", "n_edges", "solver_status",
                                "solver_objective_max", "solver_mip_gap",
                                "solver_mip_dual_bound", "solver_mip_node_count",
                                "incumbent_exact_weight",
                                "incumbent_independent_exact", "seconds"]}
        rr["rate_lower_exact_root"] = f"({r['incumbent_exact_weight']})^(1/{m*N})"
        # display-only decimal
        rr["rate_lower_decimal"] = round(float(r["incumbent_exact_weight"]) ** (1.0 / (m * N)), 12)
        item.setdefault("N_lower_bounds", {})[str(N)] = rr
        if exact_row_check and m * N <= 4:
            W = [tuple(x) for x in r["incumbent_W"]]
            rm = row_code_mask(masks, W, m)
            item.setdefault("row_code_mask_checks", {})[str(N)] = {
                "weight_rule": be.row_code_weight(W, H["sizes"], N),
                "popcount_union": rm.bit_count(),
                "equal": be.row_code_weight(W, H["sizes"], N) == rm.bit_count(),
                "union_is_code": (rm & be.neigh_mask(rm, m * N)) == rm,
            }
    if do_theta:
        th = be.theta_sdp(H["s"], H["edges_H_offdiag"], H["sizes"])
        item["theta_sdp"] = th
        if rational_theta and H["s"] <= 12:
            item["theta_rational_dual"] = be.rational_dual_certificate(
                H["s"], H["edges_H_offdiag"], H["sizes"])
    item["elapsed_seconds"] = round(time.time() - t0, 6)
    results.append(item)
    print(f"[{name}] m={m} s={H['s']} sizes={H['sizes']} edges={len(H['edges_H_offdiag'])} "
          f"Nweights={[item['N_lower_bounds'][str(N)]['incumbent_exact_weight'] for N in Ns if str(N) in item['N_lower_bounds']]} "
          f"theta={item.get('theta_sdp', {}).get('value_primal')}", flush=True)
    return item


def main():
    t_start = time.time()
    results = []

    # ---------------- m=1 controls and weighted examples
    sing7 = [be.mask_from_words([(i,)]) for i in range(7)]
    item_c7 = add_system(results, "m1_C7_singletons", 1, sing7, Ns=(1, 2, 3), rational_theta=True, time_limits={3: 8})
    ext33_path = HERE.parents[8] / "external" / "c7_proof_bundle" / "certificates" / "witness_k3_33.json"
    ext_pre = json.loads(ext33_path.read_text())
    W33 = [tuple(w) for w in ext_pre["words"]]
    item_c7["known_N3_witness_exact_lower"] = be.exact_verify_W(be.verify_block_system(sing7, 1), W33)
    item_c7["known_N3_witness_exact_lower"]["source"] = str(ext33_path)
    item_c7["known_N3_witness_exact_lower"]["rate_lower_decimal"] = round(33.0 ** (1.0 / 3.0), 12)
    sep3 = [be.mask_from_words([(x,)]) for x in (0, 2, 4)]
    add_system(results, "m1_edgeless_separated_triple", 1, sep3, Ns=(1, 2, 3), rational_theta=True)
    # weighted m=1 system: A0={0,2}, A1={4}, A2={1}; H edge A0--A2
    wmasks = [be.mask_from_words([(0,), (2,)]), be.mask_from_words([(4,)]),
              be.mask_from_words([(1,)])]
    add_system(results, "m1_weighted_split_example", 1, wmasks, Ns=(1, 2, 3),
               rational_theta=True, exact_row_check=True)

    # C5 control: synthetic H_ver (looped C5) for MILP/theta; C5 code verification
    # was done in phase 0; here only the weighted graph H_A=looped C5 is used.
    Hc5 = {"s": 5, "sizes": [1] * 5, "looped_adjacency": [[False] * 5 for _ in range(5)],
           "edges_H_offdiag": [(i, (i + 1) % 5) for i in range(5)]}
    for i in range(5):
        Hc5["looped_adjacency"][i][i] = True
        for j in range(5):
            if j in ((i + 1) % 5, (i - 1) % 5):
                Hc5["looped_adjacency"][i][j] = True
    c5 = {"name": "m1_C5_control_looped_C5", "m": 1, "s": 5, "sizes": [1] * 5,
          "H_edges": [list(e) for e in Hc5["edges_H_offdiag"]], "valid_block_system": True}
    for N in (1, 2, 3):
        r = be.mwis_milp(Hc5, N)
        c5.setdefault("N_lower_bounds", {})[str(N)] = {
            k: r[k] for k in ["N", "n_vertices", "n_edges", "solver_status",
                              "solver_objective_max", "solver_mip_gap",
                              "incumbent_exact_weight", "incumbent_independent_exact"]}
    c5["theta_sdp"] = be.theta_sdp(5, Hc5["edges_H_offdiag"], [1] * 5)
    c5["theta_rational_dual"] = be.rational_dual_certificate(5, Hc5["edges_H_offdiag"], [1] * 5)
    results.append(c5)
    print("[m1_C5_control] Nweights", [c5["N_lower_bounds"][str(N)]["incumbent_exact_weight"] for N in (1, 2, 3)],
          "theta", c5["theta_sdp"]["value_primal"])

    # ---------------- m=2 examples
    # canonical maximum 10-code orbit reps (from the catalog script; verified here)
    C0 = [(0, 3), (0, 5), (1, 1), (2, 4), (2, 6), (3, 2), (4, 0), (4, 4), (5, 2), (6, 0)]
    C1 = [(0, 3), (0, 5), (1, 0), (2, 3), (2, 5), (3, 1), (4, 4), (4, 6), (5, 2), (6, 0)]
    C2 = [(0, 3), (0, 5), (1, 1), (2, 3), (2, 6), (3, 1), (4, 4), (4, 6), (5, 2), (6, 0)]
    for nm, C in [("C0", C0), ("C1", C1), ("C2", C2)]:
        mk = be.mask_from_words(C)
        Hc = be.verify_block_system([mk], 2)
        assert Hc["is_valid_block_system"] and Hc["sizes"] == [10]
    c0_masks = [be.mask_from_words([w]) for w in C0]
    add_system(results, "m2_10code_C0_singletons", 2, c0_masks, Ns=(1, 2, 3),
               rational_theta=True, exact_row_check=True, time_limits={3: 10})
    # C0 plus one external point x with a 3-neighbor set in C0
    Cset = set(C0)
    x_ext = None
    for x in be.all_words(2):
        if x in Cset:
            continue
        k = sum(1 for c in C0 if be.related(x, c))
        if k == 3:
            x_ext = x
            break
    assert x_ext is not None
    c0_plus_x = c0_masks + [be.mask_from_words([x_ext])]
    add_system(results, f"m2_10code_C0_plus_point_{x_ext}", 2, c0_plus_x,
               Ns=(1, 2, 3), rational_theta=True, time_limits={3: 10})
    # split C0 into two subcodes (separated) + the same external point
    # choose first subcode containing a neighbor of x, second the rest
    nb = [c for c in C0 if be.related(x_ext, c)]
    first = nb + [c for c in C0 if c not in nb][: max(0, 5 - len(nb))]
    second = [c for c in C0 if c not in first]
    assert first and second and set(first).isdisjoint(second)
    split_masks = [be.mask_from_words(first), be.mask_from_words(second),
                   be.mask_from_words([x_ext])]
    add_system(results, "m2_C0_split5_5_plus_point_weighted", 2, split_masks,
               Ns=(1, 2, 3), rational_theta=True, exact_row_check=True, time_limits={3: 10})

    # ---------------- m=3 examples from the explicit 33-code
    ext = json.loads((ROOT / "external" / "c7_proof_bundle" / "certificates" /
                      "witness_k3_33.json").read_text())
    C33 = [tuple(w) for w in ext["words"]]
    assert len(C33) == 33
    mk33 = be.mask_from_words(C33)
    assert be.verify_block_system([mk33], 3)["is_valid_block_system"]
    # split 33-code into three separated subcodes of sizes 11,11,11
    three = [C33[0:11], C33[11:22], C33[22:33]]
    masks3 = [be.mask_from_words(p) for p in three]
    add_system(results, "m3_33code_split_11_11_11", 3, masks3, Ns=(1, 2, 3),
               rational_theta=True, exact_row_check=True)
    # find an external point x related to some code words and split into two parts
    C33set = set(C33)
    x3 = None
    for x in be.all_words(3):
        if x not in C33set:
            k = sum(1 for c in C33 if be.related(x, c))
            if 1 <= k < 33:
                x3 = x
                break
    assert x3 is not None
    nbmask = set(c for c in C33 if be.related(x3, c))
    part1 = sorted(nbmask, key=lambda c: C33.index(c))
    # pad part1 to 16 with non-neighbors if short, or trim to keep both parts nonempty
    others = [c for c in C33 if c not in nbmask]
    part1 += others[: max(0, min(16 - len(part1), len(others) - 1))]
    part2 = [c for c in C33 if c not in set(part1)]
    assert part1 and part2
    masks32 = [be.mask_from_words(part1), be.mask_from_words(part2),
               be.mask_from_words([x3])]
    add_system(results, f"m3_33code_two_part_plus_point_{x3}", 3, masks32,
               Ns=(1, 2, 3), rational_theta=True, exact_row_check=True)
    # two disjoint maximum 33-codes: search translations of C33 for disjoint copy
    tr = None
    for t in itertools.product(range(7), repeat=3):
        if t == (0, 0, 0):
            continue
        T = [tuple((w[i] + t[i]) % 7 for i in range(3)) for w in C33]
        if set(T).isdisjoint(C33set):
            tr = (t, T)
            break
    if tr is not None:
        add_system(results, f"m3_two_disjoint_33codes_translate_{tr[0]}", 3,
                   [mk33, be.mask_from_words(tr[1])], Ns=(1, 2, 3),
                   rational_theta=True, exact_row_check=True)
    else:
        results.append({"name": "m3_two_disjoint_33codes", "note": "no disjoint translate found by translation search"})

    payload = {
        "generated_by": "scripts/01_engine_selftest_examples.py",
        "arithmetic": "exact integer/Fraction for all exact fields; MILP/CLARABEL values are numerical and labelled",
        "results": results,
        "elapsed_seconds": round(time.time() - t_start, 6),
    }
    (OUT / "engine_examples.json").write_text(json.dumps(payload, indent=2) + "\n")
    lines = ["PHASE-1 BLOCK-SYSTEM ENGINE EXAMPLES (exact lower weights; numerical SDP/MILP labelled)", "=" * 88]
    for it in results:
        lines.append(f"* {it['name']}  (m={it.get('m')}, s={it.get('s')}, sizes={it.get('sizes')}, H-edges={it.get('H_edges', it.get('n_edges_H_offdiag'))})")
        for N, r in it.get("N_lower_bounds", {}).items():
            lines.append(f"    N={N}: MILP status={r['solver_status']} obj={r['solver_objective_max']} gap={r['solver_mip_gap']} exact_weight={r['incumbent_exact_weight']} indep={r['incumbent_independent_exact']} rate={r.get('rate_lower_decimal')}")
        if "theta_sdp" in it:
            th = it["theta_sdp"]
            lines.append(f"    theta_w SDP: value={th.get('value_primal')} status={th.get('status')} min_eig_Z={th.get('primal_min_eig_Z')} dual_y0={th.get('dual_y0')} min_eig_S={th.get('dual_slack_min_eig_numeric')} residuals=({th.get('residual_Z00_minus_1')},{th.get('residual_max_Zii_minus_Z0i')},{th.get('residual_max_edge_Zij')})")
            if "theta_rational_dual" in it:
                rd = it["theta_rational_dual"]
                lines.append(f"    rational dual upper bound: {rd.get('rational_upper_bound')} exact_PSD={rd.get('exact_PSD_verified_by_fraction_LDL')} (float {rd.get('rational_upper_bound_float')})")
        if "row_code_mask_checks" in it:
            lines.append(f"    row-code mask checks: {it['row_code_mask_checks']}")
    (OUT / "engine_examples.txt").write_text("\n".join(lines) + "\n")
    print("elapsed", round(time.time() - t_start, 3))
    print("wrote", OUT / "engine_examples.json")


if __name__ == "__main__":
    main()
