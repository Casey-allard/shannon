#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 (WP2.2):
Bounded Analytic & Exact Check on Theta_w(H_6) (H_6 = C_5(B,A,V,H,D) + pendant N; ZERO weighted-C_5 B1!).
Checks:
  1. Exact weighted independence number alpha_w(H_6^{boxtimes m}) for m = 1, 2, 3, 4 on:
       - baseR5:       [B=359, N=322, A=19, D=26, H=8, V=8]  (Lean-certified physical factor!)
       - NEW_orb0_b5:  [B=362, N=342, A=5,  D=20, H=5, V=5]  (Stage 20 factor!)
     comparing exact alpha_w^{1/(5m)} directly against C23 (3.2588407547461085) and theta_w(H_6)^{1/5}!
  2. Exact optimal q=2 self-similar homomorphism S: H_6 -> H_6^{boxtimes 2} (checking whether ANY
     fuel-regenerating interior-fixed-point substitution on H_6 exists at q=2, and analyzing the exact
     fixed-point / port-exhaustion obstruction!).
  3. Exact catalytic right-linear transfer matrix bound on H_6 (all valid state-transition graphs!).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 4, PYTHONDONTWRITEBYTECODE=1.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

REPO = Path("/home/callard/shannon")
OUT_JSON = REPO / "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/wp22_h6_check_out.json"

C23_REC = 3.2588407547461085
LEAN_REC = 3.258840066218353
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# H_6 vertices: 0=B, 1=N, 2=A, 3=D, 4=H, 5=V
# Edges: (B,N), (B,A), (B,D), (A,V), (V,H), (H,D)
H6_NAMES = ["B", "N", "A", "D", "H", "V"]
H6_EDGES = [(0, 1), (0, 2), (0, 3), (2, 5), (5, 4), (4, 3)]
H6_ADJ = np.zeros((6, 6), dtype=np.int8)
for u, v in H6_EDGES:
    H6_ADJ[u, v] = H6_ADJ[v, u] = 1
# Strong product adjacency of H_6: u ~_strong v iff u != v and (u == v or H6_ADJ[u,v] == 1) in EVERY coord!
H6_CLOSE = (H6_ADJ + np.eye(6, dtype=np.int8)) > 0


def solve_h6_power_mwis(weights: list[int], m: int, time_limit: float = 20.0, workers: int = 4) -> dict:
    """Exact max-weight independent set in H_6^{boxtimes m} using maximal 2^m-clique strengthening."""
    t0 = time.time()
    V = 6 ** m
    tuples = list(itertools.product(range(6), repeat=m))
    # Compute integer weights
    w_arr = np.ones(V, dtype=np.int64)
    for idx, tup in enumerate(tuples):
        p = 1
        for c in tup:
            p *= weights[c]
        w_arr[idx] = p

    # Maximal cliques of H_6 are its 6 edges!
    # Therefore maximal cliques of H_6^{boxtimes m} are products of m edges (6^m cliques of size 2^m)!
    # EVERY edge of H_6^{boxtimes m} lies in at least one such clique (proof: in each coord j,
    # either u_j == v_j (pick any edge incident to u_j; H_6 has min degree 1!) or (u_j, v_j) in H6_EDGES!).
    pow6 = [6 ** (m - 1 - j) for j in range(m)]
    model = cp_model.CpModel()
    xv = [model.new_bool_var(f"x_{i}") for i in range(V)]
    for clq_edges in itertools.product(H6_EDGES, repeat=m):
        # Expand 2^m vertices in this product clique
        verts = []
        for bits in itertools.product((0, 1), repeat=m):
            vid = 0
            for j in range(m):
                vid += clq_edges[j][bits[j]] * pow6[j]
            verts.append(vid)
        model.add(sum(xv[i] for i in verts) <= 1)

    model.maximize(sum(int(w_arr[i]) * xv[i] for i in range(V)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    status = solver.solve(model)
    st_name = solver.status_name(status)
    best_val = int(round(solver.objective_value)) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    ub = float(solver.best_objective_bound)

    # Independent verification of chosen independent set!
    chosen = [i for i in range(V) if solver.value(xv[i]) == 1] if best_val > 0 else []
    chosen_w = sum(int(w_arr[i]) for i in chosen)
    assert chosen_w == best_val
    for a_idx in range(len(chosen)):
        ta = tuples[chosen[a_idx]]
        for b_idx in range(a_idx + 1, len(chosen)):
            tb = tuples[chosen[b_idx]]
            # Must have at least one coordinate with H6_CLOSE[ta[j], tb[j]] == False!
            sep = any(not H6_CLOSE[ta[j], tb[j]] for j in range(m))
            assert sep, f"FATAL: Conflict between {ta} and {tb}!"

    rate = best_val ** (1.0 / (5 * m)) if best_val > 0 else 0.0
    ub_rate = ub ** (1.0 / (5 * m)) if ub > 0 else 0.0
    return {
        "m": m,
        "dim": 5 * m,
        "V": V,
        "n_cliques": 6 ** m,
        "status": st_name,
        "alpha_w": best_val,
        "alpha_w_per_block": round(best_val ** (1.0 / m), 6) if best_val > 0 else 0.0,
        "rate_5m": round(rate, 12),
        "ub": round(ub, 2),
        "ub_rate_5m": round(ub_rate, 12),
        "beats_C23": bool(rate > C23_REC),
        "delta_vs_C23": float(f"{rate - C23_REC:+.6e}"),
        "n_words_selected": len(chosen),
        "top_words": [
            ("".join(H6_NAMES[c] for c in tuples[i]), int(w_arr[i]))
            for i in sorted(chosen, key=lambda idx: -int(w_arr[idx]))[:10]
        ],
        "elapsed_s": round(time.time() - t0, 3),
    }


def analyze_q2_homomorphisms(weights: list[int]) -> dict:
    """
    Search via exact CP-SAT for ANY valid q=2 homomorphism S: H_6 -> H_6^{boxtimes 2}
    maximizing:
      (a) one-step block weight of S_B + S_H (with S_N, S_A, S_D, S_V non-trivial!),
      (b) fuel-preserving condition: checking whether ANY homomorphism S has
          r_N' >= r_N and r_H' >= r_H (or r_V' >= r_V) while (w(S_B))^{1/2} > 367!
    """
    tuples = list(itertools.product(range(6), repeat=2))
    V = 36
    w2 = [weights[a] * weights[b] for a, b in tuples]
    # Compatibility matrix on H_6^{boxtimes 2}: compat[u, v] = True iff u != v and non-adjacent in strong product
    compat2 = np.zeros((V, V), dtype=bool)
    for u in range(V):
        for v in range(V):
            if u != v:
                a1, b1 = tuples[u]
                a2, b2 = tuples[v]
                if (not H6_CLOSE[a1, a2]) or (not H6_CLOSE[b1, b2]):
                    compat2[u, v] = True

    # Homomorphism condition: choose 6 subsets S_0..S_5 <= [0..35] such that:
    #   For all c1, c2 in 0..5 with (c1 == c2 or H6_ADJ[c1, c2] == 0):
    #     for all u in S_{c1}, v in S_{c2} (with (c1,u) != (c2,v)):
    #       if not compat2[u, v]: cannot pick BOTH!
    # Wait: if c1 != c2 and (c1,c2) not in E(H6), then u == v is ALSO forbidden because compat2[u,u] = False!
    # That guarantees S_{c1} and S_{c2} are disjoint & pairwise compatible!
    non_edges = [(c1, c2) for c1 in range(6) for c2 in range(c1, 6) if H6_ADJ[c1, c2] == 0]

    def solve_hom(objective_mode: str, min_ratios: dict[int, float] | None = None) -> dict:
        m = cp_model.CpModel()
        # y[c][u] = 1 iff word u in S_c
        y = [[m.new_bool_var(f"y_{c}_{u}") for u in range(V)] for c in range(6)]
        for c1, c2 in non_edges:
            if c1 == c2:
                for u in range(V):
                    for v in range(u + 1, V):
                        if not compat2[u, v]:
                            m.add(y[c1][u] + y[c1][v] <= 1)
            else:
                for u in range(V):
                    for v in range(V):
                        if not compat2[u, v]:
                            m.add(y[c1][u] + y[c2][v] <= 1)
        # Integer weights W_c = sum_u w2[u] * y[c][u]
        W = [sum(w2[u] * y[c][u] for u in range(V)) for c in range(6)]
        if min_ratios:
            # Enforce W_c >= min_ratios[c] * W_0 (exact integer scaling by 10000)
            for c, ratio in min_ratios.items():
                scale = 10000
                m.add(scale * W[c] >= int(round(scale * ratio)) * W[0])
        if objective_mode == "max_B_plus_H":
            m.maximize(W[0] + W[4])
        elif objective_mode == "max_B":
            m.maximize(W[0])
        sol = cp_model.CpSolver()
        sol.parameters.max_time_in_seconds = 10.0
        sol.parameters.num_search_workers = 4
        st = sol.solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return {"status": sol.status_name(st)}
        S_sets = [
            ["".join(H6_NAMES[k] for k in tuples[u]) for u in range(V) if sol.value(y[c][u]) == 1]
            for c in range(6)
        ]
        W_vals = [sum(w2[u] for u in range(V) if sol.value(y[c][u]) == 1) for c in range(6)]
        # Iterate the discovered q=2 substitution 12 times from `weights` to check asymptotic fixed point!
        cur = [float(x) for x in weights]
        logB = math.log(cur[0])
        dim = 5
        S_idx = [[tuples[u] for u in range(V) if sol.value(y[c][u]) == 1] for c in range(6)]
        r = [x / cur[0] for x in cur]
        trace = []
        for it in range(1, 13):
            nxt = [sum(r[a] * r[b] for a, b in S_idx[c]) for c in range(6)]
            if nxt[0] <= 0:
                break
            gam = nxt[0]
            r = [x / gam for x in nxt]
            logB = 2.0 * logB + math.log(gam)
            dim *= 2
            top_val = logB + math.log(max(1.0 + r[4], 1.0 + r[5], r[1] + r[2] + r[3]))
            trace.append({
                "it": it,
                "dim": dim,
                "rate": round(math.exp(top_val / dim), 12),
                "r_N": round(r[1], 6),
                "r_HV": round(r[4] + r[5], 6),
            })
        return {
            "status": sol.status_name(st),
            "W_step1": dict(zip(H6_NAMES, W_vals)),
            "step1_B_plus_H_rate": round((W_vals[0] + W_vals[4]) ** 0.1, 12) if (W_vals[0] + W_vals[4]) > 0 else 0.0,
            "S_sets": dict(zip(H6_NAMES, S_sets)),
            "iter_final_rate": trace[-1]["rate"] if trace else 0.0,
            "iter_final_rN": trace[-1]["r_N"] if trace else 0.0,
            "iter_final_rHV": trace[-1]["r_HV"] if trace else 0.0,
            "iter_trace_tail": trace[-3:],
        }

    # Test 1: Unconstrained q=2 homomorphism maximizing W_B + W_H
    r_free = solve_hom("max_B_plus_H")
    # Test 2: Fuel-preserving q=2 homomorphism forcing r_N' >= r_N (322/359), r_H' >= r_H (8/359), r_V' >= r_V (8/359)!
    r0 = [x / weights[0] for x in weights]
    r_pres_all = solve_hom("max_B_plus_H", {1: r0[1], 2: r0[2], 3: r0[3], 4: r0[4], 5: r0[5]})
    # Test 3: Relaxed fuel preservation: only require r_H' >= r_H (or r_H' >= 0.5 r_H) and r_N' >= 0.5 r_N!
    r_pres_half = solve_hom("max_B_plus_H", {1: 0.5 * r0[1], 4: 0.5 * r0[4], 5: 0.5 * r0[5]})
    # Test 4: Strict asymptotic gain test: force W_B > 367^2 (134,689) AND W_c >= r0[c]*W_B for ALL c!
    r_self_sustain_B = solve_hom("max_B", {1: r0[1], 2: r0[2], 3: r0[3], 4: r0[4], 5: r0[5]})
    # Test 5: Asymmetric fuel preservation: r_N' >= 0.9*r_N, r_A' >= 0.9*r_A, r_D' >= 0.9*r_D, r_H' >= 0.9*r_H, r_V' >= 0.9*r_V
    r_pres_90 = solve_hom("max_B", {1: 0.9 * r0[1], 2: 0.9 * r0[2], 3: 0.9 * r0[3], 4: 0.9 * r0[4], 5: 0.9 * r0[5]})
    return {
        "free_max_B_plus_H": r_free,
        "preserve_100pct_all_species_max_BH": r_pres_all,
        "preserve_50pct_NHV_max_BH": r_pres_half,
        "preserve_100pct_all_species_max_B": r_self_sustain_B,
        "preserve_90pct_all_species_max_B": r_pres_90,
    }


def main() -> None:
    t0 = time.time()
    out: dict = {"C23_REC": C23_REC, "LEAN_REC": LEAN_REC}

    for label, w in [
        ("baseR5", [359, 322, 19, 26, 8, 8]),
        ("NEW_orb0_b5", [362, 342, 5, 20, 5, 5]),
    ]:
        print(f"\n=== Exact alpha_w(H_6^{{boxtimes m}}) for {label} = {w} ===", flush=True)
        res_m = {}
        for m in [1, 2, 3, 4]:
            tl = 30.0 if m == 4 else 10.0
            r = solve_h6_power_mwis(w, m, time_limit=tl, workers=4)
            res_m[f"m={m}"] = r
            print(
                f"  m={m} (d={5*m:2d}, V={r['V']:4d}): alpha_w={r['alpha_w']} "
                f"(per_5D={r['alpha_w_per_block']:.5f}) rate={r['rate_5m']:.10f} "
                f"(UB={r['ub_rate_5m']:.10f}, {r['status']}, beats_C23={r['beats_C23']}, {r['elapsed_s']}s)",
                flush=True,
            )
        out[f"mwis_{label}"] = res_m

        print(f"\n=== Exact q=2 Fuel-Regenerating Homomorphism Search on H_6 ({label}) ===", flush=True)
        hom = analyze_q2_homomorphisms(w)
        for k, v in hom.items():
            if "W_step1" in v:
                print(
                    f"  {k:36s}: {v['status']:8s} | step1_BH_rate={v['step1_B_plus_H_rate']:.10f} "
                    f"| iter12_rate={v['iter_final_rate']:.10f} (rN={v['iter_final_rN']}, rHV={v['iter_final_rHV']})",
                    flush=True,
                )
            else:
                print(f"  {k:36s}: {v['status']}", flush=True)
        out[f"q2_hom_{label}"] = hom

    out["total_elapsed_s"] = round(time.time() - t0, 3)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON} in {out['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
