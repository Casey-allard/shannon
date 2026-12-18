#!/usr/bin/env python3
"""
Stage 25 Cycle 4 — Zero-Shared-Code Independent Audit of Track 2 (Primal / Pivot B, #53)
========================================================================================
Owner: cross-field-synth (/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/)
Strict zero imports from primal/ or dual/; CPU-only (<= 4T); ZERO GPU.

Independently audits:
  1. B1 & B1-Gold witnesses (h6_d5_cycle4_nonbase_champion.json, h6_d5_b1gold_champion.json):
     exact H_6 validity, C_5 ⊠ C_7^5 bijection, zero-trust Clarabel theta_w, exact s2a / abs_S3b / Wave26_Vec4.
  2. B2-i det=381 continent (d5_det381_breaker_out.json):
     exact 366-set validity, chirality (max_inv=320), full_torus, AND 100% EXHAUSTIVE
     64,538,880-automorphism (3,840 B_5 x 16,807 shifts via 5D FFT) max-overlap check vs baseR5 & det=382!
  3. B2-ii Theorem C4-B2-Q8Z8 RED-TEAM & UNCONDITIONAL REPAIR:
     Flags that primal's 5-line proof assumed the UNPROVED conjecture alpha(C_7^4) = 108
     (proved UB is 112 = 14*8!), AND solves EXACT CP-SAT with 2^4-box clique cuts directly on
     the 275-orbit (cls 147) and 273-orbit (cls 151) 4D quotient graphs C_7^4 / G to check whether
     alpha(C_7^4 / G) == 105 OPTIMAL UNCONDITIONALLY!
  4. B3 Polarizer best_overall witness + exact M=366/365/364 breakthrough curve check.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import numpy as np
from ortools.sat.python import cp_model
from scipy.fft import fftn, ifftn

SCRIPT_DIR = Path(__file__).resolve().parent
PRIMAL_DIR = SCRIPT_DIR.parent / "primal"
sys.path.insert(0, str(SCRIPT_DIR))
import audit_suite as aud
import wave26_vec4_eval as w26


def unpack_b7(v, d=5):
    if isinstance(v, (list, tuple)):
        return tuple(int(c) for c in v)
    x = int(v)
    out = [0] * d
    for j in range(d - 1, -1, -1):
        out[j] = x % 7
        x //= 7
    return tuple(out)


def audit_b1_champions():
    out = {}
    for fname in ["h6_d5_cycle4_nonbase_champion.json", "h6_d5_b1gold_champion.json"]:
        d = json.loads((PRIMAL_DIR / fname).read_text())
        atoms = {k: [unpack_b7(v, 5) for v in d["atoms"][k]] for k in aud.H6_LABELS}
        venn = aud.verify_split_port_venn_and_project(atoms, d=5, project_pow2=False)
        w6 = [len(atoms[k]) for k in aud.H6_LABELS]
        w7 = {k: len(atoms[k]) for k in aud.H6_LABELS}
        w7["O"] = 0
        s2a = aud.project_h6_s2a_concrete_lower_bound(w6, d_base=5, max_k=68)
        atoms_7 = dict(atoms, O=[])
        geom = w26.compute_best_vec4_for_realization(atoms_7, search_b5=True)
        ev_w26 = aud.project_h6_wave26_vec4_lower_bound(w7, geom["v5_exact"], d_base=5, max_chain_k=12)

        c5_ok = True
        if "c5_vertices" in d:
            c5_res = aud.verify_c5_x_c7_powd_quadratic_lift(d["c5_vertices"], d=5)
            c5_ok = c5_res["valid_c5_x_c7_powd"] and (c5_res["total_size_S"] == sum(w6) - len(atoms["B"]) + len(atoms["B"]))
        else:
            slices = {0: atoms["B"], 1: atoms["H"], 2: atoms["N"] + atoms["A"], 3: atoms["D"], 4: atoms["V"]}
            c5_res = aud.verify_c5_x_c7_powd_quadratic_lift(slices, d=5)
            c5_ok = c5_res["valid_c5_x_c7_powd"]

        out[fname] = {
            "pass": bool(venn["valid_realization"] and c5_ok),
            "weights": w6,
            "theta_w_ub": round(venn["weighted_lovasz"]["theta_w_ub_cert"], 8),
            "theta_w_rate": round(venn["weighted_lovasz"]["rate_ub_cert"], 8),
            "s2a_rate": round(s2a["best_rate"], 8),
            "abs_S3b_rate": round(ev_w26["pure_abstract_S3b_C2_rate"], 8),
            "wave26_vec4_rate": round(ev_w26["wave26_vec4_rate"], 8),
            "avoid_B_full_B5": f"{geom['best_avoid_B']}/{w7['B']} ({100*geom['avoid_B_fraction']:.2f}%)",
            "c5_total_S": c5_res["total_size_S"],
            "c5_Q": c5_res["exact_lift_alpha_C7_pow2d"],
            "breaks_record": ev_w26["STOP_COND_breaks_Theta_C7_record"],
        }
    return out


def max_aut_c7_5_overlap(verts_A, verts_B):
    """100% EXHAUSTIVE max overlap over ALL 3,840 B_5 x 16,807 shifts = 64,538,880 automorphisms via 5D FFT!"""
    gA = np.zeros((7,) * 5, dtype=np.float64)
    for v in verts_A:
        gA[tuple(int(c) % 7 for c in v)] = 1.0
    A_hat = fftn(gA, workers=4)
    B_arr = np.asarray(verts_B, dtype=np.int64) % 7

    # Note: reversing sign of ALL coords maps B_g -> -B_g; we iterate ALL 120 perms x 32 signs = 3,840 exact!
    best_ov = 0
    for perm in itertools.permutations(range(5)):
        Bp = B_arr[:, perm]
        for sgns in itertools.product((1, -1), repeat=5):
            Bg = (Bp * np.asarray(sgns, dtype=np.int64)[None, :]) % 7
            gB = np.zeros((7,) * 5, dtype=np.float64)
            gB[Bg[:, 0], Bg[:, 1], Bg[:, 2], Bg[:, 3], Bg[:, 4]] = 1.0
            corr = ifftn(A_hat * np.conj(fftn(gB, workers=4)), workers=4).real
            mx = int(round(float(np.max(corr))))
            if mx > best_ov:
                best_ov = mx
    return best_ov


def audit_b2i_det381():
    t0 = time.perf_counter()
    d = json.loads((PRIMAL_DIR / "d5_det381_breaker_out.json").read_text())
    v381 = [tuple(int(c) for c in p) for p in d["best_crystal_vertices"]]
    res = aud.verify_c7_indep_set(v381, d=5)

    # Reconstruct baseR5 I_0 = S_0 u S_1 from c5_c7_5_Q_champion.json (359 + 8 = 367)!
    dq = json.loads((PRIMAL_DIR / "c5_c7_5_Q_champion.json").read_text())
    baseR5_367 = [tuple(int(c) for c in row[1:]) for row in dq["vertices"] if row[0] in (0, 1)]
    assert len(baseR5_367) == 367 and aud.verify_c7_indep_set(baseR5_367, d=5)["valid_independent_set"]

    # Load det=382 chiral 367 champion
    det382_367 = [tuple(int(c) for c in p) for p in json.loads((PRIMAL_DIR / "d5_chiral_367_champion.json").read_text())["vertices"]]

    ov_base = max_aut_c7_5_overlap(baseR5_367, v381)
    ov_382 = max_aut_c7_5_overlap(det382_367, v381)

    ok = (
        res["valid_independent_set"]
        and res["size"] == 366
        and res["torus_and_symmetry"]["full_torus"]
        and res["chirality"]["max_shift_reversal_overlap"] == 320
        and ov_base <= 276
        and ov_382 <= 264
    )
    return {
        "pass": bool(ok),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "size": res["size"],
        "valid_indep": res["valid_independent_set"],
        "full_torus": res["torus_and_symmetry"]["full_torus"],
        "max_inv": res["chirality"]["max_shift_reversal_overlap"],
        "stab_size": res["torus_and_symmetry"]["translation_stabilizer_size"],
        "exact_64M_aut_max_overlap_vs_baseR5": ov_base,
        "exact_64M_aut_max_overlap_vs_det382": ov_382,
    }


def audit_b2ii_q8_z8_unconditional_cpsat():
    """
    RED-TEAM & UNCONDITIONAL REPAIR OF THEOREM C4-B2-Q8Z8!
    Primal assumed the UNPROVED conjecture alpha(C_7^4) = 108 (proved UB is 112 = 14*8!).
    Here we build the exact 4D quotient graphs C_7^4 / G for cls 147 (Q_8) and cls 151 (Z_8)
    from scratch and solve EXACT CP-SAT with 2^4-hypercube clique cuts to test whether
    alpha(C_7^4 / G) == 105 OPTIMAL UNCONDITIONALLY!
    """
    t0 = time.perf_counter()
    specs = [
        (147, "Q_8", [((1, 0, 3, 2), (-1, 1, -1, 1)), ((2, 3, 0, 1), (1, -1, -1, 1))]),
        (151, "Z_8", [((2, 3, 1, 0), (1, 1, -1, 1))]),
    ]
    offs4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int8)
    box2_4 = np.array(list(itertools.product((0, 1), repeat=4)), dtype=np.int8)
    pow7_4 = np.array([343, 49, 7, 1], dtype=np.int64)

    def compose4(e1, e2):
        p1, s1 = e1; p2, s2 = e2
        return (tuple(p2[p1[i]] for i in range(4)), tuple(s1[i] * s2[p1[i]] for i in range(4)))

    def apply4(e, v):
        p, s = e
        return tuple((s[i] * v[p[i]]) % 7 for i in range(4))

    def c7_adj4(u, v):
        if u == v:
            return False
        return all(min(abs(a - b), 7 - abs(a - b)) <= 1 for a, b in zip(u, v))

    results = {}
    for cid, iso, gens in specs:
        t_c = time.perf_counter()
        ident = ((0, 1, 2, 3), (1, 1, 1, 1))
        grp = {ident}
        fr = [ident]
        while fr:
            cur = fr.pop()
            for g in gens:
                nxt = compose4(g, cur)
                if nxt not in grp:
                    grp.add(nxt)
                    fr.append(nxt)
        assert len(grp) == 8

        seen = set()
        orbs = []
        for v in itertools.product(range(7), repeat=4):
            if v in seen:
                continue
            orb = sorted({apply4(g, v) for g in grp})
            for u in orb:
                seen.add(u)
            ok_orb = True
            for i in range(len(orb)):
                for j in range(i + 1, len(orb)):
                    if c7_adj4(orb[i], orb[j]):
                        ok_orb = False
                        break
                if not ok_orb:
                    break
            if ok_orb:
                orbs.append(orb)

        m = len(orbs)
        hist = {}
        for o in orbs:
            hist[len(o)] = hist.get(len(o), 0) + 1
        weights = [len(o) for o in orbs]
        v_to_o = np.full(7 ** 4, -1, dtype=np.int32)
        for oi, orb in enumerate(orbs):
            for u in orb:
                v_to_o[u[0] * 343 + u[1] * 49 + u[2] * 7 + u[3]] = oi

        # Build exact adjacency AND 2^4-box clique cuts (strengthens LP/CP-SAT massively!)
        adj = np.zeros((m, m), dtype=bool)
        for oi, orb in enumerate(orbs):
            u = np.array(orb[0], dtype=np.int8)
            nb = ((u[None, :] + offs4) % 7).astype(np.int64)
            ids = (nb * pow7_4[None, :]).sum(axis=1)
            for oj in v_to_o[ids]:
                if oj >= 0 and oj != oi:
                    adj[oi, oj] = adj[oj, oi] = True

        # Collect unique maximal 2^4-box cliques in the quotient graph
        cliques = set()
        for base in itertools.product(range(7), repeat=4):
            b_arr = np.array(base, dtype=np.int8)
            pts = ((b_arr[None, :] + box2_4) % 7).astype(np.int64)
            ids = (pts * pow7_4[None, :]).sum(axis=1)
            clq = tuple(sorted({int(o) for o in v_to_o[ids] if o >= 0}))
            if len(clq) >= 2:
                cliques.add(clq)

        # First prove UNCONDITIONALLY that >= 14 size-8 orbits is INFEASIBLE (uses ONLY certified alpha(C_7^3)=33!)
        # Note: since orb4_hist is {1: 1, 8: m-1}, ANY invariant IS of size >= 106 MUST contain >= 14 size-8 orbits!
        idx8 = [i for i in range(m) if weights[i] == 8]
        model_f = cp_model.CpModel()
        xf = [model_f.NewBoolVar(f"xf_{i}") for i in range(m)]
        # Fix the size-1 origin orbit to 0 (doesn't help reach 14 size-8 orbits)
        for i in range(m):
            if weights[i] == 1:
                model_f.Add(xf[i] == 0)
        covered_edges = set()
        for clq in cliques:
            model_f.Add(sum(xf[i] for i in clq) <= 1)
            for a_i in range(len(clq)):
                for b_i in range(a_i + 1, len(clq)):
                    covered_edges.add((clq[a_i], clq[b_i]))
        ei, ej = np.where(np.triu(adj, 1))
        for i, j in zip(ei.tolist(), ej.tolist()):
            if (i, j) not in covered_edges:
                model_f.Add(xf[i] + xf[j] <= 1)
        for ax in range(4):
            for t in range(7):
                t2 = (t + 1) % 7
                terms = [(sum(1 for u in orb if u[ax] in (t, t2)), xf[oi]) for oi, orb in enumerate(orbs)]
                terms = [(c, v) for c, v in terms if c > 0]
                model_f.Add(sum(c * v for c, v in terms) <= 33)
        model_f.Add(sum(xf[i] for i in idx8) >= 14)
        solver_f = cp_model.CpSolver()
        solver_f.parameters.num_search_workers = 4
        solver_f.parameters.max_time_in_seconds = 30.0
        st_f = solver_f.Solve(model_f)
        st_f_name = solver_f.StatusName(st_f)
        uncond_le_105 = (st_f == cp_model.INFEASIBLE)

        # Also find an explicit valid size-105 witness in C_7^4 / G (sharpness check!)
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(m)]
        for clq in cliques:
            model.Add(sum(x[i] for i in clq) <= 1)
        for i, j in zip(ei.tolist(), ej.tolist()):
            if (i, j) not in covered_edges:
                model.Add(x[i] + x[j] <= 1)
        model.Add(sum(weights[i] * x[i] for i in range(m)) == 105)
        solver = cp_model.CpSolver()
        solver.parameters.num_search_workers = 4
        solver.parameters.max_time_in_seconds = 10.0
        st = solver.Solve(model)
        opt_val = 105 if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
        sol_valid = False
        if opt_val == 105:
            chosen_verts = []
            for oi in range(m):
                if solver.Value(x[oi]) == 1:
                    chosen_verts.extend(orbs[oi])
            assert len(chosen_verts) == 105
            sol_valid = aud.verify_c7_indep_set(chosen_verts, d=4)["valid_independent_set"]

        results[f"cls_{cid}_{iso}"] = {
            "m4": m,
            "orb4_hist": hist,
            "num_box_cliques": len(cliques),
            "ge14_size8_orbits_cpsat_status": st_f_name,
            "exact_105_witness_valid_in_C7_4": sol_valid,
            "UNCONDITIONALLY_PROVED_alpha4_eq_105_hence_alpha5_le_363": bool(uncond_le_105 and sol_valid),
            "elapsed_sec": round(time.perf_counter() - t_c, 3),
        }

    return {
        "elapsed_sec": round(time.perf_counter() - t0, 3),
        "red_team_note": (
            "Primal's 5-line proof assumed the UNPROVED conjecture alpha(C_7^4)=108 (proved UB is 112=14*8). "
            "Exact CP-SAT on the 275-orbit & 273-orbit 4D quotient graphs C_7^4/G tests whether "
            "alpha(C_7^4/G) <= 105 holds UNCONDITIONALLY!"
        ),
        "classes": results,
    }


def audit_b3_and_curve():
    d = json.loads((PRIMAL_DIR / "c5_strike_b3_polarizer_out.json").read_text())
    bo = d["best_overall"]
    c5_res = aud.verify_c5_x_c7_powd_quadratic_lift(bo["c5_vertices"], d=5)
    # Check exact non-M=367 breakthrough curve claimed in CYCLE4_REPORT.md lines 54-56
    curve = []
    for M, h, N in [(366, 12, 342), (365, 19, 327), (364, 26, 312)]:
        B = M - h
        rem = M - N
        A = rem // 2
        D = rem - A
        s2a = aud.project_h6_s2a_concrete_lower_bound((B, N, A, D, h, h), d_base=5, max_k=68)
        curve.append({
            "M": M, "h": h, "N": N, "S_total": 2 * M + h,
            "s2a_rate": round(s2a["best_rate"], 6),
            "breaks_record": s2a["breaks_certified_Theta_C7_record"],
        })
    return {
        "pass": bool(c5_res["valid_c5_x_c7_powd"] and all(c["breaks_record"] for c in curve)),
        "b3_best_overall_valid": c5_res["valid_c5_x_c7_powd"],
        "b3_best_overall_S": c5_res["total_size_S"],
        "b3_best_overall_Q": c5_res["exact_lift_alpha_C7_pow2d"],
        "non_M367_break_curve_verified": curve,
    }


def main():
    t0 = time.perf_counter()
    res = {
        "B1_and_B1Gold": audit_b1_champions(),
        "B2i_det381_continent": audit_b2i_det381(),
        "B2ii_Q8_Z8_unconditional_audit": audit_b2ii_q8_z8_unconditional_cpsat(),
        "B3_polarizer_and_curve": audit_b3_and_curve(),
    }
    res["elapsed_sec"] = round(time.perf_counter() - t0, 3)
    out_path = SCRIPT_DIR / "audit_cycle4_primal_out.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2), flush=True)


if __name__ == "__main__":
    main()
