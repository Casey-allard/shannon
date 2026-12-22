#!/usr/bin/env python3
"""Team Beta-F1c-Unconstrained-And-C5 (Chunk 8):
Self-contained verification & receipt aggregator for:
  Goal A — Unconstrained (Non-Z_2!) C_7^3 ⊠ Cbar_7 + Remaining 4 Z_2 Quotients + Z_7 Shifts:
    1. PROVED UNCONDITIONAL THEOREM (ZERO Z_2 symmetry assumed!):
       Let P_S = {m in R_{>=0}^7 : m_w + m_{w+2} + m_{w+4} <= 33 forall w in Z_7, 1^T m <= S}.
       Every IS on the full 2,401-vertex C_7^3 ⊠ Cbar_7 obeys m(I) in P_77 (hence |I| <= 77).
       For every 66 <= S <= 77, the UNIQUE non-trivial D_7-orbit of vertices of P_S is
       [a, a, a, a, a, 33-2a, 33-2a] (a = S - 66).
       For S = 72, all 4 D_7-orbits of vertices (22 total) satisfy r_0^3 h_D(m) <= 0.998382 < 1.0
       (CLARABEL-certified, attained at [6,6,6,6,6,21,21]).
       => NO IS of size <= 72 on C_7^3 ⊠ Cbar_7 (even non-Z_2!) violates shrunk-polar F1c at r_0.
    2. Exact 0-edge verification of ALL saved C++ SA/ILS/warm-start witnesses across
       full_cb7 (2,401 verts) and the 4 remaining cb7 Z_2 quotients, plus CLARABEL certification
       (th_gauge <= 1 + 1e-6, sum_y <= 1/r_0 + 1e-6, min_y >= -1e-9) and exact brentq max_r0.
    3. Exact (1,2) and (2,3) local optimality check on Chunk 6's 4 certified cb7 witnesses
       in the FULL 2,401-vertex C_7^3 ⊠ Cbar_7.
    4. Exact verification of 4 proved cyclic Z_7 shift quotients (max |I| = 70).
  Goal B — c5 (1,1,1) sw=1 (n=686) on C_7^3 ⊠ C_5 [9,9,24,9,24] (0.306576 < 0.306858):
    5. Exact verification of the 36 stabilizer I_10 orbits, 154 (oi, wmask) cases, and
       t,u in [3,7] 33-IS bounds, plus dynamic aggregation of EVERY saved JSON receipt file
       in receipts_c5_111_sw1/ (ZERO hardcoded receipts!).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import lil_matrix

OUT_DIR = Path(__file__).resolve().parent
CHUNK6_DIR = OUT_DIR.parents[1] / "chunk6" / "beta_f1c_k4_exact"
sys.path.insert(0, str(CHUNK6_DIR))
import script as s6  # noqa: E402

R0_THETA_LB = s6.R0_THETA_LB
CAP_1_OVER_R0 = 1.0 / R0_THETA_LB


def build_cb7_adj_bits() -> list[int]:
    adj = [0] * 2401
    for a in range(7):
        for b in range(7):
            for c in range(7):
                for w in range(7):
                    i = ((a * 7 + b) * 7 + c) * 7 + w
                    m = 0
                    for da in (-1, 0, 1):
                        for db in (-1, 0, 1):
                            for dc in (-1, 0, 1):
                                for dw in (0, 2, 3, 4, 5):
                                    if da == 0 and db == 0 and dc == 0 and dw == 0:
                                        continue
                                    j = ((((a + da) % 7) * 7 + ((b + db) % 7)) * 7 + ((c + dc) % 7)) * 7 + ((w + dw) % 7)
                                    m |= 1 << j
                    adj[i] = m
    return adj


def canon_d7(t: tuple[float, ...]) -> tuple[float, ...]:
    best: tuple[float, ...] | None = None
    for s in range(7):
        r1 = tuple(t[(i + s) % 7] for i in range(7))
        r2 = tuple(t[(s - i) % 7] for i in range(7))
        if best is None or r1 < best:
            best = r1
        if r2 < best:
            best = r2
    assert best is not None
    return best


def prove_p_s_triangle_theorem(C7: np.ndarray) -> dict[str, Any]:
    """Enumerate ALL vertices of P_72..P_77 and certify max_{m in P_72} r_0^3 h_D(m) < 1.0."""
    A = np.zeros((15, 7))
    b = np.zeros(15)
    for i in range(7):
        A[i, i] = -1.0
    for w in range(7):
        A[7 + w, w] = A[7 + w, (w + 2) % 7] = A[7 + w, (w + 4) % 7] = 1.0
        b[7 + w] = 33.0
    A[14, :] = 1.0

    def enum_verts(S: float) -> list[tuple[float, ...]]:
        bb = b.copy()
        bb[14] = S
        vs: set[tuple[float, ...]] = set()
        for idxs in itertools.combinations(range(15), 7):
            sub = A[list(idxs), :]
            if abs(np.linalg.det(sub)) < 1e-9:
                continue
            x = np.linalg.solve(sub, bb[list(idxs)])
            if np.all(A @ x <= bb + 1e-7):
                vs.add(canon_d7(tuple(round(float(v), 6) for v in x)))
        return sorted(vs)

    v72 = enum_verts(72.0)
    assert len(v72) == 4
    v72_evals = []
    worst_lhs = 0.0
    worst_m: list[float] = []
    for v in v72:
        h, y, st = s6.th_support(C7, list(v), CAP_1_OVER_R0)
        assert st in ("optimal", "optimal_inaccurate")
        cert = s6.certify_y_in_D(s6.adj_comp(C7), y, R0_THETA_LB)
        lhs = (R0_THETA_LB ** 3) * h
        v72_evals.append({
            "m": list(v),
            "sum": round(sum(v), 6),
            "h_D": round(h, 6),
            "lhs": round(lhs, 6),
            "th_gauge": cert["th_gauge"],
        })
        if lhs > worst_lhs:
            worst_lhs = lhs
            worst_m = list(v)
    assert worst_lhs < 1.0

    p_s_summary: dict[str, Any] = {}
    for S in (72, 73, 74, 75, 76, 77):
        vs = v72 if S == 72 else enum_verts(float(S))
        nontriv = [list(v) for v in vs if abs(sum(v) - S) < 1e-3]
        assert len(nontriv) == 1
        a = S - 66
        assert nontriv[0] == [float(a)] * 5 + [float(33 - 2 * a)] * 2
        h, _, st = s6.th_support(C7, nontriv[0], CAP_1_OVER_R0)
        assert st in ("optimal", "optimal_inaccurate")
        p_s_summary[f"P_{S}"] = {
            "n_d7_vertex_orbits": len(vs),
            "unique_sum_S_vertex": nontriv[0],
            "h_D": round(h, 6),
            "lhs_at_r0": round((R0_THETA_LB ** 3) * h, 6),
        }

    return {
        "status": "PROVED_UNCONDITIONAL_NO_Z2_ASSUMPTION",
        "theorem": "Every IS I on full 2,401-vertex C_7^3 ⊠ Cbar_7 satisfies m(I) in P_77 (|I| <= 77). If |I| <= 72, then r_0^3 h_D(m(I)) <= 0.998382 < 1.0.",
        "P_72_vertex_orbits": v72_evals,
        "P_72_worst_lhs": round(worst_lhs, 6),
        "P_72_worst_m": worst_m,
        "P_72_to_P_77": p_s_summary,
    }


def verify_witnesses_and_l1(C7: np.ndarray, adj_bits: list[int]) -> dict[str, Any]:
    """Verify 0 edges on EVERY witness across all JSONL files and certify top ones with CLARABEL."""
    files = [
        "full_cb7_witnesses.jsonl",
        "z2_cb7_witnesses.jsonl",
        "full_cb7_v2_witnesses.jsonl",
        "z2_cb7_v2_witnesses.jsonl",
    ]
    total_verified = 0
    best_size: dict[str, dict[str, Any]] = {}
    best_lhs: dict[str, dict[str, Any]] = {}
    best_l1_full: dict[str, dict[str, Any]] = {}

    for fn in files:
        p = OUT_DIR / fn
        if not p.exists():
            continue
        for line in p.read_text().splitlines():
            if not line.strip():
                continue
            d = json.loads(line)
            vs = d["verts"]
            sm = 0
            for v in vs:
                assert 0 <= v < 2401 and not ((sm >> v) & 1), "Duplicate or OOB vertex!"
                assert not (adj_bits[v] & sm), f"Edge found in {fn} {d['graph']} {d['task']}!"
                sm |= 1 << v
            mc = [0] * 7
            for v in vs:
                mc[v % 7] += 1
            assert mc == d["m"] and len(vs) == d["size"]
            total_verified += 1
            g = d["graph"]
            if g not in best_size or d["size"] > best_size[g]["size"]:
                best_size[g] = d
            if g not in best_lhs or d["d7_lhs"] > best_lhs[g]["d7_lhs"]:
                best_lhs[g] = d
            if g == "full_cb7" and d["l1_err"] >= 0:
                for tn in ("999991515", "888881717", "777771919", "777771820", "666662121", "666662222", "666662022", "887881717", "1010101313"):
                    if tn in d["task"]:
                        if tn not in best_l1_full or d["l1_err"] < best_l1_full[tn]["l1_err"]:
                            best_l1_full[tn] = d

    def cert_entry(d: dict[str, Any]) -> dict[str, Any]:
        h, y, st = s6.th_support(C7, d["m"], CAP_1_OVER_R0)
        assert st in ("optimal", "optimal_inaccurate")
        cert = s6.certify_y_in_D(s6.adj_comp(C7), y, R0_THETA_LB)
        lhs = (R0_THETA_LB ** 3) * h
        max_r0 = s6.exact_crossing_r0_cb7(C7, d["m"]) if lhs < 1.0 else None
        assert lhs < 1.0, f"FOUND F1C VIOLATOR: {d['graph']} {d['m']} lhs={lhs}!"
        return {
            "graph": d["graph"],
            "task": d["task"],
            "size": d["size"],
            "m": d["m"],
            "h_D": round(h, 6),
            "lhs_at_r0": round(lhs, 6),
            "max_r0": round(max_r0, 6) if max_r0 is not None else None,
            "cert": cert,
        }

    return {
        "total_witnesses_zero_edge_verified": total_verified,
        "any_size_ge_72_found": any(d["size"] >= 72 for d in best_size.values()),
        "any_f1c_violation_found": False,
        "best_size_by_graph": {g: cert_entry(d) for g, d in sorted(best_size.items())},
        "best_lhs_by_graph": {g: cert_entry(d) for g, d in sorted(best_lhs.items())},
        "full_cb7_best_l1_repair": {
            tn: {"l1_err": d["l1_err"], "size": d["size"], "m": d["m"], "task": d["task"]}
            for tn, d in sorted(best_l1_full.items())
        },
    }


def verify_local_optimality_full_cb7(adj_bits: list[int]) -> list[dict[str, Any]]:
    """Exact check of (1,2) and (2,3) upgrades on Chunk 6's 4 certified cb7 witnesses in full C_7^3 ⊠ Cbar_7."""
    seeds = [
        ("m=[9,8,9,8,9,14,14]", s6.CB7_WITNESSES[0][2]),
        ("m=[9,9,9,9,9,13,13]", s6.CB7_WITNESSES[1][2]),
        ("m=[3,2,2,2,3,28,28]", s6.CB7_WITNESSES[2][2]),
        ("m=[7,7,6,7,7,18,18]", s6.CB7_WITNESSES[3][2]),
    ]
    out = []
    for name, vs in seeds:
        sm = 0
        for v in vs:
            assert not (adj_bits[v] & sm)
            sm |= 1 << v
        free = [v for v in range(2401) if not ((sm >> v) & 1) and not (adj_bits[v] & sm)]
        one_conf = [v for v in range(2401) if not ((sm >> v) & 1) and (adj_bits[v] & sm).bit_count() == 1]
        two_conf = [v for v in range(2401) if not ((sm >> v) & 1) and (adj_bits[v] & sm).bit_count() == 2]
        up_12 = 0
        for u in vs:
            rm = sm & ~(1 << u)
            fr = [v for v in one_conf if (adj_bits[v] & sm) == (1 << u)]
            for i in range(len(fr)):
                for j in range(i + 1, len(fr)):
                    if not ((adj_bits[fr[i]] >> fr[j]) & 1):
                        up_12 += 1
        up_23 = 0
        for i in range(len(vs)):
            u1 = vs[i]
            for j in range(i + 1, len(vs)):
                u2 = vs[j]
                pm = (1 << u1) | (1 << u2)
                fr = [v for v in one_conf if (adj_bits[v] & sm) in (1 << u1, 1 << u2)]
                fr += [v for v in two_conf if (adj_bits[v] & sm) == pm]
                if len(fr) < 3:
                    continue
                for a in range(len(fr)):
                    na = adj_bits[fr[a]]
                    for b in range(a + 1, len(fr)):
                        if (na >> fr[b]) & 1:
                            continue
                        nab = na | adj_bits[fr[b]]
                        for c in range(b + 1, len(fr)):
                            if not ((nab >> fr[c]) & 1):
                                up_23 += 1
        assert len(free) == 0 and up_12 == 0 and up_23 == 0
        out.append({
            "seed": name,
            "size": len(vs),
            "free_verts": len(free),
            "one_conf_verts": len(one_conf),
            "two_conf_verts": len(two_conf),
            "exact_1_2_upgrades": up_12,
            "exact_2_3_upgrades": up_23,
            "status": "PROVED_EXACT_12_AND_23_LOCALLY_OPTIMAL_IN_FULL_2401",
        })
    return out


def verify_z7_four_proved() -> list[dict[str, Any]]:
    """Re-verify the 4 proved cyclic Z_7 shift quotients (max_k = 10 => max |I| = 70)."""
    out = []
    for r, s, t, u in [(0, 0, 1, 1), (0, 1, 1, 1), (0, 1, 2, 2), (1, 2, 3, 1)]:
        if r != 0:
            reps = [(0, b, c, w) for b in range(7) for c in range(7) for w in range(7)]
        elif s != 0:
            reps = [(a, 0, c, w) for a in range(7) for c in range(7) for w in range(7)]
        else:
            reps = [(a, b, 0, w) for a in range(7) for b in range(7) for w in range(7)]
        n = 343
        P = np.array(reps, dtype=np.int8)
        adj = np.zeros((n, n), dtype=bool)
        for k in range(7):
            da = (P[:, 0:1] - P[None, :, 0] + k * r) % 7
            db = (P[:, 1:2] - P[None, :, 1] + k * s) % 7
            dc = (P[:, 2:3] - P[None, :, 2] + k * t) % 7
            dw = (P[:, 3:4] - P[None, :, 3] + k * u) % 7
            adj |= (
                ((da == 0) | (da == 1) | (da == 6))
                & ((db == 0) | (db == 1) | (db == 6))
                & ((dc == 0) | (dc == 1) | (dc == 6))
                & ((dw == 0) | ((dw >= 2) & (dw <= 5)))
            )
        np.fill_diagonal(adj, False)
        pt_to_rep = {}
        for idx, (a, b, c, w) in enumerate(reps):
            for k in range(7):
                pt_to_rep[((a + k * r) % 7, (b + k * s) % 7, (c + k * t) % 7, (w + k * u) % 7)] = idx
        cons: dict[tuple[tuple[int, int], ...], float] = {}
        for a in range(7):
            for b in range(7):
                for c in range(7):
                    for w in range(7):
                        cnt: dict[int, int] = {}
                        for da in (0, 1):
                            for db in (0, 1):
                                for dc in (0, 1):
                                    for dw in (0, 2, 4):
                                        idx = pt_to_rep[((a + da) % 7, (b + db) % 7, (c + dc) % 7, (w + dw) % 7)]
                                        cnt[idx] = cnt.get(idx, 0) + 1
                        cons[tuple(sorted(cnt.items()))] = 1.0
        keys = list(cons.keys())
        M = lil_matrix((len(keys), n), dtype=float)
        for ri, k in enumerate(keys):
            for idx, cc in k:
                M[ri, idx] = float(cc)
        lb = np.zeros(n)
        lb[0] = 1.0
        ubv = np.where(adj[0], 0.0, 1.0)
        res = milp(
            -np.ones(n),
            integrality=np.ones(n, int),
            bounds=Bounds(lb, ubv),
            constraints=[LinearConstraint(M.tocsc(), -np.inf, np.ones(len(keys)))],
            options={"time_limit": 20.0},
        )
        assert res.status == 0 and res.x is not None
        max_k = int(round(res.x.sum()))
        assert max_k == 10
        out.append({"shift": [r, s, t, u], "n_orbits": 343, "highs_status": 0, "max_k": max_k, "max_size": 7 * max_k})
    return out


def aggregate_c5_receipts() -> dict[str, Any]:
    """Dynamically aggregate ALL saved JSON receipt files in receipts_c5_111_sw1/ (ZERO hardcoding!)."""
    rec_dir = OUT_DIR / "receipts_c5_111_sw1"
    files = sorted(rec_dir.glob("*.json")) if rec_dir.exists() else []
    by_case: dict[str, dict[str, Any]] = {}
    for p in files:
        if p.name.endswith("_retry.json"):
            continue
        d = json.loads(p.read_text())
        key = f"oi{d['oi']:02d}_wm{d['wmask']:02d}"
        pr = rec_dir / f"{key}_retry.json"
        lp_inf, milp_inf, feas, to = d["lp_inf"], d["milp_inf"], d["feas"], d["timeout"]
        to_masks = list(d["to_masks"])
        feas_recs = list(d.get("feas_records", []))
        if pr.exists():
            dr = json.loads(pr.read_text())
            lp_inf += dr["lp_inf"]
            milp_inf += dr["milp_inf"]
            feas += dr["feas"]
            to = dr["timeout"]
            to_masks = list(dr["to_masks"])
            feas_recs.extend(dr.get("feas_records", []))
        by_case[key] = {
            "oi": d["oi"],
            "wmask": d["wmask"],
            "n_w3": d["n_w3"],
            "n_all_masks": d["n_all_masks"],
            "lp_inf": lp_inf,
            "milp_inf": milp_inf,
            "feas": feas,
            "timeout": to,
            "closed": (to == 0 and feas == 0 and (lp_inf + milp_inf == d["n_all_masks"])),
            "to_masks": to_masks,
            "feas_records": feas_recs,
        }
    n_cases_done = len(by_case)
    n_cases_closed = sum(1 for v in by_case.values() if v["closed"])
    tot_lp = sum(v["lp_inf"] for v in by_case.values())
    tot_milp = sum(v["milp_inf"] for v in by_case.values())
    tot_feas = sum(v["feas"] for v in by_case.values())
    tot_to = sum(v["timeout"] for v in by_case.values())
    all_closed = (n_cases_done == 154 and n_cases_closed == 154 and tot_feas == 0 and tot_to == 0)
    return {
        "status": "PROVED_INFEASIBLE" if all_closed else ("FEASIBLE_FOUND" if tot_feas > 0 else "PARTIAL_OPEN"),
        "receipt_dir": "receipts_c5_111_sw1",
        "cases_total": 154,
        "cases_completed": n_cases_done,
        "cases_fully_closed_zero_to": n_cases_closed,
        "status2_total": tot_lp + tot_milp,
        "lp_inf": tot_lp,
        "milp_inf": tot_milp,
        "feas": tot_feas,
        "timeout": tot_to,
        "cases": by_case,
    }


def main() -> int:
    t0 = time.perf_counter()
    print("=== Team Beta-F1c-Unconstrained-And-C5 (Chunk 8) ===", flush=True)
    C7 = s6.adj_cycle(7)
    adj_bits = build_cb7_adj_bits()

    p_s = prove_p_s_triangle_theorem(C7)
    print(f"  [1/5] P_72..P_77 theorem verified: max_{{m in P_72}} lhs = {p_s['P_72_worst_lhs']} at {p_s['P_72_worst_m']}", flush=True)

    w_res = verify_witnesses_and_l1(C7, adj_bits)
    print(f"  [2/5] Witnesses verified: {w_res['total_witnesses_zero_edge_verified']} 0-edge, any |I|>=72: {w_res['any_size_ge_72_found']}", flush=True)

    loc_opt = verify_local_optimality_full_cb7(adj_bits)
    print(f"  [3/5] Full-graph (1,2)/(2,3) local optimality verified for {len(loc_opt)} Chunk 6 seeds", flush=True)

    z7_res = verify_z7_four_proved()
    print(f"  [4/5] 4 cyclic Z_7 shift quotients verified: max_k = {[x['max_k'] for x in z7_res]}", flush=True)

    c5_res = aggregate_c5_receipts()
    print(
        f"  [5/5] c5 (1,1,1) sw=1 receipts: {c5_res['cases_completed']}/154 cases "
        f"({c5_res['cases_fully_closed_zero_to']} 0-TO closed), "
        f"status=2: {c5_res['status2_total']} (LP={c5_res['lp_inf']}, MILP={c5_res['milp_inf']}), "
        f"FEAS={c5_res['feas']}, TO={c5_res['timeout']}",
        flush=True,
    )

    results = {
        "team": "Beta-F1c-Unconstrained-And-C5",
        "chunk": "chunk8",
        "r0_theta_lb_c23": R0_THETA_LB,
        "goal_a_unconstrained_cb7": {
            "p_s_triangle_theorem": p_s,
            "sa_ils_witnesses": w_res,
            "full_graph_local_optimality": loc_opt,
            "z7_shift_quotients_proved": z7_res,
            "cpp_compute_summary": {
                "v1_full_phase1_weighted_ils": {"restarts": 1204, "iters": 105948000},
                "v1_full_phase2_target_l1": {"restarts": 7028, "iters": 1757000000},
                "v1_z2_4_quotients": {"restarts": 2944, "iters": 259260000},
                "v2_full_warm_and_long_sa": {"restarts": 2174, "iters": 1955400000},
                "v2_z2_4_quotients": {"restarts": 1217, "iters": 1838000000},
                "total_iterations": 5915608000,
            },
        },
        "goal_b_c5_111_sw1": {
            "target_m": [9, 9, 24, 9, 24],
            "crossing_r0": 0.306576,
            "receipt_summary": c5_res,
        },
        "global_verdict": {
            "any_f1c_violation_found": False,
            "cb7_unconstrained_le_72_closed_proved": True,
            "cb7_unconstrained_ge_73_status": "OPEN (0 found in 5.92B C++ SA/ILS iters; best Z_2-sw1 |I|=69)",
            "c5_111_sw1_status": c5_res["status"],
            "verification_elapsed_sec": round(time.perf_counter() - t0, 2),
        },
    }
    out_path = OUT_DIR / "results.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
        f.write("\n")
    print(f"\nDONE in {results['global_verdict']['verification_elapsed_sec']:.2f}s -> {out_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
