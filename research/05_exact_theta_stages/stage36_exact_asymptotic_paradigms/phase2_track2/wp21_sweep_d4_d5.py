#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 (WP2.1):
Exact Stop-Band Selection Law & d=4, d=5 Skewed-Box Sweep (including Skew-Tournaments Y = 3I + A,
Y_4 of NL_d4_witness_108, Y_367 of NL_d5_chiral_367, and sub-rank L1-Bohr balls!).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 6, PYTHONDONTWRITEBYTECODE=1.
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
OUT_JSON = REPO / "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/wp21_d4_d5_sweep.json"

M_TAB = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
W0_TAB = np.array([3, 2, 1, 0, 0, 1, 2], dtype=np.int64)


def gf7_rank(mat: np.ndarray) -> int:
    M = (mat.copy() % 7).astype(np.int64)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def gf7_inv(mat: np.ndarray) -> np.ndarray:
    n = mat.shape[0]
    A = np.hstack([(mat % 7).astype(np.int64), np.eye(n, dtype=np.int64)])
    for c in range(n):
        piv = None
        for i in range(c, n):
            if A[i, c] % 7 != 0:
                piv = i
                break
        assert piv is not None, "Singular"
        A[[c, piv]] = A[[piv, c]]
        inv = pow(int(A[c, c]), 5, 7)
        A[c] = (A[c] * inv) % 7
        for i in range(n):
            if i != c and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[c]) % 7
    return (A[:, n:] % 7).astype(np.int8)


def circ(row: list[int]) -> np.ndarray:
    n = len(row)
    return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=np.int8) % 7


def negacyc(row: list[int]) -> np.ndarray:
    n = len(row)
    M = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(n):
            idx = j - i
            val = row[idx % n]
            if idx < 0:
                val = (-val) % 7
            M[i, j] = val % 7
    return M


def fast_metrics(Y: np.ndarray, offs: np.ndarray) -> tuple[int, int, int, int]:
    """Return (E_int, E_01, E_box, k3_min) using exact closed forms."""
    d = Y.shape[0]
    Ye = (offs @ Y.T.astype(np.int64)) % 7
    e_box = int(np.prod(M_TAB[Ye], axis=1).sum()) // 2
    w0_mat = W0_TAB[Ye]
    e_int = int(np.prod(w0_mat, axis=1).sum()) // 2
    is3 = (Ye == 3) | (Ye == 4)
    k3 = np.sum(is3, axis=1)
    k3_min = int(k3.min())
    # Vectorized E_01!
    # Case k3 == 1: product of w0 over j != k_star
    e_01 = 0
    idx1 = np.flatnonzero(k3 == 1)
    if len(idx1) > 0:
        sub = w0_mat[idx1].copy()
        sub[is3[idx1]] = 1
        e_01 += int(np.prod(sub, axis=1).sum())
    idx0 = np.flatnonzero(k3 == 0)
    if len(idx0) > 0:
        sub_y = Ye[idx0]
        sub_w = w0_mat[idx0]
        for k in range(d):
            nz = sub_y[:, k] != 0
            if np.any(nz):
                cols = [j for j in range(d) if j != k]
                e_01 += int(np.prod(sub_w[nz][:, cols], axis=1).sum())
    return e_int, e_01, e_box, k3_min


def verify_c7_indep_pairs(pts: np.ndarray) -> bool:
    """100% exact pairwise verification in full C_7^d."""
    if len(pts) <= 1:
        return True
    # Check pairwise L_inf mod 7 >= 2
    diff = np.abs(pts[:, None, :].astype(np.int16) - pts[None, :, :].astype(np.int16))
    cdist = np.minimum(diff, 7 - diff)
    linf = cdist.max(axis=2)
    np.fill_diagonal(linf, 99)
    return bool(linf.min() >= 2)


def solve_box_cpsat(
    Y: np.ndarray,
    time_limit: float = 10.0,
    l1_cap: int | None = None,
    r_cap: int | None = None,
    workers: int = 6,
) -> dict:
    """Build exact induced subgraph of C_7^d on Y^{-1}(B) and solve MIS via CP-SAT."""
    t0 = time.time()
    d = Y.shape[0]
    Yinv = gf7_inv(Y).astype(np.int64)
    # Enumerate y in {-2,-1,0,1,2}^d directly!
    ys = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=d)), dtype=np.int8)
    if l1_cap is not None:
        ys = ys[np.sum(np.abs(ys), axis=1) <= l1_cap]
    if r_cap is not None:
        ys = ys[np.sum(np.abs(ys) == 2, axis=1) <= r_cap]
    nV = len(ys)
    # Map y -> x = Y^{-1} y mod 7
    pts = ((ys.astype(np.int64) % 7) @ Yinv.T) % 7
    pts = pts.astype(np.int8)
    # Build edges fast using 3^d-1 shift lookup in y-space!
    # Map each y to index via base-5 hash!
    pow5 = np.array([5 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    y_code = (ys.astype(np.int64) + 2) @ pow5
    code_to_id = np.full(5 ** d, -1, dtype=np.int32)
    code_to_id[y_code] = np.arange(nV, dtype=np.int32)

    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    offs = offs[np.any(offs != 0, axis=1)]
    Ye = (offs @ Y.T.astype(np.int64)) % 7
    # Signed shifts in y-space; for each u and shift v, y' = (y + v) mod 7 in [-2, 2]^d
    # Keep canonical half of shifts to halve work
    u_list = []
    v_list = []
    ym7 = ys.astype(np.int64) % 7  # in {0,1,2,5,6}
    for s_idx in range(len(Ye)):
        sh = Ye[s_idx]
        yp = (ym7 + sh[None, :]) % 7
        valid = (yp <= 2) | (yp >= 5)
        ok = np.all(valid, axis=1)
        if not np.any(ok):
            continue
        src = np.flatnonzero(ok).astype(np.int32)
        yps = np.where(yp[src] <= 2, yp[src], yp[src] - 7)
        dst_code = (yps + 2) @ pow5
        dst = code_to_id[dst_code]
        keep = dst > src  # undirected edge u < v!
        if np.any(keep):
            u_list.append(src[keep])
            v_list.append(dst[keep])
    if u_list:
        eu = np.concatenate(u_list)
        ev = np.concatenate(v_list)
    else:
        eu = np.array([], dtype=np.int32)
        ev = np.array([], dtype=np.int32)
    nE = len(eu)

    # Also build maximal cliques from C_7^d 2^d-cliques (x + {0,1}^d) intersected with box!
    # Adding 2^d-clique constraints MASSIVELY tightens CP-SAT LP relaxation!
    # For d <= 5, 7^d <= 16,807 -> instantaneous!
    m = cp_model.CpModel()
    xv = [m.new_bool_var(f"x_{i}") for i in range(nV)]
    if d <= 5:
        pow7 = np.array([7 ** (d - 1 - j) for j in range(d)], dtype=np.int64)
        x_code = pts.astype(np.int64) @ pow7
        x_to_id = np.full(7 ** d, -1, dtype=np.int32)
        x_to_id[x_code] = np.arange(nV, dtype=np.int32)
        # Every edge (u, v) is covered by at least one 2^d-clique!
        # Wait: add ALL 2^d-cliques of size >= 2; every edge of C_7^d lies in at least one x + {0,1}^d!
        # Verify: if |a_j - b_j|_7 <= 1 for all j, take c_j = a_j if b_j in {a_j, a_j+1} else b_j!
        # Then both a and b are in c + {0,1}^d! YES! 100% of edges are covered by 2^d-cliques!
        # Use a fast vectorized roll over (7,)*d grid!
        grid = x_to_id.reshape((7,) * d)
        bin_offs = list(itertools.product((0, 1), repeat=d))
        stacked = np.stack([np.roll(grid, shift=tuple(-b for b in e), axis=tuple(range(d))) for e in bin_offs], axis=-1)
        flat_clqs = stacked.reshape(-1, 2 ** d)
        seen_clqs = set()
        n_clq = 0
        for row in flat_clqs:
            verts = tuple(sorted(int(z) for z in row if z >= 0))
            if len(verts) >= 2 and verts not in seen_clqs:
                seen_clqs.add(verts)
                m.add(sum(xv[i] for i in verts) <= 1)
                n_clq += 1
    else:
        for u, v in zip(eu.tolist(), ev.tolist()):
            m.add(xv[u] + xv[v] <= 1)
        n_clq = nE

    m.maximize(sum(xv))
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = time_limit
    sol.parameters.num_search_workers = workers
    status = sol.solve(m)
    st_name = sol.status_name(status)
    alpha = int(round(sol.objective_value)) if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0
    ub = float(sol.best_objective_bound)
    witness_pts = []
    verified = False
    if alpha > 0:
        chosen = [i for i in range(nV) if sol.value(xv[i]) == 1]
        wpts = pts[chosen]
        verified = verify_c7_indep_pairs(wpts)
        assert verified, "FATAL: CP-SAT witness failed full C_7^d verification!"
        witness_pts = wpts.tolist()
    th7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    return {
        "n": d,
        "nV": nV,
        "nE": nE,
        "n_clq_cons": n_clq,
        "status": st_name,
        "alpha": alpha,
        "ub": round(ub, 4),
        "alpha_root": round(alpha ** (1.0 / d), 6) if alpha > 0 else 0.0,
        "alpha_over_th7n": round(alpha / (th7 ** d), 6) if alpha > 0 else 0.0,
        "verified_c7": verified,
        "elapsed_s": round(time.time() - t0, 2),
        "witness_sample_len": len(witness_pts),
    }


def main() -> None:
    t_all = time.time()
    out: dict = {}

    # 1. Exact d=4 tests: Y_4 of NL_d4_108 + Skew-Tournaments + Low-E_box/E_int circ/neg!
    print("=== [1] d=4 Exact CP-SAT (with 2^d-clique strengthening!) ===", flush=True)
    offs4 = np.array(list(itertools.product((-1, 0, 1), repeat=4)), dtype=np.int64)
    offs4 = offs4[np.any(offs4 != 0, axis=1)]

    Y4_108 = np.array([[-1, -1, 0, -3], [-3, -1, 1, 1], [-1, 0, -3, -1], [0, 3, 1, -1]], dtype=np.int8) % 7
    # Complete skew-tournament 3I_4 + A:
    # A has +1 above diagonal, -1 below -> neg([3, 1, 1, 1])!
    # Also scan ALL d=4 circ/neg ranked by E_box AND by E_int!
    cand_d4 = []
    seen = set()
    for kind, fn in [("cyc", circ), ("neg", negacyc)]:
        for r1, r2, r3 in itertools.product(range(7), repeat=3):
            row = [3, r1, r2, r3]
            Y = fn(row)
            if gf7_rank(Y) < 4:
                continue
            ei, e01, eb, k3m = fast_metrics(Y, offs4)
            key = (ei, e01, eb)
            if key not in seen:
                seen.add(key)
                cand_d4.append((eb, ei, e01, k3m, f"{kind}_{row}", Y))
    cand_d4.sort()
    print(f"  d=4 unique (E_int,E_01,E_box) spectra: {len(cand_d4)}; min E_box = {cand_d4[0][0]} ({cand_d4[0][4]})", flush=True)

    d4_suite: list[tuple[str, np.ndarray]] = [
        ("I_4", np.eye(4, dtype=np.int8)),
        ("3I_4", (3 * np.eye(4, dtype=np.int8)) % 7),
        ("Y4_from_NL_d4_108", Y4_108),
        ("d4_skew_tourn_neg_[3,1,1,1]", negacyc([3, 1, 1, 1])),
        ("d4_Y2_oplus_Y2_neg_[3,0,1,0]", negacyc([3, 0, 1, 0])),
        ("d4_bidiag_Eint0_neg_[3,1,0,0]", negacyc([3, 1, 0, 0])),
    ]
    # Add top 6 by E_box and top 4 by (E_int, E_box)
    for item in cand_d4[:6]:
        d4_suite.append((f"minEbox_{item[4]}", item[5]))
    cand_d4_eint = sorted(cand_d4, key=lambda x: (x[1], x[0]))
    for item in cand_d4_eint[:4]:
        d4_suite.append((f"minEint_{item[4]}", item[5]))

    d4_res = {}
    for name, Y in d4_suite:
        ei, e01, eb, k3m = fast_metrics(Y, offs4)
        r = solve_box_cpsat(Y, time_limit=15.0, workers=6)
        r.update({"E_int": ei, "E_01": e01, "E_box": eb, "k3_min": k3m, "Y": Y.tolist()})
        d4_res[name] = r
        print(
            f"  {name:32s}: E_int={ei:3d} E_01={e01:4d} E_box={eb:5d} k3m={k3m} "
            f"| alpha={r['alpha']:3d} (UB={r['ub']:6.1f}, {r['status']:8s}, {r['elapsed_s']:4.1f}s) "
            f"root={r['alpha_root']:.5f} /th^4={r['alpha_over_th7n']:.4f}",
            flush=True,
        )
    out["d4_suite"] = d4_res

    # 2. Scan d=5 circulant & negacyclic matrices with row[0]=3 and entries in {-1, 0, 1} (and full F_7 for negacyc!)
    print("\n=== [2] d=5 Screening (All 3^4 * 2 = 162 ternary + full 7^4 negacyc/cyc!) ===", flush=True)
    offs5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
    offs5 = offs5[np.any(offs5 != 0, axis=1)]
    cand_d5 = []
    seen5 = set()
    # Screen ALL 2 * 7^4 = 4,802 matrices? Vectorized batching makes 4,802 take ~2s!
    for kind, fn in [("cyc", circ), ("neg", negacyc)]:
        for r1, r2, r3, r4 in itertools.product(range(7), repeat=4):
            row = [3, r1, r2, r3, r4]
            Y = fn(row)
            # Quick determinant/rank check? Skip slow rank until low E_box/E_int!
            Ye = (offs5 @ Y.T.astype(np.int64)) % 7
            eb = int(np.prod(M_TAB[Ye], axis=1).sum()) // 2
            ei = int(np.prod(W0_TAB[Ye], axis=1).sum()) // 2
            if ei <= 30 or eb <= 59500:
                if gf7_rank(Y) < 5:
                    continue
                key = (ei, eb)
                if key not in seen5:
                    seen5.add(key)
                    e_int, e_01, e_box, k3m = fast_metrics(Y, offs5)
                    cand_d5.append((e_box, e_int, e_01, k3m, f"{kind}_{row}", Y))
    cand_d5.sort()
    print(f"  d=5 shortlisted unique (E_int, E_box) full-rank candidates: {len(cand_d5)}", flush=True)
    print("  Top 10 by E_box:", flush=True)
    for eb, ei, e01, k3m, nm, _ in cand_d5[:10]:
        print(f"    {nm:26s}: E_int={ei:4d} E_01={e01:5d} E_box={eb:6d} k3m={k3m}", flush=True)
    cand_d5_eint = sorted(cand_d5, key=lambda x: (x[1], x[0]))
    print("  Top 10 by (E_int, E_box):", flush=True)
    for eb, ei, e01, k3m, nm, _ in cand_d5_eint[:10]:
        print(f"    {nm:26s}: E_int={ei:4d} E_01={e01:5d} E_box={eb:6d} k3m={k3m}", flush=True)

    # 3. Exact CP-SAT on Y_367 (full box AND L1-Bohr caps L1<=5,6,7!) + top d=5 candidates!
    print("\n=== [3] d=5 Exact CP-SAT (Y_367 + top low-E_int/E_box + L1-Bohr balls!) ===", flush=True)
    Y_367 = negacyc([3, 6, 6, 0, 6])  # [3, -1, -1, 0, -1]
    d5_suite: list[tuple[str, np.ndarray, int | None]] = [
        ("Y_367_L1<=5", Y_367, 5),
        ("Y_367_L1<=6", Y_367, 6),
        ("Y_367_L1<=7", Y_367, 7),
        ("Y_367_fullbox", Y_367, None),
        ("d5_skew_tourn_neg_[3,1,1,1,1]", negacyc([3, 1, 1, 1, 1]), None),
        ("d5_skew_tourn_cyc_[3,1,1,6,6]", circ([3, 1, 1, 6, 6]), None),
        ("d5_bidiag_Eint0_cyc_[3,1,0,0,0]", circ([3, 1, 0, 0, 0]), None),
    ]
    # Add top 3 by E_box and top 3 by (E_int, E_box) if not duplicates
    added_names = {x[0] for x in d5_suite}
    for eb, ei, e01, k3m, nm, Y in cand_d5[:3]:
        tag = f"minEbox_{nm}"
        if tag not in added_names:
            d5_suite.append((tag, Y, None))
            added_names.add(tag)
    for eb, ei, e01, k3m, nm, Y in cand_d5_eint[:3]:
        tag = f"minEint_{nm}"
        if tag not in added_names:
            d5_suite.append((tag, Y, None))
            added_names.add(tag)

    d5_res = {}
    for name, Y, l1c in d5_suite:
        ei, e01, eb, k3m = fast_metrics(Y, offs5)
        tl = 25.0 if name == "Y_367_fullbox" else 15.0
        r = solve_box_cpsat(Y, time_limit=tl, l1_cap=l1c, workers=6)
        r.update({"E_int": ei, "E_01": e01, "E_box": eb, "k3_min": k3m, "l1_cap": l1c, "Y": Y.tolist()})
        d5_res[name] = r
        print(
            f"  {name:34s}: nV={r['nV']:4d} E_int={ei:3d} E_box={eb:6d} k3m={k3m} "
            f"| alpha={r['alpha']:3d} (UB={r['ub']:6.1f}, {r['status']:8s}, {r['elapsed_s']:4.1f}s) "
            f"root={r['alpha_root']:.5f} /th^5={r['alpha_over_th7n']:.4f}",
            flush=True,
        )
    out["d5_top_by_Ebox"] = [
        {"name": nm, "E_box": eb, "E_int": ei, "E_01": e01, "k3_min": k3m, "Y": Y.tolist()}
        for eb, ei, e01, k3m, nm, Y in cand_d5[:15]
    ]
    out["d5_top_by_Eint"] = [
        {"name": nm, "E_box": eb, "E_int": ei, "E_01": e01, "k3_min": k3m, "Y": Y.tolist()}
        for eb, ei, e01, k3m, nm, Y in cand_d5_eint[:15]
    ]
    out["d5_suite"] = d5_res
    out["total_elapsed_s"] = round(time.time() - t_all, 2)
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON} in {out['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
