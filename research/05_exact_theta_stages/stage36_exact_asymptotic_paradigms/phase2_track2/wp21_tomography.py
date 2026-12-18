#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T2 (WP2.1 Part 1):
Exact Dual-Bohr Internal Tomography of C_7 Record Codes (d=5, 6, 7) & d=3 Skewed-Box Anatomy.
Decodes:
  - Exact top-d linearly independent stop-band matrices Y in GL_d(F_7) for:
      * witness_k5_367.json (d=5, M=367)
      * d5_chiral_367_champion.json (d=5, M=367)
      * d6_chiral_1118_champion.json (d=6, M=1,118)
      * witness_k7_3686.json (d=7, M=3,686)
      * d7_chiral_3674_champion.json (d=7, M=3,674)
  - Exact phase-centered & optimal shifts s in F_7^d;
  - Exact boundary-vs-interior shell profiles r = |{j : |y_j| == 2}| and L_1 histograms;
  - Exact induced-graph anatomy in Y-space (edges, degree distribution, clique hit rates,
    pass-band vs stop-band row structure, why [3,1,2]cyc hits 32 while [3,1,1]cyc stalls at 27!).

Strict Hygiene: CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS <= 6, PYTHONDONTWRITEBYTECODE=1.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np

REPO = Path("/home/callard/shannon")
OUT_JSON = REPO / "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track2/wp21_tomography_out.json"


def decode_int_verts(verts: list[int], d: int, q: int = 7) -> np.ndarray:
    arr = np.zeros((len(verts), d), dtype=np.int8)
    v = np.array(verts, dtype=np.int64)
    for j in range(d):
        arr[:, j] = (v // (q ** j)) % q
    return arr


def load_witness(rel_path: str, d: int) -> np.ndarray:
    p = REPO / rel_path
    data = json.loads(p.read_text())
    # Locate vertex array across repo formats
    raw = None
    for key in ("words", "vertices", "points", "code", "best_code", "independent_set", "verts", "witness", "elements"):
        if key in data and isinstance(data[key], list) and len(data[key]) > 0:
            raw = data[key]
            break
    if raw is None:
        # Check nested dicts
        for v in data.values():
            if isinstance(v, dict):
                for key in ("words", "vertices", "points", "code", "best_code", "independent_set", "verts", "elements"):
                    if key in v and isinstance(v[key], list) and len(v[key]) > 0:
                        raw = v[key]
                        break
            if raw is not None:
                break
    assert raw is not None, f"Could not find vertices in {rel_path}: keys={list(data.keys())}"
    first = raw[0]
    if isinstance(first, (list, tuple)) and len(first) == 2 and isinstance(first[1], (list, tuple)):
        pts = np.array([x[1] for x in raw], dtype=np.int8)
    elif isinstance(first, (list, tuple)) and len(first) == 2 and isinstance(first[1], int) and d != 2:
        pts = decode_int_verts([x[1] for x in raw], d)
    elif isinstance(first, int):
        pts = decode_int_verts(raw, d)
    else:
        pts = np.array(raw, dtype=np.int8)
    assert pts.shape[1] == d, f"Shape mismatch {pts.shape} vs d={d}"
    return pts % 7


def verify_c7_indep_fft(pts: np.ndarray) -> tuple[bool, np.ndarray]:
    d = pts.shape[1]
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    F = np.fft.fftn(ind)
    auto = np.fft.ifftn(np.abs(F) ** 2).real
    sl = auto[np.ix_(*([[0, 1, 6]] * d))]
    off = float(np.sum(sl) - sl[(0,) * d])
    return (abs(off) < 1e-6), F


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
        assert piv is not None, "Singular matrix over F_7"
        A[[c, piv]] = A[[piv, c]]
        inv = pow(int(A[c, c]), 5, 7)
        A[c] = (A[c] * inv) % 7
        for i in range(n):
            if i != c and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[c]) % 7
    return (A[:, n:] % 7).astype(np.int8)


def extract_top_stopband_Y(F: np.ndarray, d: int) -> tuple[np.ndarray, list[float], np.ndarray]:
    """Extract top d linearly independent stop-band modes xi in Z_d (at least one coord in {3, 4})."""
    absF = np.abs(F).ravel()
    M = float(absF[0])
    # Mask stop-band: at least one coord is 3 or 4 mod 7
    all_xi = np.array(np.unravel_index(np.arange(7 ** d), (7,) * d), dtype=np.int8).T
    is_sb = np.any((all_xi == 3) | (all_xi == 4), axis=1)
    sb_idx = np.flatnonzero(is_sb)
    # Sort descending by |F|
    order = sb_idx[np.argsort(absF[sb_idx])[::-1]]
    rows = []
    mags = []
    phases = []
    F_flat = F.ravel()
    for idx in order:
        xi = all_xi[idx]
        # Canonicalize sign so first nonzero entry is in {1, 2, 3}
        cand = np.vstack(rows + [xi]) if rows else xi[None, :]
        if gf7_rank(cand) > len(rows):
            rows.append(xi)
            mags.append(float(absF[idx]) / M)
            phases.append(F_flat[idx])
            if len(rows) == d:
                break
    Y = np.vstack(rows).astype(np.int8)
    return Y, mags, np.array(phases, dtype=np.complex128)


def best_shift_and_shell_stats(pts: np.ndarray, Y: np.ndarray) -> dict:
    M, d = pts.shape
    Ypts = (pts.astype(np.int64) @ Y.T.astype(np.int64)) % 7  # (M, d)
    # Optimal per-axis shift maximizing count in {-2,-1,0,1,2} (equiv avoiding {3,4})
    opt_shift = []
    per_axis_avoid = []
    for j in range(d):
        best_s = 0
        best_cnt = -1
        for s in range(7):
            v = (Ypts[:, j] - s) % 7
            cnt = int(np.sum((v <= 2) | (v >= 5)))
            if cnt > best_cnt:
                best_cnt = cnt
                best_s = s
        opt_shift.append(best_s)
        per_axis_avoid.append(round(best_cnt / M, 5))
    sh = np.array(opt_shift, dtype=np.int64)
    yc = (Ypts - sh[None, :]) % 7
    # Signed representation in {-3,-2,-1,0,1,2,3}
    ys = np.where(yc <= 3, yc, yc - 7)
    in_box = np.all(np.abs(ys) <= 2, axis=1)
    in_box_cnt = int(np.sum(in_box))
    ys_in = ys[in_box]
    # Boundary shell r = number of coords with |y_j| == 2!
    r_shells = np.sum(np.abs(ys_in) == 2, axis=1)
    r_hist = {int(k): int(v) for k, v in sorted(Counter(r_shells.tolist()).items())}
    # Compare against ambient box shell counts: C(d, r) * 2^r * 3^{d-r}
    r_density = {}
    for r in range(d + 1):
        amb = math.comb(d, r) * (2 ** r) * (3 ** (d - r))
        got = r_hist.get(r, 0)
        r_density[str(r)] = {
            "code_pts": got,
            "ambient_pts": amb,
            "density": round(got / amb, 6),
        }
    # L1 distribution on ALL points and in-box points
    l1_all = np.sum(np.abs(ys), axis=1)
    l1_hist = {int(k): int(v) for k, v in sorted(Counter(l1_all.tolist()).items())}
    # Signed coordinate histogram per axis (check chirality / symmetry of ys_in!)
    coord_hists = []
    for j in range(d):
        c = Counter(ys[:, j].tolist())
        coord_hists.append({int(k): int(c.get(k, 0)) for k in range(-3, 4)})
    # Analyze Y and Y^{-1} row structures (count of +-3, +-2, +-1, 0 in Y and Y^{-1})
    Y_signed = np.where(Y <= 3, Y, Y - 7)
    Yinv = gf7_inv(Y)
    Yinv_signed = np.where(Yinv <= 3, Yinv, Yinv - 7)
    # Exact formulas for E_int (r=0 to r=0), E_01 (r=0 to r=1), E_box (full [-2,2]^d), and k3(Ye) histogram!
    m_tab = np.array([5, 4, 3, 3, 3, 3, 4], dtype=np.int64)
    w0_tab = np.array([3, 2, 1, 0, 0, 1, 2], dtype=np.int64)
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
    offs = offs[np.any(offs != 0, axis=1)]
    Ye = (offs @ Y.T.astype(np.int64)) % 7
    edge_contribs = np.prod(m_tab[Ye], axis=1)
    total_edges = int(edge_contribs.sum()) // 2
    avg_deg = 2.0 * total_edges / (5 ** d)
    # Interior [-1,1]^d edges:
    int_contribs = np.prod(w0_tab[Ye], axis=1)
    e_int = int(int_contribs.sum()) // 2
    avg_deg_int = 2.0 * e_int / (3 ** d)
    # k3(Ye) = number of coordinates in {3, 4} mod 7:
    is_3 = (Ye == 3) | (Ye == 4)
    k3_arr = np.sum(is_3, axis=1)
    k3_hist = {int(k): int(v) for k, v in sorted(Counter(k3_arr.tolist()).items())}
    k3_min = int(k3_arr.min())
    # Exact E_01 (undirected edges between r=0 and r=1):
    # Count ordered pairs (y in r=0, y+v in r=1) over all e != 0!
    e_01 = 0
    for row_idx in range(len(Ye)):
        k3v = int(k3_arr[row_idx])
        if k3v >= 2:
            continue
        v = Ye[row_idx]
        if k3v == 1:
            prod = 1
            for j in range(d):
                if v[j] not in (3, 4):
                    prod *= int(w0_tab[v[j]])
            e_01 += prod
        else:
            # k3v == 0: choose any coord k with v[k] != 0
            for k in range(d):
                if v[k] != 0:
                    prod = 1
                    for j in range(d):
                        if j != k:
                            prod *= int(w0_tab[v[j]])
                    e_01 += prod
    # Also count how many conflict shifts Ye have zero coords!
    zero_coord_hist = Counter(np.sum(Ye == 0, axis=1).tolist())
    # Check 2^d-clique projection: for each base x in F_7^d, how many vertices of x+{0,1}^d land in Y^{-1}[-2,2]^d?
    # For d <= 6, exact; for d=7, sample/exact!
    box_clique_max = None
    if d <= 6:
        allx = np.array(np.unravel_index(np.arange(7 ** d), (7,) * d), dtype=np.int64).T
        Yx = (allx @ Y.T.astype(np.int64)) % 7
        in_b_mask = np.all((Yx <= 2) | (Yx >= 5), axis=1).reshape((7,) * d)
        # Convolve with {0,1}^d via prefix/shift sum!
        clq_sz = np.zeros((7,) * d, dtype=np.int32)
        for e in itertools.product((0, 1), repeat=d):
            clq_sz += np.roll(in_b_mask, shift=tuple(-c for c in e), axis=tuple(range(d)))
        box_clique_max = int(clq_sz.max())
        box_clique_mean_nz = round(float(clq_sz[clq_sz > 0].mean()), 4)
        box_clique_hist = {int(k): int(v) for k, v in sorted(Counter(clq_sz.ravel().tolist()).items()) if k >= max(1, box_clique_max - 4)}
    else:
        box_clique_mean_nz = None
        box_clique_hist = None

    return {
        "d": d,
        "M": M,
        "Y": Y.tolist(),
        "Y_signed": Y_signed.tolist(),
        "Y_inv": Yinv.tolist(),
        "Y_inv_signed": Yinv_signed.tolist(),
        "opt_shift": opt_shift,
        "per_axis_box_capture": per_axis_avoid,
        "in_box_count": in_box_cnt,
        "in_box_frac": round(in_box_cnt / M, 6),
        "box_shell_r_density": r_density,
        "l1_hist": l1_hist,
        "mean_l1": round(float(l1_all.mean()), 4),
        "coord_hists": coord_hists,
        "induced_box_edges": total_edges,
        "induced_box_avg_deg": round(avg_deg, 4),
        "induced_int_edges": e_int,
        "induced_int_avg_deg": round(avg_deg_int, 5),
        "induced_e01_edges": int(e_01),
        "k3_min": k3_min,
        "k3_hist": k3_hist,
        "conflict_zero_coord_counts": {int(k): int(v) for k, v in sorted(zero_coord_hist.items())},
        "max_2d_clique_hit_in_box": box_clique_max,
        "mean_nz_2d_clique_hit": box_clique_mean_nz,
        "top_2d_clique_hist": box_clique_hist,
    }


def analyze_d3_comparison() -> dict:
    """Fast exact d=3 anatomy + CP-SAT across Stop-Band benchmark matrices (zero slow SDP!)."""
    from ortools.sat.python import cp_model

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

    cases = {
        "I_3": np.eye(3, dtype=np.int8),
        "3I_3": (3 * np.eye(3, dtype=np.int8)) % 7,
        "StopBand_[3,1,6]cyc": circ([3, 1, 6]),
        "StopBand_[3,2,0]neg": negacyc([3, 2, 0]),
        "StopBand_[3,1,2]cyc": circ([3, 1, 2]),
        "StopBand_[3,2,1]cyc": circ([3, 2, 1]),
        "StopBand_[3,1,1]cyc": circ([3, 1, 1]),
        "StopBand_[4,1,1]cyc": circ([4, 1, 1]),
        "StopBand_[3,2,2]cyc": circ([3, 2, 2]),
        "StopBand_[3,5,1]cyc": circ([3, 5, 1]),
    }
    all3 = np.array(np.unravel_index(np.arange(343), (7, 7, 7)), dtype=np.int64).T
    offs3 = np.array(list(itertools.product((-1, 0, 1), repeat=3)), dtype=np.int64)
    offs3 = offs3[np.any(offs3 != 0, axis=1)]
    w0_tab = np.array([3, 2, 1, 0, 0, 1, 2], dtype=np.int64)
    out = {}
    for name, Y in cases.items():
        if gf7_rank(Y) < 3:
            continue
        Yx = (all3 @ Y.T.astype(np.int64)) % 7
        ys = np.where(Yx <= 3, Yx, Yx - 7)
        in_b = np.all(np.abs(ys) <= 2, axis=1)
        pts = all3[in_b]
        ys_b = ys[in_b]
        r_b = np.sum(np.abs(ys_b) == 2, axis=1)
        assert len(pts) == 125
        dmat = np.minimum(np.abs(pts[:, None, :] - pts[None, :, :]), 7 - np.abs(pts[:, None, :] - pts[None, :, :]))
        adj = (dmat.max(axis=2) <= 1).astype(np.int8)
        np.fill_diagonal(adj, 0)
        nE = int(adj.sum()) // 2
        degs = adj.sum(axis=1)
        # Verify E_int and E_01 directly on adjacency matrix!
        r0_idx = np.flatnonzero(r_b == 0)
        r1_idx = np.flatnonzero(r_b == 1)
        e_int_exact = int(adj[np.ix_(r0_idx, r0_idx)].sum()) // 2
        e_01_exact = int(adj[np.ix_(r0_idx, r1_idx)].sum())
        Ye = (offs3 @ Y.T.astype(np.int64)) % 7
        e_int_form = int(np.prod(w0_tab[Ye], axis=1).sum()) // 2
        assert e_int_exact == e_int_form, f"E_int mismatch: {e_int_exact} vs {e_int_form}"
        mask3 = in_b.reshape(7, 7, 7)
        clq = np.zeros((7, 7, 7), dtype=np.int32)
        for e in itertools.product((0, 1), repeat=3):
            clq += np.roll(mask3, shift=(-e[0], -e[1], -e[2]), axis=(0, 1, 2))
        max_clq = int(clq.max())
        m = cp_model.CpModel()
        xv = [m.new_bool_var(f"x_{i}") for i in range(125)]
        ei, ej = np.where(np.triu(adj, 1) > 0)
        for u, v in zip(ei.tolist(), ej.tolist()):
            m.add(xv[u] + xv[v] <= 1)
        m.maximize(sum(xv))
        sol = cp_model.CpSolver()
        sol.parameters.num_search_workers = 4
        assert sol.solve(m) == cp_model.OPTIMAL
        alpha = int(sol.objective_value)
        Yinv = gf7_inv(Y)
        col_linf = [int(np.minimum(Yinv[:, j], 7 - Yinv[:, j]).max()) for j in range(3)]
        x_img = (offs3 @ Yinv.T.astype(np.int64)) % 7
        y_nbr_edges = int(np.sum(np.minimum(x_img, 7 - x_img).max(axis=1) <= 1))
        out[name] = {
            "Y": Y.tolist(),
            "Yinv": Yinv.tolist(),
            "edges": nE,
            "E_int": e_int_exact,
            "E_01": e_01_exact,
            "min_max_deg": [int(degs.min()), int(degs.max())],
            "max_2d_clique": max_clq,
            "Yinv_col_linf": col_linf,
            "y_unit_nbr_edges_out_of_26": y_nbr_edges,
            "alpha_OPT": alpha,
            "alpha_root3": round(alpha ** (1.0 / 3.0), 6),
        }
    return out


def main() -> None:
    t0 = time.time()
    records = [
        ("NL_d2_witness_10", "external/c7_proof_bundle/certificates/witness_k2_10.json", 2),
        ("NL_d3_witness_33", "external/c7_proof_bundle/certificates/witness_k3_33.json", 3),
        ("NL_d4_witness_108", "external/c7_proof_bundle/certificates/witness_k4_108.json", 4),
        ("NL_d5_witness_367", "external/c7_proof_bundle/certificates/witness_k5_367.json", 5),
        ("NL_d5_chiral_367", "research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json", 5),
        ("NL_d6_chiral_1118", "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json", 6),
        ("NL_d7_witness_3686", "external/c7_proof_bundle/certificates/witness_k7_3686.json", 7),
        ("NL_d7_chiral_3674", "research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json", 7),
    ]
    tomo = {}
    for name, rel, d in records:
        t1 = time.time()
        pts = load_witness(rel, d)
        ok, F = verify_c7_indep_fft(pts)
        assert ok, f"{name} failed independence!"
        Y, mags, _ = extract_top_stopband_Y(F, d)
        st = best_shift_and_shell_stats(pts, Y)
        st["top_d_mode_mags"] = [round(x, 6) for x in mags]
        st["elapsed_s"] = round(time.time() - t1, 2)
        tomo[name] = st
        print(
            f"[{name}] d={d} M={len(pts)} | in_box={st['in_box_count']}/{len(pts)} ({100*st['in_box_frac']:.2f}%) "
            f"| E_int={st['induced_int_edges']} E_01={st['induced_e01_edges']} E_box={st['induced_box_edges']} "
            f"| k3_min={st['k3_min']} max_clq={st['max_2d_clique_hit_in_box']} "
            f"| r_dens={[round(st['box_shell_r_density'][str(r)]['density'], 3) for r in range(d+1)]}",
            flush=True,
        )
        print(f"   Y_signed = {st['Y_signed']}", flush=True)

    print("\n[d=3 Skewed-Box Anatomy Comparison]", flush=True)
    d3 = analyze_d3_comparison()
    for nm, info in d3.items():
        print(
            f"  {nm:20s}: E_int={info['E_int']:3d} E_01={info['E_01']:3d} E_box={info['edges']:4d} "
            f"maxClq={info['max_2d_clique']} YinvColLinf={info['Yinv_col_linf']} "
            f"| alpha={info['alpha_OPT']:2d} ({info['alpha_root3']:.5f})",
            flush=True,
        )

    out = {
        "total_elapsed_s": round(time.time() - t0, 3),
        "record_tomography": tomo,
        "d3_anatomy": d3,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n[DONE] Saved {OUT_JSON} in {out['total_elapsed_s']}s.", flush=True)


if __name__ == "__main__":
    main()
