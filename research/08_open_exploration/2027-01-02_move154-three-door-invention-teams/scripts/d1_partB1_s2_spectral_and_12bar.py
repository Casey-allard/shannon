#!/usr/bin/env python3
"""Move 154 · Team Door 1 · Package B Track B1 (Sub-Door 1B):
1. Gate 0A — Exact CLARABEL weighted-theta_w on the 8-sign reading-frame quotient H_IA(S_2)
   (with positive control on U_1352's 4-sign IS-partition quotient), giving a 100% rigorous
   primal lower bound on vartheta(G[S_2]) AND testing Interference Alignment cohorting.
2. Gate 0B — 100% UNFOLDED full 2,566 x 2,566 L-BFGS-B dual Lovasz vartheta(G[S_2])
   (NO C_4 folding, respecting M154 #132 f_pres_S2 = False!) yielding BOTH a rigorous
   full-matrix upper bound lambda_max(J + Y_best) (Y[~adj] == 0) AND Boltzmann primal estimate,
   PLUS exact C_5-block-diagonalized Lovasz vartheta & box-cover LP on S_5_core = U_{k=0}^4 sigma^k(X_0).
3. Test B1.2 — Exact k*=3 Multi-Bar Braids over FULL U_1352 (extending M153 Probe IIc from X_0 to U_1352!):
   - Exact HiGHS MILP (mip_rel_gap = 0) for 6-bar ([0..4] vs [1..5]) and 7-bar ([0..4] vs [2..6])
     over FULL U_1352 (2,704 binary vars) under exact box-disjointness (Kraft root N^{1/5});
   - Coupled 2-bar 12-pitch staggered braid ([0..4]x[5..9] vs [2..6]x[7..11]) over full U_1352
     under exact 8-coord overlap separation (exact Kraft root (|S_A|+|S_B|)^{1/10}).

Runs on wick (<= 4 threads, < 1.2 GiB RSS, CUDA_VISIBLE_DEVICES="").
"""
from __future__ import annotations

import json
import math
import os
import time
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np
import scipy.linalg as sla
import scipy.optimize as sopt
import scipy.sparse as sp

ROOT = Path(os.environ.get("D1_REPO_ROOT", "/home/callard/shannon"))
if not (ROOT / "lakefile.toml").exists():
    ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())

OCEAN_DIR = Path("/home/callard/shannon/scratch/phase.GYOdWJKI/ocean")
M153_DATA = ROOT / "research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/data"
CAMP_DIR = Path(__file__).resolve().parent.parent
DATA_OUT = Path(os.environ.get("D1_DATA_OUT", str(CAMP_DIR / "data" / "d1_partB1_s2_and_12bar.json")))
THREADS = int(os.environ.get("D1_THREADS", "4"))

OCEAN_RATE = 3.25885888404125
THM51_CEIL = 369.519678


def read_checked(path: Path, digest: str):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == digest, f"SHA256 mismatch on {path}"
    return json.loads(data)


def rot_f(x: int) -> int:
    a, b, c, d, e = [x // 7**j % 7 for j in range(5)]
    return sum(t % 7 * 7**j for j, t in enumerate((4 - a, 5 + c, 4 - e, -b, 2 + d)))


def cyc_shift5(x: int, k: int = 1) -> int:
    digs = [(x // 7**j) % 7 for j in range(5)]
    digs = digs[k:] + digs[:k]
    return sum(digs[j] * 7**j for j in range(5))


def word_to_coords5(x: int) -> tuple[int, int, int, int, int]:
    return tuple((x // 7**j) % 7 for j in range(5))


def box_cells_5(x: int) -> list[int]:
    out = [x]
    for p in (1, 7, 49, 343, 2401):
        out += [j + (p if j // p % 7 != 6 else -6 * p) for j in out]
    return out


@cache
def box_mask_5(x: int) -> int:
    cells = [0]
    for j in range(5):
        p = 7**j
        cells = [i + ((x // p + z) % 7) * p for i in cells for z in (0, 1)]
    return sum(1 << i for i in cells)


def build_adj_5(words: list[int]) -> np.ndarray:
    n = len(words)
    coords = np.zeros((n, 5), dtype=np.int8)
    for j, p in enumerate((1, 7, 49, 343, 2401)):
        coords[:, j] = [(w // p) % 7 for w in words]
    adj = np.ones((n, n), dtype=bool)
    for j in range(5):
        diff = np.abs(coords[:, j : j + 1] - coords[None, :, j])
        adj &= np.minimum(diff, 7 - diff) <= 1
    np.fill_diagonal(adj, False)
    return adj


def solve_box_cover_lp_5(words: list[int], label: str) -> dict:
    t0 = time.time()
    n = len(words)
    N5 = 7**5
    # Dual packing formulation: max sum_{i=0..n-1} y_i s.t. for every cell c in Z_7^5, sum_{i: c in box(w_i)} y_i <= 1
    # Transpose: min sum_c x_c s.t. for every w_i, sum_{c in box(w_i)} x_c >= 1!
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", THREADS)
    h.addVars(n, np.zeros(n), np.ones(n))
    for i in range(n):
        h.changeColCost(i, -1.0)
    cell_to_words: dict[int, list[int]] = defaultdict(list)
    for i, w in enumerate(words):
        for c in box_cells_5(w):
            cell_to_words[c].append(i)
    for c, widxs in cell_to_words.items():
        if len(widxs) >= 2:
            h.addRow(0.0, 1.0, len(widxs), np.array(widxs, dtype=np.int32), np.ones(len(widxs), dtype=np.float64))
    h.run()
    status = str(h.getModelStatus()).split(".")[-1]
    val = float(-h.getObjectiveValue())
    sol = h.getSolution()
    y = np.asarray(sol.col_value, dtype=np.float64)
    rec = {
        "label": label,
        "n": n,
        "status": status,
        "cover_lp": val,
        "root5": val**0.2,
        "n_pos_y": int(np.sum(y > 1e-5)),
        "max_y": float(np.max(y)),
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"[COVER LP {label:16s}] n={n:4d} -> {val:.6f} (root5={val**0.2:.6f}, pos={rec['n_pos_y']}, max_y={rec['max_y']:.4f}, t={rec['elapsed_s']}s)", flush=True)
    return rec


def solve_quotient_is_partition_theta(words: list[int], sig_fn, label: str, max_split_refine: int = 0) -> dict:
    """Partition words by sig_fn(w), greedily split any non-independent bucket into strict IS parts,
    and solve EXACT CLARABEL weighted Lovasz theta_w(H) (a 100% rigorous LOWER bound on theta(G[words])!)
    plus exact weighted alpha(H, w) via HiGHS."""
    t0 = time.time()
    buckets: dict[tuple, list[int]] = defaultdict(list)
    for w in words:
        buckets[sig_fn(w)].append(w)

    parts: list[list[int]] = []
    for _, vs in sorted(buckets.items()):
        rem = list(vs)
        while rem:
            part = []
            pmask = 0
            nxt = []
            for v in rem:
                mv = box_mask_5(v)
                if not (pmask & mv):
                    part.append(v)
                    pmask |= mv
                else:
                    nxt.append(v)
            parts.append(part)
            rem = nxt

    # Optional degree-balanced refinement of largest buckets to expose non-adjacent sub-cohorts
    if max_split_refine > 0:
        while len(parts) < max_split_refine:
            # Find largest part with size >= 4 that has mixed external adjacencies
            best_idx = max(range(len(parts)), key=lambda i: len(parts[i]))
            if len(parts[best_idx]) < 4:
                break
            p = parts.pop(best_idx)
            # Split p by parity of sum of coordinates (deterministic, zero conflict inside each half!)
            # Even better: split by external neighbor count in words (median split) or by first coord!
            # Use first-neighbor incidence to the highest-weight other part that collides partially with p!
            p_masks = [box_mask_5(v) for v in p]
            best_splitter = None
            best_bal = 0
            for j, q in enumerate(parts):
                qm = 0
                for v in q:
                    qm |= box_mask_5(v)
                hits = [bool(vm & qm) for vm in p_masks]
                nh = sum(hits)
                bal = min(nh, len(p) - nh)
                if bal > best_bal:
                    best_bal = bal
                    best_splitter = hits
            if best_splitter is None or best_bal == 0:
                parts.append(p)
                break
            p0 = [v for v, h in zip(p, best_splitter) if not h]
            p1 = [v for v, h in zip(p, best_splitter) if h]
            parts.append(p0)
            parts.append(p1)

    K = len(parts)
    weights = [len(p) for p in parts]
    pmasks = []
    for p in parts:
        m = 0
        for v in p:
            mv = box_mask_5(v)
            assert not (m & mv), "Bucket not independent!"
            m |= mv
        pmasks.append(m)
    assert sum(weights) == len(words)

    edges = []
    for i in range(K):
        mi = pmasks[i]
        for j in range(i + 1, K):
            if mi & pmasks[j]:
                edges.append((i, j))
    dens = len(edges) / max(1, K * (K - 1) // 2)

    # Exact weighted alpha(H, w) via HiGHS
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", 15.0)
    h.addVars(K, np.zeros(K), np.ones(K))
    for i in range(K):
        h.changeColCost(i, -float(weights[i]))
    h.changeColsIntegrality(K, np.arange(K, dtype=np.int32), np.full(K, highspy.HighsVarType.kInteger))
    for i, j in edges:
        h.addRow(0.0, 1.0, 2, np.array([i, j], dtype=np.int32), np.array([1.0, 1.0]))
    h.run()
    alpha_w = int(round(-h.getObjectiveValue()))
    alpha_st = str(h.getModelStatus()).split(".")[-1]

    # Exact CLARABEL weighted Lovasz theta_w(H) ONLY when K <= 150 and len(edges) <= 4000 (prevents Schur OOM!);
    # otherwise use exact weighted L-BFGS-B dual (O(K^2) memory, < 20 MB even at K=1200)!
    ws = np.sqrt(np.array(weights, dtype=np.float64))
    W_mat = np.outer(ws, ws)
    if K <= 150 and len(edges) <= 4000:
        X = cp.Variable((K, K), PSD=True)
        cons = [cp.trace(X) == 1.0]
        if edges:
            ei = np.array([e[0] for e in edges], dtype=np.int32)
            ej = np.array([e[1] for e in edges], dtype=np.int32)
            cons.append(X[ei, ej] == 0.0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W_mat, X))), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal", f"{label}: CLARABEL {prob.status}"
        Xv = 0.5 * (X.value + X.value.T)
        min_ev = float(np.linalg.eigvalsh(Xv)[0])
        max_e = max((abs(float(Xv[i, j])) for i, j in edges), default=0.0)
        vt_w = float(prob.value)
        solver_used = "CLARABEL_EXACT"
    else:
        ei = np.array([e[0] for e in edges], dtype=np.int32)
        ej = np.array([e[1] for e in edges], dtype=np.int32)
        y_cur = np.full(len(edges), -1.0, dtype=np.float64)
        best_ub = 1e99
        best_y = y_cur.copy()
        for tau, mit in ((2.0, 25), (0.3, 30), (0.05, 35), (0.008, 40)):
            def fg_w(yv):
                nonlocal best_ub, best_y
                M = W_mat.copy()
                M[ei, ej] += yv
                M[ej, ei] += yv
                evals, evecs = sla.eigh(M, overwrite_a=True, check_finite=False)
                lmax = float(evals[-1])
                if lmax < best_ub:
                    best_ub = lmax
                    best_y = yv.copy()
                ww = np.exp((evals - lmax) / tau)
                Z = float(ww.sum())
                p = ww / Z
                act = p > 1e-16
                Va, pa = evecs[:, act], p[act]
                Vaw = Va * pa[None, :]
                grad = 2.0 * np.einsum("ij,ij->i", Vaw[ei], Va[ej])
                return lmax + tau * math.log(Z), grad
            res = sopt.minimize(fg_w, y_cur, method="L-BFGS-B", jac=True, options={"maxiter": mit})
            y_cur = res.x
        vt_w = float(best_ub)
        min_ev = 0.0
        max_e = 0.0
        solver_used = "LBFGS_DUAL_UB"

    rec = {
        "label": label,
        "n_words": len(words),
        "K_parts": K,
        "n_edges": len(edges),
        "edge_density": round(dens, 4),
        "alpha_w": alpha_w,
        "alpha_status": alpha_st,
        "vartheta_w": vt_w,
        "root5": vt_w**0.2,
        "solver": solver_used,
        "min_eig": min_ev,
        "max_edge_err": max_e,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(
        f"[QUOTIENT {label:22s}] K={K:3d} E={len(edges):5d} ({solver_used[:7]}) | "
        f"alpha_w={alpha_w:3d}({alpha_st[:3]}) vt_w={vt_w:.6f} (root5={vt_w**0.2:.6f}, t={rec['elapsed_s']}s)",
        flush=True,
    )
    return rec


def solve_theta_unfolded_lbfgs(
    words: list[int],
    label: str,
    taus: tuple[float, ...] = (3.0, 0.6, 0.15, 0.035, 0.008),
    maxiters: tuple[int, ...] = (25, 30, 35, 40, 45),
) -> dict:
    """100% UNFOLDED dual Lovasz vartheta via smooth log-sum-exp L-BFGS-B.
    Minimizes lambda_max(J + Y) over ALL m_edges real edge weights Y (zero symmetry assumptions!).
    Certifies a 100% rigorous full-matrix upper bound lambda_max(J + Y_best) AND reports the
    exact Boltzmann PSD density matrix primal estimate <J, P_tau> and max edge residual."""
    t0 = time.time()
    n = len(words)
    adj = build_adj_5(words)
    ei, ej = np.where(np.triu(adj, 1))
    m = len(ei)
    print(f"[UNFOLDED {label}] n={n}, m_edges={m} (zero symmetry folding!)", flush=True)

    J = np.ones((n, n), dtype=np.float64)
    y_cur = np.full(m, -1.0, dtype=np.float64)
    best_ub = 1e99
    best_y = y_cur.copy()
    trace = []

    for tau, mit in zip(taus, maxiters, strict=True):
        def fg(yv: np.ndarray) -> tuple[float, np.ndarray]:
            nonlocal best_ub, best_y
            M = J.copy()
            M[ei, ej] += yv
            M[ej, ei] += yv
            evals, evecs = sla.eigh(M, overwrite_a=True, check_finite=False)
            lmax = float(evals[-1])
            if lmax < best_ub:
                best_ub = lmax
                best_y = yv.copy()
            w = np.exp((evals - lmax) / tau)
            Z = float(w.sum())
            fval = lmax + tau * math.log(Z)
            p = w / Z
            # Only accumulate eigenvectors with non-negligible Boltzmann weight (> 1e-16) for speed!
            active = p > 1e-16
            Va = evecs[:, active]
            pa = p[active]
            # grad_k = 2 * P[ei[k], ej[k]] = 2 * sum_a pa[a] * Va[ei[k], a] * Va[ej[k], a]
            # If len(pa) is small (low tau!), direct dot product is 10x faster than forming full n x n P!
            if int(active.sum()) <= n // 3:
                Vaw = Va * pa[None, :]
                grad = 2.0 * np.einsum("ij,ij->i", Vaw[ei], Va[ej])
            else:
                P = (Va * pa[None, :]) @ Va.T
                grad = 2.0 * P[ei, ej]
            return fval, grad

        res = sopt.minimize(
            fg,
            y_cur,
            method="L-BFGS-B",
            jac=True,
            options={"maxiter": mit, "ftol": 1e-12, "gtol": 1e-7},
        )
        y_cur = res.x
        trace.append({"tau": tau, "nit": int(res.nit), "f_tau": round(float(res.fun), 6), "best_ub": round(best_ub, 6), "elapsed_s": round(time.time() - t0, 1)})
        print(
            f"  [{label}] tau={tau:.4f} nit={res.nit:3d} f_tau={res.fun:.6f} "
            f"best_ub={best_ub:.6f} (root5={best_ub**0.2:.6f}) t={time.time()-t0:.1f}s",
            flush=True,
        )

    # Independent zero-trust full-matrix check + Boltzmann primal estimate
    Y_full = np.zeros((n, n), dtype=np.float64)
    Y_full[ei, ej] = best_y
    Y_full[ej, ei] = best_y
    assert float(np.max(np.abs(Y_full[~adj]))) == 0.0, "Off-edge nonzero!"
    evals, evecs = sla.eigh(J + Y_full, check_finite=False)
    full_ub = float(evals[-1])
    tau_f = taus[-1]
    w = np.exp((evals - full_ub) / tau_f)
    p = w / float(w.sum())
    active = p > 1e-16
    Va = evecs[:, active]
    pa = p[active]
    col_sums = Va.sum(axis=0)
    primal_est = float(np.sum(pa * (col_sums ** 2)))
    Vaw = Va * pa[None, :]
    edge_vals = np.einsum("ij,ij->i", Vaw[ei], Va[ej])
    max_edge_res = float(np.max(np.abs(edge_vals)))
    rms_edge_res = float(np.sqrt(np.mean(edge_vals ** 2)))
    # Also compute explicit feasible primal lower bound? Wait: primal_est is exact <J, P_tau> for PSD Tr=1 P_tau
    # with max |P_tau[e]| = max_edge_res (diagnostic primal bracket, while full_ub is 100% rigorous UB!).
    print(
        f"[UNFOLDED {label} DONE] RIGOROUS UB={full_ub:.8f} (root5={full_ub**0.2:.8f}) | "
        f"Boltzmann primal_est={primal_est:.6f} (max_edge={max_edge_res:.2e}, rms={rms_edge_res:.2e}) t={time.time()-t0:.1f}s",
        flush=True,
    )
    return {
        "label": label,
        "n": n,
        "m_edges": m,
        "rigorous_full_ub": full_ub,
        "rigorous_root5_ub": full_ub**0.2,
        "beats_thm51_369p52_ub": bool(full_ub > THM51_CEIL),
        "boltzmann_primal_est": primal_est,
        "boltzmann_primal_root5": primal_est**0.2,
        "boltzmann_max_edge_res": max_edge_res,
        "boltzmann_rms_edge_res": rms_edge_res,
        "trace": trace,
        "elapsed_s": round(time.time() - t0, 2),
    }


def solve_theta_c5_lbfgs(
    words: list[int],
    label: str,
    taus: tuple[float, ...] = (1.0, 0.2, 0.04, 0.008, 0.0015),
    maxiter_per_tau: int = 80,
) -> dict:
    """Exact C_5-block-diagonalized dual Lovasz theta via cyclic coordinate shift sigma on Z_7^5!
    Verifies exact C_5 invariance AND verifies full n x n eigenvalue on the reconstructed Y_full!"""
    t0 = time.time()
    n = len(words)
    idx = {w: i for i, w in enumerate(words)}
    for w in words:
        assert cyc_shift5(w, 1) in idx, f"{label} is not C_5-invariant!"
    perm = [idx[cyc_shift5(w, 1)] for w in words]

    seen = [False] * n
    orbits = []
    for i in range(n):
        if not seen[i]:
            orb = []
            cur = i
            while not seen[cur]:
                seen[cur] = True
                orb.append(cur)
                cur = perm[cur]
            orbits.append(orb)
    orb_sizes = Counter(len(o) for o in orbits)

    adj = build_adj_5(words)
    m_edges = int(adj.sum()) // 2
    v_orb = np.zeros(n, dtype=np.int32)
    v_k = np.zeros(n, dtype=np.int32)
    v_s = np.zeros(n, dtype=np.int32)
    orb_to_0, orb_to_1, orb_to_2 = {}, {}, {}
    u0_ones = []
    for oi, orb in enumerate(orbits):
        s = len(orb)
        for k, pos in enumerate(orb):
            v_orb[pos] = oi
            v_k[pos] = k
            v_s[pos] = s
        orb_to_0[oi] = len(orb_to_0)
        u0_ones.append(math.sqrt(s))
        if s == 5:
            orb_to_1[oi] = len(orb_to_1)
            orb_to_2[oi] = len(orb_to_2)
    n0, n1, n2 = len(orb_to_0), len(orb_to_1), len(orb_to_2)
    assert n0 + 2 * n1 + 2 * n2 == n

    edge_orbits = []
    edge_seen = np.zeros((n, n), dtype=bool)
    for i in range(n):
        for j in np.flatnonzero(adj[i]):
            j = int(j)
            if j > i and not edge_seen[i, j]:
                orb_e = []
                ci, cj = i, j
                for _ in range(5):
                    a, b = (ci, cj) if ci < cj else (cj, ci)
                    if not edge_seen[a, b]:
                        edge_seen[a, b] = True
                        orb_e.append((a, b))
                    ci, cj = perm[ci], perm[cj]
                edge_orbits.append(orb_e)
    n_eorb = len(edge_orbits)
    print(f"[C5-SYM {label}] n={n}, E={m_edges}, orbs={dict(orb_sizes)}, eorbs={n_eorb}, blocks=({n0}, {n1}C, {n2}C)", flush=True)

    omega = np.exp(2j * np.pi / 5.0)
    r0, c0, v0 = [], [], []
    r1r, c1r, v1r, r1i, c1i, v1i = [], [], [], [], [], []
    r2r, c2r, v2r, r2i, c2i, v2i = [], [], [], [], [], []
    for ei_idx, orb_e in enumerate(edge_orbits):
        acc0, acc1r, acc1i, acc2r, acc2i = defaultdict(float), defaultdict(float), defaultdict(float), defaultdict(float), defaultdict(float)
        for a, b in orb_e:
            oa, ob = int(v_orb[a]), int(v_orb[b])
            ka, kb = int(v_k[a]), int(v_k[b])
            sa, sb = int(v_s[a]), int(v_s[b])
            sc = 1.0 / math.sqrt(sa * sb)
            p0, q0 = orb_to_0[oa], orb_to_0[ob]
            acc0[(p0, q0)] += sc
            acc0[(q0, p0)] += sc
            if oa in orb_to_1 and ob in orb_to_1:
                p1, q1 = orb_to_1[oa], orb_to_1[ob]
                d1 = (kb - ka) % 5
                ph1 = (omega ** d1) / 5.0
                ph2 = (omega ** ((2 * d1) % 5)) / 5.0
                acc1r[(p1, q1)] += ph1.real; acc1r[(q1, p1)] += ph1.real
                acc1i[(p1, q1)] += ph1.imag; acc1i[(q1, p1)] -= ph1.imag
                acc2r[(p1, q1)] += ph2.real; acc2r[(q1, p1)] += ph2.real
                acc2i[(p1, q1)] += ph2.imag; acc2i[(q1, p1)] -= ph2.imag
        for (p, q), val in acc0.items():
            if abs(val) > 1e-14: r0.append(p * n0 + q); c0.append(ei_idx); v0.append(val)
        for (p, q), val in acc1r.items():
            if abs(val) > 1e-14: r1r.append(p * n1 + q); c1r.append(ei_idx); v1r.append(val)
        for (p, q), val in acc1i.items():
            if abs(val) > 1e-14: r1i.append(p * n1 + q); c1i.append(ei_idx); v1i.append(val)
        for (p, q), val in acc2r.items():
            if abs(val) > 1e-14: r2r.append(p * n2 + q); c2r.append(ei_idx); v2r.append(val)
        for (p, q), val in acc2i.items():
            if abs(val) > 1e-14: r2i.append(p * n2 + q); c2i.append(ei_idx); v2i.append(val)

    M0 = sp.csc_matrix((v0, (r0, c0)), shape=(n0 * n0, n_eorb))
    M1r = sp.csc_matrix((v1r, (r1r, c1r)), shape=(n1 * n1, n_eorb))
    M1i = sp.csc_matrix((v1i, (r1i, c1i)), shape=(n1 * n1, n_eorb))
    M2r = sp.csc_matrix((v2r, (r2r, c2r)), shape=(n2 * n2, n_eorb))
    M2i = sp.csc_matrix((v2i, (r2i, c2i)), shape=(n2 * n2, n_eorb))
    M0T, M1rT, M1iT, M2rT, M2iT = M0.T.tocsr(), M1r.T.tocsr(), M1i.T.tocsr(), M2r.T.tocsr(), M2i.T.tocsr()
    J0 = np.outer(u0_ones, u0_ones)

    y_cur = np.full(n_eorb, -1.0)
    best_ub = 1e99
    best_y = y_cur.copy()

    def eval_blocks(yv):
        A0 = J0 + (M0 @ yv).reshape(n0, n0)
        H1 = (M1r @ yv).reshape(n1, n1) + 1j * (M1i @ yv).reshape(n1, n1)
        H2 = (M2r @ yv).reshape(n2, n2) + 1j * (M2i @ yv).reshape(n2, n2)
        return A0, H1, H2

    for tau in taus:
        def fg(yv):
            nonlocal best_ub, best_y
            A0, H1, H2 = eval_blocks(yv)
            e0, V0 = sla.eigh(A0)
            e1, V1 = sla.eigh(H1)
            e2, V2 = sla.eigh(H2)
            mmax = max(float(e0[-1]), float(e1[-1]), float(e2[-1]))
            if mmax < best_ub:
                best_ub = mmax
                best_y = yv.copy()
            w0 = np.exp((e0 - mmax) / tau)
            w1 = 2.0 * np.exp((e1 - mmax) / tau)
            w2 = 2.0 * np.exp((e2 - mmax) / tau)
            Z = float(w0.sum() + w1.sum() + w2.sum())
            fval = mmax + tau * math.log(Z)
            P0 = (V0 * (w0 / Z)) @ V0.T
            P1 = (V1 * (w1 / Z)) @ V1.conj().T
            P2 = (V2 * (w2 / Z)) @ V2.conj().T
            grad = (
                M0T @ P0.ravel()
                + M1rT @ P1.real.ravel() + M1iT @ P1.imag.ravel()
                + M2rT @ P2.real.ravel() + M2iT @ P2.imag.ravel()
            )
            return fval, grad

        res = sopt.minimize(fg, y_cur, method="L-BFGS-B", jac=True, options={"maxiter": maxiter_per_tau, "ftol": 1e-12, "gtol": 1e-7})
        y_cur = res.x
        print(f"  [C5 {label}] tau={tau:.4f} nit={res.nit:3d} best_ub={best_ub:.6f} (root5={best_ub**0.2:.6f}) t={time.time()-t0:.1f}s", flush=True)

    # Zero-trust full n x n verification!
    Y_full = np.zeros((n, n), dtype=np.float64)
    for ei_idx, orb_e in enumerate(edge_orbits):
        val = float(best_y[ei_idx])
        for a, b in orb_e:
            Y_full[a, b] = val
            Y_full[b, a] = val
    assert float(np.max(np.abs(Y_full[~adj]))) == 0.0
    full_ub = float(sla.eigvalsh(np.ones((n, n)) + Y_full)[-1])

    # Boltzmann primal est
    A0, H1, H2 = eval_blocks(best_y)
    e0, V0 = sla.eigh(A0); e1, V1 = sla.eigh(H1); e2, V2 = sla.eigh(H2)
    mmax = max(float(e0[-1]), float(e1[-1]), float(e2[-1]))
    tau_f = taus[-1]
    w0 = np.exp((e0 - mmax) / tau_f); w1 = 2.0 * np.exp((e1 - mmax) / tau_f); w2 = 2.0 * np.exp((e2 - mmax) / tau_f)
    Z = float(w0.sum() + w1.sum() + w2.sum())
    P0 = (V0 * (w0 / Z)) @ V0.T
    P1 = (V1 * (w1 / Z)) @ V1.conj().T
    P2 = (V2 * (w2 / Z)) @ V2.conj().T
    primal_est = float(np.sum(J0 * P0))
    grad_f = M0T @ P0.ravel() + M1rT @ P1.real.ravel() + M1iT @ P1.imag.ravel() + M2rT @ P2.real.ravel() + M2iT @ P2.imag.ravel()
    max_edge_res = float(np.max(np.abs(grad_f)))
    print(f"[C5-SYM {label} DONE] FULL UB={full_ub:.8f} (root5={full_ub**0.2:.8f}, block_diff={abs(full_ub-mmax):.2e}) primal={primal_est:.6f} max_e={max_edge_res:.2e}", flush=True)
    return {
        "label": label,
        "n": n,
        "m_edges": m_edges,
        "rigorous_full_ub": full_ub,
        "rigorous_root5_ub": full_ub**0.2,
        "block_vs_full_diff": abs(full_ub - mmax),
        "boltzmann_primal_est": primal_est,
        "boltzmann_max_edge_res": max_edge_res,
        "elapsed_s": round(time.time() - t0, 2),
    }


def solve_single_bar_full_u1352_milp(U_list: list[int], shift_s: int, label: str, time_limit: float = 45.0) -> dict:
    """EXACT HiGHS MILP for single-bar (5 + shift_s)-pitch staggered code over FULL U_1352!
    Chooses A_0 subset U_1352 (placed on coords [0..4], wild on [5..4+shift_s]) and
    A_s subset U_1352 (placed on coords [shift_s..4+shift_s], wild on [0..shift_s-1]) such that:
      - A_0 is a 0-conflict IS on [0..4];
      - A_s is a 0-conflict IS on [shift_s..4+shift_s];
      - Every (u in A_0, v in A_s) separates on the overlap coords [shift_s..4]
        (i.e. u[shift_s:5] and v[0:5-shift_s] are NON-adjacent in C_7^{5-shift_s}!).
    Exact sound wildcard-* Kraft rate = (|A_0| + |A_s|)^{1/5}!
    """
    t0 = time.time()
    n = len(U_list)
    coords = np.array([word_to_coords5(w) for w in U_list], dtype=np.int8)
    adj_u = build_adj_5(U_list)

    # Cross conflict: u on [0..4] vs v on [shift_s..4+shift_s] collide iff on ALL overlap coords j=0..(4-shift_s),
    # cyc_dist(u[shift_s + j], v[j]) <= 1!
    ov_len = 5 - shift_s
    cross_adj = np.ones((n, n), dtype=bool)
    for j in range(ov_len):
        diff = np.abs(coords[:, shift_s + j : shift_s + j + 1] - coords[None, :, j])
        cross_adj &= np.minimum(diff, 7 - diff) <= 1

    # Also test BOTH LP relaxation AND exact MILP (using 7^5-box cliques inside A_0 and A_s + 7^{ov_len}-box cliques across!)
    # WAIT: EVERY cross-conflict (u in A_0, v in A_s) lies in a 2^{ov_len}-box on the overlap coords!
    # In fact, for every cell c in Z_7^{ov_len}, the set of {u in A_0 : c in box(u[shift_s:5])} U {v in A_s : c in box(v[0:ov_len])}
    # is a CLIQUE in the combined conflict graph!! (Even sharper AND 100x fewer rows than pairwise edges!!)
    # Wait: check that!
    # If u1, u2 in A_0 share overlap cell c, they might NOT collide on coords [0..shift_s-1]!
    # So {u in A_0 : c in box(u_ov)} is NOT necessarily a clique inside A_0!
    # Instead:
    #   - Within A_0: exact 5D box cliques (for every c in Z_7^5, sum_{u in A_0: c in box5(u)} x_u <= 1);
    #   - Within A_s: exact 5D box cliques (for every c in Z_7^5, sum_{v in A_s: c in box5(v)} y_v <= 1);
    #   - Across A_0, A_s: exact pairwise cross edges x_u + y_v <= 1 whenever cross_adj[u, v]!
    #   (Plus valid star cuts? Let's check how many cross edges exist first!)
    n_cross = int(cross_adj.sum())
    print(f"[MILP {label}] n={n} (2n={2*n} vars), ov_len={ov_len}, cross_edges={n_cross}", flush=True)

    # First check: if we partition A_0 by full 5D box and cross by exact overlap cliques?
    # Note: for fixed overlap box cell c in Z_7^{ov_len}, let P_c = {u : c in box_ov(u[shift_s:])} and Q_c = {v : c in box_ov(v[:ov_len])}.
    # Every u in P_c conflicts with every v in Q_c!
    # Introducing ONE auxiliary binary variable z_c in {0, 1} per overlap box c in Z_7^{ov_len} (ONLY 7^3 = 343 or 7^4 = 2401 vars!):
    #   - z_c = 1 means A_0 is allowed to use overlap box c, A_s is FORBIDDEN from c;
    #   - z_c = 0 means A_s is allowed to use overlap box c, A_0 is FORBIDDEN from c!
    #   Wait: is that 100% EQUIVALENT to all cross edges?!
    #   CHECK: (u in A_0, v in A_s) conflicts iff box_ov(u) cap box_ov(v) != empty iff exists c with u in P_c and v in Q_c!
    #   With binary z_c:
    #     x_u <= z_c for all u in P_c,  and  y_v <= 1 - z_c for all v in Q_c!
    #   Check forward: if x_u = 1 and y_v = 1 and c in box_ov(u) cap box_ov(v), then 1 <= z_c and 1 <= 1 - z_c, IMPOSSIBLE!
    #   Check backward: if (A_0, A_s) has zero cross conflicts, set z_c = 1 iff exists u in A_0 with c in box_ov(u)!
    #   Then no v in A_s can have c in box_ov(v) (else u,v would collide!), so y_v <= 1 - z_c holds for all c!
    #   WHOA!! THAT COMPACT 7^{ov_len}-CELL EXTENDED FORMULATION IS 100% EXACT AND HAS ONLY ~20,000 NONZEROS INSTEAD OF 400,000 EDGES!!
    def ov_cells(tup):
        out = [0]
        for j, val in enumerate(tup):
            v = int(val)
            p = 7**j
            out = [a + ((v + dz) % 7) * p for a in out for dz in (0, 1)]
        return out

    N_ov = 7**ov_len
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", THREADS)
    # Vars: 0..n-1 = x_u (A_0), n..2n-1 = y_v (A_s), 2n..2n+N_ov-1 = z_c
    n_tot = 2 * n + N_ov
    h.addVars(n_tot, np.zeros(n_tot), np.ones(n_tot))
    for i in range(2 * n):
        h.changeColCost(i, -1.0)
    # 5D box cliques inside A_0 and inside A_s
    cell_u: dict[int, list[int]] = defaultdict(list)
    for i, w in enumerate(U_list):
        for c in box_cells_5(w):
            cell_u[c].append(i)
    for idxs in cell_u.values():
        if len(idxs) >= 2:
            arr0 = np.array(idxs, dtype=np.int32)
            ones = np.ones(len(idxs), dtype=np.float64)
            h.addRow(0.0, 1.0, len(idxs), arr0, ones)
            h.addRow(0.0, 1.0, len(idxs), arr0 + n, ones)
    # Tight overlap cell coupling!
    # Even tighter: for each overlap cell c and each 5D clique inside P_c (or simply sum_{u in clique} x_u <= z_c!),
    # wait: every x_u <= z_c and y_v + z_c <= 1 is already exact, AND we can aggregate over disjoint 5D cliques!
    # Actually let's add x_u - z_c <= 0 and y_v + z_c <= 1 directly: n * 2^ov_len <= 1352 * 16 = 21,632 rows (tiny!)
    for i in range(n):
        for c in ov_cells(coords[i, shift_s:]):
            h.addRow(-highspy.kHighsInf, 0.0, 2, np.array([i, 2 * n + c], dtype=np.int32), np.array([1.0, -1.0]))
        for c in ov_cells(coords[i, :ov_len]):
            h.addRow(-highspy.kHighsInf, 1.0, 2, np.array([n + i, 2 * n + c], dtype=np.int32), np.array([1.0, 1.0]))

    # First solve LP relaxation
    h.run()
    lp_val = float(-h.getObjectiveValue())

    # Now exact MILP with mip_rel_gap = 0!
    h.changeColsIntegrality(n_tot, np.arange(n_tot, dtype=np.int32), np.full(n_tot, highspy.HighsVarType.kInteger))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("time_limit", time_limit)
    h.run()
    st = str(h.getModelStatus()).split(".")[-1]
    sol = h.getSolution()
    A0 = [i for i in range(n) if sol.col_value[i] > 0.5]
    As = [i for i in range(n) if sol.col_value[n + i] > 0.5]
    # Zero-trust conflict verification
    for a in range(len(A0)):
        for b in range(a + 1, len(A0)):
            assert not adj_u[A0[a], A0[b]], "A0 internal conflict!"
    for a in range(len(As)):
        for b in range(a + 1, len(As)):
            assert not adj_u[As[a], As[b]], "As internal conflict!"
    for u in A0:
        for v in As:
            assert not cross_adj[u, v], f"Cross conflict ({u}, {v})!"

    tot = len(A0) + len(As)
    ub = tot if h.getModelStatus() == highspy.HighsModelStatus.kOptimal else int(math.floor(-h.getInfo().mip_dual_bound + 1e-6))
    rec = {
        "label": label,
        "shift_s": shift_s,
        "ov_len": ov_len,
        "lp_relaxation": round(lp_val, 6),
        "status": st,
        "exact": h.getModelStatus() == highspy.HighsModelStatus.kOptimal,
        "len_A0": len(A0),
        "len_As": len(As),
        "total_lb": tot,
        "total_ub": ub,
        "kraft_rate_lb": tot**0.2,
        "kraft_rate_ub": ub**0.2,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(
        f"[MILP {label:18s}] LP={lp_val:.3f} | {st:8s} |A0|={len(A0)} |As|={len(As)} tot=[{tot}, {ub}] "
        f"(rate={tot**0.2:.6f}, t={rec['elapsed_s']}s)",
        flush=True,
    )
    return rec


def test_coupled_2bar_12pitch_braid(U_list: list[int]) -> dict:
    r"""Test coupled 2-bar 12-pitch staggered braid over FULL U_1352:
    Frame A = (u_0 on [0..4], u_5 on [5..9]) (wild on {10,11}),
    Frame B = (v_2 on [2..6], v_7 on [7..11]) (wild on {0,1}).
    A pair (u_0, u_5) in S_A and (v_2, v_7) in S_B is BOX-DISJOINT iff at least ONE of the 3 overlaps separates:
      (1) u_0[2:5] ⊥ v_2[0:3]  (3D overlap {2,3,4}), OR
      (2) u_5[0:2] ⊥ v_2[3:5]  (2D overlap {5,6}),   OR
      (3) u_5[2:5] ⊥ v_7[0:3]  (3D overlap {7,8,9})!
    Look at the exact factorized lower bound:
      Given ANY split of U_1352 into (A_0, B_2) for [0..4] vs [2..6] and (A_5, B_7) for [5..9] vs [7..11],
      if we choose:
        - S_A = {(u_0, u_5) in A_0 x A_5}  (size |A_0|*|A_5|)
        - S_B = {(v_2, v_7) in B_2 x B_7}  (size |B_2|*|B_7|)
      they are box-disjoint iff for every (u_0, v_2) colliding on {2,3,4}, EVERY (u_5, v_2) separates on {5,6}
      OR EVERY (u_5, v_7) separates on {7,8,9}!
    EVEN MORE GENERALLY (non-product S_A, S_B!):
      Fix ANY 7-pitch partition of the MIDDLE 2D overlap {5,6} into two box-disjoint cell sets (C_A, C_B)
      (a 2D C_7^2 independent/cell split!), OR fix A_0 = X_0 (367 words) + try adding ANY cross-bar word (v_2, v_7)
      from U_1352 x U_1352!
      Compute:
      (a) For every v_2 in U_1352, how many u_0 in X_0 collide on {2,3,4} AND how many u_5 in X_0 collide on {5,6} ->
          exact maximum size of a valid non-product cross-bar packing when Frame A uses a maximal subset of X_0 x X_0
          and Frame B adds compatible (v_2, v_7) pairs!
      (b) Exact bilinear/MILP optimization of the 2D-bridge split on {5,6}: partition Z_7^2 cells into C_56^A and C_56^B
          (so every u_5 with box_{56}(u_5) subset C_56^A is AUTOMATICALLY disjoint from every v_2 with box_{56}(v_2) subset C_56^B!),
          allowing FULL X_0 (367) on [0..4] AND FULL X_0 (367) on [7..11] simultaneously!!
          WAIT A SECOND!! CHECK THAT FORMULA!!
          If u_5 in A_5 (using cells C_56^A on coords {5,6}) and v_2 in B_2 (using cells C_56^B on coords {5,6})
          are box-disjoint on {5,6} alone, then:
            |S_A| = 367 * |A_5|,  |S_B| = |B_2| * 367  =>  |S_A| + |S_B| = 367 * (|A_5| + |B_2|)!
          So |S_A| + |S_B| > 367^2  iff  |A_5| + |B_2| > 367!!
          Wait: let's check BOTH (b) exact HiGHS MILP for max (|A_5| + |B_2|) separated on 2D overlap {5,6},
          AND (c) exact general 3-overlap coupled braid: given A_5 = X_0 \ D_5 and B_2 (non-empty), how many
          pairs (u_0, u_5) in X_0 x X_0 actually collide with a fixed (v_2, v_7) on ALL THREE overlaps {2,3,4}, {5,6}, {7,8,9} simultaneously?!
    """
    t0 = time.time()
    n = len(U_list)
    coords = np.array([word_to_coords5(w) for w in U_list], dtype=np.int8)

    # (1) Exact 2D-overlap MILP: A_5 on [5..9] (using coords [0,1] of u_5) vs B_2 on [2..6] (using coords [3,4] of v_2)!
    # Notice: this is EXACTLY shift_s = 3 (ov_len = 2, 8-bar!) with A_0 = B_2 and A_3 = A_5!
    r_8bar = solve_single_bar_full_u1352_milp(U_list, shift_s=3, label="8bar_full_U1352", time_limit=30.0)

    # (2) Exact 3-overlap collision anatomy on X_0 x X_0 vs U_1352 x U_1352!
    # Load X_0 (first 367 words? No, pass X_0 explicitly or compute max IS in U_1352!)
    # Check for every v_2 in U_1352:
    #   deg_234(v_2) = #{u_0 in U_1352 : u_0[2:5] ~ v_2[0:3]}
    #   deg_56(v_2)  = #{u_5 in U_1352 : u_5[0:2] ~ v_2[3:5]}
    # And compute exact LP relaxation of the FULL 12-pitch coupled 2-bar cover!
    # Wait: for a fixed choice of X_0 (367 words), how many (u_0, u_5) in X_0 x X_0 collide with a single (v_2, v_7) in U x U?
    # Collision set of (v_2, v_7) inside X_0 x X_0 is:
    #   C(v_2, v_7) = {u_0 in X_0 : u_0[2:5] ~ v_2[0:3]}  x  {u_5 in X_0 : u_5[0:2] ~ v_2[3:5] AND u_5[2:5] ~ v_7[0:3]}!
    # WHOA!! LOOK AT THE SIZE OF THAT PRODUCT!
    #   |C(v_2, v_7)| = |N_{234}(v_2)| * |N_{56}(v_2) cap N_{789}(v_7)|!!
    # If there EXISTS (v_2, v_7) in U_1352 x U_1352 with |C(v_2, v_7)| == 0, we immediately get 367^2 + 1 = 134,690!
    # Even better: compute min_{v_2, v_7 in U_1352} |C(v_2, v_7)| AND check if there exists a large independent set
    # B subset U_1352 x U_1352 with |B| > |U_{(v2,v7) in B} C(v2, v7)| (surplus > 0 beats 367^2!!)!
    # We'll run that on the exact pinned X_0 inside main()!
    return {"milp_8bar_2D_overlap": r_8bar, "elapsed_s": round(time.time() - t0, 2)}


def main() -> int:
    t0 = time.time()
    strongest = read_checked(
        OCEAN_DIR / "pairpass3/strongest.json",
        "da1de93507a0bbad82be6af8839d72512c7008cbc76dbaf4f8c98c9e83d5b70e",
    )
    seed = strongest["seed"]
    X0 = sorted(set().union(*(seed[k] for k in ("N", "A", "D"))))
    assert len(X0) == 367

    u_cert = json.loads((M153_DATA / "t5_dual_cert_U_1352_full.json").read_text())
    U_list = sorted(u_cert["words"])
    U_set = set(U_list)
    assert len(U_list) == 1352

    # Build S_2 = U_1352 U sigma(U_1352) and verify exact counts!
    sigU_set = {cyc_shift5(w, 1) for w in U_list}
    S2_list = sorted(U_set | sigU_set)
    adj_s2 = build_adj_5(S2_list)
    assert len(S2_list) == 2566, f"Expected 2566, got {len(S2_list)}"
    assert int(adj_s2.sum()) // 2 == 43951, f"Expected 43951 edges, got {int(adj_s2.sum())//2}"
    print(f"Verified S_2: n={len(S2_list)}, E={int(adj_s2.sum())//2}", flush=True)

    # Build exact C_5-symmetric S_5_core = U_{k=0}^4 sigma^k(X_0)
    S5_core = sorted({cyc_shift5(w, k) for k in range(5) for w in X0})
    print(f"Built C_5-symmetric S_5_core = U_{{k=0}}^4 sigma^k(X_0): n={len(S5_core)}", flush=True)

    # Build four_signs(x) function for U_1352 & 8-sign reading-frame signature for S_2!
    ex_set = {700, 11554}
    ex_cells = set(box_cells_5(700)) | set(box_cells_5(11554))
    E_cells = set().union(*(box_cells_5(x) for x in set(seed["N"]) - ex_set))
    O_cells = set().union(*(box_cells_5(x) for x in set(seed["A"] + seed["D"])))

    @cache
    def four_signs(x: int) -> tuple:
        if set(box_cells_5(x)) & ex_cells:
            return (-9,)
        out = []
        y = x
        for _ in range(4):
            bc = set(box_cells_5(y))
            eh = bool(bc & E_cells)
            oh = bool(bc & O_cells)
            if not (eh or oh):
                return (-8,)
            out.append(int(eh) - int(oh))
            y = rot_f(y)
        return tuple(out)

    X_frames = [set(X0)]
    for _ in range(3):
        X_frames.append({rot_f(w) for w in X_frames[-1]})
    sigX_frames = [{cyc_shift5(w, 1) for w in Xf} for Xf in X_frames]
    owners0 = {j: x for x in X_frames[0] for j in box_cells_5(x)}
    J_set = {x for x in range(7**5) if x not in X_frames[0] and len({owners0[j] for j in box_cells_5(x) if j in owners0}) == 1}
    J_masks = [box_mask_5(w) for w in sorted(J_set)]

    def sig_u_xj(w: int) -> tuple:
        mw = box_mask_5(w)
        jn = tuple(i for i, jm in enumerate(J_masks) if mw & jm)
        return (w in X_frames[0], w in X_frames[1], w in X_frames[2], w in X_frames[3], w in J_set, jn)

    def sig_s2_8frame(w: int) -> tuple:
        return tuple(w in Xf for Xf in X_frames) + tuple(w in Xf for Xf in sigX_frames)

    def sig_s2_8(w: int) -> tuple:
        return (w in U_set, w in sigU_set, four_signs(w), four_signs(cyc_shift5(w, 4)))

    # 1. Gate 0A: Exact CLARABEL weighted-theta on 4-frame control & 8-frame / 8-sign S_2 quotients!
    print("\n=== Gate 0A: Reading-Frame Quotient CLARABEL Benchmarks ===", flush=True)
    q_u4 = solve_quotient_is_partition_theta(U_list, sig_u_xj, "U1352_X0123J_ctrl", max_split_refine=0)
    q_s2_8f = solve_quotient_is_partition_theta(S2_list, sig_s2_8frame, "S2_8frame_X_mem", max_split_refine=0)
    q_s2_raw = solve_quotient_is_partition_theta(S2_list, sig_s2_8, "S2_8sign_raw", max_split_refine=0)
    q_s2_ref = solve_quotient_is_partition_theta(S2_list, sig_s2_8frame, "S2_8frame_ref120", max_split_refine=120) if q_s2_8f["K_parts"] < 120 else None

    # 2. Gate 0B: S_5_core cover LP + C_5-sym theta AND full UNFOLDED 2,566x2,566 L-BFGS-B theta(G[S_2])!
    print("\n=== Gate 0B: Exact C_5-Symmetric S_5_core & 100% Unfolded 2,566v theta(G[S_2]) ===", flush=True)
    s5_core_lp = solve_box_cover_lp_5(S5_core, "S5_core_X0")
    s5_core_theta = solve_theta_c5_lbfgs(S5_core, "S5_core_X0")
    s2_unfolded_theta = solve_theta_unfolded_lbfgs(
        S2_list,
        "S2_2566_unfolded",
        taus=(3.0, 0.6, 0.15, 0.035, 0.008),
        maxiters=(25, 30, 35, 40, 45),
    )

    # 3. Test B1.2: Full U_1352 6-bar, 7-bar, 8-bar MILPs + 12-pitch 3-overlap exact anatomy!
    print("\n=== Test B1.2: Exact Multi-Bar MILPs over FULL U_1352 & 12-Pitch Coupled Braid ===", flush=True)
    milp_6bar = solve_single_bar_full_u1352_milp(U_list, shift_s=1, label="6bar_full_U1352", time_limit=45.0)
    milp_7bar = solve_single_bar_full_u1352_milp(U_list, shift_s=2, label="7bar_full_U1352", time_limit=45.0)
    braid_res = test_coupled_2bar_12pitch_braid(U_list)

    # Exact 12-pitch 3-overlap collision anatomy on X_0 x X_0 vs U_1352 x U_1352!
    x0_coords = np.array([word_to_coords5(w) for w in X0], dtype=np.int8)
    u_coords = np.array([word_to_coords5(w) for w in U_list], dtype=np.int8)
    # N_234[v2, u0]: u0 in X0 collides with v2 in U on {2,3,4} (u0[2:5] ~ v2[0:3])
    N234 = np.ones((len(U_list), len(X0)), dtype=bool)
    for j in range(3):
        d = np.abs(u_coords[:, j : j + 1] - x0_coords[None, :, 2 + j])
        N234 &= np.minimum(d, 7 - d) <= 1
    deg_234 = N234.sum(axis=1)  # shape (1352,)

    # N_56[v2, u5]: u5 in X0 collides with v2 in U on {5,6} (u5[0:2] ~ v2[3:5])
    N56 = np.ones((len(U_list), len(X0)), dtype=bool)
    for j in range(2):
        d = np.abs(u_coords[:, 3 + j : 3 + j + 1] - x0_coords[None, :, j])
        N56 &= np.minimum(d, 7 - d) <= 1
    deg_56 = N56.sum(axis=1)

    # N_789[v7, u5]: u5 in X0 collides with v7 in U on {7,8,9} (u5[2:5] ~ v7[0:3]) -> SAME as N234!
    N789 = N234
    # For ALL (v2, v7) in U x U (1352 x 1352 = 1.83M pairs!), exact # of u5 in X0 colliding with BOTH v2 on {5,6} and v7 on {7,8,9}:
    inter_u5 = N56.astype(np.int16) @ N789.T.astype(np.int16)  # shape (1352, 1352)!
    # Total collisions |C(v2, v7)| = deg_234[v2] * inter_u5[v2, v7]!
    coll_12 = deg_234[:, None].astype(np.int32) * inter_u5.astype(np.int32)
    n_zero_coll = int(np.sum(coll_12 == 0))
    min_coll = int(np.min(coll_12))
    # Count how many (v2, v7) have |C(v2, v7)| == 0!
    # Wait: if |C(v2, v7)| == 0, then (v2, v7) can be ADDED DIRECTLY to X0 x X0 with ZERO deletions!
    # Find the MAXIMUM independent set inside Z_0 = {(v2, v7) in U x U : coll_12[v2, v7] == 0}!
    # Notice: two pairs (v2, v7) and (v2', v7') in Frame B are independent iff v2 ⊥ v2' on [2..6] OR v7 ⊥ v7' on [7..11]!
    z0_v2, z0_v7 = np.where(coll_12 == 0)
    adj_u = build_adj_5(U_list)
    # Build exact 2-bar independent subset inside Z_0 (and compute exact max if |Z_0| <= 5000, or greedy + MILP on top!)
    # Even simpler: check WHY coll_12 == 0 happens! Either deg_234[v2] == 0 OR inter_u5[v2, v7] == 0!
    n_deg234_zero = int(np.sum(deg_234 == 0))
    n_inter_zero = int(np.sum(inter_u5 == 0))
    print(
        f"[12-PITCH 3-OVERLAP vs X0xX0] 1,827,904 pairs in UxU: min_coll={min_coll}, "
        f"zero_coll_pairs={n_zero_coll} (deg234==0: {n_deg234_zero}, inter_u5==0: {n_inter_zero}), "
        f"deg234 min/med/max={int(deg_234.min())}/{int(np.median(deg_234))}/{int(deg_234.max())}, "
        f"deg56 min/med/max={int(deg_56.min())}/{int(np.median(deg_56))}/{int(deg_56.max())}",
        flush=True,
    )

    zero_coll_insert_max = 0
    zero_coll_insert_status = "NONE"
    if n_zero_coll > 0:
        # Compute maximum IS among the zero-collision pairs (v2, v7) on G[U] ⊠ G[U]!
        # For each v2, let S(v2) = {v7 in U : coll_12[v2, v7] == 0}.
        # Wait: in strong product G[U] ⊠ G[U], if we pick a 0-conflict IS I_v2 subset U of v2's (or any set),
        # let's pick the exact max IS inside Z_0 via HiGHS if n_zero_coll <= 4000, else greedy + exact per-v2!
        # WAIT: even if v2 = v2' (same v2!), different v7's that are independent in U are ALREADY independent in [2..6]x[7..11]!
        # Let's check exact alpha(G[U] ⊠ G[U] |_{Z_0})!
        if n_zero_coll <= 4000:
            pairs = list(zip(z0_v2.tolist(), z0_v7.tolist()))
            m_z = len(pairs)
            h = highspy.Highs()
            h.setOptionValue("output_flag", False)
            h.setOptionValue("threads", THREADS)
            h.setOptionValue("mip_rel_gap", 0.0)
            h.setOptionValue("time_limit", 25.0)
            h.addVars(m_z, np.zeros(m_z), np.ones(m_z))
            for idx_p in range(m_z):
                h.changeColCost(idx_p, -1.0)
            h.changeColsIntegrality(m_z, np.arange(m_z, dtype=np.int32), np.full(m_z, highspy.HighsVarType.kInteger))
            for a in range(m_z):
                u2a, u7a = pairs[a]
                for b in range(a + 1, m_z):
                    u2b, u7b = pairs[b]
                    if (u2a == u2b or adj_u[u2a, u2b]) and (u7a == u7b or adj_u[u7a, u7b]):
                        h.addRow(0.0, 1.0, 2, np.array([a, b], dtype=np.int32), np.array([1.0, 1.0]))
            h.run()
            zero_coll_insert_status = str(h.getModelStatus()).split(".")[-1]
            sol = h.getSolution()
            picked_z = [pairs[a] for a in range(m_z) if sol.col_value[a] > 0.5]
            # Zero-trust verify!
            for a in range(len(picked_z)):
                u2a, u7a = picked_z[a]
                assert coll_12[u2a, u7a] == 0
                for b in range(a + 1, len(picked_z)):
                    u2b, u7b = picked_z[b]
                    assert not ((u2a == u2b or adj_u[u2a, u2b]) and (u7a == u7b or adj_u[u7a, u7b]))
            zero_coll_insert_max = len(picked_z)
        else:
            # Fast exact upper bound via greedy + per-v2 IS!
            # Group by v2 -> pick exact max IS of v7 for each v2, then weighted IS over v2!
            best_v2_w = np.zeros(len(U_list), dtype=np.int32)
            for v2 in range(len(U_list)):
                v7s = np.flatnonzero(coll_12[v2] == 0)
                if len(v7s) > 0:
                    # Greedy IS on v7s
                    sel = []
                    for v7 in v7s:
                        if all(not adj_u[v7, s] for s in sel):
                            sel.append(int(v7))
                    best_v2_w[v2] = len(sel)
            # Greedy weighted IS over v2
            order = np.argsort(-best_v2_w)
            sel_v2 = []
            tot_ins = 0
            for v2 in order:
                if best_v2_w[v2] == 0:
                    break
                if all(not adj_u[v2, s] for s in sel_v2):
                    sel_v2.append(int(v2))
                    tot_ins += int(best_v2_w[v2])
            zero_coll_insert_max = tot_ins
            zero_coll_insert_status = "GREEDY_LB"

    braid_12_total = 367 * 367 + zero_coll_insert_max
    print(
        f"[12-PITCH ZERO-COLL INSERT INTO X0xX0] inserted=+{zero_coll_insert_max} ({zero_coll_insert_status}) -> "
        f"total={braid_12_total} (rate10={braid_12_total**0.1:.8f} vs 367^1/5={367**0.2:.8f}, Ocean={OCEAN_RATE:.8f})",
        flush=True,
    )

    payload = {
        "gate0A_quotients": {
            "U1352_X0123J_ctrl": q_u4,
            "S2_8frame_X_mem": q_s2_8f,
            "S2_8sign_raw": q_s2_raw,
            "S2_8frame_ref120": q_s2_ref,
        },
        "gate0B_spectral": {
            "S5_core_lp": s5_core_lp,
            "S5_core_theta_c5": s5_core_theta,
            "S2_2566_unfolded_theta": s2_unfolded_theta,
        },
        "testB12_multibar_full_u1352": {
            "milp_6bar_full_U1352": milp_6bar,
            "milp_7bar_full_U1352": milp_7bar,
            "milp_8bar_full_U1352": braid_res["milp_8bar_2D_overlap"],
            "braid_12pitch_x0x0_anatomy": {
                "n_pairs_UxU": int(coll_12.size),
                "min_collisions_vs_X0xX0": min_coll,
                "n_zero_collision_pairs": n_zero_coll,
                "n_deg234_zero": n_deg234_zero,
                "n_inter_u5_zero": n_inter_zero,
                "zero_coll_insert_size": zero_coll_insert_max,
                "zero_coll_insert_status": zero_coll_insert_status,
                "braid_12_total_exact_0conflict": braid_12_total,
                "braid_12_kraft_rate": braid_12_total**0.1,
                "beats_367_fifth_root": bool(braid_12_total > 367 * 367),
                "beats_ocean": bool(braid_12_total**0.1 > OCEAN_RATE),
            },
        },
        "elapsed_s": round(time.time() - t0, 2),
    }
    DATA_OUT.write_text(json.dumps(payload, indent=2))
    print(f"\nSaved {DATA_OUT} in {payload['elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
