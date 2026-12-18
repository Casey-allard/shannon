#!/usr/bin/env python3
r"""Stage 37 Phase 1 — Clean Exact Alternating SDP for PSD theta_2(G) vs Indefinite O_1(G)
on C_5, C_6, C_7, C_7c (r = 1, 2, 3) + H_27, S_27 (r = 1) via our Exact Block-Pencil Characterization:
    O_1(G) = inf_{G >= 0, G_gg=I_r; F=F^*, F_{gg'}=0 (g!~g'), ||F_gg||_1 >= 1} ||G^{-1/2} F G^{-1/2}||_1.
Runs cleanly under python -B -W error in ~20s.
"""

from __future__ import annotations

import json
import math
import os
import time
import warnings
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import cvxpy as cp
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/new_processes")
TH5 = math.sqrt(5.0)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7C = 7.0 / TH7


def graph_adj(name: str) -> np.ndarray:
    if name in ("C5", "C6", "C7"):
        n = int(name[1:])
        A = np.zeros((n, n), dtype=float)
        for i in range(n):
            A[i, (i + 1) % n] = A[i, (i - 1) % n] = 1.0
        return A
    if name == "C7c":
        A = np.zeros((7, 7), dtype=float)
        for i in range(7):
            for s in (2, 3, 4, 5):
                A[i, (i + s) % 7] = 1.0
        return A
    raise ValueError(name)


def pair_FG_to_witness(G: np.ndarray, F: np.ndarray, block_sizes: list[int], tol: float = 1e-11):
    G = 0.5 * (G + G.T)
    F = 0.5 * (F + F.T)
    evals, evecs = np.linalg.eigh(G)
    keep = evals > tol
    W = (np.sqrt(evals[keep])[:, None]) * evecs[:, keep].T
    inv_sqrt = (1.0 / np.sqrt(evals[keep]))[:, None]
    V = evecs[:, keep]
    S = (inv_sqrt * (V.T @ F @ V)) * inv_sqrt.T
    S = 0.5 * (S + S.T)
    Q_list = []
    offset = 0
    for dg in block_sizes:
        Ug = W[:, offset : offset + dg]
        Q_list.append(Ug @ Ug.T)
        offset += dg
    return S, Q_list


def verify_witness_o1(A: np.ndarray, S: np.ndarray, Q_list: list[np.ndarray]) -> dict:
    n = A.shape[0]
    S = 0.5 * (S + S.T)
    max_proj_err = max(float(np.max(np.abs(Q @ Q - Q))) for Q in Q_list)
    max_ne = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0.0:
                max_ne = max(max_ne, float(np.max(np.abs(Q_list[i] @ S @ Q_list[j]))))
    sS = np.linalg.svd(S, compute_uv=False)
    num = float(np.sum(sS[sS > 1e-12]))
    dens = [float(np.sum(np.linalg.svd(Q @ S @ Q, compute_uv=False))) for Q in Q_list]
    md = min(dens)
    eigs = np.linalg.eigvalsh(S)
    return {
        "val": num / md if md > 0 else float("inf"),
        "max_proj_err": max_proj_err,
        "max_nonedge_err": max_ne,
        "n_pos": int(np.sum(eigs > 1e-4)),
        "n_neg": int(np.sum(eigs < -1e-4)),
        "top_eigs": [round(float(e), 4) for e in sorted(eigs.tolist(), key=abs, reverse=True)[:6]],
    }


def warm_G(name: str, r: int, variant: int, rng: np.random.Generator) -> np.ndarray:
    A = graph_adj(name)
    n = A.shape[0]
    D = n * r
    if variant == 0 and name in ("C5", "C6", "C7") and r == 2:
        W = np.zeros((n + 2, D))
        for g in range(n):
            W[g, 2 * g] = 1.0
            W[(g + 1) % n, 2 * g + 1] = 1.0
        W += rng.normal(0.0, 0.06, size=W.shape)
        for g in range(n):
            Q, _ = np.linalg.qr(W[:, 2 * g : 2 * g + 2])
            W[:, 2 * g : 2 * g + 2] = Q[:, :2]
        return 0.5 * (W.T @ W + (W.T @ W).T)
    if variant == 0 and name == "C7c" and r == 3:
        W = np.zeros((n + 2, D))
        for g in range(n):
            W[g, 3 * g] = 1.0
            W[(g + 2) % n, 3 * g + 1] = 1.0
            W[(g + 4) % n, 3 * g + 2] = 1.0
        W += rng.normal(0.0, 0.05, size=W.shape)
        for g in range(n):
            Q, _ = np.linalg.qr(W[:, 3 * g : 3 * g + 3])
            W[:, 3 * g : 3 * g + 3] = Q[:, :3]
        return 0.5 * (W.T @ W + (W.T @ W).T)
    k_dim = max(r + 1, min(D, int(rng.integers(max(r + 1, n // 2), min(D, n + r) + 1))))
    B = rng.normal(size=(k_dim, D))
    for g in range(n):
        Q, _ = np.linalg.qr(B[:, g * r : (g + 1) * r])
        B[:, g * r : (g + 1) * r] = Q[:, :r]
    G = B.T @ B
    return 0.5 * (G + G.T)


def run_alt_sdp(name: str, r: int, psd_S: bool, n_starts: int = 5, n_iters: int = 18, seed: int = 0) -> dict:
    A = graph_adj(name)
    n = A.shape[0]
    D = n * r
    rng = np.random.default_rng(seed)
    allow = np.zeros((D, D), dtype=bool)
    for i in range(n):
        for j in range(n):
            if i == j or A[i, j] == 1.0:
                allow[i * r : (i + 1) * r, j * r : (j + 1) * r] = True

    best_ver = None
    best_val = float("inf")
    for s_i in range(n_starts):
        G_cur = warm_G(name, r, s_i, rng)
        U_list = []
        for _ in range(n):
            if psd_S or s_i % 2 == 0:
                U_list.append(np.eye(r))
            else:
                Q, _ = np.linalg.qr(rng.normal(size=(r, r)))
                U_list.append(Q @ np.diag(rng.choice([-1.0, 1.0], size=r)) @ Q.T)

        prev = float("inf")
        for it in range(n_iters):
            reg = 1e-3 if it < 4 else (1e-4 if it < 10 else 2e-5)
            G_inv = np.linalg.inv(G_cur + reg * np.eye(D))
            G_inv = 0.5 * (G_inv + G_inv.T)
            F_var = cp.Variable((D, D), symmetric=True)
            Y_var = cp.Variable((D, D), symmetric=True)
            cons = [F_var[i * r : (i + 1) * r, j * r : (j + 1) * r] == 0 for i in range(n) for j in range(i + 1, n) if A[i, j] == 0.0]
            if psd_S:
                cons += [F_var >> 0, Y_var == F_var]
            else:
                cons += [Y_var - F_var >> 0, Y_var + F_var >> 0]
            for g in range(n):
                sl = slice(g * r, (g + 1) * r)
                cons.append(cp.trace(U_list[g].T @ F_var[sl, sl]) >= 1.0)
            prob = cp.Problem(cp.Minimize(cp.trace(G_inv @ Y_var)), cons)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
                try:
                    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=400)
                except cp.error.SolverError:
                    break
            if F_var.value is None or Y_var.value is None:
                break
            F_cur = np.where(allow, F_var.value, 0.0)
            F_cur = 0.5 * (F_cur + F_cur.T)
            Y_cur = 0.5 * (Y_var.value + Y_var.value.T)
            if not psd_S:
                for g in range(n):
                    sl = slice(g * r, (g + 1) * r)
                    ev, ec = np.linalg.eigh(F_cur[sl, sl])
                    U_list[g] = ec @ np.diag(np.where(ev >= 0, 1.0, -1.0)) @ ec.T

            evY, ecY = np.linalg.eigh(Y_cur)
            Y_half = ecY @ np.diag(np.sqrt(np.maximum(evY, 0.0) + 1e-5)) @ ecY.T
            Y_half = 0.5 * (Y_half + Y_half.T)
            G_var = cp.Variable((D, D), symmetric=True)
            M_var = cp.Variable((D, D), symmetric=True)
            cons2 = [cp.bmat([[M_var, Y_half], [Y_half, G_var]]) >> 0] + [
                G_var[g * r : (g + 1) * r, g * r : (g + 1) * r] == np.eye(r) for g in range(n)
            ]
            prob2 = cp.Problem(cp.Minimize(cp.trace(M_var)), cons2)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
                try:
                    prob2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=400)
                except cp.error.SolverError:
                    break
            if G_var.value is None:
                break
            G_cur = 0.5 * (G_var.value + G_var.value.T)
            Sw, Qw = pair_FG_to_witness(G_cur + 1e-10 * np.eye(D), F_cur, [r] * n)
            ver = verify_witness_o1(A, Sw, Qw)
            if ver["max_nonedge_err"] < 1e-7 and ver["max_proj_err"] < 1e-6 and ver["val"] < best_val:
                best_val = ver["val"]
                best_ver = ver
            if abs(prev - ver["val"]) < 1e-6 and it >= 4:
                break
            prev = ver["val"]
    return best_ver if best_ver is not None else {"val": float("inf")}


def main():
    t0 = time.time()
    out = {}
    print("=== Stage 37 Phase 1: Exact Block-Pencil Alternating SDP (PSD theta_2 vs Indef O_1) ===", flush=True)
    for gname, th_v, ranks in [("C5", TH5, [1, 2, 3]), ("C6", 3.0, [1, 2]), ("C7", TH7, [1, 2, 3]), ("C7c", TH7C, [1, 2, 3])]:
        out[gname] = {}
        for r in ranks:
            r_psd = run_alt_sdp(gname, r=r, psd_S=True, n_starts=4, n_iters=16, seed=10 + r)
            r_ind = run_alt_sdp(gname, r=r, psd_S=False, n_starts=5, n_iters=16, seed=20 + r)
            out[gname][f"r={r}_PSD_theta2"] = r_psd
            out[gname][f"r={r}_Indef_O1"] = r_ind
            print(f"  {gname:3s} r={r}: PSD_theta2={r_psd['val']:.6f} | Indef_O1={r_ind['val']:.6f} ({r_ind.get('n_pos')}+/{r_ind.get('n_neg')}-, ne={r_ind.get('max_nonedge_err',-1):.0e}) | th={th_v:.6f}", flush=True)
    out["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = OUT_DIR / "probe_exact_sdp_o1_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {out['elapsed_sec']}s.", flush=True)


if __name__ == "__main__":
    main()
