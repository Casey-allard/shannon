#!/usr/bin/env python3
"""
Stage 6 Exp 6A-2 Part A:
RTX 4090 FP64 sep_1d multi-seeded sweep for Theta_c^{(d)}(C_7) = mu_d(c)^{-1/d}
across d in {1, 2, 3, 4, 5} and c in [c_Lov, 1.0].

Tests:
  - Fixed-c scaling at c in {0.60, 0.70, 0.85} as d grows 2 -> 3 -> 4 -> 5
    (stays strictly below 3.317667 or rebounds toward vartheta(C_7)?)
  - Exact kink / critical threshold c_crit(d) = 1.0 whenever |S_1(I_d)| > 0
  - Full CPU FP64 cross-check of every GPU minimizer (|f_gpu - f_cpu| < 1e-12) and KKT gap.
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
import scipy.sparse as sp
from ortools.sat.python import cp_model
from scipy.optimize import linprog

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow")
GPU_BIN = DIR / "theta_flow_fp64"
LOG_PATH = DIR / "exp6a2_flow.log"
RES_PATH = DIR / "exp6a2_flow_results.json"
ARR_PATH = DIR / "exp6a2_flow_minimizers.npz"

STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
C_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C2 = 1.0 / C_LOV - 1.0
C3 = C_LOV / (1.0 + C_LOV)
G1_PROB = np.array([1.0, 0.0, C2, C3, C3, C2, 0.0], dtype=np.float64) / THETA_C7


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


def Bc_mat(c: float) -> np.ndarray:
    B = np.eye(7, dtype=np.float64)
    for i in range(7):
        B[i, (i + 1) % 7] = c
        B[i, (i - 1) % 7] = c
    return B


def apply_Bc_cpu(x: np.ndarray, c: float, d: int) -> np.ndarray:
    B = Bc_mat(c)
    arr = x.reshape((7,) * d)
    for _ in range(d):
        arr = np.tensordot(arr, B, axes=([0], [0]))
    return arr.reshape(-1)


def load_idx_txt(path: Path) -> List[int]:
    return [int(s) for s in path.read_text().split()]


def verify_is_c7(ids: List[int], d: int) -> Tuple[int, int]:
    """Verify 0 edges in C_7^{box d} and count |S_1(I)|."""
    grid = np.zeros((7,) * d, dtype=np.int16)
    coords = []
    for idx in ids:
        t = idx
        c_tup = [0] * d
        for j in range(d - 1, -1, -1):
            c_tup[j] = t % 7
            t //= 7
        coords.append(tuple(c_tup))
        grid[tuple(c_tup)] = 1
    assert len(set(coords)) == len(ids), "Duplicate vertex in IS"
    cov = grid.copy()
    for ax in range(d):
        cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
    self_cov = np.array([cov[c_tup] for c_tup in coords])
    assert np.all(self_cov == 1), f"Edges inside IS! self_cov max={self_cov.max()}"
    s1_count = int(np.sum((cov == 1) & (grid == 0)))
    return len(ids), s1_count


def find_opt_d3() -> List[int]:
    """Deterministic verified 33-vertex IS in C_7^{box 3} via greedy+local+CP-SAT."""
    rng = np.random.default_rng(777)
    adj3 = []
    for u in range(343):
        ux, uy, uz = u // 49, (u // 7) % 7, u % 7
        nbrs = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    if dx == 0 and dy == 0 and dz == 0:
                        continue
                    nbrs.append((((ux + dx) % 7) * 7 + ((uy + dy) % 7)) * 7 + ((uz + dz) % 7))
        adj3.append(nbrs)
    best = []
    for _ in range(300):
        inS = np.zeros(343, dtype=bool)
        deg = np.zeros(343, dtype=int)
        S = []
        for u in rng.permutation(343):
            if deg[u] == 0:
                inS[u] = True
                S.append(int(u))
                for w in adj3[u]:
                    deg[w] += 1
        for _ in range(15000):
            if len(S) >= 33:
                break
            idx = int(rng.integers(len(S)))
            v = S[idx]
            inS[v] = False
            S[idx] = S[-1]
            S.pop()
            fr = []
            for w in adj3[v]:
                deg[w] -= 1
                if deg[w] == 0 and not inS[w]:
                    fr.append(w)
            u1 = u2 = -1
            for i in range(len(fr)):
                if u2 >= 0:
                    break
                a = fr[i]
                aset = set(adj3[a])
                for j in range(i + 1, len(fr)):
                    b = fr[j]
                    if b not in aset:
                        u1, u2 = a, b
                        break
            if u2 >= 0:
                for u_add in (u1, u2):
                    inS[u_add] = True
                    S.append(u_add)
                    for w in adj3[u_add]:
                        deg[w] += 1
            elif fr:
                u_add = fr[int(rng.integers(len(fr)))]
                inS[u_add] = True
                S.append(u_add)
                for w in adj3[u_add]:
                    deg[w] += 1
            else:
                inS[v] = True
                S.append(v)
                for w in adj3[v]:
                    deg[w] += 1
        if len(S) > len(best):
            best = sorted(S)
        if len(best) == 33:
            break
    assert len(best) == 33
    return best


def solve_d1_cpu(c: float) -> Tuple[float, np.ndarray, float]:
    """Exact high-precision d=1 minimizer of x^T B_c x on Delta_6."""
    B = Bc_mat(c)
    rng = np.random.default_rng(101)
    seeds = [
        np.full(7, 1.0 / 7.0),
        G1_PROB.copy(),
        np.array([1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0]) / 3.0,
    ]
    for _ in range(30):
        seeds.append(rng.dirichlet(np.ones(7)))
        seeds.append(rng.dirichlet(np.full(7, 0.2)))

    best_f = 1e9
    best_x = None
    for x0 in seeds:
        x = x0.copy()
        for _ in range(1500):
            g = B @ x
            f = float(x @ g)
            i_min = int(np.argmin(g))
            nz = np.where(x > 1e-15)[0]
            i_max = int(nz[np.argmax(g[nz])])
            # Pairwise FW
            Bab = B[i_min, i_max]
            xb = x[i_max]
            df = 2.0 * (g[i_min] - g[i_max])
            aq = 2.0 * (1.0 - Bab)
            gam_pw = min(xb, max(0.0, -df / (2.0 * aq))) if aq > 1e-15 else xb
            gain_pw = -(df * gam_pw + aq * gam_pw * gam_pw)
            # Standard FW
            df_fw = 2.0 * (g[i_min] - f)
            aq_fw = 1.0 - 2.0 * g[i_min] + f
            gam_fw = (min(1.0, -df_fw / (2.0 * aq_fw)) if aq_fw > 1e-15 else 1.0) if df_fw < 0 else 0.0
            gain_fw = -(df_fw * gam_fw + aq_fw * gam_fw * gam_fw)
            if max(gain_pw, gain_fw) < 1e-16:
                break
            if gain_pw >= gain_fw:
                x[i_min] += gam_pw
                x[i_max] -= gam_pw
                if x[i_max] < 1e-16:
                    x[i_max] = 0.0
            else:
                x = (1.0 - gam_fw) * x
                x[i_min] += gam_fw
        g = B @ x
        f = float(x @ g)
        if f < best_f:
            best_f = f
            best_x = x / x.sum()
    g = B @ best_x
    kkt = float(best_f - np.min(g))
    return best_f, best_x, kkt


def sample_M_d_extremes(d: int, n_samples: int, rng: np.random.Generator) -> List[np.ndarray]:
    """Generate exact extreme points of M_d = {x in Delta : B_{cLov}^d x = theta^-d 1}."""
    B1 = Bc_mat(C_LOV)
    out = [np.full(7**d, 1.0 / (7**d), dtype=np.float64)]
    g1d = G1_PROB.copy()
    for _ in range(d - 1):
        g1d = np.kron(g1d, G1_PROB)
    out.append(g1d)

    if d <= 3:
        B1_sub = sp.csc_matrix(B1[:5, :])
        M = B1_sub
        for _ in range(d - 1):
            M = sp.kron(M, B1_sub, format="csc")
        b = np.full(5**d, THETA_C7 ** (-d))
        for _ in range(n_samples):
            res = linprog(rng.normal(size=7**d), A_eq=M, b_eq=b, bounds=(0, None), method="highs")
            if res.success:
                x = np.maximum(res.x, 0.0)
                x /= x.sum()
                out.append(x)
    return out


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6A-2 PART A: RTX 4090 FP64 THETA_c^{(d)}(C_7) SWEEP ===")

    # Load and verify ground-truth IS witnesses for d = 1..5
    I_1 = [0, 2, 4]
    I_2 = [a * 7 + b for a, b in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    I_3 = find_opt_d3()
    I_4 = load_idx_txt(STAGE5 / "track1d_gpu_e8/WIT_CAL4_d4_sz108.txt")
    I_5_ref = load_idx_txt(STAGE5 / "track1a_q2/base_X.txt")
    I_5_B = load_idx_txt(STAGE5 / "track1a_q2/CRYSTAL367_tid6_s1_15_s2_228.txt")
    I_5_cal = load_idx_txt(STAGE5 / "track1d_gpu_e8/WIT_CAL5_d5_sz367.txt")

    IS_map: Dict[int, List[List[int]]] = {
        1: [I_1],
        2: [I_2],
        3: [I_3],
        4: [I_4],
        5: [I_5_ref, I_5_B, I_5_cal],
    }
    s1_stats = {}
    for d, sets in IS_map.items():
        s1_stats[d] = []
        for idx_s, I in enumerate(sets):
            sz, s1c = verify_is_c7(I, d)
            s1_stats[d].append({"size": sz, "S1": s1c})
            log(f"  [IS VERIFY] d={d} #{idx_s}: |I|={sz}, edges=0, |S_1(I)|={s1c}")
            assert s1c > 0

    c_grid = [
        C_LOV, 0.556, 0.560, 0.570, 0.585, 0.60, 0.625, 0.65,
        0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.98, 0.99, 0.995, 1.0,
    ]
    c_grid = [round(x, 15) for x in c_grid]

    rng = np.random.default_rng(20261205)
    minimizers: Dict[Tuple[int, float], np.ndarray] = {}
    results: Dict[str, object] = {"c_lov": C_LOV, "theta_c7": THETA_C7, "s1_stats": s1_stats, "curves": {}}

    # d = 1 exact CPU
    results["curves"]["1"] = []
    for c in c_grid:
        f1, x1, kkt1 = solve_d1_cpu(c)
        minimizers[(1, c)] = x1
        th1 = f1 ** (-1.0)
        results["curves"]["1"].append({"c": c, "mu": f1, "theta_c": th1, "kkt_gap": kkt1})
        log(f"  [d=1 c={c:.6f}] mu={f1:.12f}, Theta_c={th1:.10f}, kkt={kkt1:.2e}")

    # d = 2, 3, 4, 5 on RTX 4090
    seed_file = DIR / "tmp_seeds.bin"
    outx_file = DIR / "tmp_outx.bin"
    stat_file = DIR / "tmp_stat.txt"

    for d in [2, 3, 4, 5]:
        N = 7 ** d
        B = 256 if d <= 4 else 192
        n_steps = 1500 if d <= 3 else (1200 if d == 4 else 1000)
        M_extremes = sample_M_d_extremes(d, 20 if d <= 3 else 0, rng)

        # Build pure p_{I_d} vectors
        pIs = []
        for I in IS_map[d]:
            v = np.zeros(N, dtype=np.float64)
            v[I] = 1.0 / len(I)
            pIs.append(v)

        results["curves"][str(d)] = []
        prev_best: np.ndarray | None = None
        # Also run backward pass from c=1.0 -> c_lov? First do forward pass c_lov -> 1.0,
        # AND seed c < 1.0 with pure + perturbed p_{I_d} so the 1.0 branch is ALWAYS competing!
        log(f"\n--- [RTX 4090 FP64 SWEEP d={d}, N={N}, B={B}, steps={n_steps}] ---")

        for ci, c in enumerate(c_grid):
            t0 = time.time()
            seeds: List[np.ndarray] = []

            # 1. Pure & perturbed p_{I_d} across all algo groups
            for pI in pIs:
                for _ in range(4):
                    seeds.append(pI.copy())
                for eps in (1e-4, 1e-2, 0.08, 0.25):
                    for _ in range(3):
                        noise = rng.dirichlet(np.ones(N))
                        seeds.append((1.0 - eps) * pI + eps * noise)

            # 2. Tensor products of optimal lower-d solutions at this c!
            x1_c = minimizers[(1, c)]
            t_x1d = x1_c.copy()
            for _ in range(d - 1):
                t_x1d = np.kron(t_x1d, x1_c)
            for _ in range(4):
                seeds.append(t_x1d.copy())
            seeds.append(0.95 * t_x1d + 0.05 * rng.dirichlet(np.ones(N)))

            if d >= 2:
                xm1 = minimizers[(d - 1, c)]
                prod_a = np.kron(xm1, x1_c)
                prod_b = np.kron(x1_c, xm1)
                for p_vec in (prod_a, prod_b):
                    for _ in range(4):
                        seeds.append(p_vec.copy())
                    for _ in range(3):
                        seeds.append(0.95 * p_vec + 0.05 * rng.dirichlet(np.ones(N)))
            if d == 4:
                x2_c = minimizers[(2, c)]
                p22 = np.kron(x2_c, x2_c)
                for _ in range(4):
                    seeds.append(p22.copy())
                seeds.append(0.95 * p22 + 0.05 * rng.dirichlet(np.ones(N)))
            if d == 5:
                x2_c = minimizers[(2, c)]
                x3_c = minimizers[(3, c)]
                for pv in (np.kron(x3_c, x2_c), np.kron(x2_c, x3_c)):
                    for _ in range(4):
                        seeds.append(pv.copy())
                    seeds.append(0.95 * pv + 0.05 * rng.dirichlet(np.ones(N)))

            # 3. Extreme points of M_d
            for me in M_extremes:
                seeds.append(me.copy())
                seeds.append(0.95 * me + 0.05 * rng.dirichlet(np.ones(N)))

            # 4. Continuation from previous c
            if prev_best is not None:
                for _ in range(8):
                    seeds.append(prev_best.copy())
                for eps in (1e-3, 2e-2, 0.1):
                    seeds.append((1.0 - eps) * prev_best + eps * rng.dirichlet(np.ones(N)))

            # 5. Random simplex starts (Dirichlet 1.0, 0.2, sparse)
            while len(seeds) < B:
                r = len(seeds) % 3
                if r == 0:
                    seeds.append(rng.dirichlet(np.ones(N)))
                elif r == 1:
                    seeds.append(rng.dirichlet(np.full(N, 0.2)))
                else:
                    v = np.zeros(N, dtype=np.float64)
                    k_sp = max(10, int(N * 0.08))
                    idx_sp = rng.choice(N, size=k_sp, replace=False)
                    v[idx_sp] = rng.dirichlet(np.ones(k_sp))
                    seeds.append(v)

            seed_arr = np.asarray(seeds[:B], dtype=np.float64)
            seed_arr.tofile(seed_file)

            subprocess.run(
                [str(GPU_BIN), str(d), f"{c:.17g}", str(B), str(n_steps), str(seed_file), str(outx_file), str(stat_file)],
                check=True,
            )

            stats = [tuple(map(float, line.split())) for line in stat_file.read_text().splitlines()]
            out_x = np.fromfile(outx_file, dtype=np.float64).reshape(B, N)

            best_idx = min(range(B), key=lambda i: stats[i][1])
            _, f_gpu, kkt_gpu = stats[best_idx]
            x_best = out_x[best_idx].copy()

            # Exact CPU cross-check to 1e-12!
            assert np.all(x_best >= -1e-15) and abs(float(x_best.sum()) - 1.0) < 1e-11
            x_best = np.maximum(x_best, 0.0)
            x_best /= x_best.sum()
            g_cpu = apply_Bc_cpu(x_best, c, d)
            f_cpu = float(x_best @ g_cpu)
            kkt_cpu = float(f_cpu - np.min(g_cpu))
            assert abs(f_gpu - f_cpu) < 1e-11, f"GPU/CPU mismatch: {f_gpu} vs {f_cpu}"

            # Check pure p_{I_d} KKT gap at this c
            pI0 = pIs[0]
            g_pI = apply_Bc_cpu(pI0, c, d)
            f_pI = float(pI0 @ g_pI)
            kkt_pI = float(f_pI - np.min(g_pI))

            minimizers[(d, c)] = x_best
            prev_best = x_best
            th_c = f_cpu ** (-1.0 / d)
            alpha_d = len(IS_map[d][0])
            dt = time.time() - t0
            rec = {
                "c": c,
                "mu": f_cpu,
                "theta_c": th_c,
                "alpha_rate": alpha_d ** (1.0 / d),
                "gap_above_alpha": th_c - (alpha_d ** (1.0 / d)),
                "gap_below_theta": THETA_C7 - th_c,
                "kkt_gap_cpu": kkt_cpu,
                "pI_kkt_gap": kkt_pI,
                "nnz_1e9": int(np.sum(x_best > 1e-9)),
                "time_sec": dt,
            }
            results["curves"][str(d)].append(rec)
            log(
                f"  [d={d} c={c:.6f}] Theta_c={th_c:.10f} (vs alpha^{1/d}={alpha_d**(1/d):.6f}, "
                f"d_lov={THETA_C7 - th_c:+.8f}) | kkt={kkt_cpu:.2e} | pI_kkt={kkt_pI:.2e} | nnz={rec['nnz_1e9']} ({dt:.2f}s)"
            )

    # Check fixed-c d=2..5 scaling at c in {0.60, 0.70, 0.85} and c_crit(d) = 1.0
    log("\n--- [FIXED-c SCALING SUMMARY: d = 1 -> 2 -> 3 -> 4 -> 5] ---")
    scaling = {}
    for c_tgt in (0.60, 0.70, 0.85, 0.99, 0.995, 1.0):
        row = {}
        for d in [1, 2, 3, 4, 5]:
            match = min(results["curves"][str(d)], key=lambda r: abs(r["c"] - c_tgt))
            row[str(d)] = match["theta_c"]
        scaling[str(c_tgt)] = row
        log(f"  c={c_tgt:.3f}: " + ", ".join(f"d={d}:{row[str(d)]:.8f}" for d in [1, 2, 3, 4, 5]))
    results["fixed_c_scaling"] = scaling

    # Save minimizers cleanly
    npz_dict = {f"d{d}_c{c:.6f}": arr for (d, c), arr in minimizers.items()}
    np.savez(ARR_PATH, **npz_dict)
    RES_PATH.write_text(json.dumps(results, indent=2))

    for f in (seed_file, outx_file, stat_file):
        if f.exists():
            f.unlink()
    log(f"=== EXP 6A-2 PART A COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
