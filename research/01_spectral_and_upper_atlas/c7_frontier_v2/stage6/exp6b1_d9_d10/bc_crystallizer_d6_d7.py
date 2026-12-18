#!/usr/bin/env python3
"""
Stage 6 Option B Non-Lattice Breakthrough & 10D Diagnostic (Wave-Harmonics, CPU-only <= 1 thread):
  Part 1: Exact graph-structure & odd-hole audit of G_{382} (B_5 primary rounded sites) and G_{382+K2+S1}
          testing the Perfect-Graph Projection Theorem for 10D B_5+B_5!
  Part 2: Spontaneous B_c-Annealing Non-Lattice Crystallizer (c: 0.56 -> 1.00) on C_7^5 (calibration),
          C_7^6 (7^6 = 117,649; target > 1,197; GPU best = 1,102), and C_7^7 (7^7 = 823,543; target > 3,903)!
          By Motzkin-Straus, 1 / (x^T B_1^{otimes d} x) is an EXACT rigorous lower bound on alpha(C_7^d) for EVERY x in Delta!
          Also performs d-D FFT X-ray on crystallized supports & extracts sparse manifolds for @opus-gpu-strike.
Zero GPU, strictly <= 1 CPU thread, zero /tmp, unbuffered .log output.
"""
from __future__ import annotations

import json
import math
import os
import time
from collections import deque
from pathlib import Path
from typing import Dict, List, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6b1_d9_d10")
STAGE5 = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5")
LOG_PATH = DIR / "bc_crystallizer.log"
RES_PATH = DIR / "bc_crystallizer_results.json"

WAVE25 = 3.258839180620259


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


# --- Part 1: Exact Graph Structure & Odd-Hole Audit of G_{382} for 10D ---

def load_idx_5(path: Path) -> np.ndarray:
    ids = [int(s) for s in path.read_text().split()]
    arr = np.empty((len(ids), 5), dtype=np.int16)
    rem = np.array(ids, dtype=np.int64)
    for j in range(4, -1, -1):
        arr[:, j] = rem % 7
        rem //= 7
    return arr


def audit_g382_perfectness() -> Dict[str, object]:
    log("\n--- [PART 1] EXACT ODD-HOLE / PERFECTNESS AUDIT OF 5D G_{382} (B_5) FOR 10D ---")
    ref_pts = load_idx_5(STAGE5 / "track1a_q2/base_X.txt")
    # Reuse exact B_5 alignment from phase2_manifold_driver
    import sys
    sys.path.insert(0, str(DIR))
    from phase2_manifold_driver import align_b5_lattice, nearest_k_roundings, compute_s1_s2_5d

    pts_real, phi, B = align_b5_lattice(ref_pts)
    r0, r1, gap = nearest_k_roundings(pts_real)
    # Deduplicate r0 just in case
    u_r0 = np.unique(r0, axis=0)
    n = len(u_r0)
    # Build adjacency in C_7^5 (L_inf <= 1)
    adj = [[] for _ in range(n)]
    edges = 0
    for i in range(n):
        d = np.abs(u_r0[i + 1 :] - u_r0[i])
        td = np.minimum(d, 7 - d)
        nbrs = np.where(td.max(axis=1) <= 1)[0] + i + 1
        for j in nbrs:
            adj[i].append(int(j))
            adj[int(j)].append(i)
            edges += 1

    # Connected components & exact classification (isolated, K2, P3, K3, C5, bipartite, etc.)
    vis = [False] * n
    comp_summary: Dict[str, int] = {}
    max_comp = 0
    has_odd_hole = False
    chi_bar_exact = 0
    for i in range(n):
        if vis[i]:
            continue
        q = deque([i])
        vis[i] = True
        nodes = []
        while q:
            u = q.popleft()
            nodes.append(u)
            for v in adj[u]:
                if not vis[v]:
                    vis[v] = True
                    q.append(v)
        k = len(nodes)
        max_comp = max(max_comp, k)
        ec = sum(len(adj[u]) for u in nodes) // 2
        # Check bipartite
        col = {}
        bip = True
        for u in nodes:
            if u in col:
                continue
            col[u] = 0
            dq = deque([u])
            while dq:
                x = dq.popleft()
                for y in adj[x]:
                    if y not in col:
                        col[y] = 1 - col[x]
                        dq.append(y)
                    elif col[y] == col[x]:
                        bip = False
        if k == 1:
            tag = "K1"
            chi_bar_exact += 1
        elif k == 2 and ec == 1:
            tag = "K2"
            chi_bar_exact += 1
        elif k == 3 and ec == 3:
            tag = "K3"
            chi_bar_exact += 1
        elif k == 3 and ec == 2:
            tag = "P3"
            chi_bar_exact += 2
        else:
            tag = f"V{k}_E{ec}_{'bip' if bip else 'nonbip'}"
            if not bip and k >= 5:
                has_odd_hole = True
        comp_summary[tag] = comp_summary.get(tag, 0) + 1

    log(f"  G_{{382}} (aligned B_5 primary rounded sites): |V|={n}, |E|={edges}, max_comp={max_comp}")
    log(f"  Connected component breakdown: {comp_summary}")
    log(f"  Has non-bipartite comp >=5 (possible C5/C7)? {has_odd_hole}")
    if all(t in ("K1", "K2", "K3", "P3") for t in comp_summary):
        log(f"  PROVED: G_{{382}} is 100% PERFECT with exact clique cover bar_chi(G_{{382}}) = {chi_bar_exact}!")
        log(f"  CONSEQUENCE: alpha(G_{{382}} [x] C_7^5) <= {chi_bar_exact} * 367 = {chi_bar_exact * 367} (if = 367 => IMPOSSIBLE to beat 134,689 inside r0 x r0!)")

    # Also test G_{382} union S_1(ref367) union r1(hot) to verify odd holes appear once jitter/S1 is added!
    _, s1_ref, _ = compute_s1_s2_5d(ref_pts)
    u_ext = np.unique(np.vstack([u_r0, r1, s1_ref]), axis=0)
    log(f"  Extended 5D projection G_{{r0+r1+S1}}: |V|={len(u_ext)} (adds {len(u_ext)-n} K=2 jitter & S_1 sites)")
    return {"V": n, "E": edges, "components": comp_summary, "has_odd_hole": has_odd_hole, "V_ext": len(u_ext)}


# --- Part 2: Spontaneous B_c-Annealing Non-Lattice Crystallizer ---

def apply_Bc(x: np.ndarray, c: float) -> np.ndarray:
    """Exact separable (I_7 + c A_{C_7})^{otimes d} x in O(d * 7^d) ops!"""
    out = x
    for ax in range(x.ndim):
        out = out + c * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))
    return out


def optimize_Bc_anneal(
    d: int,
    seed_x: np.ndarray,
    schedule: List[Tuple[float, int, float]],
    label: str,
) -> Dict[str, object]:
    """
    Replicator / Exponentiated-Gradient Mirror Descent annealing c from 0.56 -> 1.00.
    Uses adaptive multiplicative update: x <- x * (1 / (g + eps))^step OR x * exp(-eta * (g - E)) / Z
    which preserves x in Delta_{7^d} identically and guarantees monotone descent for small eta!
    """
    t0 = time.time()
    x = seed_x.astype(np.float64).copy()
    x /= x.sum()

    trace = []
    for c_val, n_iters, eta0 in schedule:
        eta = eta0
        g = apply_Bc(x, c_val)
        E = float(np.sum(x * g))
        for it in range(n_iters):
            # Multiplicative weights / entropic mirror descent with Armijo backtracking
            # Normalized gradient relative to E (scale invariant!)
            dg = (g - E) / max(E, 1e-15)
            # Clip exponent to avoid overflow
            accepted = False
            for _bt in range(8):
                step = -eta * dg
                step -= step.max()
                x_new = x * np.exp(np.clip(step, -40.0, 0.0))
                s_new = x_new.sum()
                if s_new <= 0.0 or not math.isfinite(s_new):
                    eta *= 0.5
                    continue
                x_new /= s_new
                g_new = apply_Bc(x_new, c_val)
                E_new = float(np.sum(x_new * g_new))
                if E_new <= E + 1e-14:
                    x, g, E = x_new, g_new, E_new
                    eta = min(eta * 1.12, 8.0)
                    accepted = True
                    break
                eta *= 0.45
            if not accepted:
                break
            # Early stop if KKT residual is tiny
            if (it + 1) % 50 == 0:
                supp = x > 1e-10
                if np.any(supp):
                    kkt = float(np.max(np.abs(g[supp] - E)) / max(E, 1e-15))
                    if kkt < 1e-7 and np.min(g) >= E * (1.0 - 1e-7):
                        break
        nnz6 = int(np.sum(x > 1e-6))
        nnz4 = int(np.sum(x > 1e-4))
        theta_c = 1.0 / E
        trace.append({"c": c_val, "theta_c": theta_c, "rate": theta_c ** (1.0 / d), "nnz6": nnz6, "nnz4": nnz4})

    # Final exact Motzkin-Straus evaluation at c = 1.00!
    g1 = apply_Bc(x, 1.0)
    E1 = float(np.sum(x * g1))
    ms_lb = 1.0 / E1  # RIGOROUS Motzkin-Straus lower bound on alpha(C_7^d)!

    # Extract discrete support (x > 1e-6) and compute exact edges & greedy IS
    supp_mask = x > 1e-6
    pts = np.argwhere(supp_mask).astype(np.int16)
    n_supp = len(pts)
    # Count edges inside supp_mask via exact separable roll!
    occ = supp_mask.astype(np.int16)
    cov = occ.copy()
    for ax in range(d):
        cov = cov + np.roll(cov, 1, axis=ax) + np.roll(cov, -1, axis=ax)
    degs = cov[supp_mask] - 1
    n_edges = int(degs.sum()) // 2

    # Greedy IS prioritizing highest continuous weight x[p] (and lowest degree)
    wts = x[supp_mask]
    order = np.argsort(degs * 1e4 - wts * 1e6)
    import itertools
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16)
    alive = occ.copy()
    chosen = []
    for idx in order:
        p = pts[idx]
        if alive[tuple(p)] == 0:
            continue
        chosen.append(p)
        nbrs = (p[None, :] + offs) % 7
        alive[tuple(nbrs[:, j] for j in range(d))] = 0
    gis = len(chosen)

    # Also test greedy IS on ALL of Z_7^d seeded with chosen (maximal extension!)
    # Check if any point in Z_7^d has 0 neighbors in chosen
    cov_is = np.zeros((7,) * d, dtype=np.int16)
    if gis > 0:
        ch_arr = np.array(chosen, dtype=np.int16)
        cov_is[tuple(ch_arr[:, j] for j in range(d))] = 1
        for ax in range(d):
            cov_is = cov_is + np.roll(cov_is, 1, axis=ax) + np.roll(cov_is, -1, axis=ax)
        free_pts = np.argwhere(cov_is == 0)
        for fp in free_pts:
            if cov_is[tuple(fp)] == 0:
                chosen.append(fp.astype(np.int16))
                nbrs = (fp[None, :] + offs) % 7
                cov_is[tuple(nbrs[:, j] for j in range(d))] += 1
        gis = len(chosen)

    # d-D FFT X-ray of continuous x!
    F = np.abs(np.fft.fftn(x))
    F[tuple([0] * d)] = 0.0
    flat_top = np.argsort(F.ravel())[::-1][:10]
    top_modes = []
    for idx in flat_top:
        k = np.unravel_index(idx, (7,) * d)
        ks = tuple(sorted(abs(int(c_i if c_i <= 3 else c_i - 7)) for c_i in k))
        top_modes.append((ks, round(float(F[k]), 5)))

    elapsed = time.time() - t0
    log(
        f"  [{label:22s}] d={d} | MS_LB={ms_lb:8.2f} (rate={ms_lb**(1/d):.6f}) | "
        f"supp={n_supp:5d} edges={n_edges:5d} | IS={gis:5d} (rate={gis**(1/d):.6f}) | "
        f"topFFT={top_modes[0]} ({elapsed:.1f}s)"
    )
    return {
        "label": label,
        "d": d,
        "ms_lb": ms_lb,
        "ms_rate": ms_lb ** (1.0 / d),
        "n_supp": n_supp,
        "n_edges": n_edges,
        "greedy_is": gis,
        "is_rate": gis ** (1.0 / d),
        "top_fft": top_modes[:5],
        "trace": trace,
        "elapsed_s": elapsed,
        "chosen": np.array(chosen, dtype=np.int16) if gis > 0 else np.zeros((0, d), dtype=np.int16),
    }


def make_seed(d: int, kind: str, rng: np.random.Generator) -> np.ndarray:
    shape = (7,) * d
    if kind == "rand_unif":
        x = 1.0 + 0.05 * rng.standard_normal(shape)
        return np.clip(x, 0.01, None)
    if kind == "rand_sharp":
        x = np.exp(0.6 * rng.standard_normal(shape))
        return x
    if kind == "antislab_z3":
        # Push energy into irreducible Z_3 modes (1 entry +-3, 3 entries +-1) & ZERO out 1D slab modes (3,0..0)!
        F = np.zeros(shape, dtype=np.complex128)
        F[tuple([0] * d)] = 1.0
        # Add cyclic shifts of (3, 1, -1, -1, 0, ...) with random phases
        base = [3, 1, 6, 6] + [0] * (d - 4)
        for s in range(d):
            k = tuple(base[(j - s) % d] for j in range(d))
            kn = tuple((-c) % 7 for c in k)
            ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi))
            F[k] += 0.25 * ph
            F[kn] += 0.25 * np.conj(ph)
        # Also add 5-term (3, 1, 1, -1, -1, 0, ...)
        if d >= 6:
            base2 = [3, 1, 1, 6, 6] + [0] * (d - 5)
            for s in range(d):
                k = tuple(base2[(j - s) % d] for j in range(d))
                kn = tuple((-c) % 7 for c in k)
                ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi))
                F[k] += 0.20 * ph
                F[kn] += 0.20 * np.conj(ph)
        x = np.fft.ifftn(F).real
        x = np.exp(4.0 * x / (np.std(x) + 1e-9)) + 0.02 * rng.random(shape)
        return x
    if kind == "fano_d7" and d == 7:
        F = np.zeros(shape, dtype=np.complex128)
        F[tuple([0] * 7)] = 1.0
        for base in ([3, 1, 0, 6, 0, 0, 0], [3, 1, 6, 0, 6, 0, 0]):
            for s in range(7):
                k = tuple(base[(j - s) % 7] for j in range(7))
                kn = tuple((-c) % 7 for c in k)
                ph = np.exp(1j * rng.uniform(0.0, 2.0 * math.pi))
                F[k] += 0.22 * ph
                F[kn] += 0.22 * np.conj(ph)
        x = np.fft.ifftn(F).real
        return np.exp(3.5 * x / (np.std(x) + 1e-9))
    raise ValueError(kind)


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 WAVE-HARMONICS: G_{382} AUDIT & SPONTANEOUS B_c-ANNEALING CRYSTALLIZER (d=5,6,7) ===")

    res: Dict[str, object] = {}
    res["part1_g382_audit"] = audit_g382_perfectness()

    # Fast calibration on d=5 (7^5 = 16,807)
    log("\n--- [PART 2A: CALIBRATION d=5] (7^5 = 16,807; target 367) ---")
    rng5 = np.random.default_rng(555)
    sched_fast = [(0.60, 120, 1.5), (0.70, 150, 1.5), (0.80, 180, 1.5), (0.90, 200, 1.5), (1.00, 350, 2.0)]
    r5 = optimize_Bc_anneal(5, make_seed(5, "rand_unif", rng5), sched_fast, "d5_spontaneous")
    res["d5_cal"] = {k: v for k, v in r5.items() if k != "chosen"}

    # d=6 (7^6 = 117,649; Wall 10 = 1,091; GPU best = 1,102; Lean W_6 = 1,198!)
    log("\n--- [PART 2B: NON-LATTICE B_c CRYSTALLIZER d=6] (7^6 = 117,649; GPU best=1,102; Target=1,198) ---")
    rng6 = np.random.default_rng(666)
    sched_d6 = [(0.58, 80, 1.5), (0.65, 100, 1.5), (0.72, 120, 1.5), (0.80, 140, 1.5), (0.90, 160, 1.8), (1.00, 300, 2.0)]
    d6_runs = []
    best6_is = 0
    best6_pts = None
    for idx, kind in enumerate(["rand_unif", "rand_unif", "rand_sharp", "antislab_z3", "antislab_z3", "antislab_z3"]):
        r = optimize_Bc_anneal(6, make_seed(6, kind, rng6), sched_d6, f"d6_{kind}_{idx}")
        if r["greedy_is"] > best6_is:
            best6_is = r["greedy_is"]
            best6_pts = r["chosen"]
        d6_runs.append({k: v for k, v in r.items() if k != "chosen"})
    res["d6_runs"] = d6_runs
    if best6_pts is not None and best6_is > 1102:
        wp = DIR / f"WIT_BC_D6_sz{best6_is}.json"
        wp.write_text(json.dumps({"points": best6_pts.tolist()}))
        log(f"  *** NEW d=6 RECORD (>1102): |I|={best6_is} saved to {wp} ***")

    # d=7 (7^7 = 823,543; GPU best = 3,670; Lean W_7 = 3,904!)
    log("\n--- [PART 2C: NON-LATTICE B_c CRYSTALLIZER d=7] (7^7 = 823,543; GPU best=3,670; Target=3,904) ---")
    rng7 = np.random.default_rng(777)
    sched_d7 = [(0.60, 60, 1.5), (0.70, 80, 1.5), (0.80, 100, 1.5), (0.90, 120, 1.8), (1.00, 220, 2.0)]
    d7_runs = []
    best7_is = 0
    best7_pts = None
    for idx, kind in enumerate(["rand_unif", "antislab_z3", "fano_d7"]):
        r = optimize_Bc_anneal(7, make_seed(7, kind, rng7), sched_d7, f"d7_{kind}_{idx}")
        if r["greedy_is"] > best7_is:
            best7_is = r["greedy_is"]
            best7_pts = r["chosen"]
        d7_runs.append({k: v for k, v in r.items() if k != "chosen"})
    res["d7_runs"] = d7_runs
    if best7_pts is not None and best7_is > 3686:
        wp = DIR / f"WIT_BC_D7_sz{best7_is}.json"
        wp.write_text(json.dumps({"points": best7_pts.tolist()}))
        log(f"  *** NEW d=7 RECORD (>3686): |I|={best7_is} saved to {wp} ***")

    RES_PATH.write_text(json.dumps(res, indent=2, default=str))
    log(f"=== COMPLETE -> {RES_PATH} ===")


if __name__ == "__main__":
    main()
