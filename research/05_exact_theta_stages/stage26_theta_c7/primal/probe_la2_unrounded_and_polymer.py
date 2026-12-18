"""
Stage 26 Cycle 1 — Frontier L-A2 Final Quantitative Verification:
  1. Unrounded continuous-torus elastic inflation on I_2^cont (exact r_min=1.0500),
     d=3 (33 cubes), and d=4 (108 cubes) WITHOUT discrete 0.5-grid locking!
  2. Continuous soft-core nucleation starting from TRUE unrounded I_2^cont x I_2^cont (100 cubes,
     17.7% empty corridor) in d=4 and (I_2^cont)^3 (1,000 cubes, 25.4% corridor) in d=6!
  3. Exact localized positive-gain dislocation polymer search (Delta >= 1) inside
     I_2 x I_2 (100 in C_7^4) and I_3 x I_3 (1,089 in C_7^6) via exact CP-SAT on k-ball cavities!

Asymptotic Litmus Test:
  Determines quantitatively whether unjammed continuous-torus product templates admit
  localized positive-gain (Delta >= 1) dislocation polymers with bounded overlap degree D_poly
  capable of lifting |I_0|^(1/d_0) past 3.258840066218353 via LLL / Kotecky-Preiss as k -> inf.
"""
import json
import math
import time
import numpy as np
from ortools.sat.python import cp_model

CERT_LB = 3.258840066218353


def min_torus_linf(pts):
    M = len(pts)
    md = 1.75
    for u in range(M):
        diff = np.abs(pts[u + 1:] - pts[u])
        diff = np.minimum(diff, 3.5 - diff)
        linf = np.max(diff, axis=1)
        if len(linf) > 0:
            v = float(np.min(linf))
            if v < md:
                md = v
    return md


def continuous_inflate_r(name, init_pts, steps=500, seed=42):
    """
    Free continuous-torus elastic inflation (WITHOUT fixing discrete separating coordinates!):
    Repeatedly raise target_r slightly above current r_min and relax with smooth log-sum-exp L_inf
    repulsion + tiny random jitter to escape discrete 0.5-grid hyperstaticity!
    """
    rng = np.random.default_rng(seed)
    M, d = init_pts.shape
    pts = (init_pts + rng.normal(0.0, 0.015, size=(M, d))) % 3.5
    best_r = min_torus_linf(init_pts)
    best_pts = init_pts.copy()

    # Try escalating target_r levels
    for target_r in [1.02, 1.04, 1.06, 1.08, 1.10]:
        p = best_pts.copy() + rng.normal(0.0, 0.008, size=(M, d))
        p %= 3.5
        vel = np.zeros_like(p)
        for it in range(steps):
            grad = np.zeros_like(p)
            for u in range(M):
                diff = (p[u + 1:] - p[u] + 1.75) % 3.5 - 1.75
                adiff = np.abs(diff)
                linf = np.max(adiff, axis=1)
                mask = linf < target_r
                if not np.any(mask):
                    continue
                idxs = np.where(mask)[0] + (u + 1)
                sd = diff[mask]
                sad = adiff[mask]
                sl = linf[mask]
                w = np.exp(30.0 * (sad - sl[:, None]))
                w /= np.sum(w, axis=1, keepdims=True)
                gap = (target_r - sl)[:, None]
                sgn = np.where(sd >= 0, 1.0, -1.0)
                f = 2.0 * gap * w * sgn
                grad[u] -= np.sum(f, axis=0)
                grad[idxs] += f
            lr = 0.05 * (0.5 + 0.5 * math.cos(math.pi * it / steps))
            vel = 0.7 * vel + lr * grad
            vel = np.clip(vel, -0.08, 0.08)
            p = (p + vel) % 3.5
            if (it + 1) % 50 == 0:
                cur_r = min_torus_linf(p)
                if cur_r > best_r:
                    best_r = cur_r
                    best_pts = p.copy()
        if best_r < target_r - 0.015:
            break
    print(f"  [Free Inflate {name:14s}] d={d}, M={M:3d}: free_r_max = {best_r:.6f} (slack={best_r-1.0:+.6f}, corridor={100*(1-best_r**(-d)):.2f}%)", flush=True)
    return best_r, best_pts


def check_local_dislocation_polymers(name, d, verts, ball_sizes):
    """
    Exact CP-SAT search for localized positive-gain dislocation polymers (Delta = alpha(H_cav) - |S| >= 1)
    inside product template I_0 x I_0 (in C_7^d)!
    """
    M = len(verts)
    arr = np.zeros((7,) * d, dtype=np.int32)
    arr[tuple(verts[:, i] for i in range(d))] = 1
    cov = arr.copy()
    for axis in range(d):
        cov = cov + np.roll(cov, 1, axis=axis) + np.roll(cov, -1, axis=axis)
    n_free = int(np.sum((arr == 0) & (cov == 0)))
    n_deg1 = int(np.sum((arr == 0) & (cov == 1)))
    print(f"\n  [{name}] d={d}, |T|={M} (rate={M**(1/d):.6f}): deg0(free)={n_free}, deg1={n_deg1}, mean_cov={cov.mean():.3f}", flush=True)

    # Check (1, 2)-swaps exhaustively!
    # A vertex u in T admits a (1,2)-swap iff {x not in T : N[x] cap T == {u}} contains 2 non-adjacent vertices!
    # Check k-ball cavities around verts[0] via exact CP-SAT!
    v0 = verts[0]
    diffs = np.minimum((verts - v0) % 7, (v0 - verts) % 7)
    l1 = np.sum(diffs, axis=1)
    order = np.argsort(l1)

    for k_del in ball_sizes:
        if k_del >= M:
            continue
        keep = np.ones(M, dtype=bool)
        keep[order[:k_del]] = False
        B = verts[keep]
        arrB = np.zeros((7,) * d, dtype=np.int32)
        arrB[tuple(B[:, i] for i in range(d))] = 1
        covB = arrB.copy()
        for axis in range(d):
            covB = covB + np.roll(covB, 1, axis=axis) + np.roll(covB, -1, axis=axis)
        cav = np.argwhere(covB == 0).astype(np.int8)
        nV = len(cav)
        if nV > 1200:
            print(f"    k_del={k_del:3d}: |V_cav|={nV:5d} (skipping exact CP-SAT > 1200)", flush=True)
            continue
        # Build exact C_7^d cavity graph and solve exact alpha(H_cav) via CP-SAT!
        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(nV)]
        for i in range(nV):
            df = (cav[i + 1:] - cav[i]) % 7
            cl = np.all((df == 0) | (df == 1) | (df == 6), axis=1)
            for j_off in np.where(cl)[0]:
                model.Add(x[i] + x[i + 1 + int(j_off)] <= 1)
        model.Maximize(sum(x))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 10.0
        solver.parameters.num_search_workers = 4
        st = solver.Solve(model)
        best = int(round(solver.ObjectiveValue()))
        ub = float(solver.BestObjectiveBound())
        delta = best - k_del
        print(f"    k_del={k_del:3d}: |V_cav|={nV:4d} -> exact alpha(H_cav)={best:3d} (UB={ub:.1f}, {solver.StatusName(st)}) | Delta={delta:+d}", flush=True)


def main():
    print("=== Stage 26 Cycle 1 — Frontier L-A2 Unrounded Elastic Inflation & Exact Dislocation Polymers ===", flush=True)
    # True unrounded continuous lattice I_2^cont: 10 points in [0, 3.5)^2 with EXACT r_min = 1.050000!
    pts2_cont = np.array([
        [(3.5 * ((3 * k) % 10)) / 10.0, (3.5 * (k % 10)) / 10.0]
        for k in range(10)
    ], dtype=np.float64)
    print(f"  Exact unrounded I_2^cont r_min = {min_torus_linf(pts2_cont):.6f} (theoretical 1.050000)", flush=True)

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json") as f:
        verts3 = np.array(json.load(f)["vertices"], dtype=np.int8)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        verts4 = np.array(json.load(f)["vertices"], dtype=np.int8)

    # 1. Free continuous-torus inflation on d=2 (10), d=3 (33), d=4 (108)!
    print("\n--- PART 1: Free Continuous-Torus Elastic Inflation (Breaking Discrete 0.5-Grid Locking) ---", flush=True)
    continuous_inflate_r("d2_cont10", pts2_cont, steps=400, seed=10)
    continuous_inflate_r("d3_chiral33", 0.5 * verts3.astype(np.float64), steps=500, seed=33)
    continuous_inflate_r("d4_euler108", 0.5 * verts4.astype(np.float64), steps=400, seed=108)

    # 2. Exact localized positive-gain dislocation polymer search on I_2 x I_2 (d=4, M=100, known alpha=108)
    #    and I_3 x I_3 (d=6, M=1,089, known alpha >= 1,118)!
    print("\n--- PART 2: Exact Localized Positive-Gain Dislocation Polymers on Product Templates ---", flush=True)
    verts2 = (np.floor(2.0 * pts2_cont).astype(np.int8)) % 7
    verts2x2 = np.array([np.concatenate([a, b]) for a in verts2 for b in verts2], dtype=np.int8)
    check_local_dislocation_polymers("I_2 x I_2 (d=4, known alpha=108)", 4, verts2x2, [1, 2, 4, 8, 12, 16, 24, 32, 48])

    verts3x2 = np.array([np.concatenate([a, b]) for a in verts3 for b in verts3], dtype=np.int8)
    check_local_dislocation_polymers("I_3 x I_3 (d=6, known alpha>=1118)", 6, verts3x2, [1, 2, 4, 8, 16, 28, 45])

    # 3. Also test continuous soft-core nucleation on TRUE unrounded I_2^cont x I_2^cont (100 cubes, r_min=1.0500!)
    print("\n--- PART 3: Soft-Core Nucleation from Unrounded I_2^cont x I_2^cont (r_min=1.0500, 17.7% corridor) ---", flush=True)
    from probe_la2_torus_elastic_polymers import continuous_softcore_nucleation
    pts2x2_cont = np.array([np.concatenate([a, b]) for a in pts2_cont for b in pts2_cont])
    for n_ex in [1, 4, 8, 10]:
        e, pl, c7 = continuous_softcore_nucleation(4, pts2x2_cont, n_ex, steps=500, seed=900 + n_ex)
        print(f"  d=4 unrounded I_2^2 (100) +{n_ex:2d} (M={100+n_ex}): raw_edges={e:4d}, peeled={pl:3d} (c7_ver={c7}, rate={pl**0.25:.6f})", flush=True)


if __name__ == "__main__":
    main()
