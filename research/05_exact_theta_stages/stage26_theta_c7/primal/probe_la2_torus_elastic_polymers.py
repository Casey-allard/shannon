"""
Stage 26 Cycle 1 — Frontier L-A2:
Flexible Unjammed Continuous-Torus Templates, Exact Continuous Elastic Slack LP r_max(I_0),
Positive-Gain Dislocation Polymer Absorption, & Continuous Soft-Core Elastic Nucleation on (R/3.5Z)^d.

Asymptotic Litmus Test:
If this succeeds, it moves 3.258840066218353 <= Theta(C_7) <= 3.317667207395 upward directly
by either (a) finding a positive-gain (Delta >= 1) localized continuous-torus dislocation polymer
on an unjammed non-baseR5 template I_0^k whose rigorous Kotecky-Preiss / LLL asymptotic rate
|I_0|^(1/d_0) * (1 + Delta * rho_poly)^(1/d_0) > 3.258840066218353 as k -> infinity, OR
(b) nucleating an explicit continuous-torus packing in (R/3.5Z)^d (d=5,6) rounding zero-loss
via floor(2x) mod 7 to > 3.2588400662^d in C_7^d.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import linprog
import scipy.sparse as sp

CERT_LB = 3.258840066218353


def load_crystal(path):
    with open(path) as f:
        data = json.load(f)
    return int(data["d"]), np.array(data["vertices"], dtype=np.int8)


def exact_elastic_slack_lp(name, d, verts):
    """
    Exact continuous-torus elastic expansion LP on (R/3.5Z)^d!
    Given independent set I_0 in Z_7^d, embed x_u = 0.5 * verts[u] in [0, 3.5)^d.
    Allow continuous displacements delta_u in [-0.45, 0.45]^d (fix delta_0 = 0).
    For each pair (u < v), pick the widest-separation coordinate c*(u, v) (preferring |diff|_7 == 3 over 2,
    and iteratively re-picking tight coordinates!).
    Maximize r subject to signed_dist_{c*}(x_u + delta_u, x_v + delta_v) >= r for all pairs u < v.
    """
    M = len(verts)
    x = 0.5 * verts.astype(np.float64)
    # Signed shortest displacement on R/3.5Z in (-1.75, 1.75]
    # For discrete half-integers 0.5*z (z in 0..6):
    # diff_7 = (z_u - z_v) % 7:
    #   0 -> 0.0, 1 -> +0.5, 2 -> +1.0, 3 -> +1.5, 4 -> -1.5, 5 -> -1.0, 6 -> -0.5.
    # For separating pairs: diff_7 in {2, 3, 4, 5}, corresponding to |disp| in {1.0, 1.5}!
    # Constraint if disp > 0 (diff_7 in {2, 3}):  disp + (delta_{u,c} - delta_{v,c}) >= r
    #   AND disp + (delta_{u,c} - delta_{v,c}) <= 3.5 - r  (so it doesn't wrap around the other way!)
    # Constraint if disp < 0 (diff_7 in {4, 5}): -disp - (delta_{u,c} - delta_{v,c}) >= r
    #   AND -disp - (delta_{u,c} - delta_{v,c}) <= 3.5 - r!

    # Collect separating coordinates for each pair (u < v)
    pairs = []
    for u in range(M):
        for v in range(u + 1, M):
            diff7 = (verts[u] - verts[v]) % 7
            # Find all separating coordinates (diff7 in {2, 3, 4, 5})
            sep_coords = []
            for c in range(d):
                dv = int(diff7[c])
                if dv in (2, 3, 4, 5):
                    disp = 0.5 * dv if dv <= 3 else 0.5 * (dv - 7)
                    sep_coords.append((abs(disp), c, disp))
            assert len(sep_coords) >= 1, f"Not independent: {u}, {v}"
            # Sort by |disp| descending (prefer 1.5 over 1.0)
            sep_coords.sort(reverse=True)
            pairs.append((u, v, sep_coords))

    # Iterative coordinate-choice LP (2-3 passes: pick coordinate with largest current slack!)
    delta = np.zeros((M, d), dtype=np.float64)
    best_r = 1.0
    for rnd in range(4):
        # Variables: delta_{u, c} for u = 0..M-1, c = 0..d-1 (M*d vars), plus r (var index M*d)
        nvars = M * d + 1
        rows, cols, vals = [], [], []
        b_ub = []
        row_id = 0

        for u, v, sep_coords in pairs:
            # Pick separating coord with max current periodic distance!
            best_c = sep_coords[0][1]
            best_disp = sep_coords[0][2]
            best_cur = -1.0
            for _, c, disp in sep_coords:
                val = disp + (delta[u, c] - delta[v, c])
                # wrap into [-1.75, 1.75]
                av = abs(val)
                if av > 1.75:
                    av = 3.5 - av
                if av > best_cur:
                    best_cur = av
                    best_c = c
                    best_disp = disp
            c = best_c
            disp = best_disp
            if disp > 0:
                # r - delta[u,c] + delta[v,c] <= disp
                rows.extend([row_id, row_id, row_id])
                cols.extend([M * d, u * d + c, v * d + c])
                vals.extend([1.0, -1.0, 1.0])
                b_ub.append(disp)
                row_id += 1
                # r + delta[u,c] - delta[v,c] <= 3.5 - disp
                rows.extend([row_id, row_id, row_id])
                cols.extend([M * d, u * d + c, v * d + c])
                vals.extend([1.0, 1.0, -1.0])
                b_ub.append(3.5 - disp)
                row_id += 1
            else:
                # disp < 0: -(disp + delta[u,c] - delta[v,c]) >= r  => r + delta[u,c] - delta[v,c] <= -disp
                rows.extend([row_id, row_id, row_id])
                cols.extend([M * d, u * d + c, v * d + c])
                vals.extend([1.0, 1.0, -1.0])
                b_ub.append(-disp)
                row_id += 1
                # r - delta[u,c] + delta[v,c] <= 3.5 + disp
                rows.extend([row_id, row_id, row_id])
                cols.extend([M * d, u * d + c, v * d + c])
                vals.extend([1.0, -1.0, 1.0])
                b_ub.append(3.5 + disp)
                row_id += 1

        A_ub = sp.csc_matrix((vals, (rows, cols)), shape=(row_id, nvars))
        b_ub = np.array(b_ub, dtype=np.float64)
        c_obj = np.zeros(nvars)
        c_obj[M * d] = -1.0  # maximize r
        bounds = [(-0.75, 0.75)] * (M * d) + [(0.0, 1.75)]
        # Fix vertex 0 at origin to remove translation gauge freedom
        for c in range(d):
            bounds[c] = (0.0, 0.0)

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            break
        r_val = float(-res.fun)
        delta_new = res.x[:M * d].reshape(M, d)
        # Verify exact actual min pairwise L_inf distance on (R/3.5Z)^d!
        pts = (x + delta_new) % 3.5
        actual_min = 1.75
        for u in range(M):
            diff = np.abs(pts[u + 1:] - pts[u])
            diff = np.minimum(diff, 3.5 - diff)
            linf = np.max(diff, axis=1)
            if len(linf) > 0:
                mval = float(np.min(linf))
                if mval < actual_min:
                    actual_min = mval
        delta = delta_new
        if actual_min > best_r:
            best_r = actual_min
        if abs(r_val - best_r) < 1e-9 and rnd >= 1:
            break

    # Compute exact empty elastic corridor volume fraction: 1 - r^{-d}
    torus_vol = 3.5 ** d
    scaled_L = 3.5 / best_r
    corridor_frac = 1.0 - (best_r ** (-d))
    # Count how many pairs are tight (L_inf <= best_r + 1e-5)
    pts = (x + delta) % 3.5
    n_tight = 0
    for u in range(M):
        diff = np.abs(pts[u + 1:] - pts[u])
        diff = np.minimum(diff, 3.5 - diff)
        linf = np.max(diff, axis=1)
        n_tight += int(np.sum(linf <= best_r + 1e-5))
    dof = (M - 1) * d
    print(f"  [{name:16s}] d={d}, M={M:4d} (rate={M**(1/d):.6f}): r_max = {best_r:.6f} "
          f"(slack={best_r-1.0:+.6f}, L'={scaled_L:.4f}, corridor={100*corridor_frac:.2f}%, "
          f"tight_pairs={n_tight} vs DOF={dof})", flush=True)
    return best_r, pts


def continuous_softcore_nucleation(d, init_pts, n_extra, steps=400, seed=42):
    """
    Continuous-torus soft-core repulsive L_inf gradient descent on (R/3.5Z)^d!
    Start from an unjammed continuous template `init_pts` (size M0) + `n_extra` newly nucleated
    cubes (total M = M0 + n_extra), and relax with smooth log-sum-exp L_inf repulsion:
       E = sum_{u < v} max(0, 1.005 - soft_Linf(u, v))^2
    Then peel any remaining conflicts and verify ZERO-LOSS floor(2x) mod 7 rounding in C_7^d!
    """
    rng = np.random.default_rng(seed)
    M0 = len(init_pts)
    M = M0 + n_extra
    # Seed extra cubes at points maximizing distance from existing points (greedy max-min!)
    pts = np.zeros((M, d), dtype=np.float64)
    pts[:M0] = init_pts.copy()
    for k in range(n_extra):
        cands = rng.uniform(0.0, 3.5, size=(400, d))
        # Compute min L_inf distance of each candidate to current pts[:M0+k]
        best_pt = cands[0]
        best_d = -1.0
        cur = pts[:M0 + k]
        for ci in range(400):
            diff = np.abs(cur - cands[ci])
            diff = np.minimum(diff, 3.5 - diff)
            md = float(np.min(np.max(diff, axis=1)))
            if md > best_d:
                best_d = md
                best_pt = cands[ci]
        pts[M0 + k] = best_pt

    # Soft-core gradient descent with momentum!
    vel = np.zeros_like(pts)
    lr = 0.08
    target_r = 1.005
    best_edges = M * M
    best_pts = pts.copy()

    for it in range(steps):
        # Compute pairwise conflicts (L_inf < target_r)
        grad = np.zeros_like(pts)
        n_conf = 0
        # Vectorized per-point loop (fast for M <= 1250!)
        for u in range(M):
            diff = pts[u + 1:] - pts[u]
            # Signed shortest displacement in [-1.75, 1.75]
            diff = (diff + 1.75) % 3.5 - 1.75
            adiff = np.abs(diff)
            linf = np.max(adiff, axis=1)
            mask = linf < target_r
            if not np.any(mask):
                continue
            idxs = np.where(mask)[0] + (u + 1)
            n_conf += int(np.sum(linf[mask] < 1.0))
            sub_diff = diff[mask]
            sub_adiff = adiff[mask]
            sub_linf = linf[mask]
            # Push along the largest-magnitude coordinate(s) (soft-max weighting beta=25!)
            shifted = 25.0 * (sub_adiff - sub_linf[:, None])
            w = np.exp(shifted)
            w /= np.sum(w, axis=1, keepdims=True)
            gap = (target_r - sub_linf)[:, None]
            sgn = np.where(sub_diff >= 0, 1.0, -1.0)
            force = 2.0 * gap * w * sgn  # force pushing v away from u
            grad[u] -= np.sum(force, axis=0)
            grad[idxs] += force

        if n_conf < best_edges:
            best_edges = n_conf
            best_pts = pts.copy()
        if n_conf == 0:
            break
        # Adaptive learning rate & momentum
        step_lr = lr * (0.5 + 0.5 * math.cos(math.pi * it / steps))
        vel = 0.75 * vel + step_lr * grad
        # Clip max move per step
        vel = np.clip(vel, -0.15, 0.15)
        pts = (pts + vel) % 3.5

    # Exact conflict count + greedy min-degree peeling + floor(2x) mod 7 verification!
    pts = best_pts
    adj = [[] for _ in range(M)]
    raw_edges = 0
    for u in range(M):
        diff = np.abs(pts[u + 1:] - pts[u])
        diff = np.minimum(diff, 3.5 - diff)
        linf = np.max(diff, axis=1)
        hits = np.where(linf < 1.0)[0] + (u + 1)
        for v in hits:
            v = int(v)
            adj[u].append(v)
            adj[v].append(u)
            raw_edges += 1
    # Min-degree peeling
    deg = [len(adj[u]) for u in range(M)]
    alive = [True] * M
    indep = []
    while True:
        best_u = -1
        best_d = 10**9
        for u in range(M):
            if alive[u] and deg[u] < best_d:
                best_d = deg[u]
                best_u = u
        if best_u < 0:
            break
        indep.append(best_u)
        alive[best_u] = False
        for v in adj[best_u]:
            if alive[v]:
                alive[v] = False
                for w in adj[v]:
                    if alive[w]:
                        deg[w] -= 1
    # Verify exact floor(2x) mod 7 rounding in C_7^d!
    z = (np.floor(2.0 * pts[indep]).astype(np.int64)) % 7
    c7_bad = 0
    for i in range(len(z)):
        diff = (z[i + 1:] - z[i]) % 7
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == 6), axis=1)):
            c7_bad += 1
            break
    return raw_edges, len(indep), (len(indep) if c7_bad == 0 else -1)


def main():
    print("=== Stage 26 Cycle 1 — Frontier L-A2: Continuous-Torus Elastic Slack & Dislocation Polymers ===", flush=True)
    # 1. Build exact non-baseR5 crystals: d=2 (10), d=3 (33), d=4 (108)
    # d=2: 10-vertex independent set in C_7^2 (exact alpha=10)
    # Using {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,3)}? Let's construct exact 10 via (3*k mod 10):
    # Lattice B = [[3,-1],[1,3]] => 10 points in [0,3.5)^2 -> floor(2x) mod 7!
    pts2_lat = []
    for k in range(10):
        x0 = (3.5 * (k * 3 % 10) / 10.0) % 3.5
        x1 = (3.5 * (k * 1 % 10) / 10.0) % 3.5
        pts2_lat.append([int(math.floor(2.0 * x0)) % 7, int(math.floor(2.0 * x1)) % 7])
    verts2 = np.array(pts2_lat, dtype=np.int8)

    _, verts3 = load_crystal("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/c7_d3_chiral_best.json")
    _, verts4 = load_crystal("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json")

    print("\n--- PART 1: Exact Continuous-Torus Elastic Slack LP r_max(I_0) on (R/3.5Z)^d ---", flush=True)
    r2, pts2 = exact_elastic_slack_lp("d2_lat10", 2, verts2)
    r3, pts3 = exact_elastic_slack_lp("d3_chiral33", 3, verts3)
    r4, pts4 = exact_elastic_slack_lp("d4_euler108", 4, verts4)

    # 2. Continuous Soft-Core Elastic Nucleation from UNJAMMED templates:
    #    (a) d=4: start from 108 (pts4) + add 1..5 cubes (can continuous elasticity break 108 -> 109?!)
    #    (b) d=4: start from I_2 x I_2 (100 cubes, r_max=1.0500!) + add 8..12 cubes!
    #    (c) d=6: start from I_2^3 (1,000 cubes, r_max=1.0500!) + add 120..200 cubes (Gate = 1,198!)
    #    (d) d=6: start from I_3^2 (1,089 cubes!) + add 30..115 cubes (Gate = 1,198!)
    print("\n--- PART 2: Continuous-Torus Soft-Core Elastic Nucleation (Toy d=4 -> Target d=6) ---", flush=True)
    # Build I_2 x I_2 (100 cubes in d=4)
    pts2x2 = np.array([np.concatenate([p, q]) for p in pts2 for q in pts2])
    for n_ex in [8, 10, 13]:
        e, pl, c7 = continuous_softcore_nucleation(4, pts2x2, n_ex, steps=350, seed=400 + n_ex)
        print(f"  d=4 from I_2^2 (100) +{n_ex:2d} (M={100+n_ex}): raw_edges={e:4d}, peeled={pl:3d} (c7_ver={c7}, rate={pl**0.25:.6f})", flush=True)

    for n_ex in [1, 2, 5]:
        e, pl, c7 = continuous_softcore_nucleation(4, pts4, n_ex, steps=350, seed=450 + n_ex)
        print(f"  d=4 from euler108    +{n_ex:2d} (M={108+n_ex}): raw_edges={e:4d}, peeled={pl:3d} (c7_ver={c7}, rate={pl**0.25:.6f})", flush=True)

    # Build I_2^3 (1,000 cubes in d=6, r_max=1.0500!) and I_3^2 (1,089 cubes in d=6!)
    pts2x3 = np.array([np.concatenate([p, q, r]) for p in pts2 for q in pts2 for r in pts2])
    for n_ex in [120, 200]:
        e, pl, c7 = continuous_softcore_nucleation(6, pts2x3, n_ex, steps=180, seed=600 + n_ex)
        print(f"  d=6 from I_2^3 (1000) +{n_ex:3d} (M={1000+n_ex}): raw_edges={e:5d}, peeled={pl:4d} (c7_ver={c7}, rate={pl**(1/6):.6f})", flush=True)

    pts3x2 = np.array([np.concatenate([p, q]) for p in pts3 for q in pts3])
    for n_ex in [40, 110]:
        e, pl, c7 = continuous_softcore_nucleation(6, pts3x2, n_ex, steps=180, seed=650 + n_ex)
        print(f"  d=6 from I_3^2 (1089) +{n_ex:3d} (M={1089+n_ex}): raw_edges={e:5d}, peeled={pl:4d} (c7_ver={c7}, rate={pl**(1/6):.6f})", flush=True)

    # 3. Also test direct d=5 continuous soft-core nucleation from random + unjammed I_2 x I_3 (330 cubes -> 368!)
    pts2x3_5d = np.array([np.concatenate([p, q]) for p in pts2 for q in pts3])
    for n_ex in [38, 45]:
        e, pl, c7 = continuous_softcore_nucleation(5, pts2x3_5d, n_ex, steps=350, seed=500 + n_ex)
        print(f"  d=5 from I_2xI_3 (330) +{n_ex:2d} (M={330+n_ex}): raw_edges={e:4d}, peeled={pl:3d} (c7_ver={c7}, rate={pl**0.2:.6f})", flush=True)


if __name__ == "__main__":
    main()
