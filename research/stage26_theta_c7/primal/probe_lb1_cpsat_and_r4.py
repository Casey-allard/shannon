"""
Stage 26 Cycle 1 — Frontier L-B1 Final Exact Verification:
  1. Exact CP-SAT check on non-bipartite K=3 and K=4 unions of distinct [5, 3]_7 codes in C_7^5
     (confirming zero heuristic blind spot in probe_lb1_multisubspace_and_chiral_odd.cpp!).
  2. Degenerate-polar quadratic level sets Q(x) in S at fiber scale w ~ 7 (d=5, r=4, Q=2,401)
     matching C_7^c^4's fiber scale w ~ 7 (where pure-quad beat linear 16 > 13.39!).

Asymptotic Litmus Test:
  Verifies whether exact CP-SAT on K=3..4 non-parallel [5,3]_7 unions OR small-fiber (w~7)
  degenerate-polar quadratic varieties in C_7^5 can exceed 368 (3.2588400662^5).
"""
import math
import time
import numpy as np
from ortools.sat.python import cp_model

CERT_LB = 3.258840066218353


def is_ef_53(H):
    """H is 2 x 5 mod 7; check no nonzero {-1,0,1}^5 vector in ker(H)."""
    shifts = np.array(np.meshgrid(*([[0, 1, 6]] * 5))).T.reshape(-1, 5)[1:]
    prod = (shifts @ H.T) % 7
    return not np.any((prod[:, 0] == 0) & (prod[:, 1] == 0))


def code_pts_53(H, shift):
    """Return all 343 vertices of {x in F_7^5 : H x = H shift}."""
    all_x = np.array(np.meshgrid(*([np.arange(7)] * 5))).T.reshape(-1, 5)
    target = (H @ shift) % 7
    prod = (all_x @ H.T) % 7
    mask = (prod[:, 0] == target[0]) & (prod[:, 1] == target[1])
    return all_x[mask].astype(np.int8)


def exact_cpsat_mis(pts, time_limit=15.0):
    n = len(pts)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    n_edges = 0
    for i in range(n):
        df = (pts[i + 1:] - pts[i]) % 7
        cl = np.all((df == 0) | (df == 1) | (df == 6), axis=1)
        for j_off in np.where(cl)[0]:
            model.Add(x[i] + x[i + 1 + int(j_off)] <= 1)
            n_edges += 1
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 4
    st = solver.Solve(model)
    best = int(round(solver.ObjectiveValue()))
    ub = float(solver.BestObjectiveBound())
    return best, ub, solver.StatusName(st), n_edges


def main():
    print("=== Stage 26 Cycle 1 — Frontier L-B1 Exact CP-SAT & Small-Fiber r=4 Quad Check ===", flush=True)
    rng = np.random.default_rng(26099)
    # 1. Generate 10 distinct EF(5,3) codes
    Hs = []
    while len(Hs) < 10:
        H = rng.integers(0, 7, size=(2, 5))
        if is_ef_53(H):
            Hs.append(H)

    print("\n--- PART 1: Exact CP-SAT on K=3 Non-Bipartite Unions of Distinct [5, 3]_7 Codes (single=343, Gate=368) ---", flush=True)
    for tr in range(4):
        pts_map = {}
        for k in range(3):
            sh = np.zeros(5, dtype=int) if tr == 0 else rng.integers(0, 7, size=5)
            P = code_pts_53(Hs[(tr * 3 + k) % len(Hs)], sh)
            for p in P:
                pts_map[tuple(int(v) for v in p)] = p
        U = np.array(list(pts_map.values()), dtype=np.int8)
        t0 = time.time()
        best, ub, st, ne = exact_cpsat_mis(U, time_limit=20.0)
        print(f"  Trial {tr}: |U|={len(U)}, edges={ne} -> CP-SAT best={best} (UB={ub:.1f}, {st}, {time.time()-t0:.1f}s), rate={best**0.2:.6f}", flush=True)

    # 2. Small-fiber (r=4 -> Q=2,401 fibers of avg size 7!) quadratic level sets in C_7^5!
    print("\n--- PART 2: Small-Fiber (d=5, r=4, Q=2401, avg w=7) Degenerate-Polar & Pure Quadratic Varieties ---", flush=True)
    all_x = np.array(np.meshgrid(*([np.arange(7)] * 5))).T.reshape(-1, 5).astype(np.int32)
    pows7_4 = np.array([1, 7, 49, 343], dtype=np.int32)
    pows7_5 = np.array([1, 7, 49, 343, 2401], dtype=np.int32)
    shifts = np.array(np.meshgrid(*([[0, 1, 6]] * 5))).T.reshape(-1, 5)[1:].astype(np.int32)
    # Build an EF(5, 1) linear matrix H4 (4 x 5, avg fiber size 7)
    H4 = None
    for _ in range(5000):
        cand = rng.integers(0, 7, size=(4, 5))
        prod = (shifts @ cand.T) % 7
        if not np.any(np.all(prod == 0, axis=1)):
            H4 = cand
            break

    # Test: (a) Linear EF(5,1), (b) Rank-1 degenerate-polar quad pert of EF(5,1), (c) Sparse quad pert, (d) Pure quad H=0!
    for tag, mode in [("Linear_EF51", 0), ("DegPolar_Rank1_Pert", 1), ("Sparse_Quad_Pert", 2), ("Pure_Quad_H0", 3)]:
        best_direct = 0
        best_ef_cnt = 0
        for tr in range(1 if mode == 0 else 10):
            if mode == 0:
                F = (all_x @ H4.T) % 7
            elif mode == 1:
                c = rng.integers(0, 7, size=5)
                v = rng.integers(0, 7, size=4)
                if np.all(v == 0):
                    v[0] = 1
                q = ((all_x @ c) ** 2) % 7
                F = (all_x @ H4.T + np.outer(q, v)) % 7
            elif mode == 2:
                F = (all_x @ H4.T) % 7
                for _ in range(4):
                    a = int(rng.integers(0, 4))
                    i, j = int(rng.integers(0, 5)), int(rng.integers(0, 5))
                    coef = int(rng.integers(1, 7))
                    F[:, a] = (F[:, a] + coef * all_x[:, i] * all_x[:, j]) % 7
            else:
                F = np.zeros((16807, 4), dtype=np.int32)
                for a in range(4):
                    A = rng.integers(0, 7, size=(5, 5))
                    F[:, a] = np.sum((all_x @ A) * all_x, axis=1) % 7

            fid = (F @ pows7_4).astype(np.int32)
            # Check which fibers are edge-free (using quick grid lookup per shift!)
            ef = np.ones(2401, dtype=bool)
            sizes = np.bincount(fid, minlength=2401)
            # Check conflicts via all_x indexed by pows7_5:
            # Map each x to its base-7 index
            x_idx = (all_x @ pows7_5)
            fid_by_id = np.empty(16807, dtype=np.int32)
            fid_by_id[x_idx] = fid
            # Quick internal edge check on all 242 shifts!
            for sh in shifts:
                y_idx = (((all_x + sh) % 7) @ pows7_5)
                same = (fid == fid_by_id[y_idx])
                if np.any(same):
                    ef[fid[same]] = False
            n_ef = int(np.sum(ef & (sizes > 0)))
            if n_ef > best_ef_cnt:
                best_ef_cnt = n_ef
            # Greedy MIS on EF fibers (order by largest size, check collisions!)
            ef_ids = np.where(ef & (sizes > 0))[0]
            if len(ef_ids) == 0:
                continue
            order = ef_ids[np.argsort(-sizes[ef_ids])]
            # Greedy pack on 16,807 occupancy grid!
            blocked = np.zeros(16807, dtype=bool)
            # Group x_idx by fid
            fiber_pts = {}
            for xi, f in zip(x_idx, fid):
                if ef[f]:
                    fiber_pts.setdefault(int(f), []).append(int(xi))
            # Precompute shift table for fast marking? Just use coords!
            fiber_coords = {}
            for coord, f in zip(all_x, fid):
                if ef[f]:
                    fiber_coords.setdefault(int(f), []).append(coord)
            tot_w = 0
            for f in order:
                f = int(f)
                pts_f = np.array(fiber_coords[f], dtype=np.int32)
                ids_f = pts_f @ pows7_5
                if np.any(blocked[ids_f]):
                    continue
                tot_w += len(ids_f)
                # Mark closed neighborhood of pts_f!
                for pt in pts_f:
                    nb_ids = (((pt + shifts) % 7) @ pows7_5)
                    blocked[nb_ids] = True
                blocked[ids_f] = True
            if tot_w > best_direct:
                best_direct = tot_w
        print(f"  {tag:20s}: max_ef_fibers={best_ef_cnt:4d}/2401, best_direct_EF={best_direct:3d} (rate={best_direct**0.2 if best_direct>0 else 0:.6f}) vs Gate 368", flush=True)


if __name__ == "__main__":
    main()
