import os
os.environ["OMP_NUM_THREADS"] = "10"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
import time
import numpy as np
from ortools.sat.python import cp_model

DIR = "/home/callard/shannon/research/02_discovery_stages/stage13/stage3_gate1_g310"
N_COSETS = 7 ** 7  # 823,543
POWS7 = np.array([7**6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
G310_RAW = np.array([
    [2,0,0,5,2,1,0,4,1,3],
    [4,2,3,5,6,1,3,4,0,0],
    [0,4,2,4,2,6,3,5,2,2]
], dtype=np.int32)

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
W26 = 3.258840066218353


def rref_f7(G):
    G = G.copy() % 7
    k, d = G.shape
    r = 0
    pivs = []
    for c in range(d):
        if r >= k:
            break
        p = next((i for i in range(r, k) if G[i, c] != 0), -1)
        if p == -1:
            continue
        G[[r, p]] = G[[p, r]]
        G[r] = (G[r] * pow(int(G[r, c]), 5, 7)) % 7
        for i in range(k):
            if i != r and G[i, c] != 0:
                G[i] = (G[i] - G[i, c] * G[r]) % 7
        pivs.append(c)
        r += 1
    return G[:r], pivs


def build_tables():
    R, pivs = rref_f7(G310_RAW)
    assert pivs == [0, 1, 2]
    E = np.array(np.meshgrid(*([[-1, 0, 1]] * 10), indexing="ij")).reshape(10, -1).T
    r_np = ((-E[:, :3] % 7) @ R[:, 3:] + E[:, 3:]) % 7
    s_bad_all = np.unique(r_np @ POWS7)
    s_bad_nz = s_bad_all[s_bad_all != 0]
    s_bad_pts = np.array(np.unravel_index(s_bad_nz, (7,) * 7)).T.astype(np.int32)
    s_bad_mask = np.zeros(N_COSETS, dtype=bool)
    s_bad_mask[s_bad_all] = True
    coords = np.array(np.unravel_index(np.arange(N_COSETS, dtype=np.int32), (7,) * 7)).T.astype(np.int32)
    return R, s_bad_mask, s_bad_pts, coords


def verify_quotient(sol_ids, coords, s_bad_mask):
    c = coords[sol_ids]
    K = len(sol_ids)
    for i in range(K):
        diffs = ((c[i] - c[i + 1:]) % 7) @ POWS7
        if np.any(s_bad_mask[diffs]):
            raise AssertionError(f"Quotient conflict at row {i}")


def verify_decoded_c7_10(sol_ids, R, coords):
    U3 = np.array(np.meshgrid(*([range(7)] * 3), indexing="ij")).reshape(3, -1).T
    C0 = (U3 @ R) % 7  # (343, 10)
    # Check intra-coset 0 edges
    d0 = np.abs(C0[:, None, :] - C0[None, :, :])
    a0 = np.all((d0 <= 1) | (d0 == 6), axis=2)
    np.fill_diagonal(a0, False)
    assert not np.any(a0), "Intra-coset edge found!"

    # Decode full K * 343 vertices
    c_np = coords[sol_ids]  # (K, 7)
    reps_10 = np.hstack([np.zeros((len(sol_ids), 3), dtype=np.int32), c_np])
    pts = (reps_10[:, None, :] + C0[None, :, :]) % 7
    pts = pts.reshape(-1, 10).astype(np.int8)
    M = pts.shape[0]
    # Exact pairwise zero-edge check on all M vertices (chunked over i)
    for i in range(0, M, 256):
        end = min(M, i + 256)
        block = pts[i:end]  # (B, 10)
        # Check against pts[i:]
        rem = pts[i:]
        # Prune sequentially coord-by-coord to avoid huge (B, M, 10) array
        d01 = np.abs(block[:, None, 0] - rem[None, :, 0])
        m = (d01 <= 1) | (d01 == 6)
        for ax in range(1, 10):
            if not np.any(m):
                break
            da = np.abs(block[:, None, ax] - rem[None, :, ax])
            m &= ((da <= 1) | (da == 6))
        # Clear self-diagonal matches (r, i+r)
        for r in range(end - i):
            m[r, r] = False
        if np.any(m):
            raise AssertionError(f"Decoded C7^10 edge conflict in chunk {i}:{end}!")
    return pts


def spectral_audit_exact(sol_ids, R, coords):
    K = len(sol_ids)
    M = K * 343
    grid7 = np.zeros((7,) * 7, dtype=np.float64)
    c_np = coords[sol_ids]
    grid7[tuple(c_np.T)] = 1.0
    F7 = np.fft.fftn(grid7)
    P7 = np.abs(F7) ** 2
    P7_ac = P7.copy()
    P7_ac[(0,) * 7] = 0.0
    maxF = math.sqrt(float(np.max(P7_ac))) / K
    top_eta = np.unravel_index(np.argmax(P7_ac), (7,) * 7)

    # Map all eta in Z_7^7 to full dual xi in G310^perp:
    # xi_{[0..2]} = (-R[:, 3:] @ eta) mod 7, xi_{[3..9]} = eta
    R_np = R[:, 3:]  # (3, 7)
    xi0 = (-coords @ R_np[0]) % 7
    xi1 = (-coords @ R_np[1]) % 7
    xi2 = (-coords @ R_np[2]) % 7
    # Check hw and n3 for each of 823,543 dual frequencies
    is_nz = lambda x: (x != 0).astype(np.int8)
    is_3 = lambda x: ((x == 3) | (x == 4)).astype(np.int8)

    hw = is_nz(xi0) + is_nz(xi1) + is_nz(xi2) + np.sum(coords != 0, axis=1).astype(np.int8)
    n3 = is_3(xi0) + is_3(xi1) + is_3(xi2) + np.sum((coords == 3) | (coords == 4), axis=1).astype(np.int8)

    P7_flat = P7.ravel()
    ac_tot_full = (7.0 ** 10) * M - M * M
    # Full energy = 343^2 * sum_{eta != 0} P7[eta] = 343^2 * (7^7 K - K^2) = 7^{10} M - M^2
    in_012 = (hw > 0) & (n3 == 0)
    e_012 = (343.0 ** 2) * float(np.sum(P7_flat[in_012]))
    e_12 = (343.0 ** 2) * float(np.sum(P7_flat[(hw == 1) | (hw == 2)]))
    ac_1d2d_pct = 100.0 * e_12 / ac_tot_full
    lov_exact = (THETA ** 10) * M - M * M
    eff_mult = ((7.0 ** 10) * lov_exact / e_012) ** 0.1
    top_xi = (
        int((-np.array(top_eta) @ R_np[0]) % 7),
        int((-np.array(top_eta) @ R_np[1]) % 7),
        int((-np.array(top_eta) @ R_np[2]) % 7),
        *[int(v) for v in top_eta],
    )
    return {
        "maxF_M": maxF,
        "effMult": eff_mult,
        "ac_1d2d_pct": ac_1d2d_pct,
        "leak012_pct": 100.0 * e_012 / ac_tot_full,
        "top_xi": top_xi,
    }


def cpsat_lns_polish(init_sol, coords, s_bad_mask, s_bad_pts, time_budget=55.0):
    t0 = time.time()
    cur_sol = list(init_sol)
    cur_set = set(cur_sol)
    tight = np.zeros(N_COSETS, dtype=np.int32)
    for u in cur_sol:
        tight[((coords[u] - s_bad_pts) % 7) @ POWS7] += 1

    best_sol = list(cur_sol)
    rng = np.random.default_rng(2026)
    rnd = 0
    print(f"[CP-SAT] Start LNS polish: init_K={len(best_sol)}, budget={time_budget:.1f}s")

    while time.time() - t0 < time_budget - 1.5:
        rnd += 1
        mode = rnd % 3
        sol_arr = np.array(cur_sol, dtype=np.int32)
        k_unf = min(len(cur_sol), 24 if rnd % 2 == 0 else 32)
        if mode == 0:
            unfrozen = rng.choice(sol_arr, size=k_unf, replace=False).tolist()
        elif mode == 1:
            # Lowest tightness probe -> unfreeze its blockers + nearest cosets
            probes = rng.integers(0, N_COSETS, size=1024, dtype=np.int32)
            probes = probes[tight[probes] > 0]
            if len(probes) > 0:
                z = int(probes[int(np.argmin(tight[probes]))])
                diffs = ((coords[z] - coords[sol_arr]) % 7) @ POWS7
                blk = sol_arr[s_bad_mask[diffs]].tolist()
                unfrozen = blk[:k_unf]
                if len(unfrozen) < k_unf:
                    rem_pool = [x for x in cur_sol if x not in set(unfrozen)]
                    extra = rng.choice(rem_pool, size=min(len(rem_pool), k_unf - len(unfrozen)), replace=False).tolist()
                    unfrozen.extend(extra)
            else:
                unfrozen = rng.choice(sol_arr, size=k_unf, replace=False).tolist()
        else:
            # Pick random u0 in sol and find sol elements sharing smallest distance / Hamming closeness
            u0 = int(rng.choice(sol_arr))
            hdist = np.sum(coords[sol_arr] != coords[u0], axis=1)
            order = np.argsort(hdist)
            unfrozen = sol_arr[order[:k_unf]].tolist()

        unf_set = set(unfrozen)
        # Compute tight_fixed by subtracting unfrozen from tight
        tight_fixed = tight.copy()
        for u in unfrozen:
            tight_fixed[((coords[u] - s_bad_pts) % 7) @ POWS7] -= 1
        in_fixed = np.zeros(N_COSETS, dtype=bool)
        for u in cur_sol:
            if u not in unf_set:
                in_fixed[u] = True
        U = np.flatnonzero((tight_fixed == 0) & (~in_fixed))
        if len(U) > 900:
            # Keep all unfrozen + lowest-tight vertices in U
            u_non = U[~np.isin(U, unfrozen)]
            keep_n = 900 - len(unfrozen)
            if keep_n > 0 and len(u_non) > keep_n:
                ord_u = np.argsort(tight[u_non])[:keep_n]
                U = np.concatenate([np.array(unfrozen, dtype=np.int32), u_non[ord_u]])

        nu = len(U)
        if nu <= len(unfrozen):
            continue

        model = cp_model.CpModel()
        x = [model.NewBoolVar(f"x_{i}") for i in range(nu)]
        cu = coords[U]
        for i in range(nu):
            diffs = ((cu[i] - cu[i + 1:]) % 7) @ POWS7
            adj_j = np.flatnonzero(s_bad_mask[diffs]) + (i + 1)
            for j in adj_j:
                model.AddBoolOr([x[i].Not(), x[int(j)].Not()])
            if int(U[i]) in unf_set:
                model.AddHint(x[i], 1)
        model.Maximize(sum(x))

        rem_t = max(0.8, min(3.5, time_budget - (time.time() - t0) - 0.8))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = rem_t
        solver.parameters.num_search_workers = 10
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            picked = [int(U[i]) for i in range(nu) if solver.Value(x[i])]
            if len(picked) > len(unfrozen):
                # Update cur_sol and tight incrementally
                for u in unfrozen:
                    cur_set.remove(u)
                    tight[((coords[u] - s_bad_pts) % 7) @ POWS7] -= 1
                for u in picked:
                    cur_set.add(u)
                    tight[((coords[u] - s_bad_pts) % 7) @ POWS7] += 1
                cur_sol = sorted(cur_set)
                if len(cur_sol) > len(best_sol):
                    best_sol = list(cur_sol)
                    print(f"[CP-SAT rnd={rnd} t={time.time()-t0:.1f}s] IMPROVED K={len(best_sol)} (nu={nu}, st={solver.StatusName(st)})")
            elif len(picked) == len(unfrozen) and (rnd % 2 == 0):
                # Accept plateau move to diversify!
                for u in unfrozen:
                    cur_set.remove(u)
                    tight[((coords[u] - s_bad_pts) % 7) @ POWS7] -= 1
                for u in picked:
                    cur_set.add(u)
                    tight[((coords[u] - s_bad_pts) % 7) @ POWS7] += 1
                cur_sol = sorted(cur_set)

    print(f"[CP-SAT] Done in {time.time()-t0:.2f}s: rounds={rnd}, best_K={len(best_sol)}")
    return best_sol


def count_priv1_if_needed(pts, K):
    if K < 390:
        return None
    pows10 = 7 ** np.arange(9, -1, -1, dtype=np.int64)
    pt_ids = np.sort(pts.astype(np.int64) @ pows10)
    offsets = np.array(np.meshgrid(*([[-1, 0, 1]] * 10), indexing="ij")).reshape(10, -1).T
    offsets = offsets[np.any(offsets != 0, axis=1)].astype(np.int64)
    # Use uint8 counter over 7^10 (~282 MB) vectorized over chunks of offsets!
    cnt = np.zeros(7 ** 10, dtype=np.uint8)
    pts64 = pts.astype(np.int64)
    for off in offsets:
        ids = ((pts64 + off) % 7) @ pows10
        # saturate at 2 to keep uint8 safe
        cur = cnt[ids]
        cnt[ids] = np.where(cur < 2, cur + 1, 2)
    cnt[pt_ids] = 99
    return int(np.sum(cnt == 1))


def main():
    t0 = time.time()
    R, s_bad_mask, s_bad_pts, coords = build_tables()
    domA_sol = [int(x) for x in open(os.path.join(DIR, "domA_best_cosets.txt")).read().split()]
    gpu_sol = [int(x) for x in open(os.path.join(DIR, "gpu_best_cosets.txt")).read().split()]
    verify_quotient(domA_sol, coords, s_bad_mask)
    verify_quotient(gpu_sol, coords, s_bad_mask)
    print(f"[VERIFY] GPU solutions verified: K_domainA={len(domA_sol)}, K_domainB={len(gpu_sol)}")

    best_sol = cpsat_lns_polish(gpu_sol, coords, s_bad_mask, s_bad_pts, time_budget=55.0)
    verify_quotient(best_sol, coords, s_bad_mask)
    pts = verify_decoded_c7_10(best_sol, R, coords)
    K = len(best_sol)
    M = 343 * K
    rate = M ** 0.1
    spec = spectral_audit_exact(best_sol, R, coords)
    priv1 = count_priv1_if_needed(pts, K)

    with open(os.path.join(DIR, "best_g310_cosets.txt"), "w") as f:
        for cid in best_sol:
            f.write(f"{cid}\n")

    if K >= 394:
        verdict = "PASS (M1)"
    elif K == 393 and priv1 is not None and priv1 >= 2787:
        verdict = "PASS (M3)"
    else:
        verdict = "PRUNE (M1)/(M3)"

    summary = {
        "K_domainA": len(domA_sol),
        "M_domainA": 343 * len(domA_sol),
        "K_domainB_gpu": len(gpu_sol),
        "M_domainB_gpu": 343 * len(gpu_sol),
        "K_final": K,
        "M_final": M,
        "rate_M_pow_1_10": rate,
        "wave26_target_M": 135092.2614,
        "wave26_rate": W26,
        "lovasz_Q_G310": 471.014,
        "maxF_M": spec["maxF_M"],
        "effMult": spec["effMult"],
        "ac_1d2d_pct": spec["ac_1d2d_pct"],
        "leak012_pct": spec["leak012_pct"],
        "top_xi": spec["top_xi"],
        "priv1": priv1,
        "kill_switch_1a_verdict": verdict,
        "cpu_polish_verify_sec": round(time.time() - t0, 2),
    }
    with open(os.path.join(DIR, "gate1_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
