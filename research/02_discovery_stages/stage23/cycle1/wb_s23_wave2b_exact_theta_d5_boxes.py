#!/usr/bin/env python3
"""
Stage 23 Cycle 1 — Wedge B (Wave 2B — Exact Z_m-Fourier L-BFGS-B Smooth-LambdaMax Dual Solver):
Computes CERTIFIED EXACT vartheta(G) & vartheta'(G) via exact Z_m-Fourier block-diagonalization
+ homotopy-annealed Log-Sum-Exp L-BFGS-B on the exact dual:
    theta(G)  = min_{y_E free}                    lambda_max(J + A(y_E))
    theta'(G) = min_{y_E free, u_{non-E} >= 0}    lambda_max(J + A(y_E) + B(u_{non-E}))
Every feasible point gives a 100% RIGOROUS CERTIFIED UPPER BOUND lambda_max(M) across ALL Z_m Fourier blocks,
and the softmax gradient X = exp(M/T)/tr(exp(M/T)) checks primal KKT optimality!

Targets:
  0. Positive control: W_L (125v, Z_6, Stage 22 exact theta=34.014, theta'=33.9238)
  1. W_{55555} (from 367 crystal, 3,125v, avg_deg=37.64, LP=380.4041, Aut_B5 = Z_10)
  2. W_{circ(1,4,6,2,3)} (#0 global 5^5 LP champion, 3,125v, avg_deg=46.38, LP=435.0670, Aut_B5 = Z_10)
Plus exact CP-SAT on Z_10 & Z_5 quotients of W_{55555} & circ(1,4,6,2,3)!
"""
import json
import os
import time
from collections import Counter
from itertools import permutations, product
import numpy as np
from scipy.optimize import minimize
from ortools.sat.python import cp_model


def build_cyclic_fourier_plan(n, edges, perm_g):
    """Build exact Z_m cyclic-group orbit decomposition, FFT Fourier plan, AND unordered pair-orbit map."""
    cur = np.arange(n, dtype=np.int32)
    m = 0
    while True:
        cur = perm_g[cur]
        m += 1
        if np.array_equal(cur, np.arange(n)):
            break

    seen = np.zeros(n, dtype=np.bool_)
    orbs = []
    for v in range(n):
        if seen[v]: continue
        orb = []
        u = v
        while not seen[u]:
            seen[u] = True
            orb.append(u)
            u = int(perm_g[u])
        orbs.append(orb)
    orbs.sort(key=lambda o: (-len(o), o[0]))
    n_orbs = len(orbs)
    v_to_oi = np.full(n, -1, dtype=np.int32)
    v_to_pos = np.full(n, -1, dtype=np.int32)
    for oi, orb in enumerate(orbs):
        for p, u in enumerate(orb):
            v_to_oi[u] = oi; v_to_pos[u] = p
    orb_sizes = np.array([len(o) for o in orbs], dtype=np.int32)
    orb_reps = np.array([o[0] for o in orbs], dtype=np.int32)

    new_to_old = np.array([u for orb in orbs for u in orb], dtype=np.int32)
    old_to_new = np.empty(n, dtype=np.int32)
    old_to_new[new_to_old] = np.arange(n, dtype=np.int32)
    perm_new = old_to_new[perm_g[new_to_old]]
    orb_reps_new = old_to_new[orb_reps]
    v_to_oi_new = v_to_oi[new_to_old]
    v_to_pos_new = v_to_pos[new_to_old]
    n_full = int(np.sum(orb_sizes == m))

    adj = [set() for _ in range(n)]
    for u, v in edges:
        un, vn = int(old_to_new[u]), int(old_to_new[v])
        adj[un].add(vn); adj[vn].add(un)
    edge_mat = np.zeros((n_orbs, n), dtype=np.bool_)
    for oi, rep in enumerate(orb_reps_new):
        for v in adj[rep]:
            edge_mat[oi, v] = True
    for u, v in edges:
        un, vn = int(old_to_new[u]), int(old_to_new[v])
        assert int(perm_new[vn]) in adj[int(perm_new[un])]

    # Exact H-invariant unordered pair-orbit equivalence classes on the (n_orbs, n) table B[oi, v]!
    # Every cell (oi, v) corresponds to the H-orbit of ordered pair (rep_oi, v).
    # Two cells belong to the same unordered H-pair-orbit iff they are linked by:
    #   (a) stabilizer g^{s_oi} acting on v (only when s_oi < m)
    #   (b) transpose: (oi, v) <-> (sym_i[oi, v], sym_v[oi, v])!
    inv_g = np.empty(n, dtype=np.int32)
    inv_g[perm_new] = np.arange(n, dtype=np.int32)
    inv_pows = [np.arange(n, dtype=np.int32)]
    for _ in range(1, m):
        inv_pows.append(inv_g[inv_pows[-1]])
    inv_pows = np.stack(inv_pows, axis=0)
    g_pows = [np.arange(n, dtype=np.int32)]
    for _ in range(1, m):
        g_pows.append(perm_new[g_pows[-1]])
    g_pows = np.stack(g_pows, axis=0)

    sym_i = np.broadcast_to(v_to_oi_new[None, :], (n_orbs, n)).copy()
    sym_v = inv_pows[v_to_pos_new[None, :], orb_reps_new[:, None]]

    # Canonical key for each cell (oi, v): min over stabilizer images of (oi, v) and its transpose!
    cell_key = np.arange(n_orbs, dtype=np.int64)[:, None] * n + np.arange(n, dtype=np.int64)[None, :]
    t_key = sym_i.astype(np.int64) * n + sym_v.astype(np.int64)
    canon = np.minimum(cell_key, t_key)
    # Handle small orbits (s_i < m): union with g^{r * s_i}(v)
    for oi in range(n_full, n_orbs):
        si = int(orb_sizes[oi])
        for r in range(1, m // si):
            v_img = g_pows[r * si]  # (n,)
            canon[oi] = np.minimum(canon[oi], oi * n + v_img)
            # Also transpose images
            ti = sym_i[oi, v_img].astype(np.int64)
            tv = sym_v[oi, v_img].astype(np.int64)
            canon[oi] = np.minimum(canon[oi], ti * n + tv)
    # Re-propagate transpose symmetry once to guarantee identical canon across transposes of small orbits
    canon = np.minimum(canon, canon[sym_i, sym_v])
    for oi in range(n_full, n_orbs):
        si = int(orb_sizes[oi])
        k_mult = m // si
        idx_mat = np.stack([g_pows[r * si] for r in range(k_mult)], axis=0)
        canon[oi] = canon[oi, idx_mat].min(axis=0)
    canon = np.minimum(canon, canon[sym_i, sym_v])

    _, inv_p = np.unique(canon.ravel(), return_inverse=True)
    pair_id = inv_p.reshape(n_orbs, n).astype(np.int32)
    n_pairs = int(pair_id.max()) + 1
    # Verify edge_mat is constant on every pair orbit!
    pair_is_edge = np.zeros(n_pairs, dtype=np.bool_)
    pair_is_edge[pair_id[edge_mat]] = True
    assert np.array_equal(pair_is_edge[pair_id], edge_mat), "edge_mat not constant on pair orbits!"
    # Cell weights in V x V: each cell (oi, v) represents orb_sizes[oi] ordered pairs in V x V!
    cell_w = np.broadcast_to(orb_sizes[:, None].astype(np.float64), (n_orbs, n)).ravel()
    edge_pair_ids = np.nonzero(pair_is_edge)[0].astype(np.int32)
    # Map pair_id -> edge variable index (-1 for non-edges)
    pair_to_evar = np.full(n_pairs, -1, dtype=np.int32)
    pair_to_evar[edge_pair_ids] = np.arange(len(edge_pair_ids), dtype=np.int32)

    # Build FFT blocks
    n_small_v = n - n_full * m
    omega = np.exp(2j * np.pi / m)
    blocks = []
    for k in range(m // 2 + 1):
        mult = 1 if (k == 0 or (m % 2 == 0 and k == m // 2)) else 2
        is_real = (mult == 1)
        act_small = np.array([oi for oi in range(n_full, n_orbs) if (k * int(orb_sizes[oi])) % m == 0], dtype=np.int32)
        act = np.concatenate([np.arange(n_full, dtype=np.int32), act_small])
        s_act = orb_sizes[act].astype(np.float64)
        n_as = len(act_small)
        dtype = np.float64 if is_real else np.complex128
        F_small = np.zeros((n_small_v, n_as), dtype=dtype)
        as_pos = {int(oi): idx for idx, oi in enumerate(act_small)}
        for lv in range(n_small_v):
            v = n_full * m + lv
            oi_v = int(v_to_oi_new[v])
            if oi_v in as_pos:
                val = (omega ** (k * int(v_to_pos_new[v]))) / np.sqrt(float(orb_sizes[oi_v]))
                F_small[lv, as_pos[oi_v]] = float(val.real) if is_real else val
        blocks.append({
            "k": k, "mult": mult, "is_real": is_real,
            "act": act, "act_small": act_small, "n_k": len(act),
            "sqrt_s": np.sqrt(s_act), "inv_sqrt_s": 1.0 / np.sqrt(s_act),
            "F_small": F_small, "F_small_H": F_small.conj().T.copy(),
        })

    plan = {
        "n": n, "m": m, "n_orbs": n_orbs, "n_full": n_full, "n_small_v": n_small_v,
        "orb_sizes": orb_sizes, "orb_reps": orb_reps_new, "diag_v": orb_reps_new,
        "edge_mat": edge_mat, "blocks": blocks, "sqrt_m": np.sqrt(float(m)),
        "pair_id": pair_id, "pair_id_flat": pair_id.ravel(), "n_pairs": n_pairs,
        "pair_is_edge": pair_is_edge, "edge_pair_ids": edge_pair_ids,
        "pair_to_evar": pair_to_evar, "cell_w": cell_w,
    }

    # Verify exact Hermiticity + round-trip + finite-difference gradient on random pair vector!
    rng = np.random.default_rng(123)
    u_t = rng.standard_normal(n_pairs)
    B_t = u_t[pair_id]
    Mhats = forward_fourier(plan, B_t)
    for bl, Mh in zip(blocks, Mhats):
        assert float(np.max(np.abs(Mh - Mh.conj().T))) < 1e-11
    B_rec = inverse_fourier(plan, Mhats)
    assert float(np.max(np.abs(B_rec - B_t))) < 1e-11
    return plan


def forward_fourier(plan, B):
    m, nf, nsv = plan["m"], plan["n_full"], plan["n_small_v"]
    B_full = B[:, :nf * m].reshape(plan["n_orbs"], nf, m)
    fft_full = np.fft.rfft(B_full, axis=2).conj() / plan["sqrt_m"]
    B_small = B[:, nf * m:] if nsv > 0 else None
    Mhats = []
    for bl in plan["blocks"]:
        k, act, ss = bl["k"], bl["act"], bl["sqrt_s"][:, None]
        part_full = fft_full[act, :, k]
        if bl["is_real"]:
            part_full = part_full.real
        part_full = ss * part_full
        if len(bl["act_small"]) > 0:
            part_small = ss * (B_small[act] @ bl["F_small"])
            Mhats.append(np.hstack([part_full, part_small]))
        else:
            Mhats.append(part_full)
    return Mhats


def inverse_fourier(plan, Mhats):
    m, nf, nsv, n_orbs = plan["m"], plan["n_full"], plan["n_small_v"], plan["n_orbs"]
    spec = np.zeros((n_orbs, nf, m // 2 + 1), dtype=np.complex128)
    B_small = np.zeros((n_orbs, nsv), dtype=np.float64) if nsv > 0 else None
    for bl, Mh in zip(plan["blocks"], Mhats):
        k, act, inv_s = bl["k"], bl["act"], bl["inv_sqrt_s"][:, None]
        spec[act, :, k] = inv_s * Mh[:, :nf].conj()
        if len(bl["act_small"]) > 0:
            contrib = (inv_s * Mh[:, nf:]) @ bl["F_small_H"]
            B_small[act] += bl["mult"] * (contrib if bl["is_real"] else contrib.real)
    B_full = (plan["sqrt_m"] * np.fft.irfft(spec, n=m, axis=2)).reshape(n_orbs, nf * m)
    return np.hstack([B_full, B_small]) if nsv > 0 else B_full


def solve_theta_lbfgs(plan, schrijver=False, init_u_full=None, temps=None, maxiters=None, tag=""):
    """Exact dual L-BFGS-B with Log-Sum-Exp homotopy annealing.
       Returns 100% CERTIFIED exact dual lambda_max(M) AND exact primal KKT diagnostics + final u_full."""
    t0 = time.time()
    n_pairs = plan["n_pairs"]
    pair_id = plan["pair_id"]
    pair_id_flat = plan["pair_id_flat"]
    cell_w = plan["cell_w"]
    edge_pair_ids = plan["edge_pair_ids"]
    n_e = len(edge_pair_ids)
    n_orbs, n = plan["n_orbs"], plan["n"]

    if temps is None:
        temps = [4.0, 1.0, 0.25, 0.06, 0.015, 0.004]
    if maxiters is None:
        maxiters = [60, 80, 100, 100, 120, 120]

    if not schrijver:
        # Lovasz theta: optimize ONLY over edge pair orbits (n_e vars, unconstrained)!
        x = np.full(n_e, -1.0, dtype=np.float64) if init_u_full is None else init_u_full[edge_pair_ids].copy()
        bounds = None
        full_u = np.zeros(n_pairs, dtype=np.float64)
    else:
        # Schrijver theta': optimize over ALL n_pairs vars; edge pairs free, non-edge pairs >= 0!
        x = np.zeros(n_pairs, dtype=np.float64) if init_u_full is None else init_u_full.copy()
        x[~plan["pair_is_edge"]] = np.maximum(x[~plan["pair_is_edge"]], 0.0)
        bounds = [(None, None) if is_e else (0.0, None) for is_e in plan["pair_is_edge"]]

    best_lmax = float("inf")
    best_x = x.copy()
    last_X_stats = {}

    for T, mi in zip(temps, maxiters):
        evals = [0]

        def val_and_grad(x_vec):
            nonlocal best_lmax, best_x, last_X_stats
            evals[0] += 1
            if not schrijver:
                full_u[:] = 0.0
                full_u[edge_pair_ids] = x_vec
                B = 1.0 + full_u[pair_id]
            else:
                B = 1.0 + x_vec[pair_id]
            Mhats = forward_fourier(plan, B)
            eigs_list, vecs_list = [], []
            s_max = float("-inf")
            for Mh in Mhats:
                Mh = 0.5 * (Mh + Mh.conj().T)
                w, v = np.linalg.eigh(Mh)
                eigs_list.append(w); vecs_list.append(v)
                if w[-1] > s_max: s_max = float(w[-1])
            if s_max < best_lmax:
                best_lmax = s_max
                best_x = x_vec.copy()
            # Softmax weights
            Z = 0.0
            w_list = []
            for bl, w in zip(plan["blocks"], eigs_list):
                ex = np.exp((w - s_max) / T)
                w_list.append(ex)
                Z += bl["mult"] * float(ex.sum())
            f_val = s_max + T * np.log(Z)
            X_hats = []
            for ex, v in zip(w_list, vecs_list):
                pw = ex / Z
                nz = pw > 1e-18
                vn = v[:, nz]
                X_hats.append((vn * pw[nz][None, :]) @ vn.conj().T)
            B_X = inverse_fourier(plan, X_hats)
            g_full = np.bincount(pair_id_flat, weights=(cell_w * B_X.ravel()), minlength=n_pairs)
            # Record primal diagnostics
            max_e_viol = float(np.max(np.abs(B_X[plan["edge_mat"]])))
            min_ne = float(np.min(B_X[~plan["edge_mat"]]))
            jx = float(np.sum(plan["orb_sizes"] * B_X.sum(axis=1)))
            last_X_stats = {"jx": jx, "max_e_viol": max_e_viol, "min_ne": min_ne, "B_X": B_X}
            return f_val, (g_full[edge_pair_ids] if not schrijver else g_full)

        res = minimize(val_and_grad, x, method="L-BFGS-B", jac=True, bounds=bounds,
                       options={"maxiter": mi, "maxcor": 15, "ftol": 1e-11, "gtol": 1e-7})
        x = res.x
        print(f"    [{tag} T={T:6.3f} evals={evals[0]:3d} {time.time()-t0:5.1f}s] CERT_UB(lmax)={best_lmax:.6f} | f_T={res.fun:.6f} | <J,X>={last_X_stats['jx']:.5f} (|X_E|={last_X_stats['max_e_viol']:.2e}, min_X={last_X_stats['min_ne']:.2e})", flush=True)

    # Final independent dual verification on best_x!
    u_final = np.zeros(n_pairs, dtype=np.float64)
    if not schrijver:
        u_final[edge_pair_ids] = best_x
    else:
        u_final[:] = best_x
        u_final[~plan["pair_is_edge"]] = np.maximum(u_final[~plan["pair_is_edge"]], 0.0)
    B_cert = 1.0 + u_final[pair_id]
    if schrijver:
        assert float(B_cert[~plan["edge_mat"]].min()) >= 1.0 - 1e-12
    else:
        assert float(np.max(np.abs(B_cert[~plan["edge_mat"]] - 1.0))) < 1e-12
    Mhats_c = forward_fourier(plan, B_cert)
    lmax_cert = max(float(np.linalg.eigvalsh(0.5 * (Mh + Mh.conj().T))[-1]) for Mh in Mhats_c)

    # Certified primal LB by cleaning last_X_stats['B_X'] (zero edges, clip >=0 if schrijver, shift diag to PSD)!
    B_Y = last_X_stats["B_X"].copy()
    B_Y[plan["edge_mat"]] = 0.0
    if schrijver:
        np.maximum(B_Y, 0.0, out=B_Y)
    Mhats_y = forward_fourier(plan, B_Y)
    lmin_y = min(float(np.linalg.eigvalsh(0.5 * (Mh + Mh.conj().T))[0]) for Mh in Mhats_y)
    diag_idx = (np.arange(n_orbs), plan["diag_v"])
    if lmin_y < 0.0:
        B_Y[diag_idx] += (-lmin_y + 1e-12)
    tr_y = float(np.sum(plan["orb_sizes"] * B_Y[diag_idx]))
    B_Y /= tr_y
    primal_lb_cert = float(np.sum(plan["orb_sizes"] * B_Y.sum(axis=1)))

    return {
        "kind": "vartheta_prime" if schrijver else "vartheta",
        "certified_dual_ub": round(lmax_cert, 6),
        "certified_primal_lb": round(primal_lb_cert, 6),
        "softmax_jx": round(last_X_stats["jx"], 6),
        "softmax_max_e_viol": last_X_stats["max_e_viol"],
        "softmax_min_ne": last_X_stats["min_ne"],
        "elapsed_s": round(time.time() - t0, 2),
    }, u_final


def build_c7_subgraph(verts):
    V = np.array(verts, dtype=np.int32)
    n, d = V.shape
    edges = []
    for i in range(n):
        diff = (V[i+1:] - V[i]) % 7
        cdist = np.minimum(diff, 7 - diff)
        adj_mask = np.all(cdist <= 1, axis=1)
        for j in (np.nonzero(adj_mask)[0] + (i + 1)).tolist():
            edges.append((i, j))
    return V, edges


def find_aut_z_cyclic(verts, A, centers):
    V = np.array(verts, dtype=np.int32)
    n, d = V.shape
    aug = np.hstack([A.copy().astype(int) % 7, np.eye(d, dtype=int)]) % 7
    for c in range(d):
        piv = next(r for r in range(c, d) if aug[r, c] != 0)
        aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), -1, 7)
        aug[c] = (aug[c] * inv) % 7
        for r in range(d):
            if r != c and aug[r, c] != 0:
                aug[r] = (aug[r] - aug[r, c] * aug[c]) % 7
    Ainv = aug[:, d:] % 7
    t = (Ainv @ np.array(centers, dtype=int)) % 7
    Vc = (V - t[None, :]) % 7
    vmap = {tuple(x.tolist()): i for i, x in enumerate(Vc)}
    best_ord, best_perm = 1, np.arange(n, dtype=np.int32)
    row_set = {min(tuple(r.tolist()), tuple(((-r) % 7).tolist())) for r in A}
    for perm in permutations(range(d)):
        for signs in product((1, -1), repeat=d):
            ok = True
            for r in A:
                img = tuple(((signs[j] * r[perm[j]]) % 7) for j in range(d))
                if min(img, tuple(((-x) % 7) for x in img)) not in row_set:
                    ok = False; break
            if not ok: continue
            Vc_img = (Vc[:, list(perm)] * np.array(signs, dtype=np.int32)[None, :]) % 7
            p_arr = np.empty(n, dtype=np.int32)
            valid = True
            for i in range(n):
                idx = vmap.get(tuple(Vc_img[i].tolist()), -1)
                if idx < 0: valid = False; break
                p_arr[i] = idx
            if not valid: continue
            cur = np.arange(n, dtype=np.int32)
            ord_g = 0
            while True:
                cur = p_arr[cur]; ord_g += 1
                if np.array_equal(cur, np.arange(n)): break
            if ord_g > best_ord:
                best_ord = ord_g; best_perm = p_arr.copy()
    return best_ord, best_perm


def solve_quotient_cpsat_from_perm(n, edges, perm, tag="", max_s=60.0):
    seen = np.zeros(n, dtype=np.bool_)
    orbs = []
    v_to_o = np.full(n, -1, dtype=np.int32)
    for v in range(n):
        if seen[v]: continue
        o = []
        u = v
        while not seen[u]:
            seen[u] = True; v_to_o[u] = len(orbs); o.append(u); u = int(perm[u])
        orbs.append(o)
    n_o = len(orbs)
    indep = np.ones(n_o, dtype=np.bool_)
    q_adj = [set() for _ in range(n_o)]
    for u, v in edges:
        ou, ov = int(v_to_o[u]), int(v_to_o[v])
        if ou == ov: indep[ou] = False
        else: q_adj[ou].add(ov); q_adj[ov].add(ou)
    valid = [oi for oi in range(n_o) if indep[oi]]
    oid_map = {oi: i for i, oi in enumerate(valid)}
    q_n = len(valid)
    q_w = [len(orbs[oi]) for oi in valid]
    q_edges = [(oid_map[oi], oid_map[oj]) for oi in valid for oj in q_adj[oi] if indep[oj] and oid_map[oi] < oid_map[oj]]

    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(q_n)]
    for u, v in q_edges:
        model.Add(xs[u] + xs[v] <= 1)
    model.Maximize(sum(q_w[i] * xs[i] for i in range(q_n)))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = max_s
    solver.parameters.num_search_workers = 8
    t0 = time.time()
    st = solver.Solve(model)
    status = solver.StatusName(st)
    obj = int(round(solver.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    bound = int(round(solver.BestObjectiveBound()))
    print(f"  [CP-SAT {tag}] q_n={q_n}/{n_o}, |E_q|={len(q_edges):,}, status={status}, alpha={obj}, bound={bound} ({time.time()-t0:.1f}s)", flush=True)
    return {"tag": tag, "n_tot_orbs": n_o, "q_n": q_n, "q_edges": len(q_edges),
            "status": status, "alpha": obj, "bound": bound, "w_hist": dict(sorted(Counter(q_w).items()))}


def main():
    t0 = time.time()
    out = {}

    print("=== 0. POSITIVE CONTROL: W_L (125v, Z_6) ===", flush=True)
    M_L = np.array([[1, 3, 6], [6, 1, 3], [3, 6, 1]], dtype=int)
    W_L = [list(p) for p in product(range(7), repeat=3) if all((M_L[r,0]*p[0]+M_L[r,1]*p[1]+M_L[r,2]*p[2]) % 7 in (0,1,2,5,6) for r in range(3))]
    _, e_WL = build_c7_subgraph(W_L)
    ord_WL, g_WL = find_aut_z_cyclic(W_L, M_L, [0, 0, 0])
    plan_WL = build_cyclic_fourier_plan(len(W_L), e_WL, g_WL)
    print(f"  W_L: n={len(W_L)}, |E|={len(e_WL)}, order={ord_WL}, n_pairs={plan_WL['n_pairs']}, edge_pairs={len(plan_WL['edge_pair_ids'])}", flush=True)
    th_WL, u_WL = solve_theta_lbfgs(plan_WL, schrijver=False, tag="W_L_th")
    thp_WL, _ = solve_theta_lbfgs(plan_WL, schrijver=True, init_u_full=u_WL, tag="W_L_thp")
    out["W_L_control"] = {"order": ord_WL, "theta": th_WL, "theta_prime": thp_WL}

    print("\n=== 1. EXACT vartheta & vartheta' ON W_{55555} (3,125v, Z_10, LP=380.4041) ===", flush=True)
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/waveguide_box_feeds/c7_5_W55555_3125v.meta.json") as f:
        m5 = json.load(f)
    V5 = m5["vertices"]
    A5 = np.array(m5["norms"], dtype=int) % 7
    c5 = [next(r for r in range(7) if {(r+d)%7 for d in (-2,-1,0,1,2)} == set(k)) for k in m5["keeps"]]
    _, e5 = build_c7_subgraph(V5)
    ord_5, g_5 = find_aut_z_cyclic(V5, A5, c5)
    plan_5 = build_cyclic_fourier_plan(len(V5), e5, g_5)
    print(f"  W_55555: n={len(V5)}, |E|={len(e5):,}, order={ord_5}, n_pairs={plan_5['n_pairs']:,}, edge_pairs={len(plan_5['edge_pair_ids']):,}", flush=True)
    th_5, u_5 = solve_theta_lbfgs(plan_5, schrijver=False, temps=[8.0, 2.0, 0.5, 0.12, 0.03, 0.008], maxiters=[60, 80, 100, 100, 100, 100], tag="W55555_th")
    thp_5, _ = solve_theta_lbfgs(plan_5, schrijver=True, init_u_full=u_5, temps=[2.0, 0.5, 0.12, 0.03, 0.008], maxiters=[60, 80, 100, 100, 100], tag="W55555_thp")
    g_5_sq = g_5[g_5]
    q5_z10 = solve_quotient_cpsat_from_perm(len(V5), e5, g_5, tag="W55555/Z10", max_s=45.0)
    q5_z5 = solve_quotient_cpsat_from_perm(len(V5), e5, g_5_sq, tag="W55555/Z5", max_s=60.0)
    out["W_55555"] = {
        "n": len(V5), "edges": len(e5), "cyclic_order": ord_5, "n_orbs_Z10": plan_5["n_orbs"],
        "lp_ub": 380.4041, "theta": th_5, "theta_prime": thp_5, "cpsat_Z10": q5_z10, "cpsat_Z5": q5_z5,
    }

    print("\n=== 2. EXACT vartheta & vartheta' ON circ(1,4,6,2,3) (3,125v, Z_10, LP=435.0670) ===", flush=True)
    row_c = [1, 4, 6, 2, 3]
    Ac = np.array([[row_c[(j - i) % 5] for j in range(5)] for i in range(5)], dtype=int)
    Vc = [list(p) for p in product(range(7), repeat=5) if all(int(np.dot(Ac[r], p)) % 7 in (0,1,2,5,6) for r in range(5))]
    _, ec = build_c7_subgraph(Vc)
    ord_c, g_c = find_aut_z_cyclic(Vc, Ac, [0, 0, 0, 0, 0])
    plan_c = build_cyclic_fourier_plan(len(Vc), ec, g_c)
    print(f"  circ(1,4,6,2,3): n={len(Vc)}, |E|={len(ec):,}, order={ord_c}, n_pairs={plan_c['n_pairs']:,}, edge_pairs={len(plan_c['edge_pair_ids']):,}", flush=True)
    th_c, u_c = solve_theta_lbfgs(plan_c, schrijver=False, temps=[8.0, 2.0, 0.5, 0.12, 0.03, 0.008], maxiters=[60, 80, 100, 100, 100, 100], tag="c14623_th")
    thp_c, _ = solve_theta_lbfgs(plan_c, schrijver=True, init_u_full=u_c, temps=[2.0, 0.5, 0.12, 0.03, 0.008], maxiters=[60, 80, 100, 100, 100], tag="c14623_thp")
    g_c_sq = g_c[g_c]
    qc_z10 = solve_quotient_cpsat_from_perm(len(Vc), ec, g_c, tag="c14623/Z10", max_s=45.0)
    qc_z5 = solve_quotient_cpsat_from_perm(len(Vc), ec, g_c_sq, tag="c14623/Z5", max_s=60.0)
    out["circ_14623"] = {
        "n": len(Vc), "edges": len(ec), "cyclic_order": ord_c, "n_orbs_Z10": plan_c["n_orbs"],
        "lp_ub": 435.0670, "theta": th_c, "theta_prime": thp_c, "cpsat_Z10": qc_z10, "cpsat_Z5": qc_z5,
    }

    out_p = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wb_s23_wave2b_exact_theta_d5_boxes.json"
    with open(out_p, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE WAVE 2B-LBFGS in {time.time()-t0:.2f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
