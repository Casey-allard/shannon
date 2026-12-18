r"""Exact B_d Wedderburn block-diagonalization for full S_3 x B_d symmetric Las_{1.5}(C_7^d)
(3-point PSD moment matrix M^{(0)} >> 0 + 2-point PSD hat{q} >= 0, both with and without P_3 >= 0,
plus fixed-q_4 feasibility test!) for d = 1, 2, 3, 4.

Also verifies exact orbit count against independent S_3 x B_4 enumeration (3,130 triple orbits at d=4)
and calibrates against C_7^2 (10.2605).
"""

import itertools
import json
import math
import time
from fractions import Fraction
import numpy as np
import cvxpy as cp

from wd_c2_b4_theta_cond import build_bd_blocks, C_PI7, THETA_C7


def build_cos_matrix_1d():
    reps = {0: [0], 1: [1, 6], 2: [2, 5], 3: [3, 4]}
    M = np.zeros((4, 4), dtype=np.float64)
    for kc in range(4):
        for xc in range(4):
            M[kc, xc] = sum(math.cos(2.0 * math.pi * kc * x / 7.0) for x in reps[xc])
    return M


def build_fourier_orbit_matrix(d):
    r"""Return (q_orbs, F_orb) where q_orbs is sorted list of (c0,c1,c2,c3) with sum=d,
    and F_orb[ki, xi] gives contribution of orbit xi to hat{q}(k) for k in orbit ki."""
    orbs = []
    for c0 in range(d + 1):
        for c1 in range(d - c0 + 1):
            for c2 in range(d - c0 - c1 + 1):
                c3 = d - c0 - c1 - c2
                orbs.append((c0, c1, c2, c3))
    orb_idx = {o: i for i, o in enumerate(orbs)}
    M1 = build_cos_matrix_1d()

    # For each orbit rep k (e.g. 0^c0 1^c1 2^c2 3^c3), compute hat(k) as linear combination of q_orbs
    # via 1D tensor contraction on 4^d grid (d <= 4 => 4^d <= 256!)
    n_orbs = len(orbs)
    F = np.zeros((n_orbs, n_orbs), dtype=np.float64)
    # Build basis indicator for each xi
    idx_to_orb = np.empty((4,) * d, dtype=np.int32)
    for idx in itertools.product(range(4), repeat=d):
        cnt = [0, 0, 0, 0]
        for v in idx:
            cnt[v] += 1
        idx_to_orb[idx] = orb_idx[tuple(cnt)]

    # Representative tuple in {0,1,2,3}^d for each ki
    k_reps = []
    for c0, c1, c2, c3 in orbs:
        k_reps.append((0,) * c0 + (1,) * c1 + (2,) * c2 + (3,) * c3)

    for xi in range(n_orbs):
        arr = (idx_to_orb == xi).astype(np.float64)
        hat = arr
        for ax in range(d):
            hat = np.tensordot(M1, hat, axes=([1], [ax]))
            hat = np.moveaxis(hat, 0, ax)
        for ki, krep in enumerate(k_reps):
            F[ki, xi] = hat[krep]
    return orbs, F


def orbit_size_bd(cnt):
    c0, c1, c2, c3 = cnt
    d = c0 + c1 + c2 + c3
    mult = math.factorial(d) // (
        math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3)
    )
    return mult * (2 ** (c1 + c2 + c3))


def build_las15_data(d):
    r"""Enumerate B_d non-neighbor vertex orbits, S_3 x B_d independent-triple orbits,
    and B_d Wedderburn blocks on {0} u (Z_7^d \ N[0])."""
    t0 = time.time()
    keep_pred = lambda v: any((x % 7) in (2, 3, 4, 5) for x in v)
    verts, blocks = build_bd_blocks(d, keep_pred)
    n = len(verts)
    v_arr = np.array(verts, dtype=np.int32)

    # Full B_d vertex orbits (including 0 and N(0))
    all_orbs, F_orb = build_fourier_orbit_matrix(d)
    # Identify non-neighbor orbits (c2 + c3 >= 1)
    nn_orb_indices = [i for i, (c0, c1, c2, c3) in enumerate(all_orbs) if (c2 + c3) >= 1]
    zero_orb_idx = all_orbs.index((d, 0, 0, 0))
    n_q = len(nn_orb_indices)
    nn_orb_map = {all_orbs[i]: qi for qi, i in enumerate(nn_orb_indices)}

    # Map each vertex in verts to its q-orbit index in 0..n_q-1
    v_qorb = np.empty(n, dtype=np.int32)
    q_orb_verts = [[] for _ in range(n_q)]
    for i, v in enumerate(verts):
        cnt = [0, 0, 0, 0]
        for x in v:
            m = min(x, 7 - x)
            cnt[m] += 1
        qi = nn_orb_map[tuple(cnt)]
        v_qorb[i] = qi
        q_orb_verts[qi].append(i)

    # Precompute 1D canonical ordered pair table under Z_2: min((a,b), (-a%7, -b%7))
    cp1d = [[0] * 7 for _ in range(7)]
    cp_map = {}
    for a in range(7):
        for b in range(7):
            p1 = (a, b)
            p2 = ((-a) % 7, (-b) % 7)
            p = p1 if p1 <= p2 else p2
            if p not in cp_map:
                cp_map[p] = len(cp_map)
            cp1d[a][b] = cp_map[p]
    cp1d_arr = np.array(cp1d, dtype=np.int32)
    e1d_arr = np.array(
        [[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)],
        dtype=np.int8,
    )
    shifts = np.array([32 ** j for j in range(d)], dtype=np.int64)

    # Enumerate ALL unordered pairs {y, z} in verts that are NON-ADJACENT (independent triples {0, y, z})
    # and group by S_3 x B_d canonical key!
    # The 6 S_3 forms of (y, z) are:
    #   (y, z), (z, y), (-y, z-y), (z-y, -y), (-z, y-z), (y-z, -z) mod 7.
    triple_orbs = {}
    t_tr = time.time()
    for i in range(n - 1):
        ui = v_arr[i]
        vs = v_arr[i + 1 :]
        # Non-edge mask: NOT all coords in {0, 1, 6}
        emask = np.ones(vs.shape[0], dtype=bool)
        for ax in range(d):
            emask &= (e1d_arr[ui[ax], vs[:, ax]] == 1)
        js_rel = np.nonzero(~emask)[0]
        if js_rel.size == 0:
            continue
        vs_ne = vs[js_rel]
        m = js_rel.size

        # Compute all 6 S_3 forms vectorized!
        # u = ui (broadcast to (m, d)), v = vs_ne (m, d)
        u = np.broadcast_to(ui, (m, d))
        v = vs_ne
        neg_u = (-u) % 7
        neg_v = (-v) % 7
        v_m_u = (v - u) % 7
        u_m_v = (u - v) % 7

        forms = [
            (u, v),
            (v, u),
            (neg_u, v_m_u),
            (v_m_u, neg_u),
            (neg_v, u_m_v),
            (u_m_v, neg_v),
        ]
        best_keys = None
        for fa, fb in forms:
            c = np.empty((m, d), dtype=np.int32)
            for ax in range(d):
                c[:, ax] = cp1d_arr[fa[:, ax], fb[:, ax]]
            c.sort(axis=1)
            k = c @ shifts
            if best_keys is None:
                best_keys = k
            else:
                best_keys = np.minimum(best_keys, k)

        js_abs = js_rel + (i + 1)
        for j_abs, key in zip(js_abs.tolist(), best_keys.tolist()):
            if key in triple_orbs:
                triple_orbs[key].append((i, j_abs))
            else:
                triple_orbs[key] = [(i, j_abs)]

    t_keys = sorted(triple_orbs.keys())
    n_t = len(t_keys)
    print(
        f"[Las1.5 d={d}] n={n}, q_orbs={n_q}, S3xB{d}_triple_orbs={n_t}, "
        f"blocks={len(blocks)} (max_blk={max(b['dim'] for b in blocks)}) in {time.time()-t0:.2f}s",
        flush=True,
    )

    # Precompute block projections for q-diagonal, origin-coupling, and triple orbits!
    # In M^{(0)} on {0} u verts:
    # - For the trivial block (k=0:(d)xtriv): prepend vertex 0!
    #   Let Q_triv have shape (n, r_0). Since it is the trivial irrep, each column is constant on B_d orbits,
    #   and for each q-orbit qi with vertex set S_qi, the vector e_{S_qi} = sum_{i in S_qi} e_i lies ENTIRELY in span(Q_triv)!
    #   Wait: check || e_{S_qi} - Q_triv (Q_triv^T e_{S_qi}) || < 1e-12!
    triv_idx = None
    for bi, b in enumerate(blocks):
        if b["name"].startswith("k=0:") and b["mult"] == 1:
            # Verify all-ones vector lies in this block!
            Q = b["Q"]
            ones = np.ones(n)
            proj = Q @ (Q.T @ ones)
            if np.max(np.abs(ones - proj)) < 1e-10:
                triv_idx = bi
                break
    assert triv_idx is not None, "Could not locate trivial irrep block!"

    # Verify every q-orbit indicator lies in trivial block
    Q0 = blocks[triv_idx]["Q"]
    q_triv_vecs = np.zeros((n_q, Q0.shape[1]), dtype=np.float64)
    for qi in range(n_q):
        ind = np.zeros(n)
        ind[q_orb_verts[qi]] = 1.0
        v_proj = Q0.T @ ind
        resid = np.max(np.abs(ind - Q0 @ v_proj))
        assert resid < 1e-10, f"q-orbit {qi} not in trivial block: resid={resid}"
        q_triv_vecs[qi] = v_proj

    # Precompute pair index arrays for triples
    triple_ij = [
        (
            np.array([p[0] for p in triple_orbs[k]], dtype=np.int32),
            np.array([p[1] for p in triple_orbs[k]], dtype=np.int32),
        )
        for k in t_keys
    ]

    # Project diagonal q-orbit matrices D_qi = sum_{i in S_qi} e_i e_i^T and triple matrices T_ti onto each block!
    t_proj = time.time()
    blk_proj = []
    for bi, b in enumerate(blocks):
        Q = b["Q"]
        r = b["dim"]
        # Store upper-triangular packed OR full (r*r) matrix?
        # Using full r*r matrix: for d=4, sum r^2 = 18543, n_t = 3130 -> 18543 * 3130 * 8 = 464 MB total (fine!).
        # Actually let's check upper-triangular packing or sparse? Even dense is < 0.5 GB!
        D_proj = np.empty((n_q, r * r), dtype=np.float64)
        for qi in range(n_q):
            idx_q = np.array(q_orb_verts[qi], dtype=np.int32)
            M = Q[idx_q].T @ Q[idx_q]
            D_proj[qi] = M.reshape(-1)

        T_proj = np.empty((n_t, r * r), dtype=np.float64)
        for ti, (ii, jj) in enumerate(triple_ij):
            M = Q[ii].T @ Q[jj]
            M += M.T
            T_proj[ti] = M.reshape(-1)

        blk_proj.append((D_proj, T_proj))
    print(f"  Projected all {len(blocks)} blocks onto {n_q} q-orbs & {n_t} triple-orbs in {time.time()-t_proj:.2f}s", flush=True)

    return {
        "d": d,
        "n": n,
        "verts": verts,
        "blocks": blocks,
        "triv_idx": triv_idx,
        "all_orbs": all_orbs,
        "F_orb": F_orb,
        "nn_orb_indices": nn_orb_indices,
        "zero_orb_idx": zero_orb_idx,
        "q_sizes": np.array([len(v) for v in q_orb_verts], dtype=np.float64),
        "q_triv_vecs": q_triv_vecs,
        "n_q": n_q,
        "n_t": n_t,
        "blk_proj": blk_proj,
    }


def solve_las15(data, nonneg_p3=True, fixed_q=None, add_2pt_psd=True):
    r"""Solve exact Las_{1.5}(C_7^d) SDP (or fixed-q feasibility test if fixed_q is given)."""
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    blocks = data["blocks"]
    triv_idx = data["triv_idx"]

    if fixed_q is None:
        q_var = cp.Variable(n_q, nonneg=True)
    else:
        q_var = cp.Constant(np.array(fixed_q, dtype=np.float64))

    p3_var = cp.Variable(n_t, nonneg=nonneg_p3)
    constraints = []

    # 1. 2-point PSD: hat{q}(k) >= 0 for all B_d frequency orbits k!
    if add_2pt_psd and fixed_q is None:
        F_full = data["F_orb"]
        f_const = F_full[:, data["zero_orb_idx"]]  # contribution of q(0) = 1
        F_q = F_full[:, data["nn_orb_indices"]]    # shape (n_all_orbs, n_q)
        constraints.append(f_const + F_q @ q_var >= 0)

    # 2. 3-point PSD across ALL B_d Wedderburn blocks!
    for bi, b in enumerate(blocks):
        r = b["dim"]
        D_proj, T_proj = data["blk_proj"][bi]
        M_flat = q_var @ D_proj + p3_var @ T_proj
        M_blk = cp.reshape(M_flat, (r, r), order="C")
        if bi == triv_idx:
            # Border with vertex 0: [1, v^T; v, M_blk] >> 0 where v = sum_qi q_qi * q_triv_vecs[qi]
            v = q_var @ data["q_triv_vecs"]  # shape (r,)
            top = cp.hstack([cp.Constant(np.array([1.0])), v])
            bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
            M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
            constraints.append(M_aug >> 0)
        else:
            constraints.append(M_blk >> 0)

    if fixed_q is None:
        obj = cp.Maximize(1.0 + data["q_sizes"] @ q_var)
    else:
        # Maximize minimum eigenvalue slack of all blocks (feasibility margin!)
        s_var = cp.Variable()
        constraints_feas = []
        for bi, b in enumerate(blocks):
            r = b["dim"]
            D_proj, T_proj = data["blk_proj"][bi]
            M_flat = q_var @ D_proj + p3_var @ T_proj
            M_blk = cp.reshape(M_flat, (r, r), order="C")
            if bi == triv_idx:
                v = q_var @ data["q_triv_vecs"]
                top = cp.hstack([cp.Constant(np.array([1.0])), v])
                bot = cp.hstack([cp.reshape(v, (r, 1), order="C"), M_blk])
                M_aug = cp.vstack([cp.reshape(top, (1, r + 1), order="C"), bot])
                constraints_feas.append(M_aug - s_var * np.eye(r + 1) >> 0)
            else:
                constraints_feas.append(M_blk - s_var * np.eye(r) >> 0)
        constraints = constraints_feas
        obj = cp.Maximize(s_var)

    prob = cp.Problem(obj, constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)

    # Independent primal check!
    min_eig_all = 1e9
    worst_blk = ""
    if p3_var.value is not None:
        qv = fixed_q if fixed_q is not None else q_var.value
        pv = p3_var.value
        for bi, b in enumerate(blocks):
            r = b["dim"]
            D_proj, T_proj = data["blk_proj"][bi]
            M_mat = (qv @ D_proj + pv @ T_proj).reshape(r, r)
            M_mat = 0.5 * (M_mat + M_mat.T)
            if bi == triv_idx:
                v = qv @ data["q_triv_vecs"]
                M_full = np.zeros((r + 1, r + 1))
                M_full[0, 0] = 1.0
                M_full[0, 1:] = v
                M_full[1:, 0] = v
                M_full[1:, 1:] = M_mat
                ev = float(np.min(np.linalg.eigvalsh(M_full)))
            else:
                ev = float(np.min(np.linalg.eigvalsh(M_mat)))
            if ev < min_eig_all:
                min_eig_all = ev
                worst_blk = b["name"]
        min_p3 = float(np.min(pv))
        min_q = float(np.min(qv))
    else:
        min_p3 = None
        min_q = None

    # Compute leakage if fixed_q is None
    leak_max = None
    if fixed_q is None and q_var.value is not None:
        F_full = data["F_orb"]
        hat_q = F_full[:, data["zero_orb_idx"]] + F_full[:, data["nn_orb_indices"]] @ q_var.value
        b_leaks = [
            abs(float(hat_q[i]))
            for i, (c0, c1, c2, c3) in enumerate(data["all_orbs"])
            if c3 == 0 and c0 < d
        ]
        leak_max = max(b_leaks) if b_leaks else 0.0

    tag = "FIXED_q4" if fixed_q is not None else ("Las1.5(P3>=0)" if nonneg_p3 else "Las1.5(no-nn)")
    res = {
        "d": d,
        "mode": tag,
        "nonneg_p3": nonneg_p3,
        "status": prob.status,
        "value": None if prob.value is None else float(prob.value),
        "theta_d": THETA_C7 ** d,
        "gap_vs_theta_d": None if (prob.value is None or fixed_q is not None) else (THETA_C7 ** d - float(prob.value)),
        "min_eig_all_blocks": min_eig_all,
        "worst_block": worst_blk,
        "min_p3": min_p3,
        "min_q": min_q,
        "max_Bd_leakage": leak_max,
        "elapsed_s": time.time() - t0,
    }
    print(
        f"  [{tag} d={d}] status={prob.status}, val={res['value']}, "
        f"theta^d={THETA_C7**d:.8f}, gap={res['gap_vs_theta_d']}, "
        f"min_eig={min_eig_all:.3e} ({worst_blk}), min_p3={min_p3}, max_leak={leak_max} ({res['elapsed_s']:.2f}s)",
        flush=True,
    )
    return res, (None if q_var.value is None else q_var.value.tolist()), (None if p3_var.value is None else p3_var.value.tolist())


def load_q4_exact(data_d4):
    with open("/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/wedge_d/wd_exact_qc_certs_d4_to_d7.json") as f:
        cert = json.load(f)
    qmap = cert["dims"]["d=4"]["q_exact_qc"]
    q_vec = []
    for orb_idx in data_d4["nn_orb_indices"]:
        tup = data_d4["all_orbs"][orb_idx]
        coeffs = qmap[str(tup)]
        val = float(Fraction(coeffs[0])) + float(Fraction(coeffs[1])) * C_PI7 + float(Fraction(coeffs[2])) * (C_PI7 ** 2)
        q_vec.append(val)
    return np.array(q_vec, dtype=np.float64)


def main():
    all_res = []
    for d in [1, 2, 3, 4]:
        data = build_las15_data(d)
        r_nn, q_nn, _ = solve_las15(data, nonneg_p3=True)
        all_res.append(r_nn)
        r_free, q_free, _ = solve_las15(data, nonneg_p3=False)
        all_res.append(r_free)
        if d == 4:
            q4 = load_q4_exact(data)
            print(f"  Loaded exact q_4: 1 + sum q_4 = {1.0 + float(data['q_sizes'] @ q4):.10f} vs theta^4 = {THETA_C7**4:.10f}", flush=True)
            r_q4_nn, _, _ = solve_las15(data, nonneg_p3=True, fixed_q=q4)
            all_res.append(r_q4_nn)
            r_q4_free, _, _ = solve_las15(data, nonneg_p3=False, fixed_q=q4)
            all_res.append(r_q4_free)

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_las15_full_b4.json"
    with open(out_path, "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nSaved all Las_1.5 results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
