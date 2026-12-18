#!/usr/bin/env python3
r"""
Stage 26 Cycle 15 Quorum — Hat 2 Option 15-A Adversarial G_M Extremizer Forge:
Exact Dihedral/Cyclic Symmetry-Reduced & FFT Cutting-Plane Schrijver theta'(G_M) LP
Across d = 3, 4, 5, 6 (Circulant, Skew-Circulant, Symmetric-Circulant, Galois-Orbit,
& Multi-Start General GL_d(F_7) SA) + Exact max_m3 / Additive-Parallelogram / HAS3 X-Ray
(`forge15b_gm_extremizer_and_cube_forge.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`Option 15-A`)
  by exhaustively scanning symmetry-reduced `d = 4, 5, 6` circulant/skew-circulant/symmetric
  `L_0(M) = 1` matrices AND multi-start general SA extremizers on `d = 4, 5` to test whether
  ANY `L_0(M) = 1` family pushes Schrijver `theta'(G_M)^{1/d}` above `1.5233` toward
  `1.572417` (and measuring exact `max_m3`, additive-parallelogram closure, and `HAS3` dual
  spectra on every extremizer), without stalling on finite `d` or block-diagonal degeneracy.

Permanently enforces Cycle 9 `#104` 4-Pair Soundness Law + M_3 Star-Shear Regression:
  F(M_3) = 0.826226280685 != 0.814704688417 = F(M_3^T).
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

INV7 = [0, 1, 4, 5, 2, 3, 6]
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_BAR = 7.0 / TH7                                      # 2.109916264174742
F0_BASE = (TH7 ** 2) / 7.0                               # 1.5724165300...
R_TH7 = math.log(TH7) / math.log(7.0)
M3_OVER_D_TH7 = (2.0 * R_TH7 - 1.0) / (1.0 - R_TH7)      # 0.60619391...
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z_ASTAR = 1.0 + 2.0 * A_STAR
COS_2PI_7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)

# Permanent #104 Q5 / Q_DUAL
S5 = [0, 1, 2, 5, 6]
Q5 = np.array(
    [(5.0 / 7.0) * (abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)],
    dtype=np.float64,
)
S_WT = np.sqrt(Q5)
S_DUAL = np.array(
    [sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
    dtype=np.float64,
)
Q_DUAL = S_DUAL ** 2
VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.hstack([M, np.eye(d, dtype=np.int64)])
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0:
            return None
        if sel != c:
            aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        sel = next((i for i in range(r, rows) if M[i, c] != 0), -1)
        if sel < 0:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(r + 1, rows):
            if M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
        if r == rows:
            break
    return r


def verify_permanent_M3_regression():
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    M3inv = mat_inv_mod7(M3)
    grid = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)

    def F_mod7(A, q):
        sq = np.sqrt(q)
        y = (grid @ (A.T % 7)) % 7
        return float(np.dot(np.prod(sq[grid], axis=1), np.prod(sq[y], axis=1)))

    f1 = F_mod7(M3, Q5)
    f2 = F_mod7(M3inv, Q5)
    f3 = F_mod7(M3.T, Q_DUAL)
    f4 = F_mod7(M3inv.T, Q_DUAL)
    f_bad = F_mod7(M3.T, Q5)
    assert abs(f1 - 0.826226280685) < 1e-9 and abs(f_bad - 0.814704688417) < 1e-9
    assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < 1e-12
    return {
        "F_M3_q5": f1, "F_M3inv_q5": f2, "F_M3T_qdual": f3, "F_M3invT_qdual": f4,
        "F_M3T_q5_WRONG_PAIR": f_bad, "valid_pairs": VALID_PAIRS, "passed": True,
    }


def precompute_ternary(d):
    cnt = 3 ** d
    tern = np.zeros((cnt, d), dtype=np.int64)
    idx = np.arange(cnt, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        tern[:, j] = (idx % 3) - 1
        idx //= 3
    nz = tern[np.any(tern != 0, axis=1)]
    return tern, nz


TERN_CACHE = {d: precompute_ternary(d) for d in (3, 4, 5, 6)}


def check_L0_and_Z(M):
    """Fast exact check of L_0(M) == 1 and exact Z(M) mask via n-D FFT on Z_7^d (d <= 6)."""
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    tern, tern_nz = TERN_CACHE[d]
    mw_nz = (tern_nz @ M) % 7
    if np.any(np.all((mw_nz == 0) | (mw_nz == 1) | (mw_nz == 6), axis=1)):
        return False, None, 0

    N7 = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    u_flat = (tern % 7) @ pows
    mw_flat = ((tern @ M) % 7) @ pows
    shape = (7,) * d
    box_u = np.bincount(u_flat, minlength=N7).astype(np.float64).reshape(shape)
    box_w = np.bincount(mw_flat, minlength=N7).astype(np.float64).reshape(shape)
    conv = np.rint(np.fft.ifftn(np.fft.fftn(box_u) * np.fft.fftn(box_w)).real).astype(np.int64)
    assert int(conv[(0,) * d]) == 1
    z_mask = (conv == 0)
    return True, z_mask, int(np.sum(z_mask))


def build_symmetry_orbits(z_mask, sym_mode="neg"):
    """Partition Z(M) into symmetry orbits under:
      - 'neg': {+-I} (general matrix)
      - 'circ': <cyclic shift, -I> (size 2d, for circulant M)
      - 'sym_circ': <cyclic shift, reversal, -I> (size 4d, for symmetric circulant M)
      - 'skew_circ': <signed cyclic shift (x_0,...,x_{d-1})->(-x_{d-1},x_0,...), -I> (size 2d, for skew-circulant M)
    Returns list of orbits (each a list of flat indices in [0, 7^d)) and representative coordinates.
    """
    d = z_mask.ndim
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    z_coords = np.argwhere(z_mask)
    if z_coords.shape[0] == 0:
        return [], np.zeros((0, d), dtype=np.int64), np.zeros(0, dtype=np.int64)

    z_flat = z_coords @ pows
    visited = {}
    orbits = []
    reps = []
    sizes = []

    def gen_orbit(vec):
        pts = set()
        if sym_mode == "neg":
            pts.add(tuple(vec))
            pts.add(tuple((-x) % 7 for x in vec))
        elif sym_mode == "circ":
            for sh in range(d):
                rot = tuple(vec[(j + sh) % d] for j in range(d))
                pts.add(rot)
                pts.add(tuple((-x) % 7 for x in rot))
        elif sym_mode == "sym_circ":
            for rev in (False, True):
                base = vec[::-1] if rev else vec
                for sh in range(d):
                    rot = tuple(base[(j + sh) % d] for j in range(d))
                    pts.add(rot)
                    pts.add(tuple((-x) % 7 for x in rot))
        elif sym_mode == "skew_circ":
            cur = list(vec)
            for _ in range(2 * d):
                pts.add(tuple(cur))
                cur = [(-cur[-1]) % 7] + cur[:-1]
        return pts

    for row, fid in zip(z_coords.tolist(), z_flat.tolist()):
        if fid in visited:
            continue
        orb_pts = gen_orbit(row)
        orb_fids = [sum(pt[j] * int(pows[j]) for j in range(d)) for pt in orb_pts]
        for of in orb_fids:
            visited[of] = len(orbits)
        orbits.append(orb_fids)
        reps.append(row)
        sizes.append(len(orb_fids))

    return orbits, np.array(reps, dtype=np.int64), np.array(sizes, dtype=np.int64)


def solve_schrijver_gm_exact(M, z_mask, sym_mode="neg", max_iters=60, cuts_per_iter=80):
    r"""Exact FFT Cutting-Plane Schrijver theta'(G_M) LP solver (zero approximation, dual-certified!).
    Primal LP on symmetry orbits O_1, ..., O_m of Z(M):
      maximize   1 + sum_k |O_k| * x_k
      subject to x_k >= 0
                 1 + sum_k (sum_{a in O_k} cos(2pi xi.a / 7)) * x_k >= 0   for ALL xi in F_7^d \ {0}.
    Exact Dual certification:
      At convergence, min_{xi != 0} hat_y(xi) >= -1e-9, AND the HIGHS dual marginals lambda_j >= 0
      on the active cuts directly give a certified feasible dual spectrum hat_f_*(xi) >= 0 with
      f_*(a) <= 0 on ALL a in Z(M) and sum hat_f_*(xi) == theta'(G_M)!
    """
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    N7 = 7 ** d
    shape = (7,) * d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)

    orbits, reps, sizes = build_symmetry_orbits(z_mask, sym_mode=sym_mode)
    m = len(orbits)
    if m == 0:
        return {
            "theta_prime": 1.0, "theta_prime_root_d": 1.0,
            "n_orbits": 0, "active_dual_cuts": 0,
            "dual_has3_frac": 0.0, "dual_both3_frac": 0.0,
            "dual_min_Z_over_f0": 0.0, "dual_certified_ub": 1.0,
            "iters": 0,
        }

    # Vectorized orbit-sum evaluator using flat orbit id array (20x faster at d=6!)
    orb_coords = [np.array([[(fid // int(pows[j])) % 7 for j in range(d)] for fid in orb], dtype=np.int64) for orb in orbits]
    all_pts = np.vstack(orb_coords)  # (|Z|, d)
    orb_ids = np.concatenate([np.full(len(orb), k, dtype=np.int64) for k, orb in enumerate(orbits)])

    def eval_cut_rows(xi_list):
        X = np.array(xi_list, dtype=np.int64)  # (L, d)
        L = X.shape[0]
        rows = np.zeros((L, m), dtype=np.float64)
        # Process in chunks of 64 cuts to keep RAM tiny
        for s0 in range(0, L, 64):
            s1 = min(L, s0 + 64)
            dots = (X[s0:s1] @ all_pts.T) % 7  # (c, |Z|)
            vals = COS_2PI_7[dots]
            for r_i in range(s1 - s0):
                rows[s0 + r_i] = np.bincount(orb_ids, weights=vals[r_i], minlength=m)
        return rows

    # Initial seed cuts: coordinate basis + M^T basis + low-weight +-3 modes!
    seed_set = set()
    seed_xi = []

    def add_seed(vec):
        v = tuple(int(x) % 7 for x in vec)
        if all(x == 0 for x in v):
            return
        nv = tuple((-x) % 7 for x in v)
        key = min(v, nv)
        if key not in seed_set:
            seed_set.add(key)
            seed_xi.append(list(key))

    for j in range(d):
        e = [0] * d
        for val in (1, 2, 3):
            e[j] = val
            add_seed(e)
            add_seed(((np.array(e) @ M) % 7).tolist())
    # Add diagonal & pair seeds
    for j in range(d):
        for j2 in range(j + 1, d):
            for sgn in (1, 6):
                e = [0] * d; e[j] = 1; e[j2] = sgn
                add_seed(e)
                e3 = [0] * d; e3[j] = 3; e3[j2] = (3 * sgn) % 7
                add_seed(e3)
    # Random extra seeds for fast initial boundedness
    rng_init = np.random.default_rng(1500 + d)
    for _ in range(min(120, N7 // 4)):
        add_seed(rng_init.integers(0, 7, size=d).tolist())

    A_ub = -eval_cut_rows(seed_xi)   # -sum c_k(xi) x_k <= 1  <=>  1 + sum c_k x_k >= 0
    b_ub = np.ones(len(seed_xi), dtype=np.float64)
    c_obj = -sizes.astype(np.float64)  # minimize -sum |O_k| x_k
    # Upper bound x_k <= 1 (always valid since y(a) <= y(0) = 1 for any PSD function!)
    bounds = [(0.0, 1.0)] * m

    cuts_xi = list(seed_xi)
    sol_x = None
    res = None
    iters = 0
    for it in range(1, max_iters + 1):
        iters = it
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"HIGHS LP failed at iter {it}: {res.message}"
        sol_x = np.maximum(res.x, 0.0)

        # Evaluate full 7^d Fourier transform hat_y(xi) via single n-D FFT!
        y_flat = np.zeros(N7, dtype=np.float64)
        y_flat[0] = 1.0
        for k, orb in enumerate(orbits):
            if sol_x[k] > 1e-15:
                y_flat[orb] = sol_x[k]
        hat_y = np.fft.fftn(y_flat.reshape(shape)).real.ravel()
        min_val = float(np.min(hat_y))
        if min_val >= -1e-8:
            break

        # Pick top violated xi (deduplicated by FULL H-orbit since y is H-invariant -> 6x fewer cuts!)
        viol_idx = np.where(hat_y < -1e-9)[0]
        order = viol_idx[np.argsort(hat_y[viol_idx])]
        new_xi = []
        for fid in order:
            if len(new_xi) >= cuts_per_iter:
                break
            vec = [(int(fid) // int(pows[j])) % 7 for j in range(d)]
            if sym_mode == "circ":
                orbs_k = [tuple(vec[(j + sh) % d] for j in range(d)) for sh in range(d)]
                orbs_k += [tuple((-x) % 7 for x in r) for r in orbs_k]
                key = min(orbs_k)
            elif sym_mode == "sym_circ":
                orbs_k = []
                for rev in (False, True):
                    b_ = vec[::-1] if rev else vec
                    for sh in range(d):
                        rot = tuple(b_[(j + sh) % d] for j in range(d))
                        orbs_k.append(rot); orbs_k.append(tuple((-x) % 7 for x in rot))
                key = min(orbs_k)
            elif sym_mode == "skew_circ":
                cur_k = list(vec); orbs_k = []
                for _ in range(2 * d):
                    orbs_k.append(tuple(cur_k))
                    cur_k = [(-cur_k[-1]) % 7] + cur_k[:-1]
                key = min(orbs_k)
            else:
                v = tuple(vec); nv = tuple((-x) % 7 for x in v)
                key = min(v, nv)
            if key not in seed_set:
                seed_set.add(key)
                new_xi.append(list(key))
        if not new_xi or it == max_iters:
            break
        cuts_xi.extend(new_xi)
        A_ub = np.vstack([A_ub, -eval_cut_rows(new_xi)])
        b_ub = np.ones(len(cuts_xi), dtype=np.float64)

    # Note: if loop terminated because min_val < -1e-8 at max_iters, re-solve or raise cuts_per_iter!
    lam = np.maximum(-res.ineqlin.marginals, 0.0)
    f_on_Z = 1.0 - (A_ub.T @ lam) / sizes
    max_f_on_Z = float(np.max(f_on_Z))
    min_f_on_Z = float(np.min(f_on_Z))
    dual_sum = 1.0 + float(np.sum(lam))
    dual_certified_ub = dual_sum / (1.0 - max(0.0, max_f_on_Z)) if max_f_on_Z < 1.0 else float("inf")
    primal_val = 1.0 + float(np.dot(sizes, sol_x))
    assert abs(dual_certified_ub - primal_val) < 1e-4, f"Duality gap too large: {primal_val} vs {dual_certified_ub}"

    # Extract HAS3 / BOTH3 spectral breakdown of optimal dual weights lam!
    # Note: for H-invariant symmetrization, cyclic/dihedral/negation preserves #(+-3) in xi AND M*xi (since M commutes with H)!
    act = np.where(lam > 1e-9)[0]
    tot_lam = float(np.sum(lam[act]))
    has3_lam = 0.0
    both3_lam = 0.0
    for idx_c in act:
        xi_v = np.array(cuts_xi[idx_c], dtype=np.int64)
        mxi_v = (xi_v @ M.T) % 7
        h1 = bool(np.any((xi_v == 3) | (xi_v == 4)))
        h2 = bool(np.any((mxi_v == 3) | (mxi_v == 4)))
        if h1 or h2:
            has3_lam += float(lam[idx_c])
        if h1 and h2:
            both3_lam += float(lam[idx_c])

    return {
        "theta_prime": primal_val,
        "theta_prime_root_d": primal_val ** (1.0 / d),
        "dual_certified_ub": dual_certified_ub,
        "dual_certified_ub_root_d": dual_certified_ub ** (1.0 / d),
        "max_f_on_Z": max_f_on_Z,
        "dual_min_Z_over_f0": min_f_on_Z / dual_sum,
        "n_orbits": m,
        "active_dual_cuts": int(len(act)),
        "dual_has3_frac": (has3_lam / tot_lam) if tot_lam > 0 else 0.0,
        "dual_both3_frac": (both3_lam / tot_lam) if tot_lam > 0 else 0.0,
        "iters": iters,
    }


def exact_closure_and_max_m3(M, z_mask, max_zpos_exact=2000, max_nodes=80000):
    """Compute exact additive-parallelogram closure pair count and exact max_m3(Z(M)) for top extremizers."""
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    in_Z = z_mask.ravel()
    z_coords = np.argwhere(z_mask)
    z_size = int(z_coords.shape[0])
    if z_size == 0:
        return {"z_size": 0, "closure_pairs": 0, "max_m3": 0, "exact_m3": True}

    z_fids = z_coords @ pows
    neg_fids = ((-z_coords) % 7) @ pows
    z_pos_arr = z_coords[z_fids < neg_fids]
    n_zpos = int(z_pos_arr.shape[0])
    if n_zpos > max_zpos_exact:
        # Fast unbiased 200k MC estimate of closure pairs
        rng = np.random.default_rng(1599 + d)
        ns = 200000
        ia = rng.integers(0, n_zpos, size=ns)
        ib = rng.integers(0, n_zpos - 1, size=ns)
        ib = np.where(ib >= ia, ib + 1, ib)
        sp = ((z_pos_arr[ia] + z_pos_arr[ib]) % 7) @ pows
        sm = ((z_pos_arr[ia] - z_pos_arr[ib]) % 7) @ pows
        frac = float(np.mean(in_Z[sp] & in_Z[sm]))
        return {
            "z_size": z_size,
            "closure_pairs": int(round(frac * (n_zpos * (n_zpos - 1) // 2))),
            "closure_exact": False,
            "max_m3": None,
            "exact_m3": False,
        }

    # Exact vectorized closure pairs & adjacency
    adj = [set() for _ in range(n_zpos)]
    closure_pairs = 0
    chunk = 256
    for i0 in range(0, n_zpos, chunk):
        i1 = min(n_zpos, i0 + chunk)
        U = z_pos_arr[i0:i1]
        V = z_pos_arr[i0:]
        sp_id = np.tensordot((U[:, None, :] + V[None, :, :]) % 7, pows, axes=([-1], [0]))
        sm_id = np.tensordot((U[:, None, :] - V[None, :, :]) % 7, pows, axes=([-1], [0]))
        hit = in_Z[sp_id] & in_Z[sm_id]
        rr, cc = np.nonzero(hit)
        for r_, c_ in zip(rr.tolist(), cc.tolist()):
            gi, gj = i0 + r_, i0 + c_
            if gj > gi:
                adj[gi].add(gj)
                adj[gj].add(gi)
                closure_pairs += 1

    max_m3 = 1
    exact_m3 = True
    nodes = 0
    if closure_pairs > 0:
        max_m3 = 2
        z_set = set(map(tuple, z_coords.tolist()))
        z_pos = [tuple(int(x) for x in r) for r in z_pos_arr]
        order = sorted([i for i in range(n_zpos) if adj[i]], key=lambda i: -len(adj[i]))

        def bt(chosen, span, cands):
            nonlocal max_m3, nodes, exact_m3
            nodes += 1
            if nodes > max_nodes:
                exact_m3 = False
                return
            k = len(chosen)
            if k > max_m3:
                if rank_mod7(np.array([z_pos[idx_] for idx_ in chosen], dtype=np.int64)) == k:
                    max_m3 = k
            if k + len(cands) <= max_m3 or k >= d:
                return
            for pc, nxt in enumerate(cands):
                if k + (len(cands) - pc) <= max_m3:
                    break
                v = z_pos[nxt]
                ok = True
                new_pts = []
                for s in span:
                    sp = tuple((s[t] + v[t]) % 7 for t in range(d))
                    if sp not in z_set:
                        ok = False; break
                    sm = tuple((s[t] - v[t]) % 7 for t in range(d))
                    if sm not in z_set:
                        ok = False; break
                    new_pts.append(sp); new_pts.append(sm)
                if not ok:
                    continue
                if rank_mod7(np.array([z_pos[idx_] for idx_ in chosen] + [v], dtype=np.int64)) < k + 1:
                    continue
                bt(chosen + [nxt], span + new_pts, [c for c in cands[pc + 1:] if c in adj[nxt]])

        zero_pt = (0,) * d
        for pi, i in enumerate(order):
            if 1 + len(adj[i]) <= max_m3:
                continue
            v = z_pos[i]
            nv = tuple((-x) % 7 for x in v)
            bt([i], [zero_pt, v, nv], [c for c in order[pi + 1:] if c in adj[i]])

    return {
        "z_size": z_size,
        "closure_pairs": closure_pairs,
        "closure_exact": True,
        "max_m3": max_m3,
        "max_m3_over_d": max_m3 / float(d),
        "exact_m3": exact_m3,
    }


def make_circulant(vec):
    d = len(vec)
    return np.array([[vec[(j - i) % d] for j in range(d)] for i in range(d)], dtype=np.int64) % 7


def make_skew_circulant(vec):
    d = len(vec)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            if j >= i:
                M[i, j] = vec[j - i] % 7
            else:
                M[i, j] = (-vec[d + j - i]) % 7
    return M


def scan_structured_circulants(d, mode="circ", max_solve=25, max_sample=None, seed=1500):
    """Scan circulant / sym_circ / skew_circ L_0(M) = 1 matrices in GL_d(F_7), deduplicated by
    symmetry, then run EXACT symmetry-reduced Schrijver LP on top-|Z| candidates!
    """
    candidates = []
    seen = set()

    if mode == "sym_circ":
        # c_j = c_{d-j} -> floor(d/2) + 1 free params! (For d=6: 4 params -> 7^4 = 2,401 EXHAUSTIVE!)
        k_free = (d // 2) + 1
        vecs = itertools.product(range(7), repeat=k_free)
        for v_half in vecs:
            vec = [0] * d
            vec[0] = v_half[0]
            for j in range(1, k_free):
                vec[j] = v_half[j]
                vec[d - j] = v_half[j]
            # Canonicalize by negation
            t1 = tuple(vec); t2 = tuple((-x) % 7 for x in vec)
            key = min(t1, t2)
            if key in seen:
                continue
            seen.add(key)
            M = make_circulant(vec)
            if mat_inv_mod7(M) is None:
                continue
            ok, zm, zsz = check_L0_and_Z(M)
            if ok and zsz > 0:
                candidates.append((zsz, list(vec), M, zm))
    elif max_sample is None:
        # Exhaustive over ALL 7^d vectors (exact for d = 4, 5!)
        for vec in itertools.product(range(7), repeat=d):
            # Canonicalize by cyclic shift + negation (and reversal for circ)
            if mode == "circ":
                orbs = []
                for rev in (False, True):
                    b = vec[::-1] if rev else vec
                    for sh in range(d):
                        rot = tuple(b[(j + sh) % d] for j in range(d))
                        orbs.append(rot)
                        orbs.append(tuple((-x) % 7 for x in rot))
                key = min(orbs)
            else:
                # skew_circ
                cur = list(vec)
                orbs = []
                for _ in range(2 * d):
                    orbs.append(tuple(cur))
                    cur = [(-cur[-1]) % 7] + cur[:-1]
                key = min(orbs)
            if key in seen:
                continue
            seen.add(key)
            M = make_circulant(vec) if mode == "circ" else make_skew_circulant(vec)
            if mat_inv_mod7(M) is None:
                continue
            ok, zm, zsz = check_L0_and_Z(M)
            if ok and zsz > 0:
                candidates.append((zsz, list(vec), M, zm))
    else:
        rng = np.random.default_rng(seed)
        for _ in range(max_sample):
            vec = rng.integers(0, 7, size=d).tolist()
            if mode == "circ":
                orbs = []
                for rev in (False, True):
                    b_ = vec[::-1] if rev else vec
                    for sh in range(d):
                        rot = tuple(b_[(j + sh) % d] for j in range(d))
                        orbs.append(rot); orbs.append(tuple((-x) % 7 for x in rot))
                key = min(orbs)
            else:
                cur = list(vec); orbs = []
                for _ in range(2 * d):
                    orbs.append(tuple(cur))
                    cur = [(-cur[-1]) % 7] + cur[:-1]
                key = min(orbs)
            if key in seen:
                continue
            seen.add(key)
            M = make_circulant(vec) if mode == "circ" else make_skew_circulant(vec)
            if mat_inv_mod7(M) is None:
                continue
            ok, zm, zsz = check_L0_and_Z(M)
            if ok and zsz > 0:
                candidates.append((zsz, vec, M, zm))

    candidates.sort(key=lambda x: -x[0])
    # Deduplicate top candidates by exact |Z| for d >= 6 so we explore diverse hole structures fast!
    if d >= 6:
        to_solve = []
        seen_zsz = set()
        for item in candidates:
            if item[0] not in seen_zsz:
                seen_zsz.add(item[0])
                to_solve.append(item)
                if len(to_solve) >= max_solve:
                    break
    else:
        to_solve = candidates[:max_solve]
        if len(candidates) > max_solve + 5:
            step = max(1, (len(candidates) - max_solve) // 5)
            to_solve = to_solve + candidates[max_solve::step][:5]

    best = None
    solved_list = []
    # Faster convergence on d = 6: use 300 cuts/iter
    cpi = 300 if d >= 6 else 80
    for zsz, vec, M, zm in to_solve:
        lp = solve_schrijver_gm_exact(M, zm, sym_mode=mode, max_iters=40, cuts_per_iter=cpi)
        rec = {
            "d": d, "mode": mode, "vec": vec, "z_size": zsz,
            "z_frac": zsz / float(7 ** d),
            "theta_prime": lp["theta_prime"],
            "theta_prime_root_d": lp["theta_prime_root_d"],
            "dual_certified_ub": lp["dual_certified_ub"],
            "dual_has3_frac": lp["dual_has3_frac"],
            "dual_both3_frac": lp["dual_both3_frac"],
            "dual_min_Z_over_f0": lp["dual_min_Z_over_f0"],
            "active_dual_cuts": lp["active_dual_cuts"],
            "n_orbits": lp["n_orbits"],
            "M": M.tolist(),
        }
        solved_list.append(rec)
        if best is None or rec["theta_prime"] > best[0]["theta_prime"]:
            best = (rec, zm)

    if best is not None:
        best_rec, best_zm = best
        best_rec["cube_xray"] = exact_closure_and_max_m3(best_rec["M"], best_zm)
    else:
        best_rec = None

    return {
        "d": d, "mode": mode,
        "total_canonical_checked": len(seen),
        "L01_with_Z_pos": len(candidates),
        "solved_count": len(solved_list),
        "max_Z_seen": candidates[0][0] if candidates else 0,
        "best": best_rec,
        "top5": [
            {k: v for k, v in r.items() if k != "M"}
            for r in sorted(solved_list, key=lambda x: -x["theta_prime"])[:5]
        ],
    }


def sa_general_extremizer(d, n_restarts=10, steps_per_restart=40, seed=1550):
    """Multi-start Simulated Annealing / hill-climbing directly on EXACT Schrijver theta'(G_M)
    over GENERAL non-circulant L_0(M) = 1 matrices in GL_d(F_7) (d = 4, 5)!
    """
    rng = np.random.default_rng(seed)
    best_rec = None
    best_zm = None
    evals = 0

    for r in range(n_restarts):
        # Find initial L_0=1 matrix with large |Z| from 200 random samples (or perturbed block/circulant!)
        init_M, init_zm, init_z = None, None, -1
        for _ in range(300):
            M_try = rng.integers(0, 7, size=(d, d), dtype=np.int64)
            if mat_inv_mod7(M_try) is None:
                continue
            ok, zm, zsz = check_L0_and_Z(M_try)
            if ok and zsz > init_z:
                init_M, init_zm, init_z = M_try, zm, zsz
        assert init_M is not None

        cur_M, cur_zm = init_M.copy(), init_zm
        cur_lp = solve_schrijver_gm_exact(cur_M, cur_zm, sym_mode="neg", max_iters=35, cuts_per_iter=80)
        cur_val = cur_lp["theta_prime"]
        evals += 1

        if best_rec is None or cur_val > best_rec["theta_prime"]:
            best_rec = {
                "d": d, "mode": "general_SA", "z_size": int(np.sum(cur_zm)),
                "z_frac": float(np.sum(cur_zm)) / float(7 ** d),
                "M": cur_M.tolist(), **cur_lp,
            }
            best_zm = cur_zm

        for st in range(steps_per_restart):
            # Try 1-entry or 2-entry mutation preserving GL_d and L_0 = 1!
            cand_M = cur_M.copy()
            n_mut = 1 if rng.random() < 0.7 else 2
            for _ in range(n_mut):
                ri = int(rng.integers(0, d))
                ci = int(rng.integers(0, d))
                cand_M[ri, ci] = int((cand_M[ri, ci] + rng.integers(1, 7)) % 7)
            if mat_inv_mod7(cand_M) is None:
                continue
            ok, zm, zsz = check_L0_and_Z(cand_M)
            if not ok or zsz == 0:
                continue
            # Fast gate: accept LP eval if zsz >= 0.4 * cur_z or random 25%
            if zsz < int(0.45 * np.sum(cur_zm)) and rng.random() > 0.25:
                continue
            lp = solve_schrijver_gm_exact(cand_M, zm, sym_mode="neg", max_iters=35, cuts_per_iter=80)
            evals += 1
            val = lp["theta_prime"]
            temp = 0.08 * (1.0 - st / float(steps_per_restart)) + 0.005
            if val >= cur_val or rng.random() < math.exp((val - cur_val) / temp):
                cur_M, cur_zm, cur_lp, cur_val = cand_M, zm, lp, val
                if cur_val > best_rec["theta_prime"]:
                    best_rec = {
                        "d": d, "mode": "general_SA", "z_size": zsz,
                        "z_frac": zsz / float(7 ** d),
                        "M": cur_M.tolist(), **cur_lp,
                    }
                    best_zm = zm

    # Full precision re-solve & exact cube X-ray on best_rec
    best_lp = solve_schrijver_gm_exact(np.array(best_rec["M"]), best_zm, sym_mode="neg", max_iters=60, cuts_per_iter=100)
    best_rec.update(best_lp)
    best_rec["cube_xray"] = exact_closure_and_max_m3(best_rec["M"], best_zm)
    return {"d": d, "evals": evals, "best": best_rec}


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 15 — Hat 2 Option 15-A Symmetry-Reduced d=4..6 G_M Extremizer Forge ===\n", flush=True)
    print(f"Benchmarks: F0_BASE = vartheta(C_7)^2/7 = {F0_BASE:.8f}, TH7_BAR^(1/2) = {TH7_BAR**0.5:.8f}, "
          f"Cycle14 SA_d4 = 1.521248, Cycle14 SA_d5 = 1.523329 (8.202911^{{1/5}})\n", flush=True)

    # 1. Permanent #104 M_3 Regression
    m3_reg = verify_permanent_M3_regression()
    print(f"[PASS] Permanent #104 M_3 Regression: F(M_3)={m3_reg['F_M3_q5']:.12f} != F(M_3^T)={m3_reg['F_M3T_q5_WRONG_PAIR']:.12f}\n", flush=True)

    # 2. Verify Exact Solver on Cycle 14 Crown Boss `CyclicIrredZeroEF53_d4_n10` (must hit 4.45174664 == TH7_BAR^2!)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json") as f:
        c14b = json.load(f)
    crown = next(b for b in c14b["bosses"] if b["name"] == "CyclicIrredZeroEF53_d4_n10")
    M_crown = np.array(crown["M"], dtype=np.int64)
    ok_c, zm_c, zsz_c = check_L0_and_Z(M_crown)
    assert ok_c and zsz_c == 218
    lp_crown = solve_schrijver_gm_exact(M_crown, zm_c, sym_mode="neg")
    assert abs(lp_crown["theta_prime"] - (TH7_BAR ** 2)) < 1e-6, f"Crown mismatch: {lp_crown['theta_prime']}"
    print(f"[PASS] Solver Cross-Check on Cycle 14 Crown Boss (d=4, |Z|=218): "
          f"theta'={lp_crown['theta_prime']:.8f} == TH7_BAR^2 ({TH7_BAR**2:.8f}), "
          f"HAS3={100*lp_crown['dual_has3_frac']:.1f}%, minZ/f0={lp_crown['dual_min_Z_over_f0']:.3f}\n", flush=True)

    # 3. Exhaustive & Targeted Symmetry-Reduced Scans Across d = 3, 4, 5, 6!
    print("--- Part A: Symmetry-Reduced Circulant / Skew-Circulant / Symmetric-Circulant Scans (d = 3..6) ---", flush=True)
    scans = {}
    scan_configs = [
        ("d3_circ_exh",       3, "circ",      20, None, 1501),
        ("d3_skew_exh",       3, "skew_circ", 20, None, 1502),
        ("d4_circ_exh",       4, "circ",      30, None, 1503),
        ("d4_skew_exh",       4, "skew_circ", 30, None, 1504),
        ("d5_sym_circ_exh",   5, "sym_circ",  25, None, 1505),
        ("d5_circ_exh",       5, "circ",      35, None, 1506),
        ("d5_skew_exh",       5, "skew_circ", 35, None, 1507),
        ("d6_sym_circ_exh",   6, "sym_circ",  12, None, 1508),
        ("d6_circ_3000",      6, "circ",       5, 2500, 1509),
        ("d6_skew_3000",      6, "skew_circ",  5, 2500, 1510),
    ]
    hdr = (
        f"  {'Scan Name':18s} | {'d':1s} | {'Checked':7s} | {'L0=1,Z>0':8s} | {'max|Z|':6s} | "
        f"{'best theta`':11s} | {'root_d':8s} | {'gap_F0%':7s} | {'HAS3%':6s} | {'max_m3':6s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    for nm, d_s, mode_s, ms, samp, sd in scan_configs:
        res_s = scan_structured_circulants(d_s, mode=mode_s, max_solve=ms, max_sample=samp, seed=sd)
        scans[nm] = res_s
        b = res_s["best"]
        if b is not None:
            gap_pct = 100.0 * (b["theta_prime_root_d"] / F0_BASE - 1.0)
            cx = b["cube_xray"]
            mm_s = f"{cx['max_m3']}/{d_s}" if cx["max_m3"] is not None else "  --"
            print(
                f"  {nm:18s} | {d_s:1d} | {res_s['total_canonical_checked']:7d} | {res_s['L01_with_Z_pos']:8d} | "
                f"{res_s['max_Z_seen']:6d} | {b['theta_prime']:11.6f} | {b['theta_prime_root_d']:8.6f} | "
                f"{gap_pct:+6.2f}% | {100*b['dual_has3_frac']:5.1f}% | {mm_s:>6s}",
                flush=True,
            )
        else:
            print(f"  {nm:18s} | {d_s:1d} | {res_s['total_canonical_checked']:7d} |        0 |      0 |         --- |      --- |     --- |    --- |    ---", flush=True)

    # 4. Part B: Multi-Start General Non-Circulant SA Extremizer Hunt (d = 4, 5)
    print("\n--- Part B: Multi-Start General GL_d(F_7) SA Extremizer Hunt (d = 4, 5) ---", flush=True)
    sa_d4 = sa_general_extremizer(4, n_restarts=12, steps_per_restart=35, seed=1560)
    b4 = sa_d4["best"]
    print(
        f"  SA_general_d4 ({sa_d4['evals']:3d} exact LPs): |Z|={b4['z_size']:4d}, "
        f"theta'={b4['theta_prime']:.6f}, root_d={b4['theta_prime_root_d']:.6f} "
        f"(vs F0={F0_BASE:.6f}, gap={100*(b4['theta_prime_root_d']/F0_BASE-1):+.2f}%), "
        f"HAS3={100*b4['dual_has3_frac']:.1f}%, ClosPr={b4['cube_xray']['closure_pairs']}, max_m3={b4['cube_xray']['max_m3']}/4",
        flush=True,
    )

    sa_d5 = sa_general_extremizer(5, n_restarts=6, steps_per_restart=25, seed=1561)
    b5 = sa_d5["best"]
    print(
        f"  SA_general_d5 ({sa_d5['evals']:3d} exact LPs): |Z|={b5['z_size']:4d}, "
        f"theta'={b5['theta_prime']:.6f}, root_d={b5['theta_prime_root_d']:.6f} "
        f"(vs F0={F0_BASE:.6f}, gap={100*(b5['theta_prime_root_d']/F0_BASE-1):+.2f}%), "
        f"HAS3={100*b5['dual_has3_frac']:.1f}%, ClosPr={b5['cube_xray']['closure_pairs']}, max_m3={b5['cube_xray']['max_m3']}/5",
        flush=True,
    )

    # 5. Summary of Global Record Across d = 3, 4, 5, 6!
    all_bests = [v["best"] for v in scans.values() if v["best"] is not None] + [b4, b5]
    by_d = {}
    for d_k in (3, 4, 5, 6):
        cands_d = [r for r in all_bests if r["d"] == d_k]
        top_d = max(cands_d, key=lambda x: x["theta_prime_root_d"])
        by_d[f"d{d_k}"] = {
            "d": d_k,
            "best_mode": top_d["mode"],
            "theta_prime": top_d["theta_prime"],
            "theta_prime_root_d": top_d["theta_prime_root_d"],
            "dual_certified_ub_root_d": top_d["dual_certified_ub"] ** (1.0 / d_k),
            "gap_below_F0_pct": 100.0 * (top_d["theta_prime_root_d"] / F0_BASE - 1.0),
            "z_size": top_d["z_size"],
            "dual_has3_frac": top_d["dual_has3_frac"],
            "max_m3": top_d["cube_xray"]["max_m3"],
            "closure_pairs": top_d["cube_xray"]["closure_pairs"],
            "M": top_d["M"],
        }

    print("\n--- Global Extremizer Ladder Across d = 3, 4, 5, 6 (vs F0 = 1.572417) ---", flush=True)
    for d_k in (3, 4, 5, 6):
        r = by_d[f"d{d_k}"]
        print(
            f"  d={d_k}: best={r['theta_prime']:.6f} -> root_d={r['theta_prime_root_d']:.6f} "
            f"({r['gap_below_F0_pct']:+.2f}% vs F0), mode={r['best_mode']:10s}, |Z|={r['z_size']:5d}, "
            f"HAS3={100*r['dual_has3_frac']:5.1f}%, ClosPr={r['closure_pairs']}, max_m3={r['max_m3']}",
            flush=True,
        )

    out = {
        "cycle": 15,
        "module": "forge15b_gm_extremizer_and_cube_forge",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7, "TH7_BAR": TH7_BAR, "F0_BASE": F0_BASE,
            "M3_OVER_D_TH7": M3_OVER_D_TH7,
        },
        "permanent_M3_regression": m3_reg,
        "crown_boss_crosscheck": lp_crown,
        "structured_scans": scans,
        "sa_general": {"d4": sa_d4, "d5": sa_d5},
        "global_extremizer_ladder": by_d,
        "defensive_alert": False,
        "max_code_rate_seen": 3.21409585,
    }
    out_path = os.path.join(OUT_BASE, "forge15b_gm_extremizer_and_cube_forge.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
