r"""Stage 23 Cycle 2 - Wedge D: Fast Pair-State Boundary-Shell Ablation on Las_2(C_7^3) (30s!).
Tests exact pair-state shells on C_7^3 using Stab_pm(k)-trivial ALL 20/20 B_3 frequency blocks:
  - shell_3 (1-coord-3 only: 39/159 states)
  - shell_2 (1-coord-2 only: 39/159 states)
  - shell_all1 (full 1-coord non-edge shell: 77/159 states)
  - shell_all1_plus_2d (1-coord + 2D-plane pairs: 113/159 states)
Directly answers WHY shell_3 alone stalled near theta^4 on C_7^4 and picks the winning shell for C_7^4!
"""

import itertools
import json
import math
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
from scipy.optimize import minimize

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage23/cycle1/wedge_d")
from wd_s23_las2_c73_fft import build_midpoint_las2_vid

C_PI7 = math.cos(math.pi / 7.0)
THETA_3 = (7.0 * C_PI7 / (1.0 + C_PI7)) ** 3


def run_shell_on_c73(data, keep_sigs, tag, M_target=35.5):
    t0 = time.time()
    N = data["N"]
    n_st_full = data["n_st"]
    n_vars = data["n_vars"]
    VID_full = data["VID"]
    h_vid2_full = data["h_vid2"]
    k_reps = data["k_reps"]
    canon_c = data["canon_c_indices"]
    neg_c = data["neg_c_idx"]
    sqN = math.sqrt(float(N))
    s2 = math.sqrt(2.0)

    verts = list(itertools.product(range(7), repeat=3))
    h_list, seen_h = [], set()
    for h in verts:
        if h == (0, 0, 0) or h in seen_h:
            continue
        two_h = tuple((2 * x) % 7 for x in h)
        if not all(c in (0, 1, 6) for c in two_h):
            seen_h.add(h); seen_h.add(tuple((-x) % 7 for x in h))
            h_list.append(h)
    states = [(0, 0, 0)] + h_list
    assert len(states) == n_st_full
    keep_set = set(keep_sigs)
    keep_idx = [si for si, h in enumerate(states) if tuple(sorted(min(c, 7 - c) for c in h)) in keep_set]
    assert keep_idx[0] == 0
    n_st = len(keep_idx)
    VID_sub = VID_full[np.ix_(keep_idx, keep_idx, canon_c)]
    VID_pad = np.where(VID_sub >= 0, VID_sub, n_vars).astype(np.int32)
    h_vid2_sub = np.array([int(h_vid2_full[si - 1]) for si in keep_idx[1:]], dtype=np.int32)

    # B_3 action on kept states
    perms = list(itertools.permutations(range(3)))
    signs = list(itertools.product([1, -1], repeat=3))
    B3 = [(p, s) for p in perms for s in signs]
    h_to_sub = {}
    for sub_i, si in enumerate(keep_idx):
        h = states[si]
        nh = tuple((-c) % 7 for c in h)
        h_to_sub[h] = sub_i; h_to_sub[nh] = sub_i
    ST_ACT = np.empty((len(B3), n_st), dtype=np.int32)
    for gi, (p, s) in enumerate(B3):
        for sub_i, si in enumerate(keep_idx):
            h = states[si]
            gh = tuple((s[j] * h[p[j]]) % 7 for j in range(3))
            ST_ACT[gi, sub_i] = h_to_sub[gh]

    c_coords = np.array([verts[ci] for ci in canon_c], dtype=np.int32)
    mc_arr = np.where(np.array(canon_c) == np.array([neg_c[ci] for ci in canon_c]), 1.0, 2.0)

    blk_info = []
    A_sp_list = []
    off = 0
    triv_z00_idx = 0
    for (k, _, _, _) in k_reps:
        neg_k = tuple((-x) % 7 for x in k)
        stab = [gi for gi, (p, s) in enumerate(B3) if tuple((s[j] * k[p[j]]) % 7 for j in range(3)) in (k, neg_k)]
        orbs, seen = [], np.zeros(n_st, dtype=np.bool_)
        for a in range(n_st):
            if seen[a]: continue
            orb = sorted(set(ST_ACT[stab, a].tolist()))
            seen[orb] = True
            orbs.append(orb)
        is_z0 = (k == (0, 0, 0))
        dm = len(orbs) + (1 if is_z0 else 0)
        if is_z0: triv_z00_idx = off
        tril_r, tril_c, scale = [], [], []
        for col in range(dm):
            for row in range(col, dm):
                tril_r.append(row); tril_c.append(col)
                scale.append(1.0 if row == col else s2)
        tril_r = np.array(tril_r, dtype=np.int32)
        tril_c = np.array(tril_c, dtype=np.int32)
        scale = np.array(scale, dtype=np.float64)
        m_blk = len(tril_r)
        dots = (c_coords @ np.array(k, dtype=np.int32)) % 7
        cos_c = mc_arr * np.cos(2.0 * math.pi * dots / 7.0)

        indptr = np.zeros(m_blk + 1, dtype=np.int64)
        idx_c, val_c = [], []
        shift = 1 if is_z0 else 0
        for pos in range(m_blk):
            rw, cl = int(tril_r[pos]), int(tril_c[pos])
            if is_z0 and cl == 0 and rw == 0:
                indptr[pos + 1] = indptr[pos]; continue
            if is_z0 and cl == 0 and rw >= 1:
                orb = orbs[rw - 1]
                cf = scale[pos] * sqN / math.sqrt(float(len(orb)))
                vd = {}
                for a in orb:
                    vid = 0 if a == 0 else int(h_vid2_sub[a - 1])
                    vd[vid] = vd.get(vid, 0.0) + cf
                ks_v = np.array(sorted(vd.keys()), dtype=np.int32)
                vs_v = np.array([vd[v] for v in ks_v], dtype=np.float64)
                idx_c.append(ks_v); val_c.append(vs_v)
                indptr[pos + 1] = indptr[pos] + len(ks_v)
            else:
                o1, o2 = orbs[rw - shift], orbs[cl - shift]
                vs = VID_pad[np.ix_(o1, o2)]
                ws = np.broadcast_to(cos_c[None, None, :], vs.shape)
                cv = np.bincount(vs.ravel(), weights=ws.ravel(), minlength=n_vars + 1)[:n_vars]
                cv *= (scale[pos] / math.sqrt(float(len(o1) * len(o2))))
                nz = np.flatnonzero(np.abs(cv) > 1e-13).astype(np.int32)
                idx_c.append(nz); val_c.append(cv[nz])
                indptr[pos + 1] = indptr[pos] + len(nz)
        Ab = sp.csc_matrix((np.concatenate(val_c) if val_c else np.empty(0),
                            np.concatenate(idx_c) if idx_c else np.empty(0, dtype=np.int32), indptr),
                           shape=(n_vars, m_blk))
        A_sp_list.append(Ab)
        blk_info.append((off, off + m_blk, dm, tril_r, tril_c, scale, is_z0))
        off += m_blk

    A_csr = sp.hstack([Ab.tocsr() for Ab in A_sp_list], format="csr")
    AT_csr = A_csr.T.tocsr()
    active_vars = np.flatnonzero(np.asarray(A_csr.power(2).sum(axis=1)).ravel() > 1e-14)
    A_act = A_csr[active_vars].tocsr()
    AT_act = A_act.T.tocsr()
    n_act = len(active_vars)
    assert active_vars[0] == 0
    y0 = M_target / float(N)

    def eval_fg(u_vec, beta):
        y_v = np.empty(n_act, dtype=np.float64)
        y_v[0] = y0; y_v[1:] = u_vec
        sv_z = AT_act @ y_v
        eig_d, w_max = [], -1e30
        for s0, s1, dm, tr, tc, sc, is_z0 in blk_info:
            M = np.zeros((dm, dm), dtype=np.float64)
            vals = sv_z[s0:s1] / sc
            if is_z0: vals = vals.copy(); vals[0] += 1.0
            M[tr, tc] = vals; M[tc, tr] = vals
            ev, V = np.linalg.eigh(M)
            nev = -ev
            if nev[0] > w_max: w_max = float(nev[0])
            eig_d.append((s0, s1, tr, tc, sc, nev, V))
        exps = [np.exp(beta * (it[5] - w_max)) for it in eig_d]
        S = sum(float(np.sum(e)) for e in exps)
        inv_S = 1.0 / S
        x_p = np.empty(off, dtype=np.float64)
        for (s0, s1, tr, tc, sc, _, V), ex in zip(eig_d, exps):
            Zb = (V * (ex * inv_S)) @ V.T
            x_p[s0:s1] = Zb[tr, tc] * sc
        g = A_act @ x_p
        return w_max + math.log(S) / beta, -g[1:], x_p, g, w_max

    u = np.zeros(n_act - 1, dtype=np.float64)
    bounds = [(0.0, y0)] * (n_act - 1)
    best_ub, best_raw = float("inf"), float("inf")
    for beta, maxit in [(150.0, 500), (500.0, 900), (1400.0, 1400)]:
        res = minimize(lambda uv: eval_fg(uv, beta)[:2], u, jac=True, method="L-BFGS-B", bounds=bounds,
                       options={"maxiter": maxit, "ftol": 1e-13, "gtol": 1e-9, "maxcor": 20})
        u = res.x
        _, _, x_p, g, w_max = eval_fg(u, beta)
        Z00, g0, sgp = float(x_p[triv_z00_idx]), float(g[0]), float(np.sum(np.maximum(g[1:], 0.0)))
        ub = float(N) * Z00 / (-(g0 + sgp)) if -(g0 + sgp) > 1e-12 else float("inf")
        raw = float(N) * Z00 / (-g0) if -g0 > 1e-12 else float("inf")
        best_ub = min(best_ub, ub); best_raw = min(best_raw, raw)
    print(f"  [{tag:20s}] n_st={n_st:3d}/159, n_act={n_act:5d}, nx_z={off:5d} ({time.time()-t0:4.1f}s) | raw_ub={best_raw:8.4f} | CERT_UB={best_ub:8.4f} (vs th^3={THETA_3:.4f}, Las1.5=35.1275)", flush=True)
    return {"tag": tag, "n_st": n_st, "n_act": n_act, "nx_z": off, "raw_ub": best_raw, "cert_ub": best_ub}


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "4"
    os.environ["OMP_NUM_THREADS"] = "4"
    data = build_midpoint_las2_vid(3)
    shells = [
        ("shell_3", [(0,0,0), (0,0,2), (0,2,3), (2,3,3)]),
        ("shell_2", [(0,0,0), (0,0,1), (0,1,3), (1,3,3)]),
        ("shell_all1", [(0,0,0), (0,0,1), (0,1,3), (1,3,3), (0,0,2), (0,2,3), (2,3,3)]),
        ("shell_all1_plus_2d", [(0,0,0), (0,0,1), (0,1,3), (1,3,3), (0,0,2), (0,2,3), (2,3,3), (0,1,1), (0,1,2), (0,2,2)]),
        ("shell_all1_plus_22", [(0,0,0), (0,0,1), (0,1,3), (1,3,3), (0,0,2), (0,2,3), (2,3,3), (0,1,1), (1,1,3), (0,2,2), (2,2,3)]),
    ]
    out = [run_shell_on_c73(data, sigs, nm, M_target=35.8) for nm, sigs in shells]
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/wedge_d/wd_c2_d2_c73_shell_ablation.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
