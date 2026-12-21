#!/opt/homebrew/opt/python@3.15/bin/python3
"""Fast SCS preview + block-sensitivity diagnostic on full 19-block C_7^4 Terwilliger SDP."""
from __future__ import annotations

import itertools
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import scs

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import script as sc


def upper_to_lower_perm(n: int) -> np.ndarray:
    """Permutation p such that svec_lower = svec_upper[p]."""
    # Map (r, c) with r <= c -> upper idx
    up_map = {}
    idx = 0
    for c in range(n):
        for r in range(c + 1):
            up_map[(r, c)] = idx
            idx += 1
    perm = np.empty(n * (n + 1) // 2, dtype=np.int32)
    idx = 0
    for c in range(n):
        for r in range(c, n):
            perm[idx] = up_map[(c, r)]
            idx += 1
    return perm


def unsvec_lower(vec: np.ndarray, n: int) -> np.ndarray:
    M = np.zeros((n, n), dtype=np.float64)
    s2 = np.sqrt(2.0)
    idx = 0
    for c in range(n):
        M[c, c] = vec[idx]
        idx += 1
        for r in range(c + 1, n):
            v = vec[idx] / s2
            M[r, c] = v
            M[c, r] = v
            idx += 1
    return M


def build_conic_data(m: sc.TerwilligerClarabel, use_MQ: bool = True, objective: str = "phi",
                     max_block: int | None = None, drop_blocks: set[str] | None = None,
                     use_M1: bool = True, extra_cuts=None, block_filter=None,
                     scs_lower: bool = True):
    n_a = m.n_a
    n_z_nz = m.n_z - 1
    n_vars = m.n_vars
    nx = n_a + n_vars

    q_obj = np.zeros(nx, dtype=np.float64)
    if objective == "phi":
        q_obj[0] = -1.0 / m.c
        sign = -1.0
    elif objective == "edge":
        q_obj[:n_a] = m.edge_weights / m.c
        sign = 1.0
    elif objective == "psi":
        q_obj[:n_a] = -m.edge_weights / m.c
        q_obj[0] += -1.0 / m.c
        sign = -1.0
    else:
        raise ValueError(objective)

    A_parts, b_parts = [], []
    # Equalities (Zero cone)
    r0 = np.zeros((1, nx)); r0[0, :n_a] = m.P_Z[0]
    rb = np.zeros((len(m.P_B0), nx)); rb[:, :n_a] = m.P_B0
    rz = np.zeros((n_z_nz, nx)); rz[:, :n_a] = m.P_Z[1:]
    rz[np.arange(n_z_nz), n_a + np.arange(n_z_nz)] = -1.0
    A_eq = sp.csc_matrix(np.vstack([r0, rb, rz]))
    b_eq = np.concatenate([[m.lambda0], np.zeros(len(m.P_B0) + n_z_nz)]).astype(np.float64)
    A_parts.append(A_eq); b_parts.append(b_eq)
    z_dim = A_eq.shape[0]

    # Nonnegative cone
    nq = m.Q_mat.shape[0]
    nn_m = [
        sp.csc_matrix((-np.ones(n_a), (np.arange(n_a), np.arange(n_a))), (n_a, nx)),
        sp.csc_matrix((np.ones(n_a), (np.arange(n_a), np.arange(n_a))), (n_a, nx)),
        sp.hstack([sp.csc_matrix(m.Q_mat), sp.csc_matrix((nq, n_vars))], format="csc"),
        sp.csc_matrix((-np.ones(n_z_nz), (np.arange(n_z_nz), n_a + np.arange(n_z_nz))), (n_z_nz, nx)),
    ]
    nn_b = [np.zeros(n_a), np.full(n_a, m.c), np.full(nq, m.c), np.zeros(n_z_nz)]

    selected = []
    for b in m.blocks:
        if max_block is not None and b.size > max_block:
            continue
        if drop_blocks and b.name in drop_blocks:
            continue
        if block_filter is not None and not block_filter(b):
            continue
        selected.append(b)

    for b in selected:
        if b.size != 1:
            continue
        kinds = [(b.A0, b.c0)]
        if use_M1:
            kinds.append((b.A1, b.c1))
        if use_MQ:
            kinds.append((b.AQ, b.cQ))
        for As, cs in kinds:
            nn_m.append(sp.hstack([sp.csc_matrix((1, n_a)), -As], format="csc"))
            nn_b.append(cs.copy())

    if extra_cuts:
        Ra = np.array([cut[0] for cut in extra_cuts], dtype=float)
        Rz = np.array([cut[1] for cut in extra_cuts], dtype=float)
        rb_c = np.array([cut[2] for cut in extra_cuts], dtype=float)
        nn_m.append(sp.csc_matrix(np.hstack([Ra, Rz])))
        nn_b.append(rb_c)

    A_nn = sp.vstack(nn_m, format="csc")
    b_nn = np.concatenate(nn_b).astype(np.float64)
    A_parts.append(A_nn); b_parts.append(b_nn)
    l_dim = A_nn.shape[0]

    # PSD cones
    s_dims = []
    psd_meta = []
    off = z_dim + l_dim
    for b in selected:
        if b.size == 1:
            continue
        rk = b.size
        sdim = rk * (rk + 1) // 2
        kinds = [("M0", b.A0, b.c0)]
        if use_M1:
            kinds.append(("M1", b.A1, b.c1))
        if use_MQ:
            kinds.append(("MQ", b.AQ, b.cQ))
        perm = upper_to_lower_perm(rk) if scs_lower else None
        for kname, As, cs in kinds:
            if perm is not None:
                As_p = As[perm, :]
                cs_p = cs[perm]
            else:
                As_p = As
                cs_p = cs
            A_parts.append(sp.hstack([sp.csc_matrix((sdim, n_a)), -As_p], format="csc"))
            b_parts.append(cs_p.copy())
            s_dims.append(rk)
            psd_meta.append((b.name, kname, rk, off, off + sdim))
            off += sdim

    A_all = sp.vstack(A_parts, format="csc")
    b_all = np.concatenate(b_parts).astype(np.float64)
    return q_obj, sign, A_all, b_all, z_dim, l_dim, s_dims, psd_meta, A_eq, b_eq


def solve_scs(m: sc.TerwilligerClarabel, label: str, eps: float = 1e-6, max_iters: int = 20000, **kw):
    q_obj, sign, A, b, z_dim, l_dim, s_dims, psd_meta, A_eq, b_eq = build_conic_data(m, **kw)
    data = {"P": None, "A": A, "b": b, "c": q_obj}
    cone = {"z": z_dim, "l": l_dim, "s": s_dims}
    t0 = time.perf_counter()
    sol = scs.solve(data, cone, eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=True)
    dt = time.perf_counter() - t0
    x = sol["x"]
    s = sol["s"]
    y = sol["y"]
    a_val = x[: m.n_a]
    phi = float(a_val[0] / m.c)
    edge = float((m.edge_weights @ a_val) / m.c)
    p_obj = float(sign * sol["info"]["pobj"])
    d_obj = float(sign * sol["info"]["dobj"])
    eq_res = float(np.max(np.abs(A_eq @ x - b_eq)))
    print(f"    raw scs info: {sol['info']}", flush=True)
    if not (np.all(np.isfinite(s)) and np.all(np.isfinite(y))):
        print(f"    NON-FINITE s/y! finite(x)={np.all(np.isfinite(x))} finite(s)={np.all(np.isfinite(s))} finite(y)={np.all(np.isfinite(y))}", flush=True)
        return {"status": sol["info"]["status"], "dt": dt}
    # Dual block norms
    blk_norms = {}
    min_peig = float("inf")
    min_deig = float("inf")
    for bname, kname, rk, lo, hi in psd_meta:
        Sp = unsvec_lower(s[lo:hi], rk)
        Dp = unsvec_lower(y[lo:hi], rk)
        try:
            pe = float(np.min(np.linalg.eigvalsh(0.5 * (Sp + Sp.T))))
            de = float(np.min(np.linalg.eigvalsh(0.5 * (Dp + Dp.T))))
        except np.linalg.LinAlgError:
            pe = float("nan")
            de = float("nan")
        min_peig = min(min_peig, pe)
        min_deig = min(min_deig, de)
        blk_norms[f"{bname}:{kname}"] = float(np.linalg.norm(Dp, "fro"))
    top_blks = sorted(blk_norms.items(), key=lambda kv: -kv[1])[:8]
    print(
        f"[{label}] status={sol['info']['status']} it={sol['info']['iter']} t={dt:.2f}s "
        f"pobj={p_obj:.6f} dobj={d_obj:.6f} gap={abs(p_obj-d_obj):.2e} "
        f"phi={phi:.6f} edge={edge:.6f} psi={phi+edge:.6f} "
        f"peig={min_peig:.2e} deig={min_deig:.2e} eq={eq_res:.2e} "
        f"pres={sol['info']['res_pri']:.2e} dres={sol['info']['res_dual']:.2e}",
        flush=True,
    )
    print(f"    top dual blocks: {[(k, round(v, 3)) for k, v in top_blks]}", flush=True)
    return {"phi": phi, "edge": edge, "psi": phi + edge, "pobj": p_obj, "dobj": d_obj,
            "x": x, "y": y, "s": s, "top_blks": top_blks, "blk_norms": blk_norms,
            "status": sol["info"]["status"], "dt": dt}


def main():
    cache = HERE / "_cache_c7_d4.pkl"
    if cache.is_file():
        print("Loading cached C_7^4 model...", flush=True)
        with open(cache, "rb") as fh:
            m = pickle.load(fh)
    else:
        m = sc.TerwilligerClarabel(7, 4)
        with open(cache, "wb") as fh:
            pickle.dump(m, fh)
    print("\nBlock sizes:", sorted([(b.size, b.name, b.A0.nnz) for b in m.blocks], reverse=True), flush=True)

    print("\n=== FULL 19-BLOCK SCS PREVIEW on C_7^4 at P_4(vartheta) ===", flush=True)
    solve_scs(m, "FULL M0+M1 (phi)", use_M1=True, use_MQ=False, objective="phi", eps=1e-4, max_iters=2500)
    solve_scs(m, "FULL M0+M1+MQ (phi)", use_M1=True, use_MQ=True, objective="phi", eps=1e-4, max_iters=2500)
    solve_scs(m, "FULL M0+M1+MQ (min edge)", use_M1=True, use_MQ=True, objective="edge", eps=1e-4, max_iters=2500)

    print("\n=== BLOCK-SIZE LADDER (max_block <= K) SCS ===", flush=True)
    for K in (15, 21, 28, 30):
        solve_scs(m, f"max_blk={K} M0+M1+MQ (phi)", use_M1=True, use_MQ=True, max_block=K, objective="phi", eps=1e-4, max_iters=2000)


if __name__ == "__main__":
    main()
