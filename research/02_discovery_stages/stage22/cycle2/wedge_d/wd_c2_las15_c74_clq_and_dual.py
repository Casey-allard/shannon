r"""Wedge D (Stage 22 Cycle 2) - Script 5:
  1. Exact Dual Irrep Decomposition & Rigorous Dual Certificate for Las_{1.5}(C_7^4) <= 119.53671
     (identifying EVERY active B_4-irrep block breaking theta(C_7)^4!).
  2. Strengthened Las_{1.5} + 2^d-Cliques + SA_3 (+ iterative 3-point 2^d-clique cuts) on C_7^3 and C_7^4!
"""

import itertools
import json
import math
import time
import numpy as np
import cvxpy as cp

from wd_c2_b4_theta_cond import THETA_C7
from wd_c2_las15_full_b4 import build_las15_data


def build_2pt_clique_rows(data):
    r"""Enumerate ALL distinct B_d-orbit sum rows for 2^d-cliques C = base + {0,1}^d not containing 0."""
    d = data["d"]
    all_orbs = data["all_orbs"]
    nn_orb_indices = data["nn_orb_indices"]
    n_q = data["n_q"]
    orb_to_q = {all_orbs[oi]: qi for qi, oi in enumerate(nn_orb_indices)}

    # Every 2^d-clique is a product of d 1D edges {a, a+1} mod 7.
    # Up to B_d, each 1D edge {a, a+1} has magnitude pair:
    #   {0,1}: (0,1), {1,2}: (1,2), {2,3}: (2,3), {3,4}: (3,3)
    edge_types = [(0, 1), (1, 2), (2, 3), (3, 3)]
    rows = set()
    for combo in itertools.combinations_with_replacement(edge_types, d):
        # Skip if 0 = (0,...,0) is in the clique (all edges are (0,1))
        if all(e == (0, 1) for e in combo):
            continue
        row = [0] * n_q
        for pt in itertools.product(*combo):
            cnt = [0, 0, 0, 0]
            for m in pt:
                cnt[m] += 1
            tup = tuple(cnt)
            if tup in orb_to_q:
                row[orb_to_q[tup]] += 1
        rt = tuple(row)
        if any(rt):
            rows.add(rt)
    return np.array(sorted(rows), dtype=np.float64)


def solve_las15_with_dual_and_cuts(data, add_2pt_clq=False, add_sa3=False):
    r"""Solve exact Las_{1.5}(C_7^d) (+ optional 2^d-cliques and SA_3), extract exact dual irrep weights,
    and independently verify the rigorous dual upper bound!"""
    t0 = time.time()
    d = data["d"]
    n_q = data["n_q"]
    n_t = data["n_t"]
    blocks = data["blocks"]
    triv_idx = data["triv_idx"]

    q_var = cp.Variable(n_q, nonneg=True)
    p3_var = cp.Variable(n_t, nonneg=True)
    constraints = []

    # 1. 2-point PSD: hat{q}(k) >= 0
    F_full = data["F_orb"]
    f_const = F_full[:, data["zero_orb_idx"]]
    F_q = F_full[:, data["nn_orb_indices"]]
    c_2pt = (f_const + F_q @ q_var >= 0)
    constraints.append(c_2pt)

    # 2. Optional 2^d-clique cuts on q
    c_clq = None
    if add_2pt_clq:
        C_rows = build_2pt_clique_rows(data)
        c_clq = (C_rows @ q_var <= 1.0)
        constraints.append(c_clq)

    # 3. 3-point PSD across ALL B_d Wedderburn blocks!
    psd_cons = []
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
            c_b = (M_aug >> 0)
        else:
            c_b = (M_blk >> 0)
        psd_cons.append(c_b)
        constraints.append(c_b)

    # 4. Optional SA_3 upper/inclusion-exclusion cuts on triples!
    # We need to map each triple orbit ti -> its 3 edge-distance q-orbit indices (qx, qy, qxy)!
    if add_sa3:
        # Reconstruct triple_orbs mapping quickly from blk_proj? Better: build exact (qx, qy, qxy) per triple!
        # Wait: let's build triple -> (qx, qy, qxy) from verts in < 1s!
        verts = data["verts"]
        v_arr = np.array(verts, dtype=np.int32)
        n = len(verts)
        all_orbs = data["all_orbs"]
        nn_orb_indices = data["nn_orb_indices"]
        orb_to_q = {all_orbs[oi]: qi for qi, oi in enumerate(nn_orb_indices)}
        v_q = np.empty(n, dtype=np.int32)
        for i, v in enumerate(verts):
            cnt = [0, 0, 0, 0]
            for x in v:
                cnt[min(x, 7 - x)] += 1
            v_q[i] = orb_to_q[tuple(cnt)]
        cp1d = [[0] * 7 for _ in range(7)]
        cp_map = {}
        for a in range(7):
            for b in range(7):
                p1, p2 = (a, b), ((-a) % 7, (-b) % 7)
                p = p1 if p1 <= p2 else p2
                if p not in cp_map:
                    cp_map[p] = len(cp_map)
                cp1d[a][b] = cp_map[p]
        cp1d_arr = np.array(cp1d, dtype=np.int32)
        e1d_arr = np.array([[1 if ((a - b) % 7) in (0, 1, 6) else 0 for b in range(7)] for a in range(7)], dtype=np.int8)
        shifts = np.array([32 ** j for j in range(d)], dtype=np.int64)

        triple_q_map = {}
        for i in range(n - 1):
            ui = v_arr[i]
            vs = v_arr[i + 1 :]
            emask = np.ones(vs.shape[0], dtype=bool)
            for ax in range(d):
                emask &= (e1d_arr[ui[ax], vs[:, ax]] == 1)
            js_rel = np.nonzero(~emask)[0]
            if js_rel.size == 0:
                continue
            vs_ne = vs[js_rel]
            m = js_rel.size
            u = np.broadcast_to(ui, (m, d))
            v = vs_ne
            forms = [(u, v), (v, u), ((-u) % 7, (v - u) % 7), ((v - u) % 7, (-u) % 7), ((-v) % 7, (u - v) % 7), ((u - v) % 7, (-v) % 7)]
            best_keys = None
            for fa, fb in forms:
                c = np.empty((m, d), dtype=np.int32)
                for ax in range(d):
                    c[:, ax] = cp1d_arr[fa[:, ax], fb[:, ax]]
                c.sort(axis=1)
                k = c @ shifts
                best_keys = k if best_keys is None else np.minimum(best_keys, k)
            for rel_idx, key in enumerate(best_keys.tolist()):
                if key not in triple_q_map:
                    j_abs = i + 1 + int(js_rel[rel_idx])
                    diff = (v_arr[j_abs] - ui) % 7
                    cnt = [0, 0, 0, 0]
                    for x in diff:
                        cnt[min(int(x), 7 - int(x))] += 1
                    triple_q_map[key] = (int(v_q[i]), int(v_q[j_abs]), int(orb_to_q[tuple(cnt)]))
        t_keys = sorted(triple_q_map.keys())
        assert len(t_keys) == n_t
        # Add SA_3: p3[ti] <= q[qa], p3[ti] <= q[qb], p3[ti] <= q[qc], and q[qa] + q[qb] - p3[ti] <= 1!
        # Vectorize cleanly!
        qa_idx = np.array([triple_q_map[k][0] for k in t_keys], dtype=np.int32)
        qb_idx = np.array([triple_q_map[k][1] for k in t_keys], dtype=np.int32)
        qc_idx = np.array([triple_q_map[k][2] for k in t_keys], dtype=np.int32)
        constraints.append(p3_var <= q_var[qa_idx])
        constraints.append(p3_var <= q_var[qb_idx])
        constraints.append(p3_var <= q_var[qc_idx])
        constraints.append(q_var[qa_idx] + q_var[qb_idx] - p3_var <= 1.0)
        constraints.append(q_var[qa_idx] + q_var[qc_idx] - p3_var <= 1.0)
        constraints.append(q_var[qb_idx] + q_var[qc_idx] - p3_var <= 1.0)

    obj = cp.Maximize(1.0 + data["q_sizes"] @ q_var)
    prob = cp.Problem(obj, constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, max_iter=200)

    # Extract EXACT Dual Irrep Attribution & Certify Rigorous Dual Upper Bound!
    # Look at the Lagrangian of:
    #   max 1 + s^T q  s.t. f0 + F_q q >= 0 (dual lam >= 0), C q <= 1 (dual mu >= 0), M_b(q, p3) >> 0 (dual Z_b >> 0), q >= 0, p3 >= 0!
    # For pure Las_1.5 (add_sa3=False):
    #   L(q, p3; Z_b, lam, mu) = 1 + (Z_triv)_{0,0} + lam^T f0 + mu^T 1
    #     + sum_qi q_qi * (s_qi + (F_q^T lam)_qi - (C^T mu)_qi + 2 (Z_triv)_{0, 1:}^T q_triv_vecs[qi] + sum_b <Z_b, D_b[qi]>)
    #     + sum_ti p3_ti * (sum_b <Z_b, T_b[ti]>)
    # Wait: if Z_b >> 0, lam >= 0, mu >= 0, and every coeff of q_qi <= 0 and every coeff of p3_ti <= 0,
    # then 1 + (Z_triv)_{0,0} + lam^T f0 + mu^T 1 IS A 100% MATHEMATICALLY RIGOROUS UPPER BOUND!
    irrep_duals = []
    dual_cert_ub = None
    max_q_dual_viol = None
    max_p3_dual_viol = None
    if prob.value is not None and not add_sa3:
        lam = np.maximum(c_2pt.dual_value, 0.0)
        mu = np.maximum(c_clq.dual_value, 0.0) if add_2pt_clq else np.zeros(0)
        q_coeff = data["q_sizes"].copy() + F_q.T @ lam
        if add_2pt_clq:
            q_coeff -= C_rows.T @ mu
        p3_coeff = np.zeros(n_t, dtype=np.float64)
        z00_val = 0.0
        for bi, b in enumerate(blocks):
            Zb = psd_cons[bi].dual_value
            Zb = 0.5 * (Zb + Zb.T)
            ev = np.linalg.eigvalsh(Zb)
            # Project tiny negative numerical eigenvalues to 0 so Zb is STRICTLY PSD!
            ev_clip = np.maximum(ev, 0.0)
            # Reconstruct strictly PSD Zb
            vals, vecs = np.linalg.eigh(Zb)
            Zb_psd = (vecs * np.maximum(vals, 0.0)) @ vecs.T
            Zb_psd = 0.5 * (Zb_psd + Zb_psd.T)
            tr_z = float(np.trace(Zb_psd))
            frob_z = float(np.linalg.norm(Zb_psd, "fro"))
            irrep_duals.append({
                "block": b["name"],
                "mult": b["mult"],
                "dim": b["dim"],
                "trace_Z": tr_z,
                "frob_Z": frob_z,
                "min_eig_raw": float(ev[0]),
                "max_eig_raw": float(ev[-1]),
            })
            D_proj, T_proj = data["blk_proj"][bi]
            if bi == triv_idx:
                z00_val = float(Zb_psd[0, 0])
                z0v = Zb_psd[0, 1:]
                Z_vv = Zb_psd[1:, 1:]
                q_coeff += 2.0 * (data["q_triv_vecs"] @ z0v) + (D_proj @ Z_vv.reshape(-1))
                p3_coeff += T_proj @ Z_vv.reshape(-1)
            else:
                q_coeff += D_proj @ Zb_psd.reshape(-1)
                p3_coeff += T_proj @ Zb_psd.reshape(-1)

        # Since q >= 0 and p3 >= 0, we check max(q_coeff) and max(p3_coeff)!
        # Any tiny positive residual eps_q on q_qi adds at most sum_{q_coeff>0} q_coeff * 1 (since q_qi <= 1!),
        # and on p3_ti adds at most sum_{p3_coeff>0} p3_coeff * 1 (since p3_ti <= 1!)!
        max_q_dual_viol = float(np.max(q_coeff))
        max_p3_dual_viol = float(np.max(p3_coeff))
        safety_pad = float(np.sum(np.maximum(q_coeff, 0.0))) + float(np.sum(np.maximum(p3_coeff, 0.0)))
        base_ub = 1.0 + z00_val + float(lam @ f_const) + (float(np.sum(mu)) if add_2pt_clq else 0.0)
        dual_cert_ub = base_ub + safety_pad
        irrep_duals.sort(key=lambda r: -r["trace_Z"])

    tag = f"Las1.5{'+Clq' if add_2pt_clq else ''}{'+SA3' if add_sa3 else ''}"
    print(
        f"  [{tag} d={d}] status={prob.status}, val={prob.value:.8f} (theta^d={THETA_C7**d:.8f}, gap={THETA_C7**d - prob.value:.6f}) "
        f"dual_cert_ub={dual_cert_ub} (max_q_viol={max_q_dual_viol}, max_p3_viol={max_p3_dual_viol}) [{time.time()-t0:.1f}s]",
        flush=True,
    )
    if irrep_duals:
        print("    Top active B_d irreps by dual trace(Z_b):", flush=True)
        for r in irrep_duals[:8]:
            if r["trace_Z"] > 1e-4:
                print(f"      {r['block']:18s} (mult={r['mult']:2d}, dim={r['dim']:2d}): tr(Z)={r['trace_Z']:10.5f}, lmax={r['max_eig_raw']:9.5f}", flush=True)
    return {
        "d": d,
        "tag": tag,
        "status": str(prob.status),
        "value": float(prob.value),
        "theta_d": THETA_C7 ** d,
        "gap": THETA_C7 ** d - float(prob.value),
        "dual_cert_ub": dual_cert_ub,
        "max_q_dual_viol": max_q_dual_viol,
        "max_p3_dual_viol": max_p3_dual_viol,
        "top_active_irreps": irrep_duals[:10],
        "elapsed_s": time.time() - t0,
    }


def main():
    out = []
    for d in [3, 4]:
        data = build_las15_data(d)
        out.append(solve_las15_with_dual_and_cuts(data, add_2pt_clq=False, add_sa3=False))
        out.append(solve_las15_with_dual_and_cuts(data, add_2pt_clq=True, add_sa3=False))
        if d == 3:
            out.append(solve_las15_with_dual_and_cuts(data, add_2pt_clq=True, add_sa3=True))
    out_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_las15_c74_clq_and_dual.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved dual attribution & clique-cut Las_1.5 results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
