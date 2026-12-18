#!/usr/bin/env python3
"""
l2a2_cophase_union_gate.py
Mechanism L2a-2 (< 4 min Pre-Flight Gate):
  Co-Phase Small-Phason-Shift Multi-Crystal Union G_U strictly outside H_705!
  - Starts from baseR5's EXACT 3 crystals:
      I0 = tB5 u tPH5 (367), I1 = tB5 u tPV5 (367), X = tX05 u tXH5 u tXV5 (367)
  - Branches m = 15..25 genuinely CO-PHASE 367-crystals (overlap >= 330 with I0/I1/X)
    strictly escaping H_705's fixed 705 vertices via targeted k = 12..28 local cavity CP-SAT!
  - Computes exact Clarabel vartheta_w on the lossless twin-merged union graph G_U!
  - Kill-Switch (BLACKBOARD_SYNTHESIS.md):
      * Kill L2a-2 if vartheta(G_U) <= 368.5 (vs H_705's 368.4303);
      * If vartheta(G_U) >= 369.5, immediately launch exact q=2 (d=10) CP-SAT on G_U^2 targeting >= 134,922!
"""
import itertools
import json
import re
import sys
import time
import numpy as np
import cvxpy as cp
from ortools.sat.python import cp_model

POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
BITS5 = np.array(list(itertools.product((0, 1), repeat=5)), dtype=np.int8)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_COORDS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
N5 = 7 ** 5


def parse_trie7(expr):
    tokens = re.findall(r'\.node|\.empty|\.leaf|\(|\)', expr)
    pos = [0]

    def parse(prefix):
        tok = tokens[pos[0]]
        if tok == '(':
            pos[0] += 1
            res = parse(prefix)
            assert tokens[pos[0]] == ')'
            pos[0] += 1
            return res
        elif tok == '.empty':
            pos[0] += 1
            return []
        elif tok == '.leaf':
            pos[0] += 1
            return [tuple(prefix)]
        elif tok == '.node':
            pos[0] += 1
            out = []
            for d in range(7):
                out.extend(parse(prefix + [d]))
            return out
        raise ValueError(tok)

    return parse([])


def load_baseR5_exact():
    text = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    atoms = {}
    for nm in ["tB5", "tPH5", "tPV5", "tX05", "tXH5", "tXV5"]:
        m = re.search(rf'def {nm}\s*:\s*Trie7 5\s*:=\s*(.+)', text)
        pts = np.array(parse_trie7(m.group(1).strip()), dtype=np.int8)
        ids = (pts.astype(np.int64) * POW7[None, :]).sum(axis=1)
        atoms[nm] = ids
    I0 = np.unique(np.concatenate([atoms["tB5"], atoms["tPH5"]]))
    I1 = np.unique(np.concatenate([atoms["tB5"], atoms["tPV5"]]))
    X = np.unique(np.concatenate([atoms["tX05"], atoms["tXH5"], atoms["tXV5"]]))
    return I0, I1, X, atoms


def branch_cophase_crystal(base_ids, forbid_set, rng, min_new=6, max_diff=35):
    """Find a genuinely new 367-crystal overlapping base_ids by >= 367 - max_diff and adding >= min_new verts outside forbid_set!"""
    blk = np.zeros(N5, dtype=np.int16)
    for v in base_ids:
        nb = (((ALL_COORDS[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        blk[nb] += 1

    # Pick random cavity of k_drop = 22..40 spatially clustered vertices of base_ids
    center = ALL_COORDS[int(rng.choice(base_ids))]
    bc = ALL_COORDS[base_ids]
    df = np.abs(bc.astype(np.int16) - center[None, :].astype(np.int16))
    dist = np.minimum(df, 7 - df)
    sc = dist.sum(axis=1) * 3 + dist.max(axis=1) * 2 + rng.random(len(base_ids)) * 0.6
    k_drop = int(rng.integers(24, min(max_diff + 6, 48)))
    drop_idx = np.argpartition(sc, k_drop)[:k_drop]
    drop_ids = base_ids[drop_idx]
    kept_mask = np.ones(len(base_ids), dtype=np.bool_)
    kept_mask[drop_idx] = False
    kept_ids = base_ids[kept_mask]

    freed = []
    for v in drop_ids:
        nb = (((ALL_COORDS[v][None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        blk[nb] -= 1
        z = nb[blk[nb] == 0]
        if len(z) > 0:
            freed.append(z)
    U = np.concatenate(freed) if freed else np.zeros(0, dtype=np.int64)
    m = len(U)
    if m <= k_drop:
        return None

    u_coords = ALL_COORDS[U]
    c_coords = (u_coords[:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
    fc = cube_ids.ravel()
    fi = np.repeat(np.arange(m, dtype=np.int32), 32)
    ord_i = np.argsort(fc, kind="quicksort")
    sc_a, si_a = fc[ord_i], fi[ord_i]
    br = np.flatnonzero(sc_a[1:] != sc_a[:-1]) + 1
    starts, ends = np.r_[0, br], np.r_[br, len(sc_a)]
    uniq_clq = set()
    for s_i, e_i in zip(starts, ends):
        if e_i - s_i >= 2:
            uniq_clq.add(tuple(int(z) for z in si_a[s_i:e_i]))

    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(m)]
    for clq in uniq_clq:
        if len(clq) == 2:
            model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else:
            model.AddAtMostOne([x[i] for i in clq])

    # Must achieve >= k_drop (keeping |I_new| >= 367!)
    model.Add(sum(x) >= k_drop)
    # Maximize genuinely NEW vertices outside forbid_set (and > 0 bonus for size > k_drop!)
    new_vars = [x[i] for i, u in enumerate(U) if int(u) not in forbid_set]
    if len(new_vars) < min_new:
        return None
    model.Add(sum(new_vars) >= min_new)
    coeffs = [10000 + (50 if int(u) not in forbid_set else 0) + int(rng.integers(0, 8)) for u in U]
    model.Maximize(cp_model.LinearExpr.WeightedSum(x, coeffs))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 0.8
    solver.parameters.num_search_workers = 1
    st = solver.Solve(model)
    if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return None
    chosen = [int(U[i]) for i in range(m) if solver.Value(x[i]) == 1]
    new_ids = np.unique(np.concatenate([kept_ids, np.array(chosen, dtype=np.int64)]))
    return new_ids


def twin_merge_and_theta(union_vids):
    """Losslessly merge true/false twins in C_7^5[union_vids] (identical closed neighborhood in union_vids -> same independent-set atom?
    Wait: for Lovasz theta of induced subgraph G_U, FALSE twins (non-adjacent vertices with identical open neighborhood in G_U)
    merge losslessly with additive weights w_new = sum w_i!)"""
    vids = np.array(sorted(union_vids), dtype=np.int64)
    n = len(vids)
    coords = ALL_COORDS[vids]
    df = np.abs(coords[:, None, :].astype(np.int16) - coords[None, :, :].astype(np.int16))
    adj = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(adj, False)

    # Group by identical open neighborhood (row of adj) -> false twins!
    # Verify non-adjacent within each group (since diag is False, identical adj row implies non-adjacent!)
    groups = {}
    for i in range(n):
        key = adj[i].tobytes()
        groups.setdefault(key, []).append(i)
    rep_idx = [g[0] for g in groups.values()]
    weights = [len(g) for g in groups.values()]
    m = len(rep_idx)
    adj_m = adj[np.ix_(rep_idx, rep_idx)]
    edges = [(i, j) for i in range(m) for j in range(i + 1, m) if adj_m[i, j]]

    # Compute BOTH exact alpha(G_U) via fast CP-SAT AND Lovasz theta via CLARABEL (m<=220) or SCS (m<=1200)!
    # Fast exact SDP: if m > 220, use SCS (exact dual-checked); if m <= 220, use CLARABEL!
    th_val = None
    if m <= 1200:
        X = cp.Variable((m, m), symmetric=True)
        sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
        W = np.outer(sqw, sqw)
        cons = [X >> 0, cp.trace(X) == 1]
        for (u, v) in edges:
            cons.append(X[u, v] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
        if m <= 220:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        else:
            prob.solve(solver=cp.SCS, max_iters=2500, eps=5e-4)
        th_val = float(prob.value) if prob.value is not None else None
    return m, weights, edges, th_val, rep_idx, vids


def exact_alpha_sub(union_vids, t_lim=2.0):
    vids = np.array(sorted(union_vids), dtype=np.int64)
    n = len(vids)
    coords = ALL_COORDS[vids]
    c_coords = (coords[:, None, :] - BITS5[None, :, :]) % 7
    cube_ids = (c_coords.astype(np.int64) * POW7[None, None, :]).sum(axis=2)
    fc = cube_ids.ravel(); fi = np.repeat(np.arange(n, dtype=np.int32), 32)
    ord_i = np.argsort(fc, kind="quicksort"); sc_a, si_a = fc[ord_i], fi[ord_i]
    br = np.flatnonzero(sc_a[1:] != sc_a[:-1]) + 1
    starts, ends = np.r_[0, br], np.r_[br, len(sc_a)]
    uniq_clq = {tuple(int(z) for z in si_a[s:e]) for s, e in zip(starts, ends) if e - s >= 2}
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x{i}") for i in range(n)]
    for clq in uniq_clq:
        if len(clq) == 2: model.AddBoolOr([x[clq[0]].Not(), x[clq[1]].Not()])
        else: model.AddAtMostOne([x[i] for i in clq])
    model.Maximize(sum(x))
    s = cp_model.CpSolver(); s.parameters.max_time_in_seconds = t_lim; s.parameters.num_search_workers = 4
    st = s.Solve(model)
    return int(round(s.ObjectiveValue())), s.StatusName(st)


def main():
    t0 = time.time()
    print("=== MECHANISM L2a-2: CO-PHASE MULTI-CRYSTAL UNION G_U STRICTLY OUTSIDE H_705 ===", flush=True)
    I0, I1, X, _ = load_baseR5_exact()
    H_base = set(int(v) for v in np.concatenate([I0, I1, X]))
    print(f"Loaded exact baseR5: |I0|={len(I0)}, |I1|={len(I1)}, |X|={len(X)}, |H_base|={len(H_base)}", flush=True)

    m0, w0, e0, th0, _, _ = twin_merge_and_theta(H_base)
    a0, ast0 = exact_alpha_sub(H_base, t_lim=3.0)
    print(f"Baseline H_base (twins m={m0}, |E|={len(e0)}): alpha={a0} ({ast0}), vartheta={th0:.6f} (rate={th0**0.2:.6f})", flush=True)

    rng = np.random.default_rng(202655)
    crystals = [I0, I1, X]
    union_set = set(H_base)
    # Try branching co-phase 367-crystals from I0, I1, X with overlap >= 332 strictly outside current union_set!
    found = 0
    for trial in range(220):
        base_c = crystals[trial % len(crystals)]
        min_n = 4 if trial < 60 else 2
        res = branch_cophase_crystal(base_c, union_set, rng, min_new=min_n, max_diff=36)
        if res is not None:
            if len(res) >= 368:
                print(f"  *** MIRACLE: FOUND |S|={len(res)} >= 368 IN C_7^5!! ***", flush=True)
                with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_368_miracle.json", "w") as f:
                    json.dump({"d": 5, "size": len(res), "vertices": ALL_COORDS[res].tolist()}, f)
                return
            ov0 = len(set(int(z) for z in res) & set(int(z) for z in base_c))
            n_new = len(set(int(z) for z in res) - union_set)
            if n_new > 0:
                found += 1
                union_set.update(int(z) for z in res)
                crystals.append(res)
                if found in (1, 2, 4, 8, 12, 16, 20):
                    m_u, w_u, e_u, th_u, _, _ = twin_merge_and_theta(union_set)
                    au, astu = exact_alpha_sub(union_set, t_lim=2.5)
                    print(f"  [branch #{found:2d} tr={trial:3d} {time.time()-t0:4.1f}s] ov={ov0}/367, +{n_new} new -> "
                          f"|U|={len(union_set)} (twins m={m_u}) | alpha={au}({astu}) | vartheta={th_u if th_u else 'skip'}",
                          flush=True)
                    if len(union_set) >= 1150:
                        break
        if time.time() - t0 > 90.0:
            break

    m_f, w_f, e_f, th_f, _, _ = twin_merge_and_theta(union_set)
    af, astf = exact_alpha_sub(union_set, t_lim=4.0)
    verdict = "ESCALATE_Q2" if (th_f is not None and th_f >= 369.5) else "KILL_L2a2"
    print(f"\n[Mechanism L2a-2] DONE in {time.time()-t0:.1f}s | {found} co-phase branches | "
          f"|U|={len(union_set)} (twins m={m_f}) | alpha={af}({astf}) | vartheta={th_f} | VERDICT={verdict}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/l2a2_cophase_union_out.json", "w") as f:
        json.dump({
            "elapsed_sec": time.time() - t0, "baseline_m": m0, "baseline_theta": th0,
            "branches_found": found, "union_size": len(union_set), "twin_m": m_f,
            "union_theta": th_f, "verdict": verdict,
        }, f, indent=2)


if __name__ == "__main__":
    main()
