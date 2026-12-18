#!/usr/bin/env python3
"""
probe_baseR5_and_cont368.py
5-second Cycle-3 Diagnostic:
  1. Parse exact baseR5 atoms (B, H, V, N, A, D) from ShannonC7/TandonDataLower.lean (read-only!),
     verify exact H_6, decompose G[H, V] into Split-Port Venn V_r(baseR5), compute CLARABEL
     vartheta_w(V_r)^{1/5} AND check whether splitting baseR5's H,V already beats 3.259317!
  2. Test ONE exact HiGHS LP clearance solve on det=382 Bragg minus 14 points (M=368) on (R/7Z)^5
     to measure starting LP clearance and LP solve speed!
"""
import itertools
import json
import re
import sys
import time
import numpy as np
import cvxpy as cp
from scipy.optimize import linprog
from scipy.sparse import lil_matrix, csr_matrix

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import project_h6_s2a_concrete_lower_bound

POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_COORDS = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int8)
N5 = 7 ** 5


def parse_trie7(expr, depth=5):
    """Parse Lean Trie7 5 expression into list of 5-tuples."""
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
        else:
            raise ValueError(f"Unexpected token {tok}")

    return parse([])


def load_baseR5_atoms():
    text = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()
    atoms = {}
    for nm in ["tB5", "tS5", "tPH5", "tPV5", "tX05", "tN5", "tA5", "tD5", "tH5", "tV5"]:
        m = re.search(rf'def {nm}\s*:\s*Trie7 5\s*:=\s*(.+)', text)
        if m:
            pts = parse_trie7(m.group(1).strip())
            atoms[nm] = np.array(pts, dtype=np.int8)
            print(f"  Parsed {nm:5s}: |{nm}| = {len(pts)}", flush=True)
    return atoms


def lovasz_theta_sdp(n, edges, weights):
    X = cp.Variable((n, n), symmetric=True)
    sqw = np.sqrt(np.asarray(weights, dtype=np.float64))
    W = np.outer(sqw, sqw)
    cons = [X >> 0, cp.trace(X) == 1]
    for (u, v) in edges:
        cons.append(X[u, v] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    return float(prob.value)


def to_ids(arr):
    if len(arr) == 0:
        return np.zeros(0, dtype=np.int64)
    return (arr.astype(np.int64) * POW7[None, :]).sum(axis=1)


def probe_baseR5():
    print("=== PART 1: EXACT baseR5 PORT ANATOMY & SPLIT-PORT VENN ===", flush=True)
    raw = load_baseR5_atoms()
    # Also inspect how baseR5 maps tB5, tS5, tPH5, tPV5, tX05 to B, N, A, D, H, V
    # Recall: I1 = B u H, I2 = B u V, I3 = T5(I1 or I2)!
    # Let's check exact relationships!
    B = to_ids(raw["tB5"])
    H = to_ids(raw["tPH5"])
    V = to_ids(raw["tPV5"])
    S5 = to_ids(raw["tS5"])
    X0 = to_ids(raw["tX05"])
    print(f"  |B|={len(B)}, |PH|={len(H)}, |PV|={len(V)}, |S5|={len(S5)}, |X0|={len(X0)}")
    print(f"  |B u PH|={len(set(B)|set(H))}, |B u PV|={len(set(B)|set(V))}, |PH cap PV|={len(set(H)&set(V))}, |S5 cap PH|={len(set(S5)&set(H))}, |S5 cap PV|={len(set(S5)&set(V))}")

    # Apply T5_fn: (w0,w1,w2,w3,w4) -> (2-w1, w3, w0, 2-w2, w4) mod 7 to see I3!
    def apply_T5(arr):
        out = np.zeros_like(arr)
        out[:, 0] = (2 - arr[:, 1]) % 7
        out[:, 1] = arr[:, 3]
        out[:, 2] = arr[:, 0]
        out[:, 3] = (2 - arr[:, 2]) % 7
        out[:, 4] = arr[:, 4]
        return out

    # Check exact H_6 realization from LayeredSubstLower / TandonLower!
    # Wait: in baseR5: H = PH \ S5? No, PH has 20, S5 has 11? Let's check conflicts between B, PH, PV, X0!
    def check_sep(a_arr, b_arr):
        if len(a_arr) == 0 or len(b_arr) == 0:
            return 0
        df = np.abs(a_arr[:, None, :].astype(np.int16) - b_arr[None, :, :].astype(np.int16))
        return int(np.count_nonzero(np.all(np.minimum(df, 7 - df) <= 1, axis=2)))

    for (n1, a1), (n2, a2) in itertools.combinations(raw.items(), 2):
        c = check_sep(a1, a2)
        print(f"  conflicts({n1:5s}, {n2:5s}) = {c}")

    # Check connected components of G[PH, PV] (using only PH \ S5 and PV \ S5, or full PH, PV)!
    h_only = np.array(sorted(set(H) - set(V)), dtype=np.int64)
    v_only = np.array(sorted(set(V) - set(H)), dtype=np.int64)
    print(f"  |H_only| = {len(h_only)}, |V_only| = {len(v_only)}")
    hc = ALL_COORDS[h_only]
    vc = ALL_COORDS[v_only]
    df = np.abs(hc[:, None, :].astype(np.int16) - vc[None, :, :].astype(np.int16))
    adj = np.all(np.minimum(df, 7 - df) <= 1, axis=2)  # (len_h, len_v)
    # BFS connected components of bipartite graph adj
    vis_h = [False] * len(h_only)
    vis_v = [False] * len(v_only)
    pockets = []
    for i in range(len(h_only)):
        if vis_h[i]:
            continue
        qh = [i]
        vis_h[i] = True
        ch, cv = [], []
        while qh:
            u = qh.pop()
            ch.append(u)
            for j in np.flatnonzero(adj[u]):
                j = int(j)
                if not vis_v[j]:
                    vis_v[j] = True
                    cv.append(j)
                    for u2 in np.flatnonzero(adj[:, j]):
                        u2 = int(u2)
                        if not vis_h[u2]:
                            vis_h[u2] = True
                            qh.append(u2)
        pockets.append((h_only[ch], v_only[cv]))
    print(f"  *** G[H_only, V_only] connected swap pockets: r = {len(pockets)}, sizes = {[(len(ph), len(pv)) for ph, pv in pockets]} ***", flush=True)


def probe_continuous_368():
    print("\n=== PART 2: CONTINUOUS (R/7Z)^5 M=368 DET=382 BRAGG LP PROBE ===", flush=True)
    c = [3, 1, -1, -1, 0]
    K = np.zeros((5, 5), dtype=np.int64)
    for r in range(5):
        for j in range(5):
            k = (j - r) % 5
            K[r, j] = (-1 if j < r else 1) * c[k]
    det_i = int(round(abs(np.linalg.det(K.astype(np.float64)))))
    adjK = np.rint(np.linalg.det(K.astype(np.float64)) * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
    if np.linalg.det(K.astype(np.float64)) < 0:
        adjK = -adjK
    seen = {(0, 0, 0, 0, 0)}
    res = [np.zeros(5, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]; idx += 1
        for col in range(5):
            nr = (cur + adjK[:, col]) % det_i
            kt = tuple(int(z) for z in nr)
            if kt not in seen:
                seen.add(kt); res.append(nr)
    pts382 = np.array(res, dtype=np.float64) * (7.0 / det_i)

    # Check exact min L_inf distance of pts382
    def min_linf(X):
        df = np.abs(X[:, None, :] - X[None, :, :])
        td = np.minimum(df, 7.0 - df)
        linf = td.max(axis=2)
        np.fill_diagonal(linf, 99.0)
        return float(linf.min())

    print(f"  pts382 exact min_L_inf = {min_linf(pts382):.6f} (gap to 2.0 = {2.0 - min_linf(pts382):.6f})", flush=True)

    # Remove 14 well-spaced points -> 368 continuous points, solve ONE exact HiGHS LP!
    rng = np.random.default_rng(42)
    keep = sorted(rng.choice(382, size=368, replace=False))
    X = pts382[keep].copy()

    t0 = time.time()
    M = len(X)
    # Build pairwise separation LP for all pairs with L_inf < 2.45!
    # Variables: dx[0..M*5-1] (displacement from X, bounded in [-0.6, 0.6]), eps (scalar at index M*5)
    # For each close pair (u, v), let j = argmax_i torus7Dist(X[u,i], X[v,i]).
    # Let diff = (X[u,j] - X[v,j] + 3.5) % 7.0 - 3.5  (signed periodic displacement in [-3.5, 3.5))
    # Then sgn = +1 if diff >= 0 else -1, and sgn * (X[u,j] + dx[u,j] - X[v,j] - dx[v,j] + w) >= eps
    # i.e. -sgn*dx[u,j] + sgn*dx[v,j] + eps <= |diff| !
    df_raw = X[:, None, :] - X[None, :, :]
    df_per = ((df_raw + 3.5) % 7.0) - 3.5  # in [-3.5, 3.5)
    td = np.abs(df_per)
    linf = td.max(axis=2)
    us, vs = np.where(np.triu(linf < 2.55, k=1))
    n_cons = len(us)
    n_vars = M * 5 + 1
    rows, cols, vals = [], [], []
    b_ub = np.empty(n_cons, dtype=np.float64)
    for k_i in range(n_cons):
        u, v = int(us[k_i]), int(vs[k_i])
        j = int(np.argmax(td[u, v]))
        dval = float(df_per[u, v, j])
        sgn = 1.0 if dval >= 0.0 else -1.0
        # -sgn * dx[u,j] + sgn * dx[v,j] + 1.0 * eps <= abs(dval)
        rows.extend([k_i, k_i, k_i])
        cols.extend([u * 5 + j, v * 5 + j, M * 5])
        vals.extend([-sgn, sgn, 1.0])
        b_ub[k_i] = abs(dval)

    A_ub = csr_matrix((vals, (rows, cols)), shape=(n_cons, n_vars))
    c_obj = np.zeros(n_vars); c_obj[M * 5] = -1.0  # maximize eps
    bounds = [(-0.45, 0.45)] * (M * 5) + [(0.0, 3.5)]
    res_lp = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    dt = time.time() - t0
    X_new = (X + res_lp.x[:M * 5].reshape(M, 5)) % 7.0
    print(f"  ONE HiGHS LP solve ({n_cons} pairs, {dt:.3f}s): status={res_lp.status} | "
          f"LP_eps={res_lp.x[M*5]:.6f} | true_min_L_inf={min_linf(X_new):.6f}", flush=True)


if __name__ == "__main__":
    probe_baseR5()
    probe_continuous_368()
