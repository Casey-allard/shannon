#!/usr/bin/env python3
from __future__ import annotations

import itertools
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
R1_P4 = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness"


def load_txt(path: Path) -> np.ndarray:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int8)


def extract_quotient_full(V: np.ndarray, tail_coords: tuple[int, ...]) -> dict:
    d = V.shape[1]
    pref_coords = tuple(i for i in range(d) if i not in tail_coords)
    by_pref = defaultdict(list)
    for row in V.tolist():
        p = tuple(row[i] for i in pref_coords)
        t = tuple(row[i] for i in tail_coords)
        by_pref[p].append(t)
    sets_by_type = defaultdict(list)
    for p, lst in by_pref.items():
        sets_by_type[tuple(sorted(lst))].append(p)
    types = sorted(sets_by_type.items(), key=lambda kv: (-len(kv[1]), -len(kv[0])))
    pieces = [np.asarray(sets_by_type[t], dtype=np.int8) for t, _ in types]
    weights = [int(len(p)) for p in pieces]
    k = len(pieces)
    adj = np.zeros((k, k), dtype=np.int8)
    for i in range(k):
        A = pieces[i]
        for j in range(i, k):
            B = pieces[j]
            hit = False
            for a0 in range(0, len(A), 250):
                Ab = A[a0 : a0 + 250]
                diff = np.abs(Ab[:, None, :] - B[None, :, :])
                m = np.all((diff <= 1) | (diff == 6), axis=2)
                if i == j:
                    rows = np.arange(len(Ab))
                    m[rows, a0 + rows] = False
                if np.any(m):
                    hit = True
                    break
            adj[i, j] = adj[j, i] = 1 if hit else 0
    max_clqs = []
    if k <= 16:
        for mask in range(1, 1 << k):
            vs = [i for i in range(k) if (mask >> i) & 1]
            if all(adj[i, j] for a, i in enumerate(vs) for j in vs[a + 1 :]):
                if not any(all(adj[x, i] for i in vs) for x in range(k) if not ((mask >> x) & 1)):
                    max_clqs.append(vs)
        w_arr = np.asarray(weights, dtype=float)
        A_ub = np.array([[1.0 if i in c else 0.0 for i in range(k)] for c in max_clqs])
        lp = linprog(-w_arr, A_ub=A_ub, b_ub=np.ones(len(max_clqs)), bounds=(0, 1), method="highs")
        best_a = 0
        for mask in range(1 << k):
            vs = [i for i in range(k) if (mask >> i) & 1]
            if all(adj[i, j] == 0 for a, i in enumerate(vs) for j in vs[a + 1 :]):
                s = sum(weights[i] for i in vs)
                if s > best_a:
                    best_a = s
    else:
        lp = None
        best_a = None
    return {
        "tail_coords": list(tail_coords),
        "k": k,
        "weights": weights,
        "tail_types": [len(t) for t, _ in types],
        "adj": adj,
        "max_clqs": max_clqs,
        "alpha": best_a,
        "alpha_f": None if lp is None else float(-lp.fun),
        "pieces": pieces,
    }


def solve_ck_boxtimes_G(k_dim: int, weights: list[int], max_clqs: list[list[int]],
                        solve_ip: bool = False, time_limit: float = 15.0) -> dict:
    # Build clique constraints for C_7^k boxtimes G
    # Cliques of C_7^k are w + {0, 1}^k for w in Z_7^k
    # Cliques of G are max_clqs
    # Note: product cliques are (w + {0,1}^k) x K for each w, K
    # For k=1: 7 * len(max_clqs) cliques; 7 * |V(G)| vars
    # For k=2: 49 * len(max_clqs) cliques; 49 * |V(G)| vars
    # For k=3: 343 * len(max_clqs) cliques; 343 * |V(G)| vars
    N = 7 ** k_dim
    m = len(weights)
    bc = np.array(np.meshgrid(*[np.arange(7)] * k_dim, indexing="ij")).reshape(k_dim, -1).T.astype(np.int64)
    pows = np.array([7 ** (k_dim - 1 - j) for j in range(k_dim)], dtype=np.int64)
    shifts = np.array(np.meshgrid(*[[0, 1]] * k_dim, indexing="ij")).reshape(k_dim, -1).T.astype(np.int64)
    clq_ids = [((bc[w] + shifts) % 7) @ pows for w in range(N)]

    rows, cols, vals = [], [], []
    rid = 0
    for w in range(N):
        cids = clq_ids[w]
        for K in max_clqs:
            for u in cids:
                base = int(u) * m
                for i in K:
                    rows.append(rid)
                    cols.append(base + i)
                    vals.append(1.0)
            rid += 1
    A = sp.csc_matrix((vals, (rows, cols)), shape=(rid, N * m))
    c = -np.array([weights[i] for _ in range(N) for i in range(m)], dtype=float)
    lp = linprog(c, A_ub=A, b_ub=np.ones(rid), bounds=(0, 1), method="highs")
    out = {"k_dim": k_dim, "n_vars": N * m, "n_cons": rid, "lp_bound": round(float(-lp.fun), 4)}
    if solve_ip:
        res = milp(c=c, integrality=np.ones(N * m), bounds=Bounds(0, 1),
                   constraints=LinearConstraint(A, -np.inf, 1.0),
                   options={"time_limit": time_limit, "disp": False})
        out["ip_status"] = int(res.status)
        out["ip_best"] = None if res.fun is None else int(round(-res.fun))
    return out


def main() -> None:
    t0 = time.perf_counter()
    print("=== d=6 1118 (both) & 1109 ===")
    d6_sources = {
        "d6_1118_a": R1_P4 / "data/d6_stage25_1118.txt",
        "d6_1118_b": R1_P4 / "data/d6_stage25_1118_cycle2.txt",
        "d6_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    }
    for name, path in d6_sources.items():
        V = load_txt(path)
        print(f"\n--- {name} (M={len(V)}) ---")
        for c in range(6):
            q = extract_quotient_full(V, (c,))
            if q["alpha"] is not None:
                print(f"  1c tail={q['tail_coords']} k={q['k']} w={q['weights']} a={q['alpha']} af={q['alpha_f']:.4f} gap={q['alpha_f']-q['alpha']:.4f}")
            else:
                print(f"  1c tail={q['tail_coords']} k={q['k']} w={q['weights'][:8]}...")
            if q["alpha"] is not None and q["alpha_f"] > q["alpha"] + 1e-6:
                r = solve_ck_boxtimes_G(2, q["weights"], q["max_clqs"], solve_ip=True, time_limit=10.0)
                print(f"     C7^2 x G: {r}")

    print("\n=== d=7 3686 single-coord (6D) & tail=[5,6] (5D G_8) ===")
    d7_3686 = load_txt(REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt")
    for c in (5, 6, 0):
        q = extract_quotient_full(d7_3686, (c,))
        print(f"  1c tail={q['tail_coords']} k={q['k']} w={q['weights']} a={q['alpha']} af={q['alpha_f']:.4f} gap={q['alpha_f']-q['alpha']:.4f} n_clq={len(q['max_clqs'])}")
        print(f"     adj diag={np.diag(q['adj']).tolist()} isolated={[i for i in range(q['k']) if q['adj'][i].sum()==0]}")
        if c in (5, 6):
            r = solve_ck_boxtimes_G(2, q["weights"], q["max_clqs"], solve_ip=True, time_limit=15.0)
            print(f"     C7^2 x G: {r}")
            r1 = solve_ck_boxtimes_G(1, q["weights"], q["max_clqs"], solve_ip=True, time_limit=5.0)
            print(f"     C7^1 x G: {r1}")

    print("\n=== d=7 3686 tail=[5,6] -> G_8 (non-isolated G_7 + iso P2=32) ===")
    g8 = extract_quotient_full(d7_3686, (5, 6))
    print(f"  k={g8['k']} w={g8['weights']} a={g8['alpha']} af={g8['alpha_f']:.4f}")
    print(f"  max_clqs={g8['max_clqs']}")
    idx7 = [i for i in range(8) if i != 2]
    w7 = [g8["weights"][i] for i in idx7]
    # relabel max_clqs removing 2
    remap = {old: new for new, old in enumerate(idx7)}
    clqs7 = [[remap[v] for v in c if v != 2] for c in g8["max_clqs"] if any(v != 2 for v in c)]
    print(f"  G7 w={w7} clqs={clqs7}")
    for kd in (1, 2, 3):
        r = solve_ck_boxtimes_G(kd, w7, clqs7, solve_ip=(kd <= 2), time_limit=10.0)
        alpha_kd = {1: 3, 2: 10, 3: 33}[kd]
        extra = 32 * alpha_kd
        print(f"  C7^{kd} x G7 (+32*{alpha_kd}={extra}): LP+iso={r['lp_bound']+extra:.4f} raw={r}")

    print("\n=== d=7 3686 tail=[0..4] (check all) ===")
    for c in (1, 2, 3, 4):
        q = extract_quotient_full(d7_3686, (c,))
        print(f"  1c tail={q['tail_coords']} k={q['k']} w={q['weights']} a={q['alpha']} af={q['alpha_f']:.4f} gap={q['alpha_f']-q['alpha']:.4f}")

    print("\n=== d=7 3670 tail=[4], [5], [6] ===")
    d7_3670 = load_txt(REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt")
    for c in (4, 5, 6):
        q = extract_quotient_full(d7_3670, (c,))
        print(f"  1c tail={q['tail_coords']} k={q['k']} w={q['weights']} a={q['alpha']} af={q['alpha_f']:.4f} gap={q['alpha_f']-q['alpha']:.4f}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
