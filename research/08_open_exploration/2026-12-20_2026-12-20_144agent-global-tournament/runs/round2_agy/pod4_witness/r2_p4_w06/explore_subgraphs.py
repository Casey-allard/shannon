#!/usr/bin/env python3
from __future__ import annotations

import itertools
import json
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
        if s:
            rows.append([int(x) for x in s.split()])
    return np.asarray(rows, dtype=np.int8)


def extract_quotient(V: np.ndarray, tail_coords: tuple[int, ...]) -> dict:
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
    info = {
        "tail_coords": list(tail_coords),
        "k": k,
        "total_pref": int(sum(weights)),
        "weights": weights[:12],
        "tail_sizes": [len(t) for t, _ in types[:12]],
    }
    if k <= 20:
        adj = np.zeros((k, k), dtype=np.int8)
        for i in range(k):
            A = pieces[i]
            for j in range(i, k):
                B = pieces[j]
                # chunk if needed
                hit = False
                for a0 in range(0, len(A), 250):
                    Ab = A[a0 : a0 + 250]
                    diff = np.abs(Ab[:, None, :] - B[None, :, :])
                    m = np.all((diff <= 1) | (diff == 6), axis=2)
                    if i == j:
                        # diagonal corresponds to offset a0
                        rows = np.arange(len(Ab))
                        m[rows, a0 + rows] = False
                    if np.any(m):
                        hit = True
                        break
                adj[i, j] = adj[j, i] = 1 if hit else 0
        # Check internal independence
        info["internal_conflicts"] = int(np.sum(np.diag(adj)))
        if info["internal_conflicts"] == 0 and k <= 16:
            # Find maximal cliques
            max_clqs = []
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
            info["alpha"] = int(best_a)
            info["alpha_f"] = round(float(-lp.fun), 4)
            info["gap_af_minus_a"] = round(float(-lp.fun - best_a), 4)
            info["edges"] = int(np.sum(adj) // 2)
            info["isolated_w"] = int(sum(weights[i] for i in range(k) if adj[i].sum() == 0))
            info["non_isolated_k"] = int(sum(1 for i in range(k) if adj[i].sum() > 0))
    return info


def main() -> None:
    t0 = time.perf_counter()
    sources = {
        "d7_3686": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt",
        "d7_3670": REPO_ROOT / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt",
        "d7_flat_3686": R1_P4 / "p4_w05/witness_best_flat_3686.txt",
        "d7_lr_3670": R1_P4 / "p4_w05/witness_lowrank_twist_3670.txt",
        "d7_flat_3670": R1_P4 / "p4_w05/witness_best_flat_3670.txt",
    }
    print("=== d=7 ALL 21 coordinate-pair 5D quotients ===")
    for name, path in sources.items():
        V = load_txt(path)
        print(f"\n--- {name} (M={len(V)}) ---")
        rows = []
        for pair in itertools.combinations(range(7), 2):
            inf = extract_quotient(V, pair)
            rows.append(inf)
        rows.sort(key=lambda r: (r["k"], -r.get("gap_af_minus_a", 0)))
        for r in rows[:8]:
            print(f"  tail={r['tail_coords']} k={r['k']} tot={r['total_pref']} w={r['weights']} "
                  f"alpha={r.get('alpha')} af={r.get('alpha_f')} gap={r.get('gap_af_minus_a')} iso={r.get('isolated_w')}")

    print("\n=== d=7 ALL 7 single-coordinate 6D quotients (k <= 20) ===")
    for name in ("d7_3686", "d7_3670", "d7_flat_3686"):
        V = load_txt(sources[name])
        print(f"\n--- {name} ---")
        for c in range(7):
            inf = extract_quotient(V, (c,))
            print(f"  tail={inf['tail_coords']} k={inf['k']} tot={inf['total_pref']} w={inf['weights'][:8]}")

    print("\n=== d=6 1118 (both) & 1109 ALL 6 single-coord & top 2-coord quotients ===")
    d6_sources = {
        "d6_1118_a": R1_P4 / "data/d6_stage25_1118.txt",
        "d6_1118_b": R1_P4 / "data/d6_stage25_1118_cycle2.txt",
        "d6_1109": REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt",
    }
    for name, path in d6_sources.items():
        V = load_txt(path)
        print(f"\n--- {name} (M={len(V)}) ---")
        for c in range(6):
            inf = extract_quotient(V, (c,))
            print(f"  1c tail={inf['tail_coords']} k={inf['k']} tot={inf['total_pref']} w={inf['weights'][:8]} "
                  f"a={inf.get('alpha')} af={inf.get('alpha_f')} gap={inf.get('gap_af_minus_a')}")
        rows = [extract_quotient(V, p) for p in itertools.combinations(range(6), 2)]
        rows.sort(key=lambda r: (r["k"], -r.get("gap_af_minus_a", 0)))
        for r in rows[:5]:
            print(f"  2c tail={r['tail_coords']} k={r['k']} tot={r['total_pref']} w={r['weights'][:8]} "
                  f"a={r.get('alpha')} af={r.get('alpha_f')} gap={r.get('gap_af_minus_a')}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
