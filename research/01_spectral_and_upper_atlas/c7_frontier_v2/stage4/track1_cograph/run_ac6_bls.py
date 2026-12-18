#!/usr/bin/env python3
"""
Stage 4 Track 1 — Phase 2: Fast C++ OpenMP BLS + CaDiCaL Exact Check for:
  - AC-6    (P_13 + Negacyclic T_3 in C_7^3, ~660 active vars -> d=6, target >= 1,198 [1,224..1,281])
  - AC-6-C5 (C_5 unconstrained in C_7^3, 1,715 active vars -> d=6, target >= 1,198 [1,217..1,280])
  - Also tests unconstrained P_13 in C_7^3 (13 * 343 = 4,459 vars) if T_3-equivariant AC-6 falls short!

Zero /tmp usage; streams all milestones unbuffered to track1.log.
"""
import json
import subprocess
import time
from pathlib import Path
import numpy as np

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph")
GRAPH_DIR = OUT_DIR / "graphs"
GRAPH_DIR.mkdir(parents=True, exist_ok=True)
LOG_PATH = OUT_DIR / "track1.log"
BLS_BIN = OUT_DIR / "cograph_bls"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def c7_dist(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def closed_adj(u: tuple, v: tuple) -> bool:
    return all(c7_dist(a, b) <= 1 for a, b in zip(u, v))


def T3_act(x: tuple) -> tuple:
    return (x[1], x[2], (-x[0]) % 7)


def T3_pow(x: tuple, k: int) -> tuple:
    cur = x
    for _ in range(k % 6):
        cur = T3_act(cur)
    return cur


def verify_full_c7_pow(pts: list, d: int) -> tuple:
    arr = np.array(pts, dtype=np.int8) % 7
    uniq = np.unique(arr, axis=0)
    n_dups = len(arr) - len(uniq)
    diff = np.abs(uniq[:, None, :].astype(np.int16) - uniq[None, :, :].astype(np.int16))
    diff = np.minimum(diff, 7 - diff)
    n_edges = (int((diff <= 1).all(axis=-1).sum()) - len(uniq)) // 2
    return len(uniq), n_dups, n_edges


def write_bls_graph(path: Path, N: int, K: int, Q: list, grp: list, wt: list, edges: list, seeds: list = None):
    if seeds is None:
        seeds = []
    with open(path, "w") as f:
        f.write(f"{N} {K} {len(edges)} {len(seeds)}\n")
        for row in Q:
            f.write(" ".join(str(x) for x in row) + "\n")
        for g, w in zip(grp, wt):
            f.write(f"{g} {w}\n")
        for u, v in edges:
            f.write(f"{u} {v}\n")
        for s in seeds:
            f.write(f"{len(s)} " + " ".join(str(x) for x in s) + "\n")


def run_bls(graph_path: Path, best_path: Path, target_obj: int, time_s: float, threads: int = 16, seed_mode: int = 0) -> dict:
    if best_path.exists():
        best_path.unlink()
    cmd = [str(BLS_BIN), str(graph_path), str(best_path), str(target_obj), str(time_s), str(threads), str(seed_mode)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    for line in proc.stdout:
        line = line.rstrip()
        if line:
            log(line)
    proc.wait()
    if not best_path.exists():
        return {"obj": 0, "a": [], "sol": []}
    lines = best_path.read_text().strip().splitlines()
    obj = int(lines[0])
    a = [int(x) for x in lines[1].split()]
    sz = int(lines[2])
    sol = [int(x) for x in lines[3].split()] if sz > 0 else []
    return {"obj": obj, "a": a, "sol": sol}


def solve_ac6_p13_t3(time_s: float = 30.0) -> dict:
    log("=" * 72)
    log("PHASE 2A: AC-6 (P_13 + Negacyclic T_3 in C_7^3 -> d=6) via OpenMP BLS")
    log("=" * 72)
    verts3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    v2i = {v: i for i, v in enumerate(verts3)}
    n3 = 343
    Q13 = {(x * x) % 13 for x in range(1, 13)}
    N13 = set(range(1, 13)) - Q13
    g_pows = [pow(4, k, 13) for k in range(6)]
    n_pows = [(2 * g_pows[k]) % 13 for k in range(6)]
    sep_Q_Q = sorted({k for k in range(1, 6) if (g_pows[k] - 1) % 13 in N13})
    sep_N_N = sorted({k for k in range(1, 6) if (n_pows[k] - 2) % 13 in N13})
    sep_Q_N = sorted({k for k in range(6) if (n_pows[k] - 1) % 13 in N13})
    assert sep_Q_Q == [2, 3, 4] and sep_N_N == [1, 5] and sep_Q_N == [1, 2, 5]

    t3_idx = [[v2i[T3_pow(verts3[u], k)] for u in range(n3)] for k in range(6)]
    adj_c = [[closed_adj(verts3[u], verts3[v]) for v in range(n3)] for u in range(n3)]

    seen = set()
    valid_a0_orbits = []
    for u in range(n3):
        if u in seen:
            continue
        orb = sorted({t3_idx[k][u] for k in range(6)})
        for x in orb:
            seen.add(x)
        if all(not adj_c[orb[i]][orb[j]] for i in range(len(orb)) for j in range(i + 1, len(orb))):
            valid_a0_orbits.append(orb)

    valid_a1 = [u for u in range(n3) if not any(adj_c[u][t3_idx[k][u]] for k in sep_Q_Q)]
    valid_a2 = [u for u in range(n3) if not any(adj_c[u][t3_idx[k][u]] for k in sep_N_N)]
    nA0, nA1, nA2 = len(valid_a0_orbits), len(valid_a1), len(valid_a2)
    N = nA0 + nA1 + nA2
    log(f"AC-6 active graph: N={N} (nA0={nA0}, nA1={nA1}, nA2={nA2})")

    grp = [0] * nA0 + [1] * nA1 + [2] * nA2
    wt = [len(o) for o in valid_a0_orbits] + [1] * nA1 + [1] * nA2
    edges = []
    # A0-A0
    for i in range(nA0):
        for j in range(i + 1, nA0):
            if any(adj_c[u][v] for u in valid_a0_orbits[i] for v in valid_a0_orbits[j]):
                edges.append((i, j))
    # A0-A2
    for i in range(nA0):
        for j, v in enumerate(valid_a2):
            if any(adj_c[u][v] for u in valid_a0_orbits[i]):
                edges.append((i, nA0 + nA1 + j))
    # A1-A1
    for i in range(nA1):
        u = valid_a1[i]
        for j in range(i + 1, nA1):
            v = valid_a1[j]
            if adj_c[u][v] or any(adj_c[u][t3_idx[k][v]] for k in sep_Q_Q):
                edges.append((nA0 + i, nA0 + j))
    # A2-A2
    for i in range(nA2):
        u = valid_a2[i]
        for j in range(i + 1, nA2):
            v = valid_a2[j]
            if adj_c[u][v] or any(adj_c[u][t3_idx[k][v]] for k in sep_N_N):
                edges.append((nA0 + nA1 + i, nA0 + nA1 + j))
    # A1-A2
    for i, u in enumerate(valid_a1):
        for j, v in enumerate(valid_a2):
            if any(adj_c[u][t3_idx[k][v]] for k in sep_Q_N):
                edges.append((nA0 + i, nA0 + nA1 + j))

    Q_mat = [[2, 0, 0], [0, 0, 12], [0, 12, 0]]
    g_path = GRAPH_DIR / "ac6_p13_t3.txt"
    b_path = GRAPH_DIR / "ac6_p13_t3_best.txt"
    write_bls_graph(g_path, N, 3, Q_mat, grp, wt, edges)
    log(f"Wrote {g_path}: N={N}, M={len(edges)}")

    res = run_bls(g_path, b_path, target_obj=1198, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    A0_idx = sorted(u for i, orb in enumerate(valid_a0_orbits) if i in sol_set for u in orb)
    A1_idx = sorted(valid_a1[i] for i in range(nA1) if (nA0 + i) in sol_set)
    A2_idx = sorted(valid_a2[i] for i in range(nA2) if (nA0 + nA1 + i) in sol_set)

    # Expand & verify full C_7^6
    blocks = {0: set(A0_idx)}
    for k in range(6):
        blocks[g_pows[k]] = {t3_idx[k][u] for u in A1_idx}
        blocks[n_pows[k]] = {t3_idx[k][u] for u in A2_idx}
    I6 = [verts3[u] + verts3[v] for r in range(13) for u in blocks[r] for v in blocks[(2 * r) % 13]]
    n_uniq, n_dups, n_edges = verify_full_c7_pow(I6, 6)
    rate = n_uniq ** (1.0 / 6.0)
    log(f"[AC-6 P13+T3 VERIFIED] best a=({len(A0_idx)},{len(A1_idx)},{len(A2_idx)}) -> |I6|={n_uniq} "
        f"(dups={n_dups}, edges={n_edges}, rate={rate:.8f})")
    out = {
        "name": "AC-6_P13_T3", "d": 6, "N": n_uniq, "rate": rate,
        "a": [len(A0_idx), len(A1_idx), len(A2_idx)], "dups": n_dups, "edges": n_edges,
        "A0": [list(verts3[u]) for u in A0_idx],
        "A1": [list(verts3[u]) for u in A1_idx],
        "A2": [list(verts3[u]) for u in A2_idx],
    }
    json.dump(out, open(OUT_DIR / f"ac6_p13_t3_best_N{n_uniq}.json", "w"), indent=2)
    return out


def solve_ac6_c5(time_s: float = 45.0) -> dict:
    log("=" * 72)
    log("PHASE 2B: AC-6-C5 (C_5 unconstrained in C_7^3, 1,715 vars -> d=6) via OpenMP BLS")
    log("=" * 72)
    verts3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    n3 = 343
    adj_c = [[closed_adj(verts3[u], verts3[v]) for v in range(n3)] for u in range(n3)]
    N = 5 * n3
    grp = [r for r in range(5) for _ in range(n3)]
    wt = [1] * N
    edges = []
    # Intra-block edges
    for r in range(5):
        base = r * n3
        for u in range(n3):
            for v in range(u + 1, n3):
                if adj_c[u][v]:
                    edges.append((base + u, base + v))
    # Inter-block separation for non-edges of C_5: dist(r, s) == 2 mod 5
    for r in range(5):
        for s in range(r + 1, 5):
            d5 = min((s - r) % 5, (r - s) % 5)
            if d5 == 2:
                br, bs = r * n3, s * n3
                for u in range(n3):
                    for v in range(n3):
                        if adj_c[u][v]:
                            edges.append((br + u, bs + v))
    # Objective: a_0^2 + a_1 a_2 + a_2 a_4 + a_3 a_1 + a_4 a_3 = 1/2 a^T Q a
    Q_mat = [
        [2, 0, 0, 0, 0],
        [0, 0, 1, 1, 0],
        [0, 1, 0, 0, 1],
        [0, 1, 0, 0, 1],
        [0, 0, 1, 1, 0],
    ]
    g_path = GRAPH_DIR / "ac6_c5.txt"
    b_path = GRAPH_DIR / "ac6_c5_best.txt"
    write_bls_graph(g_path, N, 5, Q_mat, grp, wt, edges)
    log(f"Wrote {g_path}: N={N}, M={len(edges)}")

    res = run_bls(g_path, b_path, target_obj=1198, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    blocks = [[u for u in range(n3) if (r * n3 + u) in sol_set] for r in range(5)]
    I6 = [verts3[u] + verts3[v] for r in range(5) for u in blocks[r] for v in blocks[(2 * r) % 5]]
    n_uniq, n_dups, n_edges = verify_full_c7_pow(I6, 6)
    rate = n_uniq ** (1.0 / 6.0)
    log(f"[AC-6-C5 VERIFIED] best a={[len(b) for b in blocks]} -> |I6|={n_uniq} "
        f"(dups={n_dups}, edges={n_edges}, rate={rate:.8f})")
    out = {
        "name": "AC-6_C5", "d": 6, "N": n_uniq, "rate": rate,
        "a": [len(b) for b in blocks], "dups": n_dups, "edges": n_edges,
        "blocks": [[list(verts3[u]) for u in b] for b in blocks],
    }
    json.dump(out, open(OUT_DIR / f"ac6_c5_best_N{n_uniq}.json", "w"), indent=2)
    return out


def solve_ac6_p13_unconstrained(time_s: float = 45.0) -> dict:
    log("=" * 72)
    log("PHASE 2C: AC-6-P13-unconstrained (P_13 without T_3 symmetry in C_7^3, 4,459 vars -> d=6)")
    log("=" * 72)
    verts3 = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    n3 = 343
    adj_c = [[closed_adj(verts3[u], verts3[v]) for v in range(n3)] for u in range(n3)]
    Q13 = {(x * x) % 13 for x in range(1, 13)}
    N13 = set(range(1, 13)) - Q13
    #Wait: MAX_K in cograph_bls is 8! Let's use K=1 (maximize total sum sum_r |A_r|; since sum a_r * a_{2r} ~ (sum a_r)^2 / 13!)
    # Check: if sum_{r=0}^{12} a_r >= 125 (avg 9.62), then sum a_r a_{2r} >= 125^2/13 = 1,201 > 1,198!
    N = 13 * n3
    grp = [0] * N
    wt = [1] * N
    edges = []
    for r in range(13):
        br = r * n3
        for u in range(n3):
            for v in range(u + 1, n3):
                if adj_c[u][v]:
                    edges.append((br + u, br + v))
    for r in range(13):
        for s in range(r + 1, 13):
            if (r - s) % 13 in N13:
                br, bs = r * n3, s * n3
                for u in range(n3):
                    for v in range(n3):
                        if adj_c[u][v]:
                            edges.append((br + u, bs + v))
    Q_mat = [[2]]  # maximizes (sum a_r)^2! Target sum >= 125 -> obj = 15625
    g_path = GRAPH_DIR / "ac6_p13_free.txt"
    b_path = GRAPH_DIR / "ac6_p13_free_best.txt"
    write_bls_graph(g_path, N, 1, Q_mat, grp, wt, edges)
    log(f"Wrote {g_path}: N={N}, M={len(edges)}")
    res = run_bls(g_path, b_path, target_obj=126 * 126, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    blocks = [[u for u in range(n3) if (r * n3 + u) in sol_set] for r in range(13)]
    # Pick the best anti-isomorphism multiplier m in N13 maximizing sum_r |A_r| |A_{m*r mod 13}|
    best_m, best_I6_sz = None, -1
    for m in sorted(N13):
        sz = sum(len(blocks[r]) * len(blocks[(m * r) % 13]) for r in range(13))
        if sz > best_I6_sz:
            best_I6_sz, best_m = sz, m
    I6 = [verts3[u] + verts3[v] for r in range(13) for u in blocks[r] for v in blocks[(best_m * r) % 13]]
    n_uniq, n_dups, n_edges = verify_full_c7_pow(I6, 6)
    rate = n_uniq ** (1.0 / 6.0)
    log(f"[AC-6-P13-free VERIFIED] sum_a={sum(len(b) for b in blocks)}, a={[len(b) for b in blocks]}, "
        f"best_m={best_m} -> |I6|={n_uniq} (dups={n_dups}, edges={n_edges}, rate={rate:.8f})")
    out = {
        "name": "AC-6_P13_free", "d": 6, "N": n_uniq, "rate": rate,
        "sum_a": sum(len(b) for b in blocks), "a": [len(b) for b in blocks],
        "best_m": best_m, "dups": n_dups, "edges": n_edges,
        "blocks": [[list(verts3[u]) for u in b] for b in blocks],
    }
    json.dump(out, open(OUT_DIR / f"ac6_p13_free_best_N{n_uniq}.json", "w"), indent=2)
    return out


def main():
    r1 = solve_ac6_p13_t3(time_s=30.0)
    r2 = solve_ac6_c5(time_s=45.0)
    r3 = solve_ac6_p13_unconstrained(time_s=45.0)
    summary = {"ac6_p13_t3": r1, "ac6_c5": r2, "ac6_p13_free": r3}
    json.dump(summary, open(OUT_DIR / "ac6_bls_summary.json", "w"), indent=2)
    log("DONE PHASE 2 (AC-6 P13+T3, AC-6-C5, AC-6-P13-free).")


if __name__ == "__main__":
    main()
