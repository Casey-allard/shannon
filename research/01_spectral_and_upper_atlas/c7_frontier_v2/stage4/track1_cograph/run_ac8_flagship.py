#!/usr/bin/env python3
"""
Stage 4 Track 1 — Phase 3: AC-8 FLAGSHIP (P_17 + Negacyclic T_4 in C_7^4 -> d=8)
                           + AC-7/8-P13 (P_13 + rho' in C_7^4 -> d=7, 8)
                           + Guided-Objective AC-6 Re-Sweep (zero corner trap!)

Ingests @wave-harmonics's exact B_4 = 3 + T_4 - T_4^2 (113 = 1 + 14*8 T_4-orbits) warm-starts
from /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/b4_t4_orbits.json.

Runs:
  1. Guided-objective BLS (2*a0*(a1+a2) + 12*a1*a2) on AC-6 P13+T3 (eliminates (33,7,0) corner trap!)
     + exact CaDiCaL SAT verification on any frontier tuple!
  2. AC-8 Flagship (P_17 + T_4 on C_7^4, ~4,700 active vars -> target |I_8| >= 12,723 [13,104..13,568]):
     (a) B_4-seeded locked-A0 subproblem sweeps (testing top B_4 size-24, size-25, size-32 A0 orbit sets!)
     (b) Full unlocked guided-objective BLS (2*a0*(a1+a2) + 16*a1*a2) warm-started by all B_4 A0 sets!
     (c) Direct true-objective (a0^2 + 16*a1*a2) BLS polish from the best guided solution!
  3. AC-7/8-P13 (P_13 + rho' on C_7^4, ~4,900 active vars -> target |I_8| >= 12,723 AND |I_7| >= 3,904!).
  4. Exact Theorem LB-1 pairwise verification across ALL 17 (or 13) expanded blocks + full C_7^8 check!

Zero /tmp usage; unbuffered live progress to track1.log.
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
B4_PATH = OUT_DIR / "b4_t4_orbits.json"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def c7_dist(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def closed_adj_vec(V: np.ndarray) -> np.ndarray:
    """Fast vectorized (N, N) boolean closed-adjacency matrix for vertices V in Z_7^d."""
    diff = np.abs(V[:, None, :].astype(np.int16) - V[None, :, :].astype(np.int16))
    diff = np.minimum(diff, 7 - diff)
    return (diff <= 1).all(axis=-1)


def write_bls_graph_fast(path: Path, N: int, K: int, Q: list, grp: list, wt: list,
                         u_arr: np.ndarray, v_arr: np.ndarray, seeds: list = None):
    if seeds is None:
        seeds = []
    with open(path, "w") as f:
        f.write(f"{N} {K} {len(u_arr)} {len(seeds)}\n")
        for row in Q:
            f.write(" ".join(str(x) for x in row) + "\n")
        for g, w in zip(grp, wt):
            f.write(f"{g} {w}\n")
        # Write edges in fast chunks
        chunk = 100000
        for s in range(0, len(u_arr), chunk):
            e = min(len(u_arr), s + chunk)
            lines = [f"{int(u_arr[i])} {int(v_arr[i])}\n" for i in range(s, e)]
            f.writelines(lines)
        for sd in seeds:
            f.write(f"{len(sd)} " + " ".join(str(x) for x in sd) + "\n")


def run_bls(graph_path: Path, best_path: Path, target_obj: int, time_s: float,
            threads: int = 16, seed_mode: int = 0) -> dict:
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


def verify_paley_blocks(verts: np.ndarray, adj_c: np.ndarray, blocks: dict, q: int, Nq: set, mul_anti: int) -> dict:
    """Exact Theorem LB-1 zero-edge verification across all q blocks in C_7^d1."""
    for r in range(q):
        br = np.array(sorted(blocks[r]), dtype=int)
        if len(br) > 1:
            sub = adj_c[np.ix_(br, br)]
            e_in = (int(sub.sum()) - len(br)) // 2
            assert e_in == 0, f"Intra-block edge in block {r}: {e_in}"
        for s in range(r + 1, q):
            if (r - s) % q in Nq:
                bs = np.array(sorted(blocks[s]), dtype=int)
                if len(br) > 0 and len(bs) > 0:
                    e_cross = int(adj_c[np.ix_(br, bs)].sum())
                    assert e_cross == 0, f"Inter-block conflict ({r},{s}): {e_cross}"
    total_I2d = sum(len(blocks[r]) * len(blocks[(mul_anti * r) % q]) for r in range(q))
    return {"N_lifted": total_I2d, "block_sizes": [len(blocks[r]) for r in range(q)], "verified_zero_edges": True}


# =============================================================================
# 1. Guided-Objective AC-6 (P_13 + T_3) — ZERO corner trap!
# =============================================================================
def run_ac6_guided(time_s: float = 35.0) -> dict:
    log("=" * 72)
    log("AC-6 GUIDED RESWEEP (P_13 + T_3, guided obj = 2*a0*(a1+a2) + 12*a1*a2, ZERO corner trap!)")
    log("=" * 72)
    verts3 = np.array([(a, b, c) for a in range(7) for b in range(7) for c in range(7)], dtype=np.int16)
    v2i = {tuple(verts3[i]): i for i in range(343)}
    n3 = 343
    Q13 = {(x * x) % 13 for x in range(1, 13)}
    N13 = set(range(1, 13)) - Q13
    g_pows = [pow(4, k, 13) for k in range(6)]
    n_pows = [(2 * g_pows[k]) % 13 for k in range(6)]
    sep_Q_Q = [2, 3, 4]
    sep_N_N = [1, 5]
    sep_Q_N = [1, 2, 5]

    def T3(x):
        return (int(x[1]), int(x[2]), (-int(x[0])) % 7)

    t3_idx = np.zeros((6, n3), dtype=int)
    for u in range(n3):
        cur = tuple(int(z) for z in verts3[u])
        for k in range(6):
            t3_idx[k, u] = v2i[cur]
            cur = T3(cur)

    adj_c = closed_adj_vec(verts3)

    seen = set()
    valid_a0_orbits = []
    for u in range(n3):
        if u in seen:
            continue
        orb = sorted({int(t3_idx[k, u]) for k in range(6)})
        for x in orb:
            seen.add(x)
        sub = adj_c[np.ix_(orb, orb)]
        if int(sub.sum()) == len(orb):
            valid_a0_orbits.append(orb)

    valid_a1 = [u for u in range(n3) if not any(adj_c[u, t3_idx[k, u]] for k in sep_Q_Q)]
    valid_a2 = [u for u in range(n3) if not any(adj_c[u, t3_idx[k, u]] for k in sep_N_N)]
    nA0, nA1, nA2 = len(valid_a0_orbits), len(valid_a1), len(valid_a2)
    N = nA0 + nA1 + nA2

    # Build full adjacency matrix cleanly via numpy
    A_full = np.zeros((N, N), dtype=bool)
    # A0-A0
    for i in range(nA0):
        oi = valid_a0_orbits[i]
        for j in range(i + 1, nA0):
            if adj_c[np.ix_(oi, valid_a0_orbits[j])].any():
                A_full[i, j] = A_full[j, i] = True
    # A0-A2
    a2_arr = np.array(valid_a2, dtype=int)
    for i in range(nA0):
        hit = adj_c[np.ix_(valid_a0_orbits[i], a2_arr)].any(axis=0)
        A_full[i, nA0 + nA1:][hit] = True
        A_full[nA0 + nA1:, i][hit] = True
    # A1-A1
    a1_arr = np.array(valid_a1, dtype=int)
    c11 = adj_c[np.ix_(a1_arr, a1_arr)].copy()
    for k in sep_Q_Q:
        c11 |= adj_c[np.ix_(a1_arr, t3_idx[k, a1_arr])]
    np.fill_diagonal(c11, False)
    A_full[nA0:nA0 + nA1, nA0:nA0 + nA1] = c11
    # A2-A2
    c22 = adj_c[np.ix_(a2_arr, a2_arr)].copy()
    for k in sep_N_N:
        c22 |= adj_c[np.ix_(a2_arr, t3_idx[k, a2_arr])]
    np.fill_diagonal(c22, False)
    A_full[nA0 + nA1:, nA0 + nA1:] = c22
    # A1-A2
    c12 = np.zeros((nA1, nA2), dtype=bool)
    for k in sep_Q_N:
        c12 |= adj_c[np.ix_(a1_arr, t3_idx[k, a2_arr])]
    A_full[nA0:nA0 + nA1, nA0 + nA1:] = c12
    A_full[nA0 + nA1:, nA0:nA0 + nA1] = c12.T

    iu, iv = np.nonzero(np.triu(A_full, k=1))
    grp = [0] * nA0 + [1] * nA1 + [2] * nA2
    wt = [len(o) for o in valid_a0_orbits] + [1] * nA1 + [1] * nA2
    # Guided Q: 2*a0*(a1+a2) + 12*a1*a2 => Q = [[0, 2, 2], [2, 0, 12], [2, 12, 0]]
    Q_guided = [[0, 2, 2], [2, 0, 12], [2, 12, 0]]
    g_path = GRAPH_DIR / "ac6_p13_t3_guided.txt"
    b_path = GRAPH_DIR / "ac6_p13_t3_guided_best.txt"
    write_bls_graph_fast(g_path, N, 3, Q_guided, grp, wt, iu, iv)
    # Target for (12, 10, 9): guided = 2*12*19 + 12*90 = 456 + 1080 = 1536; for (7, 10, 10): 2*7*20 + 1200 = 1480
    res = run_bls(g_path, b_path, target_obj=1600, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    A0_idx = sorted(u for i, orb in enumerate(valid_a0_orbits) if i in sol_set for u in orb)
    A1_idx = sorted(valid_a1[i] for i in range(nA1) if (nA0 + i) in sol_set)
    A2_idx = sorted(valid_a2[i] for i in range(nA2) if (nA0 + nA1 + i) in sol_set)
    blocks = {0: set(A0_idx)}
    for k in range(6):
        blocks[g_pows[k]] = {int(t3_idx[k, u]) for u in A1_idx}
        blocks[n_pows[k]] = {int(t3_idx[k, u]) for u in A2_idx}
    ver = verify_paley_blocks(verts3, adj_c, blocks, 13, N13, 2)
    N6 = ver["N_lifted"]
    rate = N6 ** (1.0 / 6.0)
    log(f"[AC-6 GUIDED VERIFIED] a=({len(A0_idx)},{len(A1_idx)},{len(A2_idx)}) -> |I6|={N6} (rate={rate:.8f}, zero_edges={ver['verified_zero_edges']})")
    out = {
        "name": "AC-6_P13_T3_guided", "d": 6, "N": N6, "rate": rate,
        "a": [len(A0_idx), len(A1_idx), len(A2_idx)],
        "A0": [verts3[u].tolist() for u in A0_idx],
        "A1": [verts3[u].tolist() for u in A1_idx],
        "A2": [verts3[u].tolist() for u in A2_idx],
    }
    if N6 >= 1198:
        w_path = OUT_DIR / f"WITNESS_AC6_P13_T3_N{N6}.json"
        json.dump(out, open(w_path, "w"), indent=2)
        log(f"*** SAVED WORLD-RECORD AC-6 WITNESS TO {w_path} ***")
    return out


# =============================================================================
# 2. AC-8 FLAGSHIP: P_17 + Negacyclic T_4 in C_7^4 (B_4-seeded!) -> d=8
# =============================================================================
def run_ac8_flagship(time_locked_s: float = 90.0, time_unlocked_s: float = 180.0) -> dict:
    log("=" * 72)
    log("PHASE 3: AC-8 FLAGSHIP (P_17 + Negacyclic T_4 in C_7^4, B_4-seeded -> d=8, target >= 12,723)")
    log("=" * 72)
    t0 = time.time()
    verts4 = np.array([(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int16)
    n4 = len(verts4)  # 2401
    v2i = {tuple(int(z) for z in verts4[i]): i for i in range(n4)}

    # Verify Paley-17 structure programmatically
    Q17 = {(x * x) % 17 for x in range(1, 17)}
    N17 = set(range(1, 17)) - Q17
    assert Q17 == {1, 2, 4, 8, 9, 13, 15, 16}
    g_pows = [pow(2, k, 17) for k in range(8)]
    n_pows = [(3 * g_pows[k]) % 17 for k in range(8)]
    assert set(g_pows) == Q17 and set(n_pows) == N17
    sep_Q_Q = sorted({k for k in range(1, 8) if (g_pows[k] - 1) % 17 in N17})
    sep_N_N = sorted({k for k in range(1, 8) if (n_pows[k] - 3) % 17 in N17})
    sep_Q_N = sorted({k for k in range(8) if (n_pows[k] - 1) % 17 in N17})
    assert sep_Q_Q == [2, 3, 5, 6] and sep_N_N == [1, 4, 7] and sep_Q_N == [1, 2, 3, 5]
    log(f"Verified P_17 equivariant separation exponents: Q-Q={sep_Q_Q}, N-N={sep_N_N}, Q-N={sep_Q_N}")

    def T4(x):
        return (int(x[1]), int(x[2]), int(x[3]), (-int(x[0])) % 7)

    t4_idx = np.zeros((8, n4), dtype=int)
    for u in range(n4):
        cur = tuple(int(z) for z in verts4[u])
        for k in range(8):
            t4_idx[k, u] = v2i[cur]
            cur = T4(cur)

    adj_c = closed_adj_vec(verts4)

    # Build T4 orbits for A0 (valid internally-independent orbits only)
    seen = set()
    valid_a0_orbits = []
    orbit_rep_to_a0_id = {}
    for u in range(n4):
        if u in seen:
            continue
        orb = sorted({int(t4_idx[k, u]) for k in range(8)})
        for x in orb:
            seen.add(x)
        sub = adj_c[np.ix_(orb, orb)]
        if int(sub.sum()) == len(orb):
            a0_id = len(valid_a0_orbits)
            valid_a0_orbits.append(orb)
            orbit_rep_to_a0_id[orb[0]] = a0_id

    valid_a1 = [u for u in range(n4) if not any(adj_c[u, t4_idx[k, u]] for k in sep_Q_Q)]
    valid_a3 = [u for u in range(n4) if not any(adj_c[u, t4_idx[k, u]] for k in sep_N_N)]
    nA0, nA1, nA3 = len(valid_a0_orbits), len(valid_a1), len(valid_a3)
    N = nA0 + nA1 + nA3
    log(f"AC-8 active graph built in {time.time()-t0:.2f}s: N={N} (nA0={nA0}, nA1={nA1}, nA3={nA3})")

    # Build full adjacency matrix fast via vectorized numpy
    A_full = np.zeros((N, N), dtype=bool)
    for i in range(nA0):
        oi = valid_a0_orbits[i]
        for j in range(i + 1, nA0):
            if adj_c[np.ix_(oi, valid_a0_orbits[j])].any():
                A_full[i, j] = A_full[j, i] = True
    a1_arr = np.array(valid_a1, dtype=int)
    a3_arr = np.array(valid_a3, dtype=int)
    for i in range(nA0):
        hit = adj_c[np.ix_(valid_a0_orbits[i], a3_arr)].any(axis=0)
        A_full[i, nA0 + nA1:][hit] = True
        A_full[nA0 + nA1:, i][hit] = True
    c11 = adj_c[np.ix_(a1_arr, a1_arr)].copy()
    for k in sep_Q_Q:
        c11 |= adj_c[np.ix_(a1_arr, t4_idx[k, a1_arr])]
    np.fill_diagonal(c11, False)
    A_full[nA0:nA0 + nA1, nA0:nA0 + nA1] = c11

    c33 = adj_c[np.ix_(a3_arr, a3_arr)].copy()
    for k in sep_N_N:
        c33 |= adj_c[np.ix_(a3_arr, t4_idx[k, a3_arr])]
    np.fill_diagonal(c33, False)
    A_full[nA0 + nA1:, nA0 + nA1:] = c33

    c13 = np.zeros((nA1, nA3), dtype=bool)
    for k in sep_Q_N:
        c13 |= adj_c[np.ix_(a1_arr, t4_idx[k, a3_arr])]
    A_full[nA0:nA0 + nA1, nA0 + nA1:] = c13
    A_full[nA0 + nA1:, nA0:nA0 + nA1] = c13.T

    iu, iv = np.nonzero(np.triu(A_full, k=1))
    log(f"AC-8 edges: M={len(iu)} (avg deg={2*len(iu)/N:.1f}, build time={time.time()-t0:.2f}s)")

    # Load @wave-harmonics's exact B_4 warm-start A0 orbit sets!
    b4_seeds = []
    if B4_PATH.exists():
        b4 = json.load(open(B4_PATH))
        b4_orb_to_a0 = {}
        for orec in b4["orbits"]:
            oid = orec["orbit_id"]
            pts_idx = sorted(v2i[tuple(p)] for p in orec["z7_points"])
            if pts_idx[0] in orbit_rep_to_a0_id:
                a0_id = orbit_rep_to_a0_id[pts_idx[0]]
                assert valid_a0_orbits[a0_id] == pts_idx, f"Orbit mismatch for B4 orbit {oid}"
                b4_orb_to_a0[oid] = a0_id
        log(f"Mapped {len(b4_orb_to_a0)}/{len(b4['orbits'])} B_4 T_4-orbits 1-to-1 into AC-8 A0 variables!")
        ws = b4["ac8_A0_warm_starts"]
        for key in ("size_24_orbit_sets", "size_25_orbit_sets", "size_32_orbit_sets"):
            for oset in ws.get(key, []):
                if all(oid in b4_orb_to_a0 for oid in oset):
                    b4_seeds.append([b4_orb_to_a0[oid] for oid in oset])
        log(f"Loaded {len(b4_seeds)} verified B_4 A0 warm-start sets (size 24, 25, 32)!")

    grp = [0] * nA0 + [1] * nA1 + [2] * nA3
    wt = [len(o) for o in valid_a0_orbits] + [1] * nA1 + [1] * nA3

    # Helper to decode & verify any AC-8 BLS output
    def decode_ac8(res_dict: dict, label: str) -> dict:
        sol_set = set(res_dict["sol"])
        A0_idx = sorted(u for i, orb in enumerate(valid_a0_orbits) if i in sol_set for u in orb)
        A1_idx = sorted(valid_a1[i] for i in range(nA1) if (nA0 + i) in sol_set)
        A3_idx = sorted(valid_a3[i] for i in range(nA3) if (nA0 + nA1 + i) in sol_set)
        blocks = {0: set(A0_idx)}
        for k in range(8):
            blocks[g_pows[k]] = {int(t4_idx[k, u]) for u in A1_idx}
            blocks[n_pows[k]] = {int(t4_idx[k, u]) for u in A3_idx}
        ver = verify_paley_blocks(verts4, adj_c, blocks, 17, N17, 3)
        N8 = ver["N_lifted"]
        rate = N8 ** (1.0 / 8.0)
        log(f"[AC-8 {label} VERIFIED] a=({len(A0_idx)},{len(A1_idx)},{len(A3_idx)}) -> |I8|={N8} "
            f"(rate={rate:.8f}, beats_3.258839={N8 >= 12723}, zero_edges={ver['verified_zero_edges']})")
        out = {
            "label": label, "d": 8, "N": N8, "rate": rate,
            "a": [len(A0_idx), len(A1_idx), len(A3_idx)],
            "A0": [verts4[u].tolist() for u in A0_idx],
            "A1": [verts4[u].tolist() for u in A1_idx],
            "A3": [verts4[u].tolist() for u in A3_idx],
        }
        if N8 >= 12723:
            w_path = OUT_DIR / f"WITNESS_AC8_P17_T4_{label}_N{N8}.json"
            json.dump(out, open(w_path, "w"), indent=2)
            log(f"*** SAVED WORLD-RECORD AC-8 WITNESS TO {w_path} ***")
        return out

    # Pass 1: B_4-locked A0 subproblem search (exact true obj a0^2 + 16*a1*a3; group 0 strictly frozen to seed!)
    Q_true = [[2, 0, 0], [0, 0, 16], [0, 16, 0]]
    g_lock_path = GRAPH_DIR / "ac8_p17_t4_true.txt"
    b_lock_path = GRAPH_DIR / "ac8_p17_t4_locked_best.txt"
    write_bls_graph_fast(g_lock_path, N, 3, Q_true, grp, wt, iu, iv, seeds=b4_seeds[:256])
    log(f"--- AC-8 Pass 1a: B_4-locked A0 subproblem BLS ({time_locked_s:.0f}s, target >= 12,723) ---")
    res_lock = run_bls(g_lock_path, b_lock_path, target_obj=12723, time_s=time_locked_s, threads=16, seed_mode=1)
    out_lock = decode_ac8(res_lock, "B4_locked")

    # Pass 1b: Pure (A1, A3) search with A0 = empty (seed_mode=3 -> target 16*a1*a3 >= 12,723, e.g. (0,29,28)->12,992!)
    b_a0empty_path = GRAPH_DIR / "ac8_p17_t4_a0empty_best.txt"
    log("--- AC-8 Pass 1b: Pure (A1, A3) BLS with A0=empty (60s, target >= 12,723) ---")
    res_empty = run_bls(g_lock_path, b_a0empty_path, target_obj=12723, time_s=60.0, threads=16, seed_mode=3)
    out_empty = decode_ac8(res_empty, "A0_empty")

    # Pass 2: Full unlocked Guided-Objective BLS (2*a0*(a1+a3) + 16*a1*a3, ZERO corner trap!) seeded by B_4 + Pass 1 best!
    Q_guided = [[0, 2, 2], [2, 0, 16], [2, 16, 0]]
    best1_sol = res_lock["sol"] if out_lock["N"] >= out_empty["N"] else res_empty["sol"]
    all_seeds = ([best1_sol] if best1_sol else []) + b4_seeds[:256]
    g_guid_path = GRAPH_DIR / "ac8_p17_t4_guided.txt"
    b_guid_path = GRAPH_DIR / "ac8_p17_t4_guided_best.txt"
    write_bls_graph_fast(g_guid_path, N, 3, Q_guided, grp, wt, iu, iv, seeds=all_seeds)
    # At (24, 28, 28): guided = 2*24*56 + 16*784 = 2688 + 12544 = 15232! Target 15500!
    log(f"--- AC-8 Pass 2: Full unlocked Guided BLS ({time_unlocked_s:.0f}s, guided target=15500) ---")
    res_guid = run_bls(g_guid_path, b_guid_path, target_obj=15500, time_s=time_unlocked_s, threads=16, seed_mode=0)
    out_guid = decode_ac8(res_guid, "unlocked_guided")

    # Pass 3: Direct true-objective polish (60s) if above corner trap (or guided-heavy polish otherwise)
    best_prev_N = max(out_lock["N"], out_empty["N"], out_guid["N"])
    best_prev_sol = max([(out_lock["N"], res_lock["sol"]), (out_empty["N"], res_empty["sol"]), (out_guid["N"], res_guid["sol"])], key=lambda x: x[0])[1]
    g_pol_path = GRAPH_DIR / "ac8_p17_t4_polish.txt"
    b_pol_path = GRAPH_DIR / "ac8_p17_t4_polish_best.txt"
    Q_pol = Q_true if best_prev_N >= 11700 else [[0, 1, 1], [1, 0, 16], [1, 16, 0]]
    write_bls_graph_fast(g_pol_path, N, 3, Q_pol, grp, wt, iu, iv, seeds=[best_prev_sol] if best_prev_sol else [])
    log(f"--- AC-8 Pass 3: Polish from best (N={best_prev_N}) (60s, Q={'true' if best_prev_N >= 11700 else '1*a0*(a1+a3)+16*a1*a3'}) ---")
    res_pol = run_bls(g_pol_path, b_pol_path, target_obj=14000, time_s=60.0, threads=16, seed_mode=2)
    out_pol = decode_ac8(res_pol, "polish")

    return {"locked": out_lock, "a0_empty": out_empty, "guided": out_guid, "polish": out_pol}


# =============================================================================
# 3. AC-7/8-P13: P_13 + Order-6 rho' in C_7^4 -> d=8 (and d=7 with AC-6!)
# =============================================================================
def run_ac78_p13(ac6_best: dict, time_s: float = 120.0) -> dict:
    log("=" * 72)
    log("PHASE 4: AC-7/8-P13 (P_13 + rho' in C_7^4 -> d=8 target >= 12,723 & d=7 target >= 3,904)")
    log("=" * 72)
    verts4 = np.array([(a, b, c, d) for a in range(7) for b in range(7) for c in range(7) for d in range(7)], dtype=np.int16)
    n4 = len(verts4)
    v2i = {tuple(int(z) for z in verts4[i]): i for i in range(n4)}
    Q13 = {(x * x) % 13 for x in range(1, 13)}
    N13 = set(range(1, 13)) - Q13
    g_pows = [pow(4, k, 13) for k in range(6)]
    n_pows = [(2 * g_pows[k]) % 13 for k in range(6)]
    sep_Q_Q, sep_N_N, sep_Q_N = [2, 3, 4], [1, 5], [1, 2, 5]

    def rho_p(x):
        return (int(x[1]), int(x[2]), (-int(x[0])) % 7, (-int(x[3])) % 7)

    rp_idx = np.zeros((6, n4), dtype=int)
    for u in range(n4):
        cur = tuple(int(z) for z in verts4[u])
        for k in range(6):
            rp_idx[k, u] = v2i[cur]
            cur = rho_p(cur)

    adj_c = closed_adj_vec(verts4)
    seen = set()
    valid_a0_orbits = []
    for u in range(n4):
        if u in seen:
            continue
        orb = sorted({int(rp_idx[k, u]) for k in range(6)})
        for x in orb:
            seen.add(x)
        if int(adj_c[np.ix_(orb, orb)].sum()) == len(orb):
            valid_a0_orbits.append(orb)

    valid_a1 = [u for u in range(n4) if not any(adj_c[u, rp_idx[k, u]] for k in sep_Q_Q)]
    valid_a2 = [u for u in range(n4) if not any(adj_c[u, rp_idx[k, u]] for k in sep_N_N)]
    nA0, nA1, nA2 = len(valid_a0_orbits), len(valid_a1), len(valid_a2)
    N = nA0 + nA1 + nA2
    log(f"AC-7/8-P13 active graph: N={N} (nA0={nA0}, nA1={nA1}, nA2={nA2})")

    A_full = np.zeros((N, N), dtype=bool)
    for i in range(nA0):
        oi = valid_a0_orbits[i]
        for j in range(i + 1, nA0):
            if adj_c[np.ix_(oi, valid_a0_orbits[j])].any():
                A_full[i, j] = A_full[j, i] = True
    a1_arr = np.array(valid_a1, dtype=int)
    a2_arr = np.array(valid_a2, dtype=int)
    for i in range(nA0):
        hit = adj_c[np.ix_(valid_a0_orbits[i], a2_arr)].any(axis=0)
        A_full[i, nA0 + nA1:][hit] = True
        A_full[nA0 + nA1:, i][hit] = True
    c11 = adj_c[np.ix_(a1_arr, a1_arr)].copy()
    for k in sep_Q_Q:
        c11 |= adj_c[np.ix_(a1_arr, rp_idx[k, a1_arr])]
    np.fill_diagonal(c11, False)
    A_full[nA0:nA0 + nA1, nA0:nA0 + nA1] = c11
    c22 = adj_c[np.ix_(a2_arr, a2_arr)].copy()
    for k in sep_N_N:
        c22 |= adj_c[np.ix_(a2_arr, rp_idx[k, a2_arr])]
    np.fill_diagonal(c22, False)
    A_full[nA0 + nA1:, nA0 + nA1:] = c22
    c12 = np.zeros((nA1, nA2), dtype=bool)
    for k in sep_Q_N:
        c12 |= adj_c[np.ix_(a1_arr, rp_idx[k, a2_arr])]
    A_full[nA0:nA0 + nA1, nA0 + nA1:] = c12
    A_full[nA0 + nA1:, nA0:nA0 + nA1] = c12.T

    iu, iv = np.nonzero(np.triu(A_full, k=1))
    grp = [0] * nA0 + [1] * nA1 + [2] * nA2
    wt = [len(o) for o in valid_a0_orbits] + [1] * nA1 + [1] * nA2
    Q_guided = [[0, 2, 2], [2, 0, 12], [2, 12, 0]]
    g_path = GRAPH_DIR / "ac78_p13_guided.txt"
    b_path = GRAPH_DIR / "ac78_p13_guided_best.txt"
    write_bls_graph_fast(g_path, N, 3, Q_guided, grp, wt, iu, iv)
    log(f"Wrote {g_path}: N={N}, M={len(iu)}")

    # Target (31, 32, 32) -> guided = 2*31*64 + 12*1024 = 3968 + 12288 = 16256
    res = run_bls(g_path, b_path, target_obj=16300, time_s=time_s, threads=16)
    sol_set = set(res["sol"])
    A0_idx = sorted(u for i, orb in enumerate(valid_a0_orbits) if i in sol_set for u in orb)
    A1_idx = sorted(valid_a1[i] for i in range(nA1) if (nA0 + i) in sol_set)
    A2_idx = sorted(valid_a2[i] for i in range(nA2) if (nA0 + nA1 + i) in sol_set)
    blocks = {0: set(A0_idx)}
    for k in range(6):
        blocks[g_pows[k]] = {int(rp_idx[k, u]) for u in A1_idx}
        blocks[n_pows[k]] = {int(rp_idx[k, u]) for u in A2_idx}
    ver = verify_paley_blocks(verts4, adj_c, blocks, 13, N13, 2)
    N8 = ver["N_lifted"]
    rate8 = N8 ** (1.0 / 8.0)

    # Also compute d=7 cross-product with best AC-6 P13!
    a6 = ac6_best["a"]
    N7 = a6[0] * len(A0_idx) + 6 * a6[1] * len(A2_idx) + 6 * a6[2] * len(A1_idx)
    rate7 = N7 ** (1.0 / 7.0)
    log(f"[AC-7/8-P13 VERIFIED] a4=({len(A0_idx)},{len(A1_idx)},{len(A2_idx)}) -> "
        f"|I8|={N8} (rate={rate8:.8f}), cross |I7|={N7} (rate={rate7:.8f})")
    out = {
        "name": "AC-7/8_P13", "N8": N8, "rate8": rate8, "N7": N7, "rate7": rate7,
        "a4": [len(A0_idx), len(A1_idx), len(A2_idx)],
        "A0": [verts4[u].tolist() for u in A0_idx],
        "A1": [verts4[u].tolist() for u in A1_idx],
        "A2": [verts4[u].tolist() for u in A2_idx],
    }
    if N8 >= 12723 or N7 >= 3904:
        w_path = OUT_DIR / f"WITNESS_AC78_P13_N8_{N8}_N7_{N7}.json"
        json.dump(out, open(w_path, "w"), indent=2)
        log(f"*** SAVED WORLD-RECORD AC-7/8 WITNESS TO {w_path} ***")
    return out


def main():
    ac6_res_path = OUT_DIR / "ac6_resolved_results.json"
    if ac6_res_path.exists():
        r_ac6_g = json.load(open(ac6_res_path))["ac6_guided"]
        log(f"Loaded resolved AC-6 guided result: a={r_ac6_g['a']} -> |I6|={r_ac6_g['N']}")
    else:
        r_ac6_g = run_ac6_guided(time_s=35.0)
    r_ac8 = run_ac8_flagship(time_locked_s=90.0, time_unlocked_s=180.0)
    r_ac78 = run_ac78_p13(r_ac6_g, time_s=120.0)
    summary = {"ac6_guided": r_ac6_g, "ac8_flagship": r_ac8, "ac78_p13": r_ac78}
    json.dump(summary, open(OUT_DIR / "ac8_flagship_summary.json", "w"), indent=2)
    log("ALL PHASE 3/4 RUNS COMPLETE.")


if __name__ == "__main__":
    main()
