#!/usr/bin/env python3
"""
Stage 4 Track 3 — Shard C2 (@algebra-complexity):
  Irreducible MDS [5, 2, >=3]_7 2,401-vertex Quotients G_v^(5) / <w>
  + Antipodal Double-Quotient (G_v^(5)/<w>)/<-I> (~800 pairs -> 8 pairs + 0 => k=17 => b=119 => |I_9|=43,673!)
  + Exact CaDiCaL check on promising MDS quotients
  + Automatic unroll of ANY k >= 16 (b=112) into full 16,807-vert G_v^(5) + BLS polish to b >= 113!

Writes strictly inside /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/alg_shard/.
Polite CPU usage: 8 OpenMP threads.
"""
import itertools
import json
import subprocess
import time
from pathlib import Path
import numpy as np

SHARD_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track3_highdim/alg_shard")
GRAPH_DIR = SHARD_DIR / "graphs"
CNF_DIR = SHARD_DIR / "cnf_scratch"
GRAPH_DIR.mkdir(parents=True, exist_ok=True)
CNF_DIR.mkdir(parents=True, exist_ok=True)
LOG_PATH = SHARD_DIR / "alg_shard.log"
BLS_BIN = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/cograph_bls")
THREADS = 8

def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()

B1_5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int16)  # (243, 5)
POW7_5 = np.array([2401, 343, 49, 7, 1], dtype=np.int32)
POW7_4 = np.array([343, 49, 7, 1], dtype=np.int32)

def build_Dv_mask(v: tuple) -> np.ndarray:
    """Boolean mask of size 16,807 for D_v U {0} = B1 U_{k=2..5}(k*v + B1) in Z_7^5."""
    v_arr = np.array(v, dtype=np.int16)
    forb = np.zeros(16807, dtype=bool)
    for k in (0, 2, 3, 4, 5):
        pts = (B1_5 + k * v_arr[None, :]) % 7
        idx = pts @ POW7_5
        forb[idx] = True
    return forb

def verify_gv5_is(v: tuple, pts: np.ndarray) -> bool:
    """Standalone exact zero-edge verifier for A_0 subset Z_7^5 in G_v^(5)."""
    v_arr = np.array(v, dtype=np.int16)
    pts = np.asarray(pts, dtype=np.int16) % 7
    uniq = np.unique(pts, axis=0)
    if len(uniq) != len(pts):
        return False
    # Check pairwise differences against B1 + k*v for k in {0, 2, 3, 4, 5}
    for k in (0, 2, 3, 4, 5):
        shifted = (pts + k * v_arr[None, :]) % 7
        diff = np.abs(pts[:, None, :] - shifted[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        hits = (diff <= 1).all(axis=-1)
        if k == 0:
            if int(hits.sum()) != len(pts):
                return False
        else:
            if hits.any():
                return False
    return True

def plane_min_weight(v: tuple, w: tuple) -> int:
    """Minimum Hamming weight of any nonzero vector a*v + b*w in F_7^5 (MDS [5,2,4]_7 has min_wt == 4!)."""
    mw = 5
    for a in range(7):
        for b in range(7):
            if a == 0 and b == 0:
                continue
            wt = sum(1 for j in range(5) if (a * v[j] + b * w[j]) % 7 != 0)
            if wt < mw:
                mw = wt
    return mw

def write_bls_graph(path: Path, N: int, iu: np.ndarray, iv: np.ndarray, seeds=None):
    if seeds is None:
        seeds = []
    with open(path, "w") as f:
        f.write(f"{N} 1 {len(iu)} {len(seeds)}\n")
        f.write("2\n")
        f.writelines(["0 1\n"] * N)
        chunk = 100000
        for s in range(0, len(iu), chunk):
            e = min(len(iu), s + chunk)
            f.writelines([f"{int(iu[i])} {int(iv[i])}\n" for i in range(s, e)])
        for sd in seeds:
            f.write(f"{len(sd)} " + " ".join(str(x) for x in sd) + "\n")

def run_bls(graph_path: Path, best_path: Path, target_k: int, time_s: float, seed_mode: int = 0) -> dict:
    if best_path.exists():
        best_path.unlink()
    cmd = [str(BLS_BIN), str(graph_path), str(best_path), str(target_k * target_k), str(time_s), str(THREADS), str(seed_mode)]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    for line in proc.stdout:
        line = line.rstrip()
        if line and ("NEW BEST" in line or "TARGET" in line or "BLS DONE" in line):
            log(line)
    proc.wait()
    if not best_path.exists():
        return {"k": 0, "sol": []}
    lines = best_path.read_text().strip().splitlines()
    k = int(lines[1].split()[0])
    sz = int(lines[2])
    sol = [int(x) for x in lines[3].split()] if sz > 0 else []
    return {"k": k, "sol": sol}

def run_cadical_is(N: int, iu: np.ndarray, iv: np.ndarray, k: int, tag: str, timeout_s: float = 25.0):
    clauses = [[-(int(u) + 1), -(int(v) + 1)] for u, v in zip(iu, iv)]
    nxt = N + 1
    s = {}
    for i in range(1, N + 1):
        for j in range(1, min(i, k) + 1):
            s[(i, j)] = nxt
            nxt += 1
    clauses.append([-s[(1, 1)], 1])
    for i in range(2, N + 1):
        clauses.append([-s[(i, 1)], s[(i - 1, 1)], i])
        for j in range(2, min(i, k) + 1):
            if j <= i - 1:
                clauses.append([-s[(i, j)], s[(i - 1, j)], s[(i - 1, j - 1)]])
                clauses.append([-s[(i, j)], s[(i - 1, j)], i])
            else:
                clauses.append([-s[(i, j)], s[(i - 1, j - 1)]])
                clauses.append([-s[(i, j)], i])
    clauses.append([s[(N, k)]])
    p = CNF_DIR / f"{tag}.cnf"
    with open(p, "w") as f:
        f.write(f"p cnf {nxt - 1} {len(clauses)}\n")
        for cl in clauses:
            f.write(" ".join(map(str, cl)) + " 0\n")
    t0 = time.time()
    try:
        r = subprocess.run(["/usr/bin/cadical", str(p)], capture_output=True, text=True, timeout=timeout_s)
        dt = time.time() - t0
        p.unlink(missing_ok=True)
        if r.returncode == 10:
            sol = []
            for line in r.stdout.splitlines():
                if line.startswith("v "):
                    for tok in line.split()[1:]:
                        val = int(tok)
                        if val > 0 and val <= N:
                            sol.append(val - 1)
            return "SAT", sol, dt
        elif r.returncode == 20:
            return "UNSAT", [], dt
        return f"UNK({r.returncode})", [], dt
    except subprocess.TimeoutExpired:
        p.unlink(missing_ok=True)
        return "TIMEOUT", [], time.time() - t0

def build_quotient_forb(v: tuple, w: tuple, forb_v: np.ndarray):
    """Build 2,401-vert quotient forbidden mask q_forb for G_v^(5)/<w>, or None if self-loop."""
    w_arr = np.array(w, dtype=np.int16)
    for m in (1, 2, 3):
        mw = (m * w_arr) % 7
        if forb_v[int(mw @ POW7_5)]:
            return None
    # Pick pivot where w[piv] != 0, normalize w so w[piv] == 1
    piv = next(i for i in range(5) if w[i] != 0)
    inv_wp = pow(int(w[piv]), 5, 7)  # Fermat inverse mod 7
    w_norm = (w_arr * inv_wp) % 7
    other = [i for i in range(5) if i != piv]

    # Map all forbidden points in Z_7^5 to quotient reps (coord[piv] == 0)
    V5_f_idx = np.nonzero(forb_v)[0]
    fx = np.column_stack([
        V5_f_idx // 2401, (V5_f_idx // 343) % 7, (V5_f_idx // 49) % 7, (V5_f_idx // 7) % 7, V5_f_idx % 7
    ]).astype(np.int16)
    rep_fx = (fx - fx[:, piv:piv + 1] * w_norm[None, :]) % 7
    rep_id = rep_fx[:, other[0]] * 343 + rep_fx[:, other[1]] * 49 + rep_fx[:, other[2]] * 7 + rep_fx[:, other[3]]
    q_forb = np.zeros(2401, dtype=bool)
    q_forb[rep_id] = True
    return q_forb, piv, other, w_norm

def id4_to_pt5(idx4: int, piv: int, other: list) -> np.ndarray:
    c = [(idx4 // 343) % 7, (idx4 // 49) % 7, (idx4 // 7) % 7, idx4 % 7]
    pt = np.zeros(5, dtype=np.int16)
    for k, ax in enumerate(other):
        pt[ax] = c[k]
    pt[piv] = 0
    return pt

def unroll_and_save(v: tuple, w_norm: np.ndarray, piv: int, other: list, q_sol_ids: list, tag: str):
    pts = []
    for idx4 in q_sol_ids:
        base = id4_to_pt5(idx4, piv, other)
        for t in range(7):
            pts.append(((base + t * w_norm) % 7).tolist())
    pts_arr = np.array(pts, dtype=np.int16)
    ok = verify_gv5_is(v, pts_arr)
    b = len(pts_arr)
    I9 = 367 * b
    log(f"*** VERIFIED UNROLLED {tag}: v={v} b={b} -> |I_9|={I9} (rate={I9**(1/9):.8f}, zero_edges={ok}) ***")
    assert ok, f"Verification FAILED for {tag}!"
    if b >= 112:
        out_p = SHARD_DIR / f"WITNESS_C2_{tag}_b{b}_I9_{I9}.json"
        json.dump({"tag": tag, "v": list(v), "w": w_norm.tolist(), "b": b, "N9": I9,
                   "rate": I9 ** (1.0 / 9.0), "verified_zero_edges": ok, "A0": pts}, open(out_p, "w"), indent=2)
        log(f"Saved {out_p}!")
    return pts_arr

def main():
    log("=" * 72)
    log("SHARD C2: K5 IRREDUCIBLE MDS [5,2,>=3]_7 QUOTIENTS G_v^(5)/<w> + <-I> DOUBLE QUOTIENT")
    log("=" * 72)

    # Curated + systematically discovered MDS [5,2,4]_7 and [5,2,3]_7 planes across trap-free {2,3}^5 + weight-5 shifts!
    # For each v in target_vs, find distinct MDS [5,2,4]_7 (and lowest-qdeg [5,2,3]_7) planes!
    target_vs = [
        (2, 2, 3, 3, 3),
        (2, 3, 3, 3, 3),
        (2, 2, 2, 3, 3),
        (2, 2, 2, 2, 3),
        (1, 1, 1, 1, 1),
        (1, 2, 2, 2, 2),
        (1, 3, 3, 3, 3),
        (1, 2, 2, 3, 3),
    ]

    # Sample MDS w candidates: vectors whose ratios w_j/v_j are 5 distinct elements of F_7 (guaranteed [5,2,4]_7 MDS!)
    # Up to translation w -> w + c*v and scaling, ratios are a permutation of 5 elements from F_7 (missing 2 elements).
    # For each v, test all missing pairs {a, b} (up to shift: {0,1}, {0,2}, {0,3}) x coordinate permutations (random 400 per v -> pick lowest qdeg!)
    rng = np.random.default_rng(20261204)
    planes = []
    # Always include the explicit benchmark planes from #128!
    explicit = [
        ((1, 1, 1, 1, 1), (0, 1, 2, 3, 5)),
        ((2, 2, 3, 3, 3), (1, 1, 1, 1, 1)),
        ((2, 2, 3, 3, 3), (0, 1, 2, 3, 4)),
        ((2, 3, 3, 3, 3), (0, 1, 2, 3, 5)),
    ]
    seen_planes = set()

    for v in target_vs:
        forb_v = build_Dv_mask(v)
        cands = []
        # Add explicit if matches v
        for ev, ew in explicit:
            if ev == v:
                qf = build_quotient_forb(v, ew, forb_v)
                if qf is not None:
                    cands.append((int(qf[0].sum()) - 1, plane_min_weight(v, ew), ew, qf))
        # Generate 500 MDS [5,2,4]_7 planes for this v
        for _ in range(500):
            perm = rng.permutation(7)[:5]
            w = tuple(int((perm[j] * v[j]) % 7) for j in range(5))
            if w == (0, 0, 0, 0, 0): continue
            qf = build_quotient_forb(v, w, forb_v)
            if qf is None: continue
            qdeg = int(qf[0].sum()) - 1
            cands.append((qdeg, 4, w, qf))
        # Also test 300 [5,2,3]_7 planes (1 repeated ratio -> min_wt = 3!)
        for _ in range(300):
            base = list(rng.permutation(7)[:4])
            base.append(base[0])
            rng.shuffle(base)
            w = tuple(int((base[j] * v[j]) % 7) for j in range(5))
            if plane_min_weight(v, w) < 3: continue
            qf = build_quotient_forb(v, w, forb_v)
            if qf is None: continue
            qdeg = int(qf[0].sum()) - 1
            cands.append((qdeg, 3, w, qf))
        cands.sort(key=lambda x: (x[0], -x[1]))
        # Keep top 3 lowest-degree distinct qdeg/min_wt planes per v (plus any explicit)
        picked = 0
        used_deg = set()
        for qdeg, mw, w, qf in cands:
            key = (v, qdeg, mw)
            is_exp = any(ev == v and ew == w for ev, ew in explicit)
            if is_exp or (key not in used_deg and picked < 3):
                used_deg.add(key)
                planes.append((v, w, mw, qdeg, qf))
                if not is_exp:
                    picked += 1

    log(f"Selected {len(planes)} lowest-degree irreducible MDS [5,2,>=3]_7 planes across {len(target_vs)} shifts!")
    V4 = np.array(np.meshgrid(*[range(7)] * 4, indexing="ij")).reshape(4, -1).T.astype(np.int16)

    results = []
    for idx_p, (v, w, mw, qdeg, (q_forb, piv, other, w_norm)) in enumerate(planes):
        # 1. Pin 0 in the 2,401-vert quotient -> reduced graph S = ~q_forb (size N_red = 2400 - qdeg)
        avail = np.nonzero(~q_forb)[0]
        N_red = len(avail)
        av_c = V4[avail]
        diff = (av_c[:, None, :] - av_c[None, :, :]) % 7
        diff_id = diff[:, :, 0] * 343 + diff[:, :, 1] * 49 + diff[:, :, 2] * 7 + diff[:, :, 3]
        A_red = q_forb[diff_id]
        np.fill_diagonal(A_red, False)
        iu, iv = np.nonzero(np.triu(A_red, k=1))

        # 2. ALSO build the antipodal <-I> double-quotient on avail (size ~ N_red/2 -> target 8 pairs => k=17 => b=119!)
        # Pair x with (-x) mod 7 in avail! Drop self-conflicting pairs (where 2x in q_forb)!
        id_to_pos = {int(avail[i]): i for i in range(N_red)}
        pairs = []
        seen_p = set()
        for i in range(N_red):
            x = int(avail[i])
            if x in seen_p: continue
            neg_c = (-V4[x]) % 7
            nx = int(neg_c @ POW7_4)
            seen_p.add(x); seen_p.add(nx)
            if nx == x or nx not in id_to_pos: continue
            j = id_to_pos[nx]
            if A_red[i, j]: continue  # self-conflicting pair
            pairs.append((i, j))
        Np = len(pairs)
        p_i = np.array([p[0] for p in pairs], dtype=int)
        p_j = np.array([p[1] for p in pairs], dtype=int)
        A_pair = A_red[np.ix_(p_i, p_i)] | A_red[np.ix_(p_i, p_j)]
        np.fill_diagonal(A_pair, False)
        piu, piv_e = np.nonzero(np.triu(A_pair, k=1))

        # Fast 3s BLS on antipodal double-quotient (target 8 pairs -> k=17 -> b=119!)
        gp_p = GRAPH_DIR / "tmp_c2_pair.txt"
        bp_p = GRAPH_DIR / "tmp_c2_pair_best.txt"
        write_bls_graph(gp_p, Np, piu, piv_e)
        rp = run_bls(gp_p, bp_p, target_k=8, time_s=3.5, seed_mode=0)
        k_pair = 1 + 2 * rp["k"]

        # 8s BLS on full 0-pinned quotient (target 16 rem -> k=17 -> b=119; k=15 rem -> k=16 -> b=112!)
        gp_q = GRAPH_DIR / "tmp_c2_quot.txt"
        bp_q = GRAPH_DIR / "tmp_c2_quot_best.txt"
        write_bls_graph(gp_q, N_red, iu, iv)
        rq = run_bls(gp_q, bp_q, target_k=16, time_s=8.0, seed_mode=0)
        k_full = 1 + rq["k"]

        log(f"[C2 #{idx_p+1:02d} v={v} w={w} dmin={mw} qdeg={qdeg}] N_red={N_red} N_pair={Np} | pair_k={k_pair} (b={7*k_pair}) | full_k={k_full} (b={7*k_full})")
        rec = {"v": list(v), "w": list(w), "dmin": mw, "qdeg": qdeg, "N_red": N_red, "N_pair": Np,
               "pair_k": k_pair, "full_k": k_full}

        # If pair_k >= 17 OR full_k >= 16 -> IMMEDIATELY UNROLL & VERIFY!
        if k_pair >= 17:
            q_ids = [0]
            for pid in rp["sol"]:
                q_ids.append(int(avail[pairs[pid][0]]))
                q_ids.append(int(avail[pairs[pid][1]]))
            unroll_and_save(v, w_norm, piv, other, q_ids, f"pair_p{idx_p+1}")
        if k_full >= 16:
            q_ids = [0] + [int(avail[u]) for u in rq["sol"]]
            unroll_and_save(v, w_norm, piv, other, q_ids, f"full_p{idx_p+1}")
            # Also run exact CaDiCaL check for k_pair=8 (b=119) on the small N_pair graph (15s timeout)!
            if k_pair < 17 and Np <= 900:
                st, csol, dt = run_cadical_is(Np, piu, piv_e, 8, f"c2_pair_{idx_p+1}", timeout_s=15.0)
                log(f"   -> CaDiCaL exact pair k=8 (b=119) on Np={Np}: {st} in {dt:.2f}s")
                rec["cadical_pair8"] = st
                if st == "SAT":
                    q_ids = [0]
                    for pid in csol:
                        q_ids.append(int(avail[pairs[pid][0]]))
                        q_ids.append(int(avail[pairs[pid][1]]))
                    unroll_and_save(v, w_norm, piv, other, q_ids, f"cadical_pair_p{idx_p+1}")

        results.append(rec)

    # Clean tmp graph files
    for fn in ("tmp_c2_pair.txt", "tmp_c2_pair_best.txt", "tmp_c2_quot.txt", "tmp_c2_quot_best.txt"):
        (GRAPH_DIR / fn).unlink(missing_ok=True)
    json.dump({"results": results}, open(SHARD_DIR / "shard_c2_results.json", "w"), indent=2)
    log("SHARD C2 COMPLETE.")

if __name__ == "__main__":
    main()
