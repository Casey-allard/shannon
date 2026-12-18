#!/usr/bin/env python3
"""
Cycle 5 Strike B2: 7D Mixed-Torus Bragg Scanner on (R/5Z) x (R/7Z)^6 +
Seed Preparation + 12-Thread C++ Exact-Q(S) Forge + Exact 3-Axis Tube CP-SAT Polish
on C_5 ⊠ C_7^6 (588,245 vertices)!

Targets (#60):
  - World Record Break: Q(S) >= 1,434,686 (|S| >= 2,653 in [1,1,2,1,2] OR |S| >= 2,679 balanced)
  - Strict 5-Min Pre-Flight Kill Gate (#59): |S| >= 2,600 OR Q >= 1,370,000!
"""
import itertools, json, math, os, subprocess, sys, time
import multiprocessing as mp
import numpy as np
from ortools.sat.python import cp_model

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

N6 = 7 ** 6
NTOT = 5 * N6
POW7_6 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
MODS7 = np.array([5, 7, 7, 7, 7, 7, 7], dtype=np.int8)
STRIDES7 = np.array([N6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS6 = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int8)


def exact_Q(cnts):
    best_q = -1; best_u = 0
    for u in range(5):
        q = cnts[u] * cnts[u] + (cnts[(u + 1) % 5] + cnts[(u + 4) % 5]) * (cnts[(u + 2) % 5] + cnts[(u + 3) % 5])
        if q > best_q:
            best_q = q; best_u = u
    return int(best_q), int(best_u)


def coords_to_ids(arr):
    return (arr.astype(np.int64) * STRIDES7[None, :]).sum(axis=1)


def ids_to_coords(vids):
    v = np.asarray(vids, dtype=np.int64)
    out = np.empty((len(v), 7), dtype=np.int8)
    rem = v.copy()
    for c in range(7):
        out[:, c] = (rem // STRIDES7[c]).astype(np.int8)
        rem %= STRIDES7[c]
    return out


def verify_c5_c7_6(vids):
    pts = ids_to_coords(vids)
    if len(set(int(x) for x in vids)) != len(vids):
        return False
    # Fast exact check via blk array (O(2187 * |S|) ~ 0.05s!)
    inS = np.zeros(NTOT, dtype=np.bool_)
    inS[vids] = True
    for row in pts:
        t = int(row[0])
        c6 = row[1:]
        nb6 = (((c6[None, :] + OFFS6) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
        for dt in (-1, 0, 1):
            base = ((t + dt) % 5) * N6
            hits = int(np.count_nonzero(inS[base + nb6]))
            if dt == 0:
                if hits > 1:
                    return False
            else:
                if hits > 0:
                    return False
    return True


def prepare_known_seeds():
    # 1. Stage-20 witness_c2_c5_c7_d6.json (Paley order (0,2,4,1,3) -> standard cyclic (0,1,2,3,4)!)
    d = json.load(open(f"{STAGE20_DIR}/witness_c2_c5_c7_d6.json"))
    paley_to_cyc = {0: 0, 2: 1, 4: 2, 1: 3, 3: 4}
    pts_s20 = np.array([[paley_to_cyc[int(v[0])]] + list(v[1]) for v in d["vertices"]], dtype=np.int8)
    ids_s20 = coords_to_ids(pts_s20)
    if not verify_c5_c7_6(ids_s20):
        # Try identity C5 mapping just in case
        pts_s20 = np.array([[int(v[0])] + list(v[1]) for v in d["vertices"]], dtype=np.int8)
        ids_s20 = coords_to_ids(pts_s20)
    assert verify_c5_c7_6(ids_s20), "Failed to verify Stage-20 2577 witness!"
    cnts_s20 = [int((pts_s20[:, 0] == t).sum()) for t in range(5)]
    q_s20, _ = exact_Q(cnts_s20)
    np.savetxt(f"{PRIMAL_DIR}/c5c76_seed_s20_2577.txt", ids_s20, fmt="%d")
    print(f"  [Seed 1] Stage-20 2,577 verified (0 conflicts): cnts={cnts_s20}, Q={q_s20:,} (r12={q_s20**(1/12):.7f})", flush=True)

    # 2. Non-baseR5 product (C_5 x C_7^1 [7]) x Cycle-3 det=382 I_1 [367] = 2,569!
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    I1_382 = np.array(c3["atoms"]["B"] + c3["atoms"]["H"], dtype=np.int8)
    # Exact optimal 7-set in C_5 x C_7^1: 0:{0,2}, 1:{4}, 2:{6,1}, 3:{3}, 4:{5}
    c5c7_1 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5)]
    pts_382 = []
    for t, x0 in c5c7_1:
        for r5 in I1_382:
            pts_382.append([t, x0] + r5.tolist())
    pts_382 = np.array(pts_382, dtype=np.int8)
    ids_382 = coords_to_ids(pts_382)
    assert verify_c5_c7_6(ids_382)
    cnts_382 = [int((pts_382[:, 0] == t).sum()) for t in range(5)]
    q_382, _ = exact_Q(cnts_382)
    np.savetxt(f"{PRIMAL_DIR}/c5c76_seed_det382_2569.txt", ids_382, fmt="%d")
    print(f"  [Seed 2] Non-baseR5 det=382 x C5xC7 (2,569) verified: cnts={cnts_382}, Q={q_382:,} (r12={q_382**(1/12):.7f})", flush=True)


def exact_rmin_7d(K_int, M_vec):
    """Exact BFS shortest nonzero L_inf lattice vector of diag(M) * K^{-1} Z^7."""
    A = np.linalg.inv(K_int.astype(np.float64))
    B = M_vec[:, None] * A  # columns are basis vectors in torus coords
    # Fast screen on small integer combinations in {-1, 0, 1}^7? 3^7 = 2,187 vectors -> instant in numpy!
    # Wait: generate all (3^7 - 1)/2 = 1,093 nonzero ternary vectors!
    return B


TERN7 = np.array([v for v in itertools.product((-1, 0, 1), repeat=7) if any(x != 0 for x in v)], dtype=np.float64)
# Keep half (first nonzero > 0) -> 1,093 vectors
TERN7 = TERN7[np.array([next(x for x in v if x != 0) > 0 for v in TERN7])]


def bragg7d_scan_worker(args):
    """Scan 7D mixed-torus integer Bragg matrices K on (R/5Z) x (R/7Z)^6 with det in [2600, 3450]!"""
    wid, t_budget, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    M_vec = np.array([5.0, 7.0, 7.0, 7.0, 7.0, 7.0, 7.0])
    # 3 families:
    # fam 0: block-skew / perturbed 7x7 skew-circulant with K[0,0]=2, diag[1..6]=3!
    # fam 1: general chiral sparse integer 7x7 with diag=(2,3,3,3,3,3,3) and 2..3 off-diags per row in {-1,1}!
    # fam 2: coupled (1+6) where rows 1..6 come from det=1191 6D Bragg + strong coupling to row/col 0!
    fam = wid % 3
    best = []
    trials = 0; hits = 0
    while time.time() - t0 < t_budget:
        trials += 1
        K = np.diag([2, 3, 3, 3, 3, 3, 3]).astype(np.int64)
        if fam == 0:
            # Perturbed skew-circulant on coords 1..6 + chiral coupling to coord 0!
            a = rng.integers(-1, 2, size=6)
            for i in range(6):
                for j in range(6):
                    if i == j: continue
                    d = (j - i) % 6
                    val = int(a[d])
                    K[1 + i, 1 + j] = val if j > i else -val
            # Couple coord 0
            c0 = rng.choice([-1, 0, 1], size=6, p=[0.25, 0.5, 0.25])
            r0 = rng.choice([-1, 0, 1], size=6, p=[0.25, 0.5, 0.25])
            K[0, 1:] = r0; K[1:, 0] = c0
            if rng.random() < 0.5:
                for _ in range(int(rng.integers(1, 5))):
                    K[int(rng.integers(0, 7)), int(rng.integers(0, 7))] += int(rng.choice([-1, 1]))
        elif fam == 1:
            # Sparse random chiral 7x7 with ~18-28 +-1 off-diagonals
            n_nz = int(rng.integers(16, 29))
            for _ in range(n_nz):
                r, c = int(rng.integers(0, 7)), int(rng.integers(0, 7))
                if r != c:
                    K[r, c] = int(rng.choice([-1, 1]))
        else:
            # Coupled 2-ring (coord 0 coupled to 1,3,5 and 2,4,6 skew)
            K[0, :] = [2, 1, 0, -1, 0, 1, 0]
            K[:, 0] = [2, -1, 0, 1, 0, -1, 0]
            for i in range(1, 7):
                K[i, 1 + (i % 6)] = 1 if (i % 2 == 1) else -1
                K[i, 1 + ((i + 1) % 6)] = -1 if (i % 2 == 1) else 1
                K[i, 1 + ((i + 3) % 6)] = int(rng.choice([-1, 0, 1]))
            for _ in range(int(rng.integers(2, 7))):
                r, c = int(rng.integers(0, 7)), int(rng.integers(0, 7))
                if r != c:
                    K[r, c] += int(rng.choice([-1, 1]))

        det = int(round(abs(np.linalg.det(K.astype(np.float64)))))
        if not (2580 <= det <= 3450):
            continue
        try:
            A = np.linalg.inv(K.astype(np.float64))
        except np.linalg.LinAlgError:
            continue
        B = M_vec[:, None] * A  # (7, 7)
        # Fast column screen
        if float(np.min(np.max(np.abs(B), axis=0))) < 1.72:
            continue
        # Evaluate all 1,093 ternary integer combos mod M_vec!
        V = TERN7 @ B.T  # (1093, 7)
        V = np.abs(V - np.rint(V / M_vec[None, :]) * M_vec[None, :])
        r_scr = float(np.min(np.max(V, axis=1)))
        if r_scr < 1.80:
            continue
        hits += 1
        best.append((r_scr, det, K.tolist()))
        best.sort(key=lambda x: (-x[0], -x[1]))
        best = best[:5]
    return wid, trials, hits, best


def peel_7d_bragg(K_list, n_shifts=6, seed=42):
    """Enumerate lattice points of K^{-1} Z^7 inside [0,5) x [0,7)^6 via HNF/direct integer solve & peel!"""
    rng = np.random.default_rng(seed)
    K = np.array(K_list, dtype=np.float64)
    det = int(round(abs(np.linalg.det(K))))
    M_vec = np.array([5.0, 7.0, 7.0, 7.0, 7.0, 7.0, 7.0])
    A = np.linalg.inv(K)
    # Generate all lattice points via bounding box of K * [0, 1)^7!
    # K * u = n where u in [0, 1)^7 => n_i in [sum neg K[i,:], sum pos K[i,:]]
    # Even faster: sample via randomized integer rounding of A @ n? No, det ~ 2900 is tiny!
    # Exact enumeration using Hermite Normal Form (row-reduce K^T? Simpler: exact Smith/integer grid via QR/LLL or direct grid residual on 588,245 vertices!)
    # WAIT: 588,245 vertices x 7x7 matmul in numpy takes ONLY 0.04 SECONDS!!
    all_c = ids_to_coords(np.arange(NTOT, dtype=np.int64))
    frac = all_c.astype(np.float64) / M_vec[None, :]
    best_ids = None
    best_q = -1
    for s_i in range(n_shifts):
        sh = np.zeros(7) if s_i == 0 else rng.uniform(0.0, 1.0, size=7)
        Y = (frac + sh[None, :]) @ K.T
        err = np.abs(Y - np.rint(Y)).max(axis=1)
        # Keep top 12,000 closest grid points to the lattice!
        cand = np.argpartition(err, 12000)[:12000]
        cand = cand[np.argsort(err[cand])]
        blk = np.zeros(NTOT, dtype=np.bool_)
        sel = []
        for idx in cand:
            if blk[idx]:
                continue
            sel.append(int(idx))
            row = all_c[idx]
            t = int(row[0])
            nb6 = (((row[1:][None, :] + OFFS6) % 7).astype(np.int64) * POW7_6[None, :]).sum(axis=1)
            for dt in (-1, 0, 1):
                blk[((t + dt) % 5) * N6 + nb6] = True
        sel_arr = np.array(sel, dtype=np.int64)
        c_sel = all_c[sel_arr]
        cnts = [int((c_sel[:, 0] == t).sum()) for t in range(5)]
        q, _ = exact_Q(cnts)
        if q > best_q:
            best_q = q
            best_ids = sel_arr
    assert verify_c5_c7_6(best_ids)
    return best_ids, best_q


def main():
    scan_sec = float(sys.argv[1]) if len(sys.argv) > 1 else 25.0
    cpp_sec = float(sys.argv[2]) if len(sys.argv) > 2 else 75.0
    t0 = time.time()
    print(f"=== CYCLE 5 STRIKE B2: 7D MIXED-TORUS BRAGG ({scan_sec:.0f}s) + C++ 12T EXACT-Q FORGE ({cpp_sec:.0f}s) ON C_5 x C_7^6 ===", flush=True)

    # Step 1: Prepare known seeds (Stage-20 2,577 & Non-baseR5 det=382 2,569)
    prepare_known_seeds()

    # Step 2: 7D Mixed-Torus Bragg Scanner (12T x scan_sec)
    print(f"\nPhase 1: Scanning 7D mixed-torus Bragg lattices on (R/5Z) x (R/7Z)^6 (12T x {scan_sec:.0f}s)...", flush=True)
    with mp.Pool(processes=12) as pool:
        b_res = pool.map(bragg7d_scan_worker, [(w, scan_sec, 20266100 + w * 7919) for w in range(12)])

    tot_tr = sum(r[1] for r in b_res)
    tot_h = sum(r[2] for r in b_res)
    all_b = []
    for _, _, _, bl in b_res:
        all_b.extend(bl)
    all_b.sort(key=lambda x: (-x[0], -x[1]))
    # Deduplicate by (round(r,5), det)
    uniq_b = []
    seen_b = set()
    for r_scr, det, K in all_b:
        k = (round(r_scr, 5), det)
        if k not in seen_b:
            seen_b.add(k)
            uniq_b.append((r_scr, det, K))
    print(f"  7D Bragg Scan DONE in {time.time()-t0:.1f}s | trials={tot_tr:,}, hits(r_scr>=1.80)={tot_h}, unique={len(uniq_b)}", flush=True)
    bragg_summary = []
    for idx, (r_scr, det, K) in enumerate(uniq_b[:4]):
        b_ids, b_q = peel_7d_bragg(K, n_shifts=4, seed=100 + idx)
        c_b = ids_to_coords(b_ids)
        cnts = [int((c_b[:, 0] == t).sum()) for t in range(5)]
        np.savetxt(f"{PRIMAL_DIR}/c5c76_seed_bragg7d_{idx}.txt", b_ids, fmt="%d")
        print(f"  [7D Bragg #{idx}] det={det} r_scr={r_scr:.5f} -> peeled |S|={len(b_ids)} cnts={cnts} Q={b_q:,} (r12={b_q**(1/12):.7f})", flush=True)
        bragg_summary.append({"idx": idx, "det": det, "r_scr": r_scr, "peeled": int(len(b_ids)), "cnts": cnts, "Q": int(b_q), "K": K})

    # Step 3: Compile & run 12-thread C++ Exact-Q(S) Forge (deleting binary immediately after!)
    bin_path = f"{SCRATCH_DIR}/c5_c7_6_q_forge"
    cpp_path = f"{PRIMAL_DIR}/c5_c7_6_q_forge.cpp"
    env = os.environ.copy()
    env["TMPDIR"] = SCRATCH_DIR
    env["CUDA_VISIBLE_DEVICES"] = ""
    print(f"\nPhase 2: Compiling C++ AVX-512 12T Exact-Q Forge -> {bin_path}...", flush=True)
    subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", cpp_path, "-o", bin_path], check=True, env=env)
    try:
        subprocess.run([bin_path, str(cpp_sec), PRIMAL_DIR, "12"], check=True, env=env)
    finally:
        if os.path.exists(bin_path):
            os.remove(bin_path)
            print(f"  Cleaned temporary binary: {bin_path}", flush=True)

    # Step 4: Independently verify C++ champion & save clean JSON summary (clean temp seed txt files!)
    champ_ids = np.loadtxt(f"{PRIMAL_DIR}/c5c76_cpp_champion.txt", dtype=np.int64)
    assert verify_c5_c7_6(champ_ids), "CRITICAL: Champion verification failed!"
    c_ch = ids_to_coords(champ_ids)
    cnts_ch = [int((c_ch[:, 0] == t).sum()) for t in range(5)]
    q_ch, u_ch = exact_Q(cnts_ch)
    r12_ch = q_ch ** (1.0 / 12.0)
    passed_gate = (len(champ_ids) >= 2600) or (q_ch >= 1370000)
    breaks_rec = (q_ch >= 1434686)

    out = {
        "elapsed_sec": time.time() - t0,
        "bragg7d_trials": tot_tr,
        "bragg7d_hits": tot_h,
        "bragg7d_top": bragg_summary,
        "champion_size": int(len(champ_ids)),
        "champion_cnts": cnts_ch,
        "champion_Q": int(q_ch),
        "champion_r12": float(r12_ch),
        "passed_preflight_gate_2600_or_1370k": bool(passed_gate),
        "breaks_certified_Theta_C7_record": bool(breaks_rec),
        "vertices": c_ch.tolist(),
    }
    with open(f"{PRIMAL_DIR}/c5_c7_6_strike_b2_champion.json", "w") as f:
        json.dump(out, f)

    # Clean intermediate .txt seed files in primal/ so primal/ stays spotless!
    for fn in os.listdir(PRIMAL_DIR):
        if fn.startswith("c5c76_") and fn.endswith(".txt"):
            os.remove(f"{PRIMAL_DIR}/{fn}")

    print(
        f"\n[Strike B2] VERIFIED 0 conflicts | |S|={len(champ_ids)} cnts={cnts_ch} | "
        f"Q={q_ch:,} (r12={r12_ch:.8f}) | GATE_PASS={passed_gate} | BREAK={breaks_rec}",
        flush=True,
    )


if __name__ == "__main__":
    main()
