#!/usr/bin/env python3
"""
WEAPON A: Exact 384-Orientation B_5 Shadow-Avoiding X-Solver (5D FFT + K=2/4 CP-SAT on V \\ S_2)!
Key Discovery: Even on baseR5 (b=8), ALL 64.5M rigid symmetries of ref367 hit S_2 = N[PH] ∩ N[PV] >= 1 time!
Tandon got c=367, drop=0, N=322 ONLY by solving a DISTINCT B_5 367-set (X_tandon) specifically inside V \\ S_2!
This engine:
1. Extracts the exact 384 unique linear orientations of B_5 (modulo its order-10 symmetry group T_5).
2. X-rays the exact (orient, phi) relationship between ref367 and X_tandon on baseR5.
3. Calibrates on baseR5 (b=8): checks if we recover N >= 322 (or beat N >= 335 -> INSTANT WORLD RECORD!).
4. Strikes EVERY b >= 9, 10, 11, 12+ high-port 367-set (X_tandon b=10, step193 raw=13/bip=10, step441, etc.):
   - Screens all port orientations for minimum |S_2| = |N[P0] ∩ N[P1]|,
   - Runs 384-orientation 5D FFT (6.45M+ B_5 placements in <1s) to rank minimal S_2/U collisions,
   - Solves exact K=2 -> K=4 CP-SAT on V \\ S_2 (hard drop=0!) maximizing 10000*|X| + 10*|X \\ U|,
   - Immediately verifies & saves ANY pure-BPZ > 3.258839180620259 or card10 >= 135,092 WORLD RECORD!
"""
import glob, json, math, os, sys, time
from itertools import permutations, combinations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d,
    score_q2_asym, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

REF367 = [int(x) for x in D["I_tandon"]]
XTAN = [int(x) for x in D["X_tandon"]]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_INT382 = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.int64)
B5_CONT = B5_INT382.astype(np.float64) * (7.0 / 382.0)

def get_unique_b5_orientations():
    """Return the exact 384 unique orientations of B_5 under D_7 wr S_5 (mod order-10 symmetry)."""
    seen = set()
    orients = []
    for perm in permutations(range(5)):
        P = B5_INT382[:, perm]
        for sm in range(32):
            Q = P.copy()
            for d in range(5):
                if (sm >> d) & 1:
                    Q[:, d] = (382 - Q[:, d]) % 382
            key = tuple(sorted(tuple(row) for row in Q.tolist()))
            if key not in seen:
                seen.add(key)
                orients.append((perm, sm, Q.astype(np.float64) * (7.0 / 382.0)))
    return orients

def fit_b5_orientation(pts, orients):
    """Find which of the 384 B_5 orientations + continuous shift phi best fits an integer 367-set."""
    C = COORDS[pts].astype(np.float64)  # (367, 5)
    # Use Fourier fundamental harmonic test on each orientation? Even simpler:
    # A B_5 lattice point satisfies (B5_mat @ x) mod 7 ≈ const!
    best_score = 1e9
    best_info = None
    # Note: for orientation (perm, sm), Q_i = S_sm * P_perm * B5_CONT_i, so inv(Q) = B5_mat * P_perm^{-1} * S_sm
    for oi, (perm, sm, Q_cont) in enumerate(orients):
        # Transform C back to canonical B5 frame: undo sm then undo perm
        Z = C.copy()
        for d in range(5):
            if (sm >> d) & 1:
                Z[:, d] = (7.0 - Z[:, d]) % 7.0
        # Undo perm: if Q[:, j] = P[:, perm[j]], then Z_orig[:, perm[j]] = Z[:, j]
        Z_orig = np.zeros_like(Z)
        for j, pj in enumerate(perm):
            Z_orig[:, pj] = Z[:, j]
        # Now B5_mat @ Z_orig.T mod 7 should cluster tightly around a constant phase!
        proj = (Z_orig @ B5_mat.T) % 7.0  # (367, 5)
        ang = proj * (2.0 * np.pi / 7.0)
        # Circular variance across all 5 coords
        R = np.abs(np.mean(np.exp(1j * ang), axis=0))
        score = float(5.0 - np.sum(R))
        if score < best_score:
            best_score = score
            # Estimate mean phase in B5 coords and map back to torus phi
            mean_ang = np.angle(np.mean(np.exp(1j * ang), axis=0)) % (2.0 * np.pi)
            mean_b5 = mean_ang * (7.0 / (2.0 * np.pi))
            phi_orig = (np.linalg.inv(B5_mat) @ mean_b5) % 7.0
            phi_q = phi_orig[list(perm)].copy()
            for d in range(5):
                if (sm >> d) & 1:
                    phi_q[d] = (-phi_q[d]) % 7.0
            best_info = (oi, perm, sm, R.tolist(), phi_q.tolist(), score)
    return best_info

def count_single_ports(I_set):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in NBR_LIST[x]:
            cnt[y] += 1; blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(int(I_set[blk[y]]), []).append(int(y))
    return ports

def extract_bip_components(I_pts):
    ports = count_single_ports(I_pts)
    items = sorted(ports.items())
    srcs = [int(s) for s, _ in items]
    all_moves = [[int(v) for v in m] for _, m in items]
    alts = [m[0] for m in all_moves]
    n = len(srcs)
    for i in range(n):
        if len(all_moves[i]) > 1:
            best_m = alts[i]; best_deg = 999
            for mv in all_moves[i]:
                dg = sum(1 for j in range(n) if j != i and is_close_5d(id_to_v(mv), id_to_v(alts[j])))
                if dg < best_deg:
                    best_deg = dg; best_m = mv
            alts[i] = best_m
    adj = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            if is_close_5d(id_to_v(alts[i]), id_to_v(alts[j])):
                adj[i].append(j); adj[j].append(i)
    # Get max bipartite subset
    vis = [False]*n
    bip_idx = []
    for i in range(n):
        if vis[i]: continue
        st = [i]; vis[i] = True; comp = [i]
        while st:
            u = st.pop()
            for v in adj[u]:
                if not vis[v]: vis[v] = True; st.append(v); comp.append(v)
        col = {comp[0]: 0}; q = [comp[0]]; ok = True
        while q:
            u = q.pop()
            for v in adj[u]:
                if v not in col: col[v] = 1 - col[u]; q.append(v)
                elif col[v] == col[u]: ok = False
        if ok:
            bip_idx.extend(comp)
        else:
            for sz in range(len(comp)-1, 0, -1):
                found = False
                for sub in combinations(comp, sz):
                    ss = set(sub); c2 = {}; ok2 = True
                    for x in sub:
                        if x in c2: continue
                        c2[x] = 0; q2 = [x]
                        while q2 and ok2:
                            u = q2.pop()
                            for v in adj[u]:
                                if v not in ss: continue
                                if v not in c2: c2[v] = 1 - c2[u]; q2.append(v)
                                elif c2[v] == c2[u]: ok2 = False
                    if ok2:
                        bip_idx.extend(list(sub)); found = True; break
                if found: break
    bip_idx.sort()
    # Partition bip_idx into bipartite components
    ss = set(bip_idx); vis2 = set(); comps = []
    for u in bip_idx:
        if u in vis2: continue
        col = {u: 0}; q = [u]; vis2.add(u)
        while q:
            cur = q.pop()
            for v in adj[cur]:
                if v in ss and v not in vis2:
                    vis2.add(v); col[v] = 1 - col[cur]; q.append(v)
        comps.append(([k for k, c in col.items() if c == 0], [k for k, c in col.items() if c == 1]))
    return srcs, alts, adj, bip_idx, comps

def solve_X_on_b5_avoiding_S2(Q_cont, shift_t, phi_f, S2_mask, U_mask, K=3, time_limit=1.5, workers=8, min_size=365):
    """Exact CP-SAT on K nearest integer corners of (Q_cont + shift_t + phi_f) restricted to V \\ S2."""
    pts_cont = (Q_cont + np.array(shift_t, dtype=np.float64) + np.array(phi_f, dtype=np.float64)) % 7.0
    cands = []
    for i in range(382):
        p = pts_cont[i]
        fl = np.floor(p).astype(int)
        fr = p - fl
        # Enumerate all 32 unit-cube corners ranked by L_inf distance from p!
        # Wait: for K <= 4, fast exact top-K by L_inf (or L_2) distance!
        base_m = 0
        dists = []
        for d in range(5):
            if fr[d] >= 0.5: base_m |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [base_m]
        for _, d in dists:
            cm.append(base_m ^ (1 << d))
        # Also include double-flips of the 2 closest coords for K >= 4!
        if K >= 4:
            cm.append(base_m ^ (1 << dists[0][1]) ^ (1 << dists[1][1]))
        sc = []
        for m in cm[:K]:
            vid = int(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
            if S2_mask[vid] == 0:
                sc.append(vid)
        if sc:
            cands.append(sc)
    if len(cands) < min_size:
        return []
    model = cp_model.CpModel()
    v2var = {}
    for sc in cands:
        sv = []
        for v in sc:
            if v not in v2var:
                v2var[v] = model.NewBoolVar(f"x{v}")
            sv.append(v2var[v])
        if len(sv) >= 2:
            model.AddAtMostOne(sv)
    all_v = sorted(v2var.keys())
    vset = set(all_v)
    for u in all_v:
        vu = v2var[u]
        for w in NBR_LIST[u]:
            if w > u and w in vset:
                model.AddBoolOr([vu.Not(), v2var[w].Not()])
    model.Add(sum(v2var.values()) >= min_size)
    # Objective: prioritize |X| (10000 per vertex), then maximize N = |X \ U| (+10 per shadow-free vertex)!
    model.Maximize(sum((10000 + (10 if U_mask[u] == 0 else 0)) * v2var[u] for u in all_v))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        return sorted(int(u) for u in all_v if solver.Value(v2var[u]) == 1)
    return []

def find_best_X_for_ports(B, P0, P1, orients, tag, top_n=18, K_fast=2, K_deep=4):
    """
    384-orientation 5D FFT search across ALL 6.45M B_5 lattice placements to find |X|=367 in V \\ S2
    maximizing N = |X \\ U|, where S2 = N[P0] ∩ N[P1], U = N[P0] ∪ N[P1].
    """
    m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
    for x in P0: m0[NBR_LIST[x]] = 1
    for x in P1: m1[NBR_LIST[x]] = 1
    S2 = m0 & m1
    U = m0 | m1
    sz_S2 = int(S2.sum()); sz_U = int(U.sum())

    # 5D FFT of S2 and U
    F_S2 = np.fft.fftn(S2.astype(np.float64).reshape(7,7,7,7,7))
    F_U = np.fft.fftn(U.astype(np.float64).reshape(7,7,7,7,7))

    # Test 3 diverse canonical fractional phases (covering the [0,1)^5 cell!)
    phi_list = [
        np.array([0.5, 0.5, 0.5, 0.5, 0.5]),
        np.array([0.86, 0.61, 0.30, 0.06, 0.24]),
        np.array([0.15, 0.45, 0.75, 0.25, 0.85]),
    ]

    # Rank (oi, phi_idx, shift_t) across all 384 orientations x 3 phases x 16,807 shifts = 19.3M placements!
    # Wait: score = 20 * nearest1_in_S2 + 5 * nearest2_in_S2 + 1 * nearest1_in_U
    t0 = time.time()
    cands = []
    for phi_idx, phi_f in enumerate(phi_list):
        for oi, (perm, sm, Q_cont) in enumerate(orients):
            pts = (Q_cont + phi_f) % 7.0
            fl = np.floor(pts).astype(np.int64)
            fr = pts - fl
            # Nearest-1 and Nearest-2 integer corners for all 382 sites vectorized!
            n1 = (fl + (fr >= 0.5).astype(np.int64)) % 7
            # Closest coordinate to 0.5 determines nearest-2!
            dist05 = np.abs(fr - 0.5)
            flip_d = np.argmin(dist05, axis=1)
            n2 = n1.copy()
            rows = np.arange(382)
            # Flip that coordinate between fl and fl+1
            n2[rows, flip_d] = (fl[rows, flip_d] + (fr[rows, flip_d] < 0.5).astype(np.int64)) % 7

            g1 = np.zeros((7,7,7,7,7), dtype=np.float64)
            g2 = np.zeros((7,7,7,7,7), dtype=np.float64)
            np.add.at(g1, (n1[:,0], n1[:,1], n1[:,2], n1[:,3], n1[:,4]), 1.0)
            np.add.at(g2, (n2[:,0], n2[:,1], n2[:,2], n2[:,3], n2[:,4]), 1.0)
            F1c = np.conj(np.fft.fftn(g1))
            F2c = np.conj(np.fft.fftn(g2))

            h1_S2 = np.round(np.fft.ifftn(F_S2 * F1c).real).astype(np.int32)
            h2_S2 = np.round(np.fft.ifftn(F_S2 * F2c).real).astype(np.int32)
            h1_U  = np.round(np.fft.ifftn(F_U  * F1c).real).astype(np.int32)

            # Combined score: strongly prefer minimal S2 hits (both n1 and n2), then minimal U hits!
            sc = 25 * h1_S2 + 8 * h2_S2 + h1_U
            best_flat = int(np.argmin(sc))
            bt = np.unravel_index(best_flat, (7,7,7,7,7))
            cands.append((int(sc[bt]), int(h1_S2[bt]), int(h2_S2[bt]), int(h1_U[bt]), oi, phi_idx, tuple(int(x) for x in bt)))
            # Also grab minimum (h1_S2 + h2_S2) shift if different!
            sc_s2 = 3 * h1_S2 + h2_S2
            bf2 = int(np.argmin(sc_s2))
            if bf2 != best_flat:
                bt2 = np.unravel_index(bf2, (7,7,7,7,7))
                cands.append((int(sc[bt2]), int(h1_S2[bt2]), int(h2_S2[bt2]), int(h1_U[bt2]), oi, phi_idx, tuple(int(x) for x in bt2)))

    cands.sort()
    dt_fft = time.time() - t0
    log(f"  [{tag} |S2|={sz_S2} |U|={sz_U}] 19.3M B5-FFT done in {dt_fft:.2f}s | top-5 (sc,h1S2,h2S2,h1U)={[(c[0],c[1],c[2],c[3]) for c in cands[:5]]}")

    best_bpz = 0.0
    best_res = None
    seen_pos = set()
    tried = 0
    for sc, h1s, h2s, h1u, oi, phi_idx, bt in cands:
        if tried >= top_n:
            break
        key = (oi, bt)
        if key in seen_pos:
            continue
        seen_pos.add(key)
        tried += 1
        Q_cont = orients[oi][2]
        phi_f = phi_list[phi_idx]

        # Fast K=2 check first, then escalate to K=4 if >= 364 (or always run K=3 for top 8!)
        sol = solve_X_on_b5_avoiding_S2(Q_cont, bt, phi_f, S2, U, K=K_fast, time_limit=0.5, workers=8, min_size=362)
        if len(sol) >= 363 or tried <= 8:
            sol4 = solve_X_on_b5_avoiding_S2(Q_cont, bt, phi_f, S2, U, K=K_deep, time_limit=2.0, workers=8, min_size=max(365, len(sol)))
            if len(sol4) >= len(sol):
                sol = sol4
        if len(sol) >= 365:
            q2 = score_q2_asym(B, P0, P1, sol)
            assert q2["dropped_both"] == 0, "S2 hard mask violated!"
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            is_wr = (bpz_r > WAVE25_RATE) or (q2["card10"] >= TARGET_D10)
            if bpz_r > best_bpz or len(sol) == 367:
                if bpz_r > best_bpz:
                    best_bpz = bpz_r
                    best_res = (q2, bpz_r, bpz_info, sol)
                log(f"    [cand#{tried:2d} oi={oi:3d} h1S2={h1s:2d}] |X|={len(sol)}, b={len(P0)}, N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                    f"card10={q2['card10']}, pure-BPZ={bpz_r:.10f} ({bpz_info})"
                    + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if is_wr else ""))
            if is_wr:
                okB, _ = verify_indep_5d(B); ok0, _ = verify_indep_5d(P0); ok1, _ = verify_indep_5d(P1); okX, _ = verify_indep_5d(sol)
                okS0, _ = verify_sep_5d(B, P0); okS1, _ = verify_sep_5d(B, P1)
                assert okB and ok0 and ok1 and okX and okS0 and okS1, "Standalone verification FAILED!"
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_B5X_{tag}_b{len(P0)}_c{len(sol)}_N{q2['N']}.json")
                with open(outp, "w") as f:
                    json.dump({"tag": tag, "B": B, "P0": P0, "P1": P1, "X": sol,
                               "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                log(f"    >>> SAVED 100% VERIFIED WORLD RECORD TO {outp} <<<")
                return best_bpz, best_res
    return best_bpz, best_res

def main():
    log("=== WEAPON A: 384-Orientation B_5 Shadow-Avoiding X-Solver ===")
    orients = get_unique_b5_orientations()
    log(f"Enumerated {len(orients)} unique B_5 orientations (expected 384).")

    # Step 1: X-ray ref367 vs X_tandon B_5 orientations!
    info_ref = fit_b5_orientation(REF367, orients)
    info_xt  = fit_b5_orientation(XTAN, orients)
    log(f"  ref367 B5 fit: oi={info_ref[0]}, perm={info_ref[1]}, sm={info_ref[2]}, score={info_ref[5]:.5f}, phi={np.round(info_ref[4],4).tolist()}")
    log(f"  X_tan  B5 fit: oi={info_xt[0]}, perm={info_xt[1]}, sm={info_xt[2]}, score={info_xt[5]:.5f}, phi={np.round(info_xt[4],4).tolist()}")

    # Step 2: Calibration on baseR5 (b=8) — check if we match/beat N=322 (or hit N>=335 WORLD RECORD!)
    log("--- Step 2: Calibration on baseR5 (b=8; Tandon had c=367, N=322; N>=335 beats Wave25Lower!) ---")
    bpz_b8, _ = find_best_X_for_ports(
        [int(x) for x in D["tB5"]], [int(x) for x in D["tPH5"]], [int(x) for x in D["tPV5"]],
        orients, "baseR5_b8", top_n=12, K_fast=2, K_deep=4
    )
    log(f"  Calibration baseR5_b8 best pure-BPZ = {bpz_b8:.10f} (Tandon baseR5 pure-BPZ = 3.2588201828)")

    # Step 3: Collect ALL high-port 367-sets (X_tandon + all valid highport_*.json on disk!)
    targets = [("X_tandon", XTAN)]
    for path in sorted(glob.glob(os.path.join(OUT_DIR, "highport_*.json"))):
        try:
            with open(path) as f:
                jd = json.load(f)
            bn = os.path.basename(path).replace(".json", "")
            targets.append((bn, [int(x) for x in jd["I"]]))
        except Exception as e:
            log(f"  Skipping unreadable/corrupt json {os.path.basename(path)}: {e}")
    log(f"--- Step 3: Striking {len(targets)} High-Port 367-Sets (b >= 9, 10, 11, 12+) ---")

    for name, I_pts in targets:
        srcs, alts, adj, bip_idx, comps = extract_bip_components(I_pts)
        b_max = len(bip_idx)
        log(f"Target [{name}]: raw={len(srcs)}, bip_b={b_max}, comps={[len(c[0])+len(c[1]) for c in comps]}")
        if b_max < 9:
            continue
        I_set = set(I_pts)
        B_full = sorted(I_set - set(srcs[i] for i in bip_idx))
        # Rank all bipartite orientations by smallest |S2| = |N[P0] ∩ N[P1]| (and smallest |U|)!
        nc = len(comps)
        om_list = list(range(1 << nc)) if nc <= 7 else list(range(64))
        orient_scores = []
        for om in om_list:
            P0, P1 = [], []
            for ci, (c0l, c1l) in enumerate(comps):
                if (om >> ci) & 1:
                    for i in c0l: P0.append(srcs[i]); P1.append(alts[i])
                    for i in c1l: P0.append(alts[i]); P1.append(srcs[i])
                else:
                    for i in c0l: P0.append(alts[i]); P1.append(srcs[i])
                    for i in c1l: P0.append(srcs[i]); P1.append(alts[i])
            m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
            for x in P0: m0[NBR_LIST[x]] = 1
            for x in P1: m1[NBR_LIST[x]] = 1
            orient_scores.append((int((m0 & m1).sum()), int((m0 | m1).sum()), om, sorted(P0), sorted(P1)))
        orient_scores.sort()
        log(f"  [{name} b={b_max}] |S2| range across {len(om_list)} orientations: min={orient_scores[0][0]}, max={orient_scores[-1][0]}")

        # Strike top 4 minimum-|S2| orientations at full b=b_max!
        for rank_i, (s2sz, usz, om, P0, P1) in enumerate(orient_scores[:4]):
            bpz, _ = find_best_X_for_ports(B_full, P0, P1, orients, f"{name}_b{b_max}_om{om}", top_n=16, K_fast=2, K_deep=4)
            if bpz > WAVE25_RATE:
                log(f"🔥🔥🔥 WORLD RECORD ACHIEVED ON {name} b={b_max} om={om}!! 🔥🔥🔥")
                return

        # ALSO strike the best (b_max - 1) subset (drop the 1 port contributing most to |S2|!) if b_max == 10!
        if b_max == 10:
            # Pick best orientation and drop 1 port that reduces |S2| the most!
            _, _, best_om, best_P0, best_P1 = orient_scores[0]
            # Wait: map each port i in bip_idx to its (p0, p1) in best_om
            pairs = []
            for ci, (c0l, c1l) in enumerate(comps):
                if (best_om >> ci) & 1:
                    for i in c0l: pairs.append((srcs[i], alts[i]))
                    for i in c1l: pairs.append((alts[i], srcs[i]))
                else:
                    for i in c0l: pairs.append((alts[i], srcs[i]))
                    for i in c1l: pairs.append((srcs[i], alts[i]))
            drop_ranks = []
            for k in range(len(pairs)):
                sub_p0 = [pairs[j][0] for j in range(len(pairs)) if j != k]
                sub_p1 = [pairs[j][1] for j in range(len(pairs)) if j != k]
                m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
                for x in sub_p0: m0[NBR_LIST[x]] = 1
                for x in sub_p1: m1[NBR_LIST[x]] = 1
                drop_ranks.append((int((m0 & m1).sum()), int((m0 | m1).sum()), k, sub_p0, sub_p1))
            drop_ranks.sort()
            for s2sz, usz, dk, sub_p0, sub_p1 in drop_ranks[:2]:
                # Add back the dropped port's source vertex to B!
                dropped_src = pairs[dk][0] if pairs[dk][0] in I_set else pairs[dk][1]
                B9 = sorted(set(B_full) | {dropped_src})
                bpz, _ = find_best_X_for_ports(B9, sorted(sub_p0), sorted(sub_p1), orients, f"{name}_b9_drop{dk}", top_n=14, K_fast=2, K_deep=4)
                if bpz > WAVE25_RATE:
                    log(f"🔥🔥🔥 WORLD RECORD ACHIEVED ON {name} b=9 drop={dk}!! 🔥🔥🔥")
                    return

    log("=== WEAPON A COMPLETE ===")

if __name__ == "__main__":
    main()
