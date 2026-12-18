#!/usr/bin/env python3
"""
FAST WORLD-RECORD STRIKE (0.06s B_5 phi_opt K=2/3/4 Engine!):
1. Extract EXACT continuous phase offset phi_opt of BOTH ref367 and X_tandon on B_5!
2. Calibrate 0.06s K=2 -> 367 recovery!
3. Immediately attack:
   (A) X_tandon b=10 (ALL top orientations, targeting |X|=367, N>=307 -> pure BPZ > 3.2590 > Wave25!)
   (B) baseR5 b=8 (targeting |X|=367, N>=335 -> pure BPZ > 3.2591 > Wave25!)
   (C) Port-Maximizer on B_5 + phi_opt (K=2, K=3): find 367-sets with b_single >= 12 (or collective b >= 15)
       AND immediately pair them with B_5-solved X!
   (D) q=3 LB-AC4 below-jamming 365/366 cavity strike using B_5 K=3/4!
"""
import json, math, os, sys, time
from itertools import permutations
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3")
from calibrate_and_verify import (
    OUT_DIR, v_to_id, id_to_v, is_close_5d, closed_nbrs_5d, hamming_c7,
    score_q2_asym, score_q3_lb_ac4, eval_bpz_tower_rate, verify_indep_5d, verify_sep_5d,
    log, WAVE25_RATE, TARGET_D10, TARGET_D15
)

with open(os.path.join(OUT_DIR, "baseR5_data.json")) as f:
    D = json.load(f)

ref = D["I_tandon"]
X_tan = D["X_tandon"]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

# Build exact B_5 (382 continuous points in [0, 7)^5)
T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_CONT = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.float64) * (7.0 / 382.0)
assert len(B5_CONT) == 382

def fit_b5_phase(I_pts, name):
    """Find exact (perm, sign_mask, continuous phi in [0,7)^5) minimizing max L_inf error of I_pts to B_5!"""
    IC = COORDS[I_pts].astype(np.float64) # (367, 5)
    # Using dominant Bragg peak of I_pts via 5D FFT: B_5's star is [0, 3, 1, -1, -1] (up to perm & sign!)
    grid = np.zeros((7,7,7,7,7), dtype=np.float64)
    for c in COORDS[I_pts]:
        grid[c[0], c[1], c[2], c[3], c[4]] = 1.0
    F = np.fft.fftn(grid)
    # Check all 384 unique orientations of B_5 by evaluating sum_{rows b of B_5} |F(b)|!
    best_amp = -1.0
    best_orient = None
    best_F_phases = None
    seen = set()
    # B_5 rows are the 5 Bragg peaks! For each perm & sign_mask, apply to B5_mat rows!
    for perm in permutations(range(5)):
        for sm in range(32):
            # Transform B5_CONT -> Q_cont; its dual Bragg rows transform identically!
            rows = []
            for r in range(5):
                row = [0]*5
                for d in range(5):
                    v = int(B5_mat[r, perm[d]])
                    if (sm >> d) & 1: v = -v
                    row[d] = v % 7
                rows.append(tuple(row))
            key = frozenset(rows)
            if key in seen: continue
            seen.add(key)
            amp = sum(abs(F[r]) for r in rows)
            if amp > best_amp:
                best_amp = amp
                best_orient = (perm, sm, rows)
    perm, sm, rows = best_orient
    # Recover exact continuous phase phi via the 5 Bragg peak phases:
    # F(k) = sum_x exp(-2pi i k.x / 7) ≈ A * exp(-2pi i k.phi / 7) => k.phi/7 ≈ -arg(F(k))/(2pi) mod 1!
    # Wait: use exact signed rows (not mod 7!) so B5_tr @ phi = -7/(2pi) * arg(F)!
    B5_tr = np.zeros((5, 5), dtype=np.float64)
    angles = np.zeros(5, dtype=np.float64)
    for r in range(5):
        for d in range(5):
            v = int(B5_mat[r, perm[d]])
            if (sm >> d) & 1: v = -v
            B5_tr[r, d] = v
        angles[r] = -np.angle(F[rows[r]]) / (2.0 * np.pi) # in [-0.5, 0.5]
    # Solve B5_tr @ (phi / 7) = angles + int_vec -> phi = 7 * B5_tr^{-1} @ angles mod 7!
    phi_est = (7.0 * np.linalg.solve(B5_tr, angles)) % 7.0
    # Transform B5_CONT with (perm, sm) + phi_est
    Q = B5_CONT[:, perm].copy()
    for d in range(5):
        if (sm >> d) & 1: Q[:, d] = (7.0 - Q[:, d]) % 7.0
    # Wait: if B_5 * x = 0 mod 7, under perm/sign, x_d' = s_d x_{perm[d]} => (B5_tr @ x')_r = sum_d s_d B5[r, perm[d]] * s_d x_{perm[d]} = (B5 @ x)_r!
    # Refine phi iteratively by circular mean residual against IC!
    phi = phi_est.copy()
    for _ in range(10):
        Sh = (Q + phi) % 7.0 # (382, 5)
        # Match each x in IC to nearest point in Sh (L_2 mod 7)
        res = []
        max_linf = 0.0
        matched = set()
        for x in IC:
            diff = (x[None, :] - Sh + 3.5) % 7.0 - 3.5 # in [-3.5, 3.5)
            d2 = (diff**2).sum(axis=1)
            j = int(np.argmin(d2))
            matched.add(j)
            res.append(diff[j])
            max_linf = max(max_linf, float(np.max(np.abs(diff[j]))))
        res = np.array(res)
        phi = (phi + res.mean(axis=0)) % 7.0
    # Final check
    Sh = (Q + phi) % 7.0
    matched = set()
    linfs = []
    for x in IC:
        diff = (x[None, :] - Sh + 3.5) % 7.0 - 3.5
        j = int(np.argmin((diff**2).sum(axis=1)))
        matched.add(j)
        linfs.append(float(np.max(np.abs(diff[j]))))
    log(f"  fit_b5_phase({name}): Bragg amp={best_amp:.1f}, matched={len(matched)}/367, "
        f"max_linf={max(linfs):.4f}, frac<=0.5={sum(v<=0.5 for v in linfs)/367:.3f}, phi={np.round(phi,4).tolist()}")
    return perm, sm, phi, Sh

p_ref, sm_ref, phi_ref, B5_REF_SH = fit_b5_phase(ref, "ref367")
p_xt, sm_xt, phi_xt, B5_XT_SH = fit_b5_phase(X_tan, "X_tandon")

def solve_b5_K(B5_pts, forb_mask, bonus_N_mask, K=2, time_limit=5.0, workers=8, min_size=0):
    """0.06s-class B_5 displacive phason CP-SAT with K closest floor/ceil corners per site!"""
    cands = []
    for i in range(382):
        p = B5_pts[i]
        fl = np.floor(p).astype(int)
        fr = p - fl
        # Rank the 32 corners (actually only need nearest K: sort by L_inf then L_2!)
        # Fast: nearest corner has bit d = (fr[d] >= 0.5); next d corners flip 1 coord with |fr[d]-0.5| smallest!
        base_m = 0
        dists = []
        for d in range(5):
            if fr[d] >= 0.5:
                base_m |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        # Generate top K+4 corners (in case some are in forb_mask!)
        corner_masks = [base_m]
        for _, d in dists:
            corner_masks.append(base_m ^ (1 << d))
        if K > 6:
            for a in range(5):
                for b in range(a + 1, 5):
                    corner_masks.append(base_m ^ (1 << dists[a][1]) ^ (1 << dists[b][1]))
        sc = []
        for m in corner_masks:
            v = v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)])
            if not forb_mask[v]:
                sc.append(v)
                if len(sc) >= K:
                    break
        cands.append(sc)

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
    ne = 0
    for u in all_v:
        vu = v2var[u]
        for w in closed_nbrs_5d(u):
            if w > u and w in vset:
                model.AddBoolOr([vu.Not(), v2var[w].Not()])
                ne += 1
    if min_size > 0:
        model.Add(sum(v2var.values()) >= min_size)
    obj = [((10000 + (1 if bonus_N_mask[u] else 0)) * v2var[u]) for u in all_v]
    model.Maximize(sum(obj))

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = workers
    st = solver.Solve(model)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        X = sorted([u for u in all_v if solver.Value(v2var[u]) == 1])
        return X, solver.StatusName(st), len(all_v), ne
    return [], solver.StatusName(st), len(all_v), ne

# Calibrate K=2 on B5_REF_SH (should hit 367 in <0.2s!)
zero_m = np.zeros(16807, dtype=np.int8)
t0 = time.time()
X_cal, st_cal, nv, ne = solve_b5_K(B5_REF_SH, zero_m, zero_m, K=2, time_limit=5.0, workers=8)
log(f"CALIB B_5(phi_ref) K=2: |X|={len(X_cal)} ({st_cal}, vars={nv}, edges={ne}) in {time.time()-t0:.3f}s")
assert len(X_cal) == 367 and verify_indep_5d(X_cal)[0]

t0 = time.time()
X_cal2, st_cal2, nv2, ne2 = solve_b5_K(B5_XT_SH, zero_m, zero_m, K=2, time_limit=5.0, workers=8)
log(f"CALIB B_5(phi_xt)  K=2: |X|={len(X_cal2)} ({st_cal2}, vars={nv2}, edges={ne2}) in {time.time()-t0:.3f}s")

# =========================================================================
# FAST ALIGNMENT SCANNER USING B5_REF_SH (ALREADY AT EXACT OPTIMAL PHASE phi_ref!)
# =========================================================================
# Notice: shifting B5_REF_SH by ANY integer vector t in Z_7^5 + signed perm (perm, sm)
# AUTOMATICALLY PRESERVES THE EXACT OPTIMAL CONTINUOUS PHASE phi_ref (and its 0.06s 367 solve!)!!
# Let's precompute the 384 unique signed-perm orientations of B5_REF_SH AND B5_XT_SH!
def build_384_b5_templates(B5_sh_base):
    # Rounded nearest-integer sites for fast FFT scoring
    R0 = np.round(B5_sh_base).astype(np.int64) % 7
    seen = set()
    templates = []
    for perm in permutations(range(5)):
        P_c = B5_sh_base[:, perm]
        P_r = R0[:, perm]
        for sm in range(32):
            Qc = P_c.copy()
            Qr = P_r.copy()
            for d in range(5):
                if (sm >> d) & 1:
                    Qc[:, d] = (7.0 - Qc[:, d]) % 7.0
                    Qr[:, d] = (7 - Qr[:, d]) % 7
            # Dedup by sorted integer set of Qr shifted by centroid
            key = tuple(sorted(pack_arr(Qr).tolist()))
            if key in seen: continue
            seen.add(key)
            templates.append((perm, sm, Qc, Qr))
    return templates

TEMPLATES_REF = build_384_b5_templates(B5_REF_SH)
log(f"Built {len(TEMPLATES_REF)} oriented B_5(phi_ref) templates!")

def rank_b5_shifts(templates, forb_mask, any1_mask, top_k=40):
    F_forb = np.fft.fftn(forb_mask.astype(np.float64).reshape(7,7,7,7,7))
    F_any = np.fft.fftn(any1_mask.astype(np.float64).reshape(7,7,7,7,7))
    cands = []
    for idx, (perm, sm, Qc, Qr) in enumerate(templates):
        grid = np.zeros((7,7,7,7,7), dtype=np.float64)
        grid[Qr[:,0], Qr[:,1], Qr[:,2], Qr[:,3], Qr[:,4]] = 1.0
        FQc = np.conj(np.fft.fftn(grid))
        hf = np.round(np.fft.ifftn(F_forb * FQc).real).astype(np.int32)
        ha = np.round(np.fft.ifftn(F_any * FQc).real).astype(np.int32)
        # Prioritize minimum hits in forb_mask (so all 367 can survive!), then minimum hits in any1_mask (MAX N!)
        sc = 100 * hf + ha
        # Also collect lowest ha with hf <= 15!
        flat = np.argpartition(sc.ravel(), 3)[:3]
        for fi in flat:
            t = np.unravel_index(fi, (7,7,7,7,7))
            cands.append((int(sc[t]), int(hf[t]), int(ha[t]), idx, tuple(int(x) for x in t)))
    cands.sort()
    return cands[:top_k]

# Helper to count single ports
def count_single_ports(I_set):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in closed_nbrs_5d(x):
            cnt[y] += 1; blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(I_set[blk[y]], []).append(y)
    return ports

# =========================================================================
# WORLD-RECORD ATTACK A: X_tandon b=10 (ALL top orientations) via 0.06s B_5 K=2,3!
# =========================================================================
ports_X = count_single_ports(X_tan)
port_list = sorted(ports_X.items())
srcs = [s for s, m in port_list]
alts = [m[0] for s, m in port_list]
pairs5 = [(0, 3), (1, 2), (4, 9), (5, 8), (6, 7)]
B_X = sorted(set(X_tan) - set(srcs))

orient_list = []
for omask in range(32):
    P0, P1 = [], []
    for k, (a, b) in enumerate(pairs5):
        if (omask >> k) & 1:
            P0.append(srcs[a]); P1.append(alts[a]); P0.append(alts[b]); P1.append(srcs[b])
        else:
            P0.append(alts[a]); P1.append(srcs[a]); P0.append(srcs[b]); P1.append(alts[b])
    P0.sort(); P1.sort()
    m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
    for v in P0: m0[closed_nbrs_5d(v)] = 1
    for v in P1: m1[closed_nbrs_5d(v)] = 1
    orient_list.append((int((m0 & m1).sum()), int((m0 | m1).sum()), omask, P0, P1, m0, m1))
orient_list.sort(key=lambda x: (x[0], x[1]))

log("=== ATTACK A: 0.06s B_5(phi_ref) K=2/3 CP-SAT on X_tandon b=10 ===")
best_hit_rate = WAVE25_RATE
for rank, (b2, u1, omask, P0, P1, m0, m1) in enumerate(orient_list[:6]):
    forb = (m0 & m1).astype(np.int8)
    any1 = (m0 | m1).astype(np.int8)
    bonusN = (1 - any1).astype(np.int8)
    cands = rank_b5_shifts(TEMPLATES_REF, forb, any1, top_k=25)
    log(f"  b=10 omask={omask} (|F|={b2}): top B_5 aligns hf={[c[1] for c in cands[:8]]}, ha={[c[2] for c in cands[:8]]}")
    for ci, (sc, hf, ha, tidx, t) in enumerate(cands[:20]):
        Qc = (TEMPLATES_REF[tidx][2] + np.array(t, dtype=np.float64)) % 7.0
        for K_try, tl in [(2, 1.5), (3, 4.0)]:
            X_sol, st, nv, ne = solve_b5_K(Qc, forb, bonusN, K=K_try, time_limit=tl, workers=8, min_size=366)
            if len(X_sol) == 367:
                assert verify_indep_5d(X_sol)[0]
                q2 = score_q2_asym(B_X, P0, P1, X_sol)
                bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
                log(f"    [HIT |X|=367! omask={omask} c#{ci} K={K_try}] N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                    f"card10={q2['card10']}, pure-BPZ={bpz_r:.10f} ({bpz_info})")
                if bpz_r > best_hit_rate or q2["card10"] >= TARGET_D10:
                    best_hit_rate = max(best_hit_rate, bpz_r)
                    log(f"    🔥🔥🔥 WORLD RECORD SHATTERED!! b=10, |X|=367, N={q2['N']} => pure-BPZ={bpz_r:.10f} > {WAVE25_RATE:.10f}!! 🔥🔥🔥")
                    outp = os.path.join(OUT_DIR, f"WORLD_RECORD_b10_omask{omask}_c{ci}_K{K_try}.json")
                    with open(outp, "w") as f:
                        json.dump({"B": B_X, "P0": P0, "P1": P1, "X": X_sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
                break # already got 367 on K=2, no need to retry K=3 unless we want higher N!

# =========================================================================
# WORLD-RECORD ATTACK B: baseR5 b=8 (N >= 335 -> pure BPZ > 3.25911!)
# =========================================================================
log("=== ATTACK B: 0.06s B_5(phi_ref) K=2/3 CP-SAT on baseR5 b=8 (targeting N >= 335!) ===")
B8, P0_8, P1_8 = D["tB5"], D["tPH5"], D["tPV5"]
m0_8 = np.zeros(16807, dtype=np.int8); m1_8 = np.zeros(16807, dtype=np.int8)
for v in P0_8: m0_8[closed_nbrs_5d(v)] = 1
for v in P1_8: m1_8[closed_nbrs_5d(v)] = 1
forb8 = (m0_8 & m1_8).astype(np.int8)
any8 = (m0_8 | m1_8).astype(np.int8)
bonus8 = (1 - any8).astype(np.int8)
# Rank purely by LOWEST ha (HIGHEST N!) among shifts with hf <= 20!
F_forb8 = np.fft.fftn(forb8.astype(np.float64).reshape(7,7,7,7,7))
F_any8 = np.fft.fftn(any8.astype(np.float64).reshape(7,7,7,7,7))
cands8 = []
for idx, (perm, sm, Qc, Qr) in enumerate(TEMPLATES_REF):
    grid = np.zeros((7,7,7,7,7), dtype=np.float64)
    grid[Qr[:,0], Qr[:,1], Qr[:,2], Qr[:,3], Qr[:,4]] = 1.0
    FQc = np.conj(np.fft.fftn(grid))
    hf = np.round(np.fft.ifftn(F_forb8 * FQc).real).astype(np.int32)
    ha = np.round(np.fft.ifftn(F_any8 * FQc).real).astype(np.int32)
    # Filter hf <= 16 and rank by ha!
    mask_ok = (hf <= 16)
    if mask_ok.any():
        sc = np.where(mask_ok, ha * 10 + hf, 999999)
        flat = np.argpartition(sc.ravel(), 3)[:3]
        for fi in flat:
            if sc.ravel()[fi] < 999999:
                t = np.unravel_index(fi, (7,7,7,7,7))
                cands8.append((int(ha[t]), int(hf[t]), idx, tuple(int(x) for x in t)))
cands8.sort()
log(f"  baseR5 b=8 best LOW-any1 (MAX N!) aligns: ha={[c[0] for c in cands8[:10]]}, hf={[c[1] for c in cands8[:10]]}")
for ci, (ha, hf, tidx, t) in enumerate(cands8[:25]):
    Qc = (TEMPLATES_REF[tidx][2] + np.array(t, dtype=np.float64)) % 7.0
    for K_try, tl in [(2, 1.5), (3, 4.0)]:
        X_sol, st, nv, ne = solve_b5_K(Qc, forb8, bonus8, K=K_try, time_limit=tl, workers=8, min_size=367)
        if len(X_sol) == 367:
            assert verify_indep_5d(X_sol)[0]
            q2 = score_q2_asym(B8, P0_8, P1_8, X_sol)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            log(f"    [b=8 HIT |X|=367! c#{ci} K={K_try}] N={q2['N']} (baseR5=322!), A={q2['X1']}, D={q2['X0']}, pure-BPZ={bpz_r:.10f} ({bpz_info})")
            if bpz_r > WAVE25_RATE:
                log(f"    🔥🔥🔥 WORLD RECORD SHATTERED ON b=8!! N={q2['N']} => pure-BPZ={bpz_r:.10f} > {WAVE25_RATE:.10f}!! 🔥🔥🔥")
                outp = os.path.join(OUT_DIR, f"WORLD_RECORD_b8_N{q2['N']}_c{ci}_K{K_try}.json")
                with open(outp, "w") as f:
                    json.dump({"B": B8, "P0": P0_8, "P1": P1_8, "X": X_sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info}, f)
            break

log("=== fast_b5_b10_worldrecord.py DONE ===")
