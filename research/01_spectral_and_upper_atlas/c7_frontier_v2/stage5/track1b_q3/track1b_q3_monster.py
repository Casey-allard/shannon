#!/usr/bin/env python3
"""
Stage 5 Track 1B — Flagship q=3 Below-Jamming LB-AC4 & q=2 Asymmetric Sacrificial Engine!
Phase 1:
  (1A) Local-repair CP-SAT for X (|X|=367) on X_tandon's b=10 ports (starting from min_drop=6!)
       and on baseR5 b=8 (targeting N >= 335!).
  (1B) B_5(phi) single-site port maximizer (hunting 367-sets with b_single >= 12!).
Phase 2 (Track 1B Flagship — Uncapped Coupled Co-Evolution):
  (2A) Coupled q=2 Asymmetric (|I1| in {364,365,366,367}) CP-SAT on B_5 K=3 + cnt<=2 + Hamming-4/5 pool
       with fixed X (c=367 locked!) — live callback scoring exact |I_10^asym| AND pure-BPZ S3b/C2!
  (2B) Coupled q=3 Below-Jamming (|I1|,|I2| in {365,366,367}) CP-SAT on B_5 K=3 + cnt<=2 + Hamming-4/5 pool
       with hard zero-triple-shadow on fixed X (c=367 locked!) — live callback scoring exact LB-AC4!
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

REF367 = D["I_tandon"]
XTAN = D["X_tandon"]
COORDS = np.array([id_to_v(i) for i in range(16807)], dtype=np.int16)

# Precompute closed neighborhood list for all 16,807 vertices once (~0.4s)
t_init = time.time()
NBR_LIST = [closed_nbrs_5d(i) for i in range(16807)]

def pack_arr(arr):
    return (((arr[:,0]*7 + arr[:,1])*7 + arr[:,2])*7 + arr[:,3])*7 + arr[:,4]

# Build exact B_5 (382 continuous points in [0, 7)^5)
T5 = np.array([[0,0,0,0,-1],[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,1,0]], dtype=np.int64)
B5_mat = 3*T5 + T5@T5 - T5@T5@T5 - T5@T5@T5@T5
B5_inv_382 = np.round(382.0 * np.linalg.inv(B5_mat)).astype(np.int64)
c0 = B5_inv_382[:, 0]
B5_CONT = np.array(sorted({tuple(((k * c0) % 382).tolist()) for k in range(382)}), dtype=np.float64) * (7.0 / 382.0)

def fit_b5_sites(I_pts):
    """Return exact aligned 382 continuous B_5 points in [0,7)^5 matching I_pts."""
    IC = COORDS[I_pts].astype(np.float64)
    grid = np.zeros((7,7,7,7,7), dtype=np.float64)
    for c in COORDS[I_pts]:
        grid[c[0], c[1], c[2], c[3], c[4]] = 1.0
    F = np.fft.fftn(grid)
    best_amp = -1.0
    best_orient = None
    seen = set()
    for perm in permutations(range(5)):
        for sm in range(32):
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
    B5_tr = np.zeros((5, 5), dtype=np.float64)
    angles = np.zeros(5, dtype=np.float64)
    for r in range(5):
        for d in range(5):
            v = int(B5_mat[r, perm[d]])
            if (sm >> d) & 1: v = -v
            B5_tr[r, d] = v
        angles[r] = -np.angle(F[rows[r]]) / (2.0 * np.pi)
    phi = (7.0 * np.linalg.solve(B5_tr, angles)) % 7.0
    Q = B5_CONT[:, perm].copy()
    for d in range(5):
        if (sm >> d) & 1: Q[:, d] = (7.0 - Q[:, d]) % 7.0
    for _ in range(10):
        Sh = (Q + phi) % 7.0
        res = []
        for x in IC:
            diff = (x[None, :] - Sh + 3.5) % 7.0 - 3.5
            j = int(np.argmin((diff**2).sum(axis=1)))
            res.append(diff[j])
        phi = (phi + np.array(res).mean(axis=0)) % 7.0
    return (Q + phi) % 7.0

B5_REF_SH = fit_b5_sites(REF367)
B5_XT_SH = fit_b5_sites(XTAN)

def get_b5_pool(B5_sh, I0, K=3, add_soft2=True, add_h5=True, h5_max_cov=3):
    """Build compact high-entropy candidate pool around I0: I0 + B_5 K-corners + cnt<=2 + low-cov Hamming-4/5!"""
    pool = set(I0)
    # 1. B_5 K closest corners per site
    for i in range(382):
        p = B5_sh[i]
        fl = np.floor(p).astype(int)
        fr = p - fl
        base_m = 0
        dists = []
        for d in range(5):
            if fr[d] >= 0.5: base_m |= (1 << d)
            dists.append((abs(fr[d] - 0.5), d))
        dists.sort()
        cm = [base_m] + [base_m ^ (1 << d) for _, d in dists]
        if K > 6:
            for a in range(5):
                for b in range(a+1, 5):
                    cm.append(base_m ^ (1 << dists[a][1]) ^ (1 << dists[b][1]))
        for m in cm[:K]:
            pool.add(v_to_id([(fl[d] + ((m >> d) & 1)) % 7 for d in range(5)]))
    # 2. All cnt <= 2 vertices around I0
    cnt = [0]*16807
    for u in I0:
        for w in NBR_LIST[u]:
            cnt[w] += 1
    if add_soft2:
        for w in range(16807):
            if cnt[w] <= 2:
                pool.add(w)
    # 3. Low-covering Hamming-4/5 diagonal neighbors of I0 (huge shadow suppression!)
    if add_h5:
        for u in I0:
            cu = COORDS[u]
            for w in NBR_LIST[u]:
                if cnt[w] <= h5_max_cov and hamming_c7(cu, COORDS[w]) >= 4:
                    pool.add(w)
    return sorted(pool)

def count_single_ports(I_set):
    cnt = [0]*16807; blk = [-1]*16807
    for idx, x in enumerate(I_set):
        for y in NBR_LIST[x]:
            cnt[y] += 1; blk[y] = idx
    I_s = set(I_set)
    ports = {}
    for y in range(16807):
        if cnt[y] == 1 and y not in I_s:
            ports.setdefault(I_set[blk[y]], []).append(y)
    return ports

def save_hit(fname, data):
    path = os.path.join(OUT_DIR, fname)
    with open(path, "w") as f:
        json.dump(data, f)
    log(f"  >>> SAVED WITNESS TO {path}")

# =========================================================================
# PHASE 1A: Direct Local-Repair CP-SAT for X (|X|=367) on X_tandon b=10!
# =========================================================================
def phase1a_repair_X_b10():
    log("=== PHASE 1A: Local-Repair CP-SAT for X on X_tandon b=10 (min_drop=6 -> 0!) ===")
    ports_X = count_single_ports(XTAN)
    port_list = sorted(ports_X.items())
    srcs = [s for s, m in port_list]
    alts = [m[0] for s, m in port_list]
    pairs5 = [(0, 3), (1, 2), (4, 9), (5, 8), (6, 7)]
    B_X = sorted(set(XTAN) - set(srcs))

    # Pick best orientation omask=3 (|F|=1240)
    omask = 3
    P0, P1 = [], []
    for k, (a, b) in enumerate(pairs5):
        if (omask >> k) & 1:
            P0.append(srcs[a]); P1.append(alts[a]); P0.append(alts[b]); P1.append(srcs[b])
        else:
            P0.append(alts[a]); P1.append(srcs[a]); P0.append(srcs[b]); P1.append(alts[b])
    P0.sort(); P1.sort()
    m0 = np.zeros(16807, dtype=np.int8); m1 = np.zeros(16807, dtype=np.int8)
    for v in P0: m0[NBR_LIST[v]] = 1
    for v in P1: m1[NBR_LIST[v]] = 1
    forb = (m0 & m1).astype(np.int8)
    any1 = (m0 | m1).astype(np.int8)

    # Find TOP 6 rotated seeds of XTAN & REF367 with smallest drop in forb!
    F_forb = np.fft.fftn(forb.astype(np.float64).reshape(7,7,7,7,7))
    F_any = np.fft.fftn(any1.astype(np.float64).reshape(7,7,7,7,7))
    seeds = []
    for sname, spts, sb5 in [("XTAN", XTAN, B5_XT_SH), ("REF367", REF367, B5_REF_SH)]:
        SC = COORDS[spts]
        best_local = []
        for perm in permutations(range(5)):
            P = SC[:, perm]
            for sm in range(32):
                Q = P.copy()
                for d in range(5):
                    if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
                grid = np.zeros((7,7,7,7,7), dtype=np.float64)
                grid[Q[:,0], Q[:,1], Q[:,2], Q[:,3], Q[:,4]] = 1.0
                FQc = np.conj(np.fft.fftn(grid))
                dr = np.round(np.fft.ifftn(F_forb * FQc).real).astype(np.int32)
                mn = int(dr.min())
                if mn <= 7:
                    ha = np.round(np.fft.ifftn(F_any * FQc).real).astype(np.int32)
                    for t in np.argwhere(dr == mn)[:2]:
                        tt = tuple(int(x) for x in t)
                        best_local.append((mn, int(ha[tt]), sname, perm, sm, tt, sb5))
        best_local.sort()
        # Dedup by actual clean set
        seen_k = set()
        for item in best_local:
            mn, ha, sname, perm, sm, tt, sb5 = item
            Q = COORDS[spts][:, perm].copy()
            for d in range(5):
                if (sm >> d) & 1: Q[:, d] = (7 - Q[:, d]) % 7
            X_tr = sorted(pack_arr((Q + np.array(tt)) % 7).tolist())
            k = tuple(X_tr)
            if k not in seen_k:
                seen_k.add(k)
                # Transform sb5 identically!
                B5_tr = sb5[:, perm].copy()
                for d in range(5):
                    if (sm >> d) & 1: B5_tr[:, d] = (7.0 - B5_tr[:, d]) % 7.0
                B5_tr = (B5_tr + np.array(tt, dtype=np.float64)) % 7.0
                seeds.append((mn, ha, sname, X_tr, B5_tr))
                if len(seen_k) >= 4:
                    break
    seeds.sort(key=lambda x: (x[0], x[1]))
    log(f"  Found {len(seeds)} distinct low-drop seeds for b=10 (drops={[s[0] for s in seeds]}, ha={[s[1] for s in seeds]})")

    for si, (mn, ha, sname, X_tr, B5_tr) in enumerate(seeds[:6]):
        # Build rich repair pool: B5_tr K=4 + all cnt<=2 around X_tr + all non-forb nbrs of dropped verts!
        pool = set(get_b5_pool(B5_tr, X_tr, K=4, add_soft2=True, add_h5=False))
        dropped_v = [v for v in X_tr if forb[v]]
        for v in dropped_v:
            for w in NBR_LIST[v]:
                if not forb[w]:
                    pool.add(w)
        # Filter out forbidden vertices!
        pool = sorted(v for v in pool if not forb[v])
        vset = set(pool)
        t0 = time.time()
        model = cp_model.CpModel()
        v2var = {v: model.NewBoolVar(f"x{v}") for v in pool}
        ne = 0
        for u in pool:
            vu = v2var[u]
            for w in NBR_LIST[u]:
                if w > u and w in vset:
                    model.AddBoolOr([vu.Not(), v2var[w].Not()])
                    ne += 1
        # Warm-start with clean vertices of X_tr!
        clean_set = set(v for v in X_tr if not forb[v])
        for v in pool:
            model.AddHint(v2var[v], 1 if v in clean_set else 0)
        model.Maximize(sum((10000 + (0 if any1[v] else 1)) * v2var[v] for v in pool))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 20.0
        solver.parameters.num_search_workers = 10
        st = solver.Solve(model)
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            X_sol = sorted(v for v in pool if solver.Value(v2var[v]) == 1)
            q2 = score_q2_asym(B_X, P0, P1, X_sol)
            bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
            log(f"  [Phase 1A seed#{si} ({sname}, drop0={mn}, vars={len(pool)}, edges={ne}, {time.time()-t0:.1f}s)] "
                f"|X|={len(X_sol)} ({solver.StatusName(st)}): N={q2['N']}, A={q2['X1']}, D={q2['X0']}, "
                f"card10={q2['card10']}, pure-BPZ={bpz_r:.10f} ({bpz_info})")
            if bpz_r > WAVE25_RATE or q2["card10"] >= TARGET_D10:
                log(f"  🔥🔥🔥 WORLD RECORD SHATTERED IN PHASE 1A!! pure-BPZ={bpz_r:.10f} > {WAVE25_RATE:.10f}!! 🔥🔥🔥")
                save_hit(f"WORLD_RECORD_phase1a_b10_s{si}.json",
                         {"B": B_X, "P0": P0, "P1": P1, "X": X_sol, "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info})
                return True
    return False

# =========================================================================
# PHASE 2A: Coupled q=2 Asymmetric (|I1| in {364,365,366,367}) CP-SAT
#           with Fixed X (c=367 LOCKED!) — Zero Frozen B!
# =========================================================================
class Q2Callback(cp_model.CpSolverSolutionCallback):
    def __init__(self, I0, X, pool, y1_vars, best_state, tag):
        super().__init__()
        self.I0 = I0
        self.I0_set = set(I0)
        self.X = X
        self.pool = pool
        self.y1_vars = y1_vars
        self.best = best_state
        self.tag = tag

    def on_solution_callback(self):
        I1 = sorted(v for v in self.pool if self.Value(self.y1_vars[v]) == 1)
        s1 = set(I1)
        B = sorted(self.I0_set & s1)
        P0 = sorted(self.I0_set - s1)
        P1 = sorted(s1 - self.I0_set)
        if not P0 or not P1:
            return
        q2 = score_q2_asym(B, P0, P1, self.X)
        bpz_r, bpz_info = eval_bpz_tower_rate(q2["w5"])
        hit_wr = (bpz_r > WAVE25_RATE) or (q2["card10"] >= TARGET_D10)
        if bpz_r > self.best["bpz"] or q2["card10"] > self.best["card10"] or hit_wr:
            if bpz_r > self.best["bpz"]: self.best["bpz"] = bpz_r
            if q2["card10"] > self.best["card10"]: self.best["card10"] = q2["card10"]
            log(f"  [2A-{self.tag} NEW BEST] |I1|={len(I1)}, B={len(B)}, b=({len(P0)},{len(P1)}), "
                f"c={q2['c_clean']}(drop={q2['dropped']}), N={q2['N']}, A={q2['X1']}, D={q2['X0']} => "
                f"card10={q2['card10']} ({q2['rate10']:.8f}), pure-BPZ={bpz_r:.10f} ({bpz_info})"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if hit_wr else ""))
            if hit_wr:
                assert verify_indep_5d(I1)[0] and verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0]
                save_hit(f"WORLD_RECORD_2A_{self.tag}_bpz{int(bpz_r*1e6)}_c10_{q2['card10']}.json",
                         {"B": B, "P0": P0, "P1": P1, "X": self.X, "I0": self.I0, "I1": I1,
                          "q2": q2, "bpz_rate": bpz_r, "bpz_info": bpz_info})

def run_phase2a_q2_coupled(I0, B5_sh, X, tag, K=3, min_I1=365, b_min=10, b_max=36, time_limit=60.0):
    pool = get_b5_pool(B5_sh, I0, K=K, add_soft2=True, add_h5=True, h5_max_cov=2)
    I0_set = set(I0)
    vset = set(pool)
    log(f"=== PHASE 2A [{tag}]: Coupled q=2 Asym CP-SAT (pool={len(pool)}, |I1|>={min_I1}, b in [{b_min},{b_max}], |X|={len(X)}, tl={time_limit}s) ===")
    model = cp_model.CpModel()
    y1 = {v: model.NewBoolVar(f"y1_{v}") for v in pool}
    # Independent set constraints on I1
    ne = 0
    for u in pool:
        vu = y1[u]
        for w in NBR_LIST[u]:
            if w > u and w in vset:
                model.AddBoolOr([vu.Not(), y1[w].Not()])
                ne += 1
    size_I1 = sum(y1.values())
    model.Add(size_I1 >= min_I1)
    # b0 = |I0 \ I1| = sum_{u in I0} (1 - y1[u])
    b0_expr = sum(1 - y1[u] for u in I0)
    model.Add(b0_expr >= b_min)
    model.Add(b0_expr <= b_max)

    # Exact shadow tracking on all 367 vertices of X!
    # For x in X:
    #   h0[x] = 1 iff some u in I0 ∩ N[x] has y1[u] == 0 (i.e. u in P0!)
    #   h1[x] = 1 iff some v in (pool \ I0) ∩ N[x] has y1[v] == 1 (i.e. v in P1!)
    #   Hard zero-overlap: h0[x] + h1[x] <= 1 (so c = 367 LOCKED!)
    h0_vars, h1_vars = [], []
    for xi, x in enumerate(X):
        nx = NBR_LIST[x]
        p0_cands = [u for u in nx if u in I0_set]
        p1_cands = [v for v in nx if v in vset and v not in I0_set]
        h0 = model.NewBoolVar(f"h0_{xi}")
        h1 = model.NewBoolVar(f"h1_{xi}")
        for u in p0_cands:
            model.Add(h0 >= 1 - y1[u])
        if not p0_cands:
            model.Add(h0 == 0)
        for v in p1_cands:
            model.Add(h1 >= y1[v])
        if not p1_cands:
            model.Add(h1 == 0)
        # Hard zero shadow drop (c = 367!)
        model.Add(h0 + h1 <= 1)
        h0_vars.append(h0)
        h1_vars.append(h1)

    # Linearized objective directly aligned with BOTH |I_10^asym| AND pure-BPZ rate!
    # At c=367:
    #   - Each +1 in |I1| (keeping b0 fixed, i.e. +1 in b1) is worth ~ +110 (in BPZ/card10)
    #   - Each +1 in b0 (keeping |I1| fixed, i.e. +1 in BOTH b0 and b1!) is worth ~ +2*b ~ +40!
    #   - Wait: reducing (h0 + h1) by 1 (i.e. +1 in N!) is HUGE for BOTH BPZ (N>=307!) and asymmetric card10!
    #   Let's maximize: 200 * (|I1| - min_I1) + 45 * b0 - 12 * sum(h0 + h1)!
    #   Check trade-off: +1 in (b0,b1) adds ~3 vertices to h0+h1 (costs -36, gains +45 => net +9, pushes b0 UP!);
    #   dropping |I1| by 1 costs -200, worth it ONLY if it unlocks >= +5 extra b0 with clean N!
    sum_hits = sum(h0_vars) + sum(h1_vars)
    model.Maximize(220 * size_I1 + 48 * b0_expr - 12 * sum_hits)

    best_state = {"bpz": 0.0, "card10": 0}
    cb = Q2Callback(I0, X, pool, y1, best_state, tag)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 10
    st = solver.Solve(model, cb)
    log(f"  [2A-{tag} DONE] status={solver.StatusName(st)}, edges={ne}, best_card10={best_state['card10']}, best_bpz={best_state['bpz']:.10f}")
    return best_state

# =========================================================================
# PHASE 2B: FLAGSHIP TRACK 1B — Coupled q=3 Below-Jamming LB-AC4 CP-SAT!
#           (I0 fixed at 367, I1 & I2 co-evolved at 365/366/367, hard zero-triple-shadow on X!)
# =========================================================================
class Q3Callback(cp_model.CpSolverSolutionCallback):
    def __init__(self, I0, X, pool, y1_vars, y2_vars, best_state, tag):
        super().__init__()
        self.I0 = I0
        self.I0_set = set(I0)
        self.X = X
        self.pool = pool
        self.y1_vars = y1_vars
        self.y2_vars = y2_vars
        self.best = best_state
        self.tag = tag

    def on_solution_callback(self):
        I1 = sorted(v for v in self.pool if self.Value(self.y1_vars[v]) == 1)
        I2 = sorted(v for v in self.pool if self.Value(self.y2_vars[v]) == 1)
        s0, s1, s2 = self.I0_set, set(I1), set(I2)
        B = sorted(s0 & s1 & s2)
        P0 = sorted(s0 - set(B))
        P1 = sorted(s1 - set(B))
        P2 = sorted(s2 - set(B))
        if not P0 or not P1 or not P2:
            return
        q3 = score_q3_lb_ac4(B, P0, P1, P2, self.X)
        # Also check all 3 q=2 pairs for free!
        best_q2_bpz = 0.0
        best_q2_c10 = 0
        for (Ia, Ib) in [(self.I0, I1), (self.I0, I2), (I1, I2)]:
            sa, sb = set(Ia), set(Ib)
            Bb = sorted(sa & sb); Pa = sorted(sa - sb); Pb = sorted(sb - sa)
            if Pa and Pb:
                q2 = score_q2_asym(Bb, Pa, Pb, self.X)
                r, _ = eval_bpz_tower_rate(q2["w5"])
                if r > best_q2_bpz: best_q2_bpz = r
                if q2["card10"] > best_q2_c10: best_q2_c10 = q2["card10"]

        hit_wr = (q3["card15"] >= TARGET_D15) or (best_q2_bpz > WAVE25_RATE) or (best_q2_c10 >= TARGET_D10)
        if q3["card15"] > self.best["card15"] or hit_wr:
            if q3["card15"] > self.best["card15"]: self.best["card15"] = q3["card15"]
            log(f"  [2B-{self.tag} NEW BEST q=3] |I|=(367,{len(I1)},{len(I2)}), B={len(B)}, b={q3['b']}, "
                f"N={q3['N']}, D1={q3['D1']}, D2={q3['D2']}, drop3={q3['dropped_triple']} => "
                f"LB-AC4={q3['card15']} (rate15={q3['rate15']:.8f}) | best_q2_bpz={best_q2_bpz:.8f}"
                + (" 🔥🔥🔥 WORLD RECORD!! 🔥🔥🔥" if hit_wr else ""))
            if hit_wr:
                assert verify_indep_5d(I1)[0] and verify_indep_5d(I2)[0]
                assert verify_sep_5d(B, P0)[0] and verify_sep_5d(B, P1)[0] and verify_sep_5d(B, P2)[0]
                save_hit(f"WORLD_RECORD_2B_q3_{self.tag}_{q3['card15']}.json",
                         {"B": B, "P0": P0, "P1": P1, "P2": P2, "X": self.X, "I0": self.I0, "I1": I1, "I2": I2,
                          "q3": q3, "best_q2_bpz": best_q2_bpz, "best_q2_c10": best_q2_c10})

def run_phase2b_q3_coupled(I0, B5_sh, X, tag, K=3, min_I=365, b_min=16, b_max=34, time_limit=120.0):
    pool = get_b5_pool(B5_sh, I0, K=K, add_soft2=True, add_h5=True, h5_max_cov=2)
    I0_set = set(I0)
    vset = set(pool)
    log(f"=== PHASE 2B [{tag}]: Coupled q=3 Below-Jamming LB-AC4 CP-SAT (pool={len(pool)}, |I1|,|I2|>={min_I}, b0 in [{b_min},{b_max}], |X|={len(X)}, tl={time_limit}s) ===")
    model = cp_model.CpModel()
    y1 = {v: model.NewBoolVar(f"y1_{v}") for v in pool}
    y2 = {v: model.NewBoolVar(f"y2_{v}") for v in pool}

    ne = 0
    for u in pool:
        v1u, v2u = y1[u], y2[u]
        for w in NBR_LIST[u]:
            if w > u and w in vset:
                model.AddBoolOr([v1u.Not(), y1[w].Not()])
                model.AddBoolOr([v2u.Not(), y2[w].Not()])
                ne += 1

    sz1 = sum(y1.values())
    sz2 = sum(y2.values())
    model.Add(sz1 >= min_I)
    model.Add(sz2 >= min_I)

    # Bulk indicator z[u] = y1[u] AND y2[u] for u in I0
    z = {}
    p0_ind = {}
    for u in I0:
        zu = model.NewBoolVar(f"z_{u}")
        model.Add(zu <= y1[u])
        model.Add(zu <= y2[u])
        model.Add(zu >= y1[u] + y2[u] - 1)
        z[u] = zu
        p0_ind[u] = 1 - zu

    b0_expr = sum(p0_ind.values())
    model.Add(b0_expr >= b_min)
    model.Add(b0_expr <= b_max)

    # Break symmetry & force genuine 3-state diversity:
    # require I1 and I2 to differ on at least b_min//2 vertices outside B!
    diff12 = []
    for u in I0:
        # d12[u] = 1 iff y1[u] != y2[u]
        d = model.NewBoolVar(f"d12_{u}")
        model.Add(d <= y1[u] + y2[u])
        model.Add(d <= 2 - y1[u] - y2[u])
        diff12.append(d)
    # Also outside I0, encourage different choices via shadow constraint!
    # Exact port indicators for r=1, 2:
    #   For v in pool \ I0: p1[v] = y1[v], p2[v] = y2[v].
    #   For u in I0: p1[u] = y1[u] - z[u], p2[u] = y2[u] - z[u]!
    # Exact shadow tracking on all 367 vertices of X:
    d2_vars = []
    n_vars = []
    for xi, x in enumerate(X):
        nx = NBR_LIST[x]
        h0 = model.NewBoolVar(f"h0_{xi}")
        h1 = model.NewBoolVar(f"h1_{xi}")
        h2 = model.NewBoolVar(f"h2_{xi}")
        c0_list = [u for u in nx if u in I0_set]
        c_all = [v for v in nx if v in vset]
        for u in c0_list:
            model.Add(h0 >= 1 - z[u])
        if not c0_list:
            model.Add(h0 == 0)
        for v in c_all:
            if v in I0_set:
                model.Add(h1 >= y1[v] - z[v])
                model.Add(h2 >= y2[v] - z[v])
            else:
                model.Add(h1 >= y1[v])
                model.Add(h2 >= y2[v])
        if not c_all:
            model.Add(h1 == 0); model.Add(h2 == 0)
        # HARD ZERO TRIPLE SHADOW (c = 367 LOCKED!)
        model.Add(h0 + h1 + h2 <= 2)
        # Pairwise shadow d2[x] = 1 iff h0+h1+h2 == 2
        d2 = model.NewBoolVar(f"d2_{xi}")
        model.Add(d2 >= h0 + h1 + h2 - 1)
        d2_vars.append(d2)
        # Clean bulk n[x] = 1 iff h0+h1+h2 == 0
        nv = model.NewBoolVar(f"n_{xi}")
        model.Add(nv <= 1 - h0)
        model.Add(nv <= 1 - h1)
        model.Add(nv <= 1 - h2)
        n_vars.append(nv)

    # Force at least some non-identical port usage (forbid P1 == P2 by forbidding y1 == y2 everywhere?
    # Note if P1 == P2, every vertex hitting P1 hits P2 AND if it hits P0 it hits triple shadow!
    # Even cleaner: require sum_{v in pool \ I0} |y1[v] - y2[v]| >= b_min // 2!)
    xor_out = []
    for v in pool:
        if v not in I0_set:
            xv = model.NewBoolVar(f"xo_{v}")
            model.Add(xv <= y1[v] + y2[v])
            model.Add(xv <= 2 - y1[v] - y2[v])
            xor_out.append(xv)
    model.Add(sum(xor_out) >= max(8, b_min // 2))

    # Linearized LB-AC4 objective!
    #   +1 in |I1| or |I2| => ~ +55,000 (weight 55)
    #   +1 in b0 (reducing |B| by 1, growing b0,b1,b2 by 1) => ~ +50,000 (weight 50)
    #   -1 in d2 (moving D2 -> D1) => ~ +6,000 (weight -7)
    #   +1 in |N| => ~ +4,000 (weight +4, huge for asymmetric 365/366!)
    model.Maximize(55 * (sz1 + sz2) + 50 * b0_expr + 4 * sum(n_vars) - 7 * sum(d2_vars))

    best_state = {"card15": 0}
    cb = Q3Callback(I0, X, pool, y1, y2, best_state, tag)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 10
    st = solver.Solve(model, cb)
    log(f"  [2B-{tag} DONE] status={solver.StatusName(st)}, edges={ne}, best_card15={best_state['card15']} ({best_state['card15']**(1/15) if best_state['card15']>0 else 0:.8f})")
    return best_state

def main():
    log(f"=== TRACK 1B MONSTER ENGINE LAUNCH (NBR precomp={time.time()-t_init:.2f}s) ===")

    # PHASE 1A: Immediate surgical strike on X_tandon b=10!
    phase1a_repair_X_b10()

    # PHASE 2A: Coupled q=2 Asymmetric (including sacrificial 364/365/366!) on BOTH (REF367, XTAN) and (XTAN, REF367)!
    run_phase2a_q2_coupled(REF367, B5_REF_SH, XTAN, "REF_vs_XTAN_K2_365", K=2, min_I1=365, b_min=9, b_max=34, time_limit=45.0)
    run_phase2a_q2_coupled(REF367, B5_REF_SH, XTAN, "REF_vs_XTAN_K3_364", K=3, min_I1=364, b_min=10, b_max=36, time_limit=60.0)
    run_phase2a_q2_coupled(XTAN, B5_XT_SH, REF367, "XTAN_vs_REF_K2_365", K=2, min_I1=365, b_min=9, b_max=34, time_limit=45.0)
    run_phase2a_q2_coupled(XTAN, B5_XT_SH, REF367, "XTAN_vs_REF_K3_364", K=3, min_I1=364, b_min=10, b_max=36, time_limit=60.0)

    # PHASE 2B: FLAGSHIP TRACK 1B — Coupled q=3 Below-Jamming (365/366) LB-AC4 CP-SAT!
    run_phase2b_q3_coupled(REF367, B5_REF_SH, XTAN, "REF_vs_XTAN_K2_b16_30", K=2, min_I=365, b_min=16, b_max=30, time_limit=120.0)
    run_phase2b_q3_coupled(XTAN, B5_XT_SH, REF367, "XTAN_vs_REF_K2_b16_30", K=2, min_I=365, b_min=16, b_max=30, time_limit=120.0)
    run_phase2b_q3_coupled(REF367, B5_REF_SH, XTAN, "REF_vs_XTAN_K3_b18_32", K=3, min_I=365, b_min=18, b_max=32, time_limit=180.0)
    run_phase2b_q3_coupled(XTAN, B5_XT_SH, REF367, "XTAN_vs_REF_K3_b18_32", K=3, min_I=365, b_min=18, b_max=32, time_limit=180.0)

    log("=== TRACK 1B MONSTER ENGINE COMPLETE ===")

if __name__ == "__main__":
    main()
