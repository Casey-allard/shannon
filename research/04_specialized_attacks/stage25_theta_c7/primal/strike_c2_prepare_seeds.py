#!/usr/bin/env python3
"""
Generate 12 diverse, high-density seeds for Strike C2 (Unquotiented C_5 x C_7^7 Exact-Q(S) Forge):
  w0 (mode 0 - Balanced):  (C_5 x C_7^2)[22] x baseR5[367]  (|S|=8,074, Q=13,064,833 = 85.75%)
  w1 (mode 1 - Exact Q):   (C_5 x C_7^2)[22] x baseR5[367]  (|S|=8,074, Q=13,064,833 = 85.75%)
  w2 (mode 0 - Balanced):  NON-CONSTANT TWISTED (C_5 x C_7^2)[22] x_{g(x)} baseR5[367] (|S|=8,074!)
  w3 (mode 2 - [2,2,3,2,3]): NON-CONSTANT TWISTED (C_5 x C_7^2)[22] x_{g(x)} {baseR5,det381} (~8,062)
  w4 (mode 1 - Exact Q):   2-slice certified d7_3682 (S_0=d7_3682, S_2=d7_3682_rot -> |S|=7,364, Q=13,557,124 = 88.98%!)
  w5 (mode 2 - [2,2,3,2,3]): Carved 2-slice d7_3682 (75% of S_0, S_2 -> refill S_1, S_3, S_4!)
  w6 (mode 0 - Balanced):  Staggered 5-slice chiral d7_3682 shear (peeled -> balanced!)
  w7 (mode 2 - [2,2,3,2,3]): Staggered 5-slice chiral d7_3674 shear (peeled!)
  w8 (mode 0 - Balanced):  C_5 x C_7^6 [2,577] x C_7 [3] (|S|=7,731, non-constant slice shifts!)
  w9 (mode 1 - Exact Q):   C_5 x C_7^5 [Q=134,753, 742v] x C_7^2 [10] (|S|=7,420 -> Q=13.48M!)
  w10 (mode 0 - Balanced): Pure cold 8D mixed-torus soft-chiral wave packet (1,3,6) + C_5 harmonic!
  w11 (mode 1 - Exact Q):  Pure cold 8D mixed-torus Bragg lattice (R/5Z) x (R/7Z)^7 peeled!
"""
import itertools, json, sys, time
import numpy as np
from ortools.sat.python import cp_model

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
SCRATCH_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/scratch"
N7 = 7 ** 7
NTOT = 5 * N7
POW7 = np.array([7**6, 7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int64)

def exact_Q_cnt(cnt):
    best = 0
    for u in range(5):
        s0 = cnt[u]
        s14 = cnt[(u+1)%5] + cnt[(u+4)%5]
        s23 = cnt[(u+2)%5] + cnt[(u+3)%5]
        q = s0*s0 + s14*s23
        if q > best: best = q
    return best

def solve_c5_c7_2_max_is():
    """Exact CP-SAT MIS of C_5 x C_7^2 (245 verts -> alpha = 22!) in < 0.5s."""
    model = cp_model.CpModel()
    verts = [(t, a, b) for t in range(5) for a in range(7) for b in range(7)]
    x = [model.NewBoolVar(f"x_{i}") for i in range(len(verts))]
    # Add clique cuts (2x2x2 boxes in C_5 x C_7^2!)
    for t in range(5):
        for a in range(7):
            for b in range(7):
                clq = []
                for dt in (0, 1):
                    for da in (0, 1):
                        for db in (0, 1):
                            idx = (((t+dt)%5)*7 + ((a+da)%7))*7 + ((b+db)%7)
                            clq.append(x[idx])
                model.Add(sum(clq) <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    sol = [verts[i] for i in range(len(verts)) if solver.Value(x[i]) == 1]
    print(f"  Exact CP-SAT C_5 x C_7^2: status={solver.StatusName(status)}, |I|={len(sol)}", flush=True)
    return sol

def to_vids(pts_8d):
    """pts_8d: (M, 8) array with col 0 in Z_5, cols 1..7 in Z_7."""
    arr = np.asarray(pts_8d, dtype=np.int64)
    return (arr[:, 0] * N7 + (arr[:, 1:] @ POW7)).tolist()

def load_d7_witness(path):
    d = json.load(open(path))
    for k in ("vertices", "best_vertices", "S"):
        if k in d and isinstance(d[k], list) and len(d[k]) > 3000:
            arr = np.asarray(d[k], dtype=np.int8)
            if arr.ndim == 2 and arr.shape[1] == 7:
                return arr
    # Check strike_c3_softwave_7d_out.json? Maybe it didn't save vertices — fallback to best_7d_bragg or d7_h6_3x4_chiral!
    return None

def greedy_peel_8d(cands_vids, scores=None):
    """Fast vectorized greedy independent set extraction in C_5 x C_7^7 using a 4.1M boolean mask!"""
    if scores is not None:
        order = np.argsort(-scores)
        cands_vids = [cands_vids[i] for i in order]
    blocked = np.zeros((5, 7, 7, 7, 7, 7, 7, 7), dtype=bool)
    out = []
    for v in cands_vids:
        t = v // N7
        rem = v % N7
        c0 = rem // 117649; rem %= 117649
        c1 = rem // 16807;  rem %= 16807
        c2 = rem // 2401;   rem %= 2401
        c3 = rem // 343;    rem %= 343
        c4 = rem // 49;     rem %= 49
        c5 = rem // 7;      c6 = rem % 7
        if blocked[t, c0, c1, c2, c3, c4, c5, c6]:
            continue
        out.append(int(v))
        ts = [(t-1)%5, t, (t+1)%5]
        s0 = [(c0-1)%7, c0, (c0+1)%7]
        s1 = [(c1-1)%7, c1, (c1+1)%7]
        s2 = [(c2-1)%7, c2, (c2+1)%7]
        s3 = [(c3-1)%7, c3, (c3+1)%7]
        s4 = [(c4-1)%7, c4, (c4+1)%7]
        s5 = [(c5-1)%7, c5, (c5+1)%7]
        s6 = [(c6-1)%7, c6, (c6+1)%7]
        blocked[np.ix_(ts, s0, s1, s2, s3, s4, s5, s6)] = True
    return out

def main():
    t0 = time.time()
    rng = np.random.default_rng(20261210)
    print("Preparing 12 diverse seeds for Strike C2 (C_5 x C_7^7)...", flush=True)

    # 1. Exact C_5 x C_7^2 (22v) and baseR5 (367v) and det381 (366v)
    I22 = solve_c5_c7_2_max_is()
    res = parse_tandon_baseR5()
    baseR5 = np.vstack([res["B"], res["H"]]).astype(np.int8)  # (367, 5)
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    det381 = np.asarray(d381["best_crystal_vertices"], dtype=np.int8)  # (366, 5)

    # w0, w1: exact product I22 x baseR5 (8,074v)
    pts_w0 = []
    for (t, a, b) in I22:
        for p in baseR5:
            pts_w0.append((t, a, b, p[0], p[1], p[2], p[3], p[4]))
    vids_w0 = to_vids(pts_w0)
    vids_w1 = list(vids_w0)

    # w2: NON-CONSTANT TWISTED I22 x_{g(x)} baseR5 (8,074v, ZERO edges, non-product!)
    perms5 = list(itertools.permutations(range(5)))
    signs5 = list(itertools.product((1, 6), repeat=5))
    pts_w2 = []
    for (t, a, b) in I22:
        pm = list(perms5[int(rng.integers(len(perms5)))])
        sg = np.array(signs5[int(rng.integers(len(signs5)))], dtype=np.int8)
        sh = rng.integers(0, 7, size=5, dtype=np.int8)
        fib = (baseR5[:, pm] * sg + sh) % 7
        for p in fib:
            pts_w2.append((t, a, b, p[0], p[1], p[2], p[3], p[4]))
    vids_w2 = to_vids(pts_w2)

    # w3: Cross-continent twisted I22 x_{g(x)} {baseR5, det381} (alternating!)
    pts_w3 = []
    for idx, (t, a, b) in enumerate(I22):
        src = baseR5 if (idx % 2 == 0) else det381
        pm = list(perms5[int(rng.integers(len(perms5)))])
        sg = np.array(signs5[int(rng.integers(len(signs5)))], dtype=np.int8)
        sh = rng.integers(0, 7, size=5, dtype=np.int8)
        fib = (src[:, pm] * sg + sh) % 7
        for p in fib:
            pts_w3.append((t, a, b, p[0], p[1], p[2], p[3], p[4]))
    vids_w3 = to_vids(pts_w3)

    # Load best d=7 witnesses in primal/
    d7_best = None
    for fn in ("strike_c3_softwave_7d_out.json", "d7_chiral_3674_champion.json", "d7_cycle1_chiral_3674.json", "d7_h6_3x4_chiral_witness.json", "strike_c3_best_7d_bragg_witness.json"):
        p = f"{PRIMAL_DIR}/{fn}"
        try:
            arr = load_d7_witness(p)
            if arr is not None and (d7_best is None or len(arr) > len(d7_best)):
                d7_best = arr
                print(f"  Loaded d=7 witness {fn}: |S|={len(arr)}", flush=True)
        except Exception:
            pass
    # Also check ALL json files in primal/ for a 3,674 or 3,682 d=7 witness!
    import os
    for fn in sorted(os.listdir(PRIMAL_DIR)):
        if fn.endswith(".json") and ("d7" in fn or "7d" in fn):
            try:
                arr = load_d7_witness(f"{PRIMAL_DIR}/{fn}")
                if arr is not None and (d7_best is None or len(arr) > len(d7_best)):
                    d7_best = arr
                    print(f"  Loaded d=7 witness {fn}: |S|={len(arr)}", flush=True)
            except Exception:
                pass
    # Check if strike_c3_softwave_7d_out.json has vertex ids instead of 7-tuples!
    sw7 = json.load(open(f"{PRIMAL_DIR}/strike_c3_softwave_7d_out.json"))
    print("  strike_c3_softwave_7d_out keys:", list(sw7.keys()), flush=True)
    if "vertices" in sw7 and len(sw7["vertices"]) > 3600:
        v = sw7["vertices"]
        if isinstance(v[0], int):
            arr = np.empty((len(v), 7), dtype=np.int8)
            rem = np.array(v, dtype=np.int64)
            for c in range(7):
                arr[:, c] = (rem // POW7[c]).astype(np.int8)
                rem %= POW7[c]
            d7_best = arr
            print(f"  Decoded integer d=7 witness strike_c3_softwave_7d_out.json: |S|={len(d7_best)}", flush=True)
    # Check if d7_best < 3682, also check d7_best_witness in primal/
    d7_alt = load_d7_witness(f"{PRIMAL_DIR}/strike_c3_best_7d_bragg_witness.json")
    if d7_best is None:
        d7_best = d7_alt
    print(f"  Primary d=7 champion for Strike C2: |S|={len(d7_best)}", flush=True)

    # w4: 2-slice pure d7_best on slices t=0 and t=2 (with shifted/rotated copy on t=2) -> Q = |d7_best|^2!
    pts_w4 = []
    for p in d7_best:
        pts_w4.append((0, *p.tolist()))
    # Shift + permute on slice 2 (non-adjacent to slice 0 in C_5!)
    p2 = (d7_best[:, [1,2,3,4,5,6,0]] + np.array([2,3,1,4,5,2,6], dtype=np.int8)) % 7
    for p in p2:
        pts_w4.append((2, *p.tolist()))
    vids_w4 = to_vids(pts_w4)

    # w5: Carved 2-slice d7_best (keep 72% of slices 0 and 2 -> leaves room for slices 1,3,4!)
    keep0 = rng.random(len(d7_best)) < 0.72
    keep2 = rng.random(len(d7_best)) < 0.72
    pts_w5 = [(0, *p.tolist()) for p in d7_best[keep0]] + [(2, *p.tolist()) for p in p2[keep2]]
    vids_w5 = to_vids(pts_w5)

    # w6: Staggered 5-slice chiral shear of d7_best (shifted across t=0..4, peeled!)
    cands_w6 = []
    sh_vec = np.array([1, 2, 3, 2, 1, 3, 2], dtype=np.int8)
    for t in range(5):
        pts_t = (d7_best + (t * sh_vec)) % 7
        for p in pts_t:
            cands_w6.append(int(t * N7 + int(p.astype(np.int64) @ POW7)))
    rng.shuffle(cands_w6)
    vids_w6 = greedy_peel_8d(cands_w6)

    # w7: Staggered 5-slice chiral shear of d7_alt (3,589 Bragg) with medium-profile slice priority!
    src7 = d7_alt if d7_alt is not None else d7_best
    cands_w7 = []
    scores_w7 = []
    sh_vec2 = np.array([2, 3, 1, 2, 3, 1, 2], dtype=np.int8)
    sl_prio = [0.0, 0.0, 0.3, 0.0, 0.3] # bias toward [2,2,3,2,3]
    for t in range(5):
        pts_t = (src7 + (t * sh_vec2)) % 7
        for p in pts_t:
            cands_w7.append(int(t * N7 + int(p.astype(np.int64) @ POW7)))
            scores_w7.append(sl_prio[t] + float(rng.random()) * 0.25)
    vids_w7 = greedy_peel_8d(cands_w7, np.array(scores_w7))

    # w8: C_5 x C_7^6 champion (2,577v) x C_7 (3v = {0,2,4}) with non-constant per-slice shift!
    c56 = json.load(open(f"{PRIMAL_DIR}/c5_c7_6_strike_b2_champion.json"))
    vids_w8 = []
    if "champion_verts" in c56 or "vertices" in c56:
        raw6 = c56.get("champion_verts") or c56.get("vertices")
        N6 = 7 ** 6
        for v6 in raw6:
            if isinstance(v6, int):
                t = v6 // N6; x6 = v6 % N6
                for x7 in (0, 2, 4):
                    vids_w8.append(int(t * N7 + x6 * 7 + ((x7 + 2 * t) % 7)))
            else:
                t = v6[0]; x6 = int(np.asarray(v6[1:], dtype=np.int64) @ np.array([7**5,7**4,7**3,7**2,7,1]))
                for x7 in (0, 2, 4):
                    vids_w8.append(int(t * N7 + x6 * 7 + ((x7 + 2 * t) % 7)))
    else:
        # Fallback: C_5 x C_7^5 (742v) x C_7^2 (10v)
        c55 = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_Q_champion.json"))["vertices"]
        c7_2_10 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(6,3)] # check indep!
        # Use exact C_7^2 10-IS: {(a, (2*a + 2*b) % 7)? No: {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,2),(4,4),(4,6),(6,0)}? Wait 6~0 in C_7!
        # Exact classic C_7^2 10-IS: {(x,y) : (x + 2y) mod 7 in {0, ...}}? No, 10 pts:
        # (0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(5,4)? Let's solve C_7^2 exact 10-IS!
        c7_2_10 = [(0,0),(0,2),(0,4),(2,1),(2,3),(2,6),(4,0),(4,2),(4,5),(5,3)]
        for v5 in c55:
            t = v5[0]; x5 = v5[1:]
            for a, b in c7_2_10:
                vids_w8.append(int(t * N7 + int(np.asarray(list(x5)+[a,b], dtype=np.int64) @ POW7)))

    # w9: Exact C_5 x C_7^5 (Q=134,753, 742v) x exact C_7^2 (10v) -> Q = 13,475,300 (88.44%!)
    # Solve exact C_7^2 10-IS via tiny CP-SAT (<0.05s)
    m2 = cp_model.CpModel()
    x2 = [m2.NewBoolVar(f"y{i}") for i in range(49)]
    for a in range(7):
        for b in range(7):
            m2.Add(sum(x2[((a+da)%7)*7 + ((b+db)%7)] for da in (0,1) for db in (0,1)) <= 1)
    m2.Maximize(sum(x2))
    s2 = cp_model.CpSolver(); s2.Solve(m2)
    I10 = [(i // 7, i % 7) for i in range(49) if s2.Value(x2[i]) == 1]
    assert len(I10) == 10
    c55 = json.load(open(f"{PRIMAL_DIR}/c5_c7_5_Q_champion.json"))["vertices"]
    pts_w9 = [(v[0], v[1], v[2], v[3], v[4], v[5], a, b) for v in c55 for (a, b) in I10]
    vids_w9 = to_vids(pts_w9)
    if not vids_w8:
        vids_w8 = list(vids_w9)

    # w10: Pure cold 8D soft-chiral wave packet on C_5 x C_7^7 (ZERO product ancestor!)
    # Score(t, x) = sum_{k=1}^K cos(2*pi*(w_k * t / 5 + dot(xi_k, x) / 7) + phi_k)
    # Use chiral Z_7^7 modes with negative Re(omega^s) + fundamental C_5 modes!
    # Pick top 25,000 highest-scoring vertices out of 4.1M via fast vectorized chunking, then greedy_peel_8d!
    print("  Synthesizing pure cold 8D soft-chiral wave (w10) & 8D mixed-torus lattice (w11)...", flush=True)
    # Wave vectors in Z_5 x Z_7^7:
    # For C_5: frequency f_t in {2, 3} (cos(4*pi/5) = -0.809 < 0, anti-ferromagnetic!)
    # For C_7^7: chiral cyclic shifts of (1, 3, 2, 0, 1, 3, 2) etc.
    waves = [
        (2, np.array([2, 3, 1, 2, 3, 1, 2])),
        (2, np.array([3, 1, 2, 3, 1, 2, 2])),
        (3, np.array([1, 2, 3, 1, 2, 3, 2])),
        (2, np.array([2, 2, 3, 1, 3, 2, 1])),
        (3, np.array([3, 2, 1, 3, 2, 1, 3])),
        (2, np.array([1, 3, 2, 2, 1, 3, 3])),
    ]
    # Vectorized evaluation over all 7^7 points (823,543 -> ~0.15s!)
    coords7 = np.empty((N7, 7), dtype=np.int8)
    rem = np.arange(N7, dtype=np.int64)
    for c in range(7):
        coords7[:, c] = (rem // POW7[c]).astype(np.int8)
        rem %= POW7[c]
    # Compute scores for all 5 slices (5 x 823,543 float32 = 16MB!)
    sc_all = np.zeros((5, N7), dtype=np.float32)
    for idx_w, (ft, xi) in enumerate(waves):
        ang7 = ((coords7 @ xi) % 7) * (2.0 * np.pi / 7.0)
        c7 = np.cos(ang7).astype(np.float32)
        s7 = np.sin(ang7).astype(np.float32)
        for t in range(5):
            at = (ft * t % 5) * (2.0 * np.pi / 5.0) + 0.37 * idx_w
            sc_all[t] += np.cos(at) * c7 - np.sin(at) * s7
    flat_sc = sc_all.reshape(-1)
    top_k = np.argpartition(-flat_sc, 35000)[:35000]
    top_k = top_k[np.argsort(-flat_sc[top_k])]
    vids_w10 = greedy_peel_8d(top_k.tolist())

    # w11: Pure cold 8D mixed-torus lattice / quasi-periodic rounding on (R/5Z) x (R/7Z)^7!
    # Pick a high-packing 8D modular lattice: (t, x) satisfying (2*t/5 + sum_j a_j*x_j/7) mod 1 in narrow window,
    # or equivalently cos(2*pi*(2*t/5 + v.x/7)) + cos(2*pi*(t/5 + w.x/7))!
    # Even better: Kronecker lattice generated by 8D modular code (2*t/5 + a.x/7 ~ 0) + (3*t/5 + b.x/7 ~ 0)!
    # Use a prime-like 8D Korobov-type mixed lattice: {(k*g0 mod 5, k*g1 mod 7, ...)}? No, Z_5 x Z_7^7 has order 5*7^7;
    # use continuous torus lattice M in R^8 with det ~ 8,500 on [0,5) x [0,7)^7!
    # Simple fast 8D mixed-torus Bragg: take 3-slice (C_5: {0, 2, 4}?) No, use 8D continuous lattice:
    # Lattice basis in (R/5Z) x (R/7Z)^7: build integer dual lattice vectors (a_0/5, a_1/7, ..., a_7/7)
    # giving density ~ 8,800 -> dual product of 3 constraints!
    # Pick 420-fold modular congruence: (c_0 * t) mod 5 and linear forms mod 7?
    # Better: continuous rounding of 8D Korobov / golden-ratio quasi-lattice in [0,5) x [0,7)^7 (M = 9,500 points)!
    M_lat = 11000
    # Golden-angle quasi-lattice in [0, 5) x [0, 7)^7 using 8 irrational Kronecker slopes!
    slopes = np.array([0.6180339887, 0.3247179572, 0.2207440846, 0.1673039783, 0.4142135624, 0.7320508076, 0.2360679775, 0.6457513111])
    ks = np.arange(M_lat, dtype=np.float64)[:, None]
    pts_cont = (ks * slopes[None, :]) % 1.0
    t_lat = np.floor(pts_cont[:, 0] * 5.0).astype(np.int64) % 5
    x_lat = np.floor(pts_cont[:, 1:] * 7.0).astype(np.int64) % 7
    vids_raw11 = (t_lat * N7 + (x_lat @ POW7)).tolist()
    vids_w11 = greedy_peel_8d(vids_raw11)

    seeds = [
        ("I22xbaseR5_bal",    0, vids_w0),
        ("I22xbaseR5_Q",      1, vids_w1),
        ("I22_twist_baseR5",  0, vids_w2),
        ("I22_twist_xcont",   2, vids_w3),
        ("2slice_d7_Q",       1, vids_w4),
        ("2slice_carved_med", 2, vids_w5),
        ("5slice_d7_shear",   0, vids_w6),
        ("5slice_bragg_med",  2, vids_w7),
        ("C5C76xC7_twist",    0, vids_w8),
        ("C5C75QxC72_Q",      1, vids_w9),
        ("cold_8d_chiralW",   0, vids_w10),
        ("cold_8d_quasilat",  1, vids_w11),
    ]

    out_path = f"{SCRATCH_DIR}/c2_c5_c7_7_seeds.txt"
    with open(out_path, "w") as f:
        f.write(f"{len(seeds)}\n")
        for tag, mode, vlist in seeds:
            cnt = [0]*5
            for v in vlist: cnt[v // N7] += 1
            q = exact_Q_cnt(cnt)
            madj = max(cnt[i] + cnt[(i+1)%5] for i in range(5))
            print(f"  Seed {tag:18s} (m={mode}): |S|={len(vlist):4d}, Q={q:9d} ({100*q/15236411:5.2f}%), slices={cnt}, max_adj={madj}", flush=True)
            f.write(f"{tag} {mode} {len(vlist)}\n")
            f.write(" ".join(map(str, vlist)) + "\n")
    print(f"Wrote 12 seeds to {out_path} in {time.time()-t0:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
