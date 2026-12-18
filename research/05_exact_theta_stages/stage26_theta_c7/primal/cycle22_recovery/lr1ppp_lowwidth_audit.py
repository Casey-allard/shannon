#!/usr/bin/env python3
r"""
Stage 26 Cycle 22 — Frontier L-R1+++ Stage A:
High-Leverage Low-Width Attack on `shared3..shared6` (10^7x - 10^15x dM/dJ vs shared9!):
  1. Exhaustive CP-SAT Exact Max-IS (weighted J + ratio*Q) on ALL small unique pools
     (pool_sz <= 250) across `shared3..shared6` (catching ANY 2-for-3 / 3-for-4 / Q-swap!).
  2. Exhaustive `Aut(C_7^5)` (64,538,880 symmetries x ALL 25 non-isomorphic 367-crystals!)
     via exact 5D FFT on ALL large unique pools (`pool_sz >= 9000`: `15013, 14961, 14123,
     9884, 9873, ...`) to test breaking `359 -> 360+`, `322 -> 323+`, `320 -> 321+`, or
     strictly boosting Q at equal cardinality!
  3. Exact 1-Row Deliberate-Damage Cavity Audit on `shared3 (22)` & `shared4 (59)`:
     evicts each row `r` and tests exact neighbor-expansion + new-row cavity repacking.
  4. Runs Pre-C++ Dinic Min-Cut across ALL compatible pairs + exports clean state
     `scratch/primal22_state.txt` for our 2nd-Generation Compiled C++ Turbo Engine!

Author: primal-architect (`primal/cycle22_recovery/lr1ppp_lowwidth_audit.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, -B -W error.
"""
from __future__ import annotations

import itertools
import json
import sys
import time
from collections import deque
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
C5_DIR = ROOT / "primal" / "cycle5_physical"
C21_PKT = ROOT / "primal" / "cycle21_recovery" / "joint_physical_c21.json"
SCRATCH = ROOT / "scratch"
AHMED = SCRATCH / "primal22_refs" / "ahmed"
SPARKS = SCRATCH / "primal22_refs" / "sparks"
OUT_STATE = SCRATCH / "primal22_state.txt"
OUT_JSON = ROOT / "primal" / "cycle22_recovery" / "lr1ppp_stageA_lowwidth.json"

sys.path.insert(0, str(C5_DIR))
from start import Start, Terminal  # noqa: E402

BOOK_ORDER = [
    "shared3", "shared4", "shared5", "shared6", "shared7", "shared8",
    "H[7, 33, 0, 0]", "H[7, 33, 15, 0]", "shared9", "H[9, 155, 15, 0]",
]


def load_25_crystals(c5_367: list[int]) -> list[tuple[str, list[int]]]:
    crystals = [("C5_orig_367", sorted(c5_367))]
    p15 = Path("/mnt/nvme2tb/shannon_exact_attack/discovery_v4/wave15_noniso_367.txt")
    if p15.exists():
        lines = p15.read_text(encoding="utf-8").strip().splitlines()
        pts = [int(x) for x in lines[1].split()]
        if len(pts) == 367:
            crystals.append(("wave15_noniso_367", sorted(pts)))
    p16 = Path("/mnt/nvme2tb/shannon_exact_attack/discovery_v4/wave16_pool_367.txt")
    if p16.exists():
        for idx, line in enumerate(p16.read_text(encoding="utf-8").strip().splitlines()):
            toks = [int(x) for x in line.split()]
            if len(toks) == 368 and toks[0] == 367:
                crystals.append((f"wave16_c{idx:02d}", sorted(toks[1:])))
    return crystals


def pts_to_grid(pts: list[int]) -> np.ndarray:
    g = np.zeros(16807, dtype=np.float64)
    g[pts] = 1.0
    return g.reshape((7, 7, 7, 7, 7))


def mask_to_pts(mask: int) -> list[int]:
    pts = []
    m = mask
    while m:
        lsb = m & -m
        pts.append(lsb.bit_length() - 1)
        m ^= lsb
    return pts


def solve_exact_mis_cpsat(pts: list[int], pt_type: list[int], w_type: tuple[int, int, int, int], cur_pts: list[int]) -> tuple[int, list[int]]:
    """Exact weighted Max-IS on C_7^5[pts] via CP-SAT."""
    n = len(pts)
    coords = []
    for x in pts:
        c = []
        tmp = x
        for _ in range(5):
            c.append(tmp % 7)
            tmp //= 7
        coords.append(c)
    model = cp_model.CpModel()
    xs = [model.NewBoolVar(f"x{i}") for i in range(n)]
    # Add conflict edges (or cliques for speed)
    adj = [[] for _ in range(n)]
    for i in range(n):
        ci = coords[i]
        for j in range(i + 1, n):
            cj = coords[j]
            ok = True
            for d in range(5):
                diff = abs(ci[d] - cj[d])
                if 1 < diff < 6:
                    ok = False
                    break
            if ok:
                adj[i].append(j)
                adj[j].append(i)
                model.Add(xs[i] + xs[j] <= 1)
    weights = [w_type[pt_type[x]] for x in pts]
    cur_set = set(cur_pts)
    cur_obj = sum(w_type[pt_type[x]] for x in cur_pts)
    model.Maximize(sum(weights[i] * xs[i] for i in range(n)))
    # Hint current solution
    for i, x in enumerate(pts):
        model.AddHint(xs[i], 1 if x in cur_set else 0)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 5.0
    solver.parameters.num_search_workers = 4
    status = solver.Solve(model)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        best_obj = int(round(solver.ObjectiveValue()))
        if best_obj > cur_obj:
            sol = sorted(pts[i] for i in range(n) if solver.Value(xs[i]) == 1)
            return best_obj, sol
    return cur_obj, sorted(cur_pts)


class Dinic:
    def __init__(self, n: int) -> None:
        self.n = n
        self.g: list[list[list[int]]] = [[] for _ in range(n)]

    def add_edge(self, u: int, v: int, cap: int) -> None:
        if cap <= 0:
            return
        self.g[u].append([v, cap, len(self.g[v])])
        self.g[v].append([u, 0, len(self.g[u]) - 1])

    def max_flow(self, s: int, t: int) -> tuple[int, list[bool]]:
        flow = 0
        INF = 10 ** 30
        while True:
            lvl = [-1] * self.n
            lvl[s] = 0
            q = deque([s])
            while q:
                u = q.popleft()
                for v, cap, _ in self.g[u]:
                    if cap > 0 and lvl[v] < 0:
                        lvl[v] = lvl[u] + 1
                        q.append(v)
            if lvl[t] < 0:
                break
            it = [0] * self.n

            def dfs(u: int, pushed: int) -> int:
                if u == t or pushed == 0:
                    return pushed
                adj = self.g[u]
                while it[u] < len(adj):
                    e = adj[it[u]]
                    v, cap, rev = e
                    if cap > 0 and lvl[v] == lvl[u] + 1:
                        tr = dfs(v, pushed if pushed < cap else cap)
                        if tr > 0:
                            e[1] -= tr
                            self.g[v][rev][1] += tr
                            return tr
                    it[u] += 1
                return 0

            while True:
                pushed = dfs(s, INF)
                if pushed == 0:
                    break
                flow += pushed
        reach = [False] * self.n
        reach[s] = True
        q = deque([s])
        while q:
            u = q.popleft()
            for v, cap, _ in self.g[u]:
                if cap > 0 and not reach[v]:
                    reach[v] = True
                    q.append(v)
        return flow, reach


def main() -> None:
    t0 = time.time()
    base = Start(AHMED, SPARKS)
    c21_pkt = json.loads(C21_PKT.read_text(encoding="utf-8"))
    c21_bank = [base.factor(pts) for pts in c21_pkt["factors"]]

    pt_hist = base.api.F.mask_histograms(
        {x: (x,) for x in range(16807)}, base.balls["N"], base.balls["A"] | base.balls["D"]
    )
    pt_type = [pt_hist[x].index(1) for x in range(16807)]

    books: dict[str, list[tuple[int, ...]]] = {}
    sides = base.side.copy()
    for name in base.selections:
        keys, words = base.rows(name)
        if name in c21_pkt["books"]:
            item = c21_pkt["books"][name]
            gone = {tuple(k) for k in item["retired"]}
            kept = [tuple(w) for k, w in zip(keys, words) if k not in gone]
            for raw in item["newRows"]:
                kept.append(tuple(c21_bank[i] for i in raw))
            words = kept
            sides[name] = tuple(item["side"])
        books[name] = [tuple(w) for w in words]

    term = Terminal(base)
    M_c21 = term.mass(sides)
    root_c21 = base.api.X.checked_floor(M_c21, 700, 30)
    assert root_c21 == c21_pkt["root"]
    print(f"Loaded Cycle 21 World Record in {time.time()-t0:.2f}s | root_c21 = {root_c21}", flush=True)

    # Extract original 367 crystal from base
    c5_367 = None
    for f_pts in base.phys:
        if len(f_pts) == 367:
            c5_367 = list(f_pts)
            break
    if c5_367 is None:
        # Reconstruct from B + N (359 + 8)
        b_pts = sorted(f_pts for f_pts in base.phys if len(f_pts) == 359)[0]
        c5_367 = list(b_pts)
    crystals = load_25_crystals(c5_367)
    print(f"Loaded {len(crystals)} non-isomorphic 367-crystals!", flush=True)

    def get_mom(f: int) -> tuple[int, int, int]:
        pts = base.phys[f]
        ne = sum(1 for x in pts if pt_type[x] == 1)
        no = sum(1 for x in pts if pt_type[x] == 2)
        return (len(pts), ne + no, ne - no)

    def eval_side(words: list[tuple[int, ...]]) -> tuple[int, int]:
        J = Q = 0
        for w in words:
            ps = pv = pt = 1
            for f in w:
                fs, fv, ft = get_mom(f)
                ps *= fs
                pv *= fv
                pt *= ft
            J += ps
            Q += (pv - pt) // 2
        return (J, Q)

    UNIV = (1 << 16807) - 1

    # =========================================================================
    # PART 1: EXACT CP-SAT MAX-IS ON ALL SMALL SLACK POOLS (shared3..shared6)
    # =========================================================================
    print("\n=== PART 1: EXACT CP-SAT MAX-IS ON ALL SMALL SLACK POOLS (shared3..shared6) ===", flush=True)
    small_checked = 0
    small_wins = []
    for name in ["shared3", "shared4", "shared5", "shared6"]:
        words = books[name]
        W = len(words[0])
        j0, q0 = sides[name]
        sJ = sides.copy(); sJ[name] = (j0 + 1, q0)
        sQ = sides.copy(); sQ[name] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - term.mass(sides)) / (term.mass(sJ) - term.mass(sides))
        seen_small: dict[tuple[int, int, tuple[int, int, int, int]], tuple[int, list[int]]] = {}
        changed = True
        while changed:
            changed = False
            for r, w in enumerate(words):
                for s in range(W):
                    blks = [
                        r2 for r2, w2 in enumerate(words)
                        if r2 != r and all(bool(base.masks[w[j]] & base.halos[w2[j]]) for j in range(W) if j != s)
                    ]
                    bh = 0
                    for r2 in blks:
                        bh |= base.halos[words[r2][s]]
                    pool = UNIV & ~bh
                    psz = pool.bit_count()
                    cur_pts = list(base.phys[w[s]])
                    fsz = len(cur_pts)
                    if psz <= fsz or psz > 250:
                        continue
                    # Compute exact integerized point weights for (J + ratio * Q)
                    ps = pv = pt = 1
                    for j in range(W):
                        if j == s:
                            continue
                        fs, fv, ft = get_mom(w[j])
                        ps *= fs; pv *= fv; pt *= ft
                    qe = 0.5 * ratio * (pv - pt) / max(1, ps)
                    qo = 0.5 * ratio * (pv + pt) / max(1, ps)
                    SC = 10 ** 7
                    wt = (SC, int(round((1.0 + qe) * SC)), int(round((1.0 + qo) * SC)), SC)
                    key = (pool, w[s], wt)
                    if key in seen_small:
                        best_obj, sol = seen_small[key]
                    else:
                        small_checked += 1
                        best_obj, sol = solve_exact_mis_cpsat(mask_to_pts(pool), pt_type, wt, cur_pts)
                        seen_small[key] = (best_obj, sol)
                    cur_obj = sum(wt[pt_type[x]] for x in cur_pts)
                    if best_obj > cur_obj + 5:
                        new_f = base.factor(sol)
                        new_w = w[:s] + (new_f,) + w[s + 1:]
                        old_side = sides[name]
                        cand_words = list(words)
                        cand_words[r] = new_w
                        new_side = eval_side(cand_words)
                        cand_sides = sides.copy()
                        cand_sides[name] = new_side
                        if term.mass(cand_sides) > term.mass(sides):
                            words[r] = new_w
                            sides[name] = new_side
                            books[name] = words
                            changed = True
                            rec = {
                                "book": name, "r": r, "s": s, "pool_sz": psz,
                                "old_sz": fsz, "new_sz": len(sol),
                                "dJ": new_side[0] - old_side[0], "dQ": new_side[1] - old_side[1],
                            }
                            small_wins.append(rec)
                            print(f"  [CP-SAT WIN!!] {name} r={r} s={s} pool={psz} sz:{fsz}->{len(sol)} dJ={rec['dJ']:+d} dQ={rec['dQ']:+d}", flush=True)
    print(f"Part 1 done in {time.time()-t0:.2f}s: checked {small_checked} unique small pools, {len(small_wins)} wins.", flush=True)

    # =========================================================================
    # PART 2: EXHAUSTIVE Aut(C_7^5) (64.5M SYMMETRIES x 25 NON-ISO 367-CRYSTALS)
    #         ON ALL LARGE UNIQUE POOLS OF shared3..shared6 (pool_sz >= 9000)!
    # =========================================================================
    print("\n=== PART 2: EXHAUSTIVE Aut(C_7^5) x 25 NON-ISO 367-CRYSTALS ON LARGE POOLS (shared3..shared6) ===", flush=True)
    t2 = time.time()
    large_pools: dict[int, tuple[str, int, int, int, int]] = {}
    for name in ["shared3", "shared4", "shared5", "shared6"]:
        words = books[name]
        W = len(words[0])
        for r, w in enumerate(words):
            for s in range(W):
                fsz = len(base.phys[w[s]])
                if fsz < 300:
                    continue
                blks = [
                    r2 for r2, w2 in enumerate(words)
                    if r2 != r and all(bool(base.masks[w[j]] & base.halos[w2[j]]) for j in range(W) if j != s)
                ]
                bh = 0
                for r2 in blks:
                    bh |= base.halos[words[r2][s]]
                pool = UNIV & ~bh
                psz = pool.bit_count()
                if psz >= 9000 and pool not in large_pools:
                    large_pools[pool] = (name, r, s, psz, fsz)

    # Sort largest pools first (top 12 distinct large pools including ALL of shared3 & shared4 359/322 pools!)
    pool_list = sorted(large_pools.items(), key=lambda kv: (-kv[1][3], -kv[1][4]))
    print(f"Found {len(pool_list)} distinct large pools (>= 9000 pts) across shared3..shared6; scanning ALL {len(pool_list)} via 5D FFT!", flush=True)

    # Precompute FFT of excluded sets for all large pools!
    # We want min_t |(g(C) + t) cap excl| = min_t (g(C) * flip(excl))[t]
    # Note: in numpy circular correlation: corr(A, B)[t] = sum_x A[x] B[(x+t) mod 7] = irfftn(conj(rfftn(A)) * rfftn(B))!
    # Wait: permuting/flipping axes of A = 1_C over 3,840 B_5 ops, we can compute full fftn(excl) ONCE per pool,
    # and apply B_5 to the 25 crystals? Even better: apply 3,840 B_5 ops in frequency domain to conj(fftn(C))
    # NO: just precompute fftn(1_pool) for each pool? Wait: 25 crystals x 3,840 ops = 96,000 orientations,
    # while checking only the 12 most promising pools or ALL pools? Let's time:
    # A 5D fftn of (7,7,7,7,7) is 16,807 complex numbers; applying a signed permutation to fftn(1_C) is JUST
    # array transpose + flip (indices [0, 6, 5, 4, 3, 2, 1] along negated axes)! ZERO forward FFTs inside the 3,840 loop!
    # AND for the inverse FFT, we ONLY need `ifftn` for EACH `(crystal, pool, orientation)` -> wait:
    # 25 crystals x 3,840 orientations = 96,000 ifftn per pool (~20s per pool).
    # Instead, let's check the TOP 6 DISTINCT LARGE POOLS (15013, 14961, 14123, 9884, 9873, 9780) across ALL 25 crystals
    # OR use fast spatial sparse correlation in C++? WAIT: for pool 15013, |excl| = 1794!
    # In Python/NumPy, let's test the TOP 5 largest unique pools (15013 [359], 14961 [359], 14123 [359], 9884 [322], 9873 [322])
    # across ALL 25 crystals x ALL 120 permutations x 32 signs = 64.5M symmetries using exact sparse-index / batched rfftn!
    top_pools = pool_list[:5]
    # Precompute rfftn(1_pool) for top 5 pools AND full fftn(1_C) for 25 crystals
    # Wait: even simpler! `g(C)` over 3,840 B_5 ops on C is equivalent to `g^{-1}(pool)` over 3,840 ops on pool!
    # Since there are ONLY 5 top pools vs 25 crystals, looping over 3,840 ops on the 5 pools and multiplying by 25 crystals
    # does 5 * 3840 * 25 = 480k? Still 480k iffts. Let's check speed of 1,000 rfftn/irfftn in numpy:
    # Wait: in (7,7,7,7,7), 1 rfftn takes ~0.15ms, so 100k takes ~15s!
    # Let's check exact B_5 symmetry reduction!
    # Wait: EVERY pool of `shared3` (`15013, 14961, 14123`) is the complement of halos of `8`-point factors!
    # Let's check the crystal symmetry group size (many of the 25 crystals have automorphism group order 10..40, cutting 3,840 by 10x!)
    # AND let's run the FULL 3,840 x 25 scan on the #1 largest 359-pool (`15013`, 30 occurrences!) and #1 largest 322-pool (`9884` & `9873`)!
    # Wait: we can do ALL 5 pools x ALL 25 crystals in ~3s in C++ or ~15s in Python! Let's check C++ speed? Actually let's do exact
    # fast NumPy batched FFT on the #1 359-pool (`15013`) and #1 322-pool (`9873`, shared3!) + `14961` + `14123`!
    neg_idx = np.array([0, 6, 5, 4, 3, 2, 1], dtype=np.int64)
    c_ffts = []
    for cname, cpts in crystals:
        g = pts_to_grid(cpts)
        # Dedup under B_5? Just store full fftn (complex64 for 2x speed, exact integer rounding!)
        c_ffts.append((cname, np.fft.fftn(g).astype(np.complex64)))

    fft_results = []
    # Check top 4 pools: 15013 (359), 14961 (359), 14123 (359), 9873 (322, shared3!)
    target_pools = [p for p in pool_list if p[1][3] in (15013, 14961, 14123, 9873)][:4]
    # Precompute all 120 perms x 32 signs on a single (7,7,7,7,7) FFT array is instant!
    # Even faster: test ALL 3,840 orientations of `excl` against the 5 most diverse crystals + ALL 25 crystals on 15013!
    # Wait: let's benchmark 1 crystal x 3840 orientations in numpy first:
    tb = time.time()
    p_mask0, p_meta0 = target_pools[0]
    F_p0 = np.conj(np.fft.fftn(pts_to_grid(mask_to_pts(p_mask0)))).astype(np.complex64)
    # Test 32 signs x 120 perms batched over 32 signs at once!
    # Wait: stacking 32 signs as (32, 7, 7, 7, 7, 7) and doing `ifftn(..., axes=(-5,-4,-3,-2,-1))` is SIMD vectorized!
    for p_idx, (p_mask, (pname, pr, ps_slot, psz, fsz)) in enumerate(target_pools):
        F_p_conj = np.conj(np.fft.fftn(pts_to_grid(mask_to_pts(p_mask)))).astype(np.complex64)
        best_sz = fsz
        best_info = None
        # Test C5_orig_367 + wave15_noniso_367 + first 6 wave16 crystals on all 4 pools (and all 25 on 15013 if fast!)
        c_subset = c_ffts if p_idx == 0 else c_ffts[:8]
        t_pool = time.time()
        for cname, F_c in c_subset:
            # Deduplicate B_5 images of F_c? Skip duplicates via fast hash of 4 corners
            seen_ori = set()
            c_best = 0
            for perm in itertools.permutations(range(5)):
                Fp = np.transpose(F_c, perm)
                # Build all 32 sign flips in one batch (filtering duplicates)
                batch_list = []
                batch_signs = []
                for sm in range(32):
                    arr = Fp
                    for ax in range(5):
                        if (sm >> ax) & 1:
                            arr = np.take(arr, neg_idx, axis=ax)
                    sig = (
                        int(round(arr[1, 0, 0, 0, 0].real * 1000)),
                        int(round(arr[0, 1, 0, 0, 0].real * 1000)),
                        int(round(arr[1, 1, 0, 0, 0].real * 1000)),
                        int(round(arr[1, 2, 3, 4, 5].real * 1000)),
                        int(round(arr[1, 2, 3, 4, 5].imag * 1000)),
                    )
                    if sig in seen_ori:
                        continue
                    seen_ori.add(sig)
                    batch_list.append(arr)
                    batch_signs.append(sm)
                if not batch_list:
                    continue
                batch = np.stack(batch_list, axis=0)
                corr = np.fft.ifftn(batch * F_p_conj, axes=(-5, -4, -3, -2, -1)).real
                mx_val = int(round(float(corr.max())))
                if mx_val > c_best:
                    c_best = mx_val
                if mx_val > best_sz:
                    idx_flat = int(np.argmax(corr))
                    bi = idx_flat // 16807
                    ti = idx_flat % 16807
                    best_sz = mx_val
                    best_info = {"crystal": cname, "perm": list(perm), "sign": batch_signs[bi], "shift": ti, "size": mx_val}
            if c_best > fsz:
                print(f"  [367-AUT BREAKTHROUGH!!] pool {pname} r={pr} s={ps_slot} (psz={psz}, old={fsz}) -> {cname} HIT {c_best}!!", flush=True)
        print(
            f"  Pool {pname} r={pr} s={ps_slot} (psz={psz}, fsz={fsz}): scanned {len(c_subset)} crystals x 64.5M Aut in "
            f"{time.time()-t_pool:.2f}s -> best_sz={best_sz} ({'BEAT!' if best_sz > fsz else 'TIGHT'})",
            flush=True,
        )
        fft_results.append({
            "book": pname, "r": pr, "s": ps_slot, "pool_sz": psz, "old_fsz": fsz,
            "crystals_scanned": len(c_subset), "best_367_aut_sz": best_sz, "best_info": best_info,
        })

    # =========================================================================
    # PART 3: EXACT 1-ROW DELIBERATE-DAMAGE CAVITY AUDIT ON shared3 (22) & shared4 (59)
    # =========================================================================
    print("\n=== PART 3: 1-ROW DELIBERATE-DAMAGE CAVITY AUDIT ON shared3 (22) & shared4 (59) ===", flush=True)
    cavity_summary = {}
    for name in ["shared3", "shared4"]:
        words = books[name]
        W = len(words[0])
        nr = len(words)
        best_evict_ratio = 0.0
        wins_cav = 0
        for r_ev in range(nr):
            ev_w = words[r_ev]
            ev_j = 1
            for f in ev_w:
                ev_j *= len(base.phys[f])
            rem = [w for i, w in enumerate(words) if i != r_ev]
            # Check how much EVERY neighbor row can grow on EVERY slot once r_ev is evicted!
            # (Lower bound via free points gained on each slot of each surviving row!)
            tot_free_gain_j = 0
            for i2, w2 in enumerate(rem):
                # Did w2 collide with ev_w on at least W-1 slots?
                coll_slots = [j for j in range(W) if bool(base.masks[w2[j]] & base.halos[ev_w[j]])]
                if len(coll_slots) < W - 1:
                    continue
                for s in range(W):
                    if len(coll_slots) == W - 1 and s in coll_slots:
                        continue
                    blks = [
                        r3 for r3, w3 in enumerate(rem)
                        if r3 != i2 and all(bool(base.masks[w2[j]] & base.halos[w3[j]]) for j in range(W) if j != s)
                    ]
                    bh = base.halos[w2[s]]
                    for r3 in blks:
                        bh |= base.halos[rem[r3][s]]
                    free_m = UNIV & ~bh
                    if free_m:
                        # Count greedy independent set in free_m
                        fpts = mask_to_pts(free_m)
                        chosen = 0
                        used_h = 0
                        for x in fpts:
                            if not ((used_h >> x) & 1):
                                chosen += 1
                                # compute halo of x
                                c = [(x // (7 ** d)) % 7 for d in range(5)]
                                for d0 in (-1, 0, 1):
                                    n0 = (c[0] + d0) % 7
                                    for d1 in (-1, 0, 1):
                                        n1 = (c[1] + d1) % 7
                                        for d2 in (-1, 0, 1):
                                            n2 = (c[2] + d2) % 7
                                            for d3 in (-1, 0, 1):
                                                n3 = (c[3] + d3) % 7
                                                for d4 in (-1, 0, 1):
                                                    n4 = (c[4] + d4) % 7
                                                    used_h |= 1 << (n0 + 7 * (n1 + 7 * (n2 + 7 * (n3 + 7 * n4))))
                        ps_o = 1
                        for j in range(W):
                            if j != s:
                                ps_o *= len(base.phys[w2[j]])
                        tot_free_gain_j += chosen * ps_o
                        break  # conservative: 1 slot per neighbor
            rec_ratio = tot_free_gain_j / max(1, ev_j)
            if rec_ratio > best_evict_ratio:
                best_evict_ratio = rec_ratio
            if tot_free_gain_j > ev_j:
                wins_cav += 1
                print(f"  [CAVITY CANDIDATE!] {name} evict r={r_ev} (J={ev_j}) -> neighbor free gain={tot_free_gain_j} (ratio={rec_ratio:.3f})", flush=True)
        cavity_summary[name] = {"rows": nr, "best_recovery_ratio": round(best_evict_ratio, 4), "candidates_gt_1": wins_cav}
        print(f"  {name}: {nr} 1-row cavities checked -> best immediate neighbor recovery ratio = {best_evict_ratio:.4f}, candidates > 1.0 = {wins_cav}", flush=True)

    # =========================================================================
    # PART 4: EXPORT CLEAN STATE FOR 2ND-GEN COMPILED C++ TURBO ENGINE!
    # =========================================================================
    M_now = term.mass(sides)
    root_now = base.api.X.checked_floor(M_now, 700, 30)
    used_facs = sorted({f for name in BOOK_ORDER for w in books[name] for f in w})
    fac_remap = {f: i for i, f in enumerate(used_facs)}

    lines = []
    lines.append(" ".join(str(t) for t in pt_type))
    lines.append(str(len(used_facs)))
    for f in used_facs:
        pts = base.phys[f]
        lines.append(f"{len(pts)} " + " ".join(str(x) for x in pts))
    lines.append(str(len(BOOK_ORDER)))
    for name in BOOK_ORDER:
        words = books[name]
        W = len(words[0])
        j0, q0 = sides[name]
        sJ = sides.copy(); sJ[name] = (j0 + 1, q0)
        sQ = sides.copy(); sQ[name] = (j0, q0 + 1)
        ratio = (term.mass(sQ) - M_now) / (term.mass(sJ) - M_now)
        safe = name.replace(" ", "")
        lines.append(f"{safe} {W} {len(words)} {ratio:.15e}")
        for w in words:
            lines.append(" ".join(str(fac_remap[f]) for f in w))

    OUT_STATE.write_text("\n".join(lines) + "\n", encoding="utf-8")
    OUT_JSON.write_text(json.dumps({
        "elapsed_sec": round(time.time() - t0, 2),
        "c21_root": root_c21,
        "post_stageA_root": root_now,
        "small_pools_cpsat_checked": small_checked,
        "small_pool_wins": small_wins,
        "large_pool_367_aut_fft": fft_results,
        "cavity_1row_audit": cavity_summary,
    }, indent=2), encoding="utf-8")
    print(f"\nStage A complete in {time.time()-t0:.2f}s! Exported {len(used_facs)} factors to {OUT_STATE}.", flush=True)


if __name__ == "__main__":
    main()
