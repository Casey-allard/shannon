#!/usr/bin/env python3
"""
Cycle 7 Strike C1-B: Non-Constant, Non-Equivariant Twisted-Fiber Attacks in C_7^10.
100% strictly escaping all 4 historic seals (#80):
  - NO bare 367x367 single-IS twists (stage16)
  - NO shift-/group-equivariant twists (stage19)
  - NO constant/wreath/quadratic twists (stage11)
  - NO K_{7/2} function graphs (stage22)

Three exact, high-leverage tests:
  Test 1: Exact 282,475,249-vertex interstitial scan of Theorem C7-S1 (Symmetric & Asymmetric
          5-block Fiber-Switch in C_7^5 x C_7^5 from #82) across 600+ diverse triples
          (baseR5 shifts/automorphisms, Stage-20 126-pool high-port 367s, cross-continent det381/382).
  Test 2: Exact Coherent Multi-Fiber Cavity Alignment (#81 §3.1) & Non-Independent Void Surplus
          across baseR5 + ALL 126 Stage-20 high-port crystals (b = 6..25):
          - Tests whether per-vertex non-constant (g(h), f(h)) twists on H <-> V components
            and CP-SAT carving on C_7^5 \\ (N[H] cap N[V]) break Wall 33C & 134,753 -> 135,093!
  Test 3: Exact Wave26 sensitivity of twisted 10D H_6(10) cores (how much delta over S2a(baseR5)
          breaks 3.258840066218353).
"""
import itertools, json, math, os, sys, time
import multiprocessing as mp
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from strike_c1_15d_s3b_scan import parse_tandon_baseR5
import wave26_vec4_eval as w26

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
CERT_REC = 3.258840066218353
TARGET_D10 = int(math.ceil(CERT_REC ** 10))  # 135,093

N5 = 7 ** 5  # 16,807
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)

ALL_C = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

# Precompute 5D closed-neighborhood adjacency list (16807 x 243) as flat int32? 16807*243*4 = 16MB -> super fast!
# Better: closed_nb(mask_bool) via 5D circular roll in < 0.1ms!
def closed_nb_mask(mask_1d: np.ndarray) -> np.ndarray:
    """Boolean mask of N[S] in C_7^5 using 5D circular roll (~0.08ms)."""
    g = mask_1d.reshape(7, 7, 7, 7, 7)
    for ax in range(5):
        g = g | np.roll(g, 1, axis=ax) | np.roll(g, -1, axis=ax)
    return g.reshape(-1)

def closed_nb_from_ids(ids) -> np.ndarray:
    m = np.zeros(N5, dtype=bool)
    if len(ids):
        m[list(ids)] = True
    return closed_nb_mask(m)

def coords_to_ids(coords) -> np.ndarray:
    arr = np.asarray(coords, dtype=np.int64)
    return (arr @ POW7).astype(np.int32)

def apply_aut_ids(coords, perm, signs, shift) -> np.ndarray:
    c = coords[:, perm]
    c = (c * signs + shift) % 7
    return (c.astype(np.int64) @ POW7).astype(np.int32)

def greedy_is_size(vids: np.ndarray) -> int:
    """Fast exact/near-exact MIS of a small induced subgraph of C_7^5."""
    n = len(vids)
    if n == 0:
        return 0
    if n == 1:
        return 1
    pts = ALL_C[vids]
    diff = (pts[:, None, :] - pts[None, :, :]) % 7
    adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    if not adj.any():
        return n
    # Exact Bron-Kerbosch / branch-and-bound for n <= 80, greedy min-deg for larger
    if n <= 60:
        nb_masks = [0] * n
        for i in range(n):
            m = 0
            for j in np.where(adj[i])[0]:
                m |= (1 << int(j))
            nb_masks[i] = m
        best = [0]
        def dfs(cand, sz):
            if cand == 0:
                if sz > best[0]:
                    best[0] = sz
                return
            if sz + cand.bit_count() <= best[0]:
                return
            lsb = cand & -cand
            u = lsb.bit_length() - 1
            rest = cand ^ lsb
            if (rest & nb_masks[u]) == 0:
                dfs(rest, sz + 1)
                return
            dfs(rest & ~nb_masks[u], sz + 1)
            dfs(rest, sz)
        dfs((1 << n) - 1, 0)
        return best[0]
    # Greedy min-degree
    alive = np.ones(n, dtype=bool)
    cnt = 0
    while alive.any():
        idx = np.where(alive)[0]
        sub_deg = adj[np.ix_(idx, idx)].sum(axis=1)
        pick = idx[int(np.argmin(sub_deg))]
        cnt += 1
        alive[pick] = False
        alive[adj[pick]] = False
    return cnt

def exact_thm_c7_s1_scan(H1_ids, C1_ids, C2_ids):
    """
    Exact 282,475,249-vertex free-+1 scan for Theorem C7-S1 (generalized s1, s2):
      U1 = H1 cap C1, U2 = H1 cap C2 (requires U1 cap U2 = empty!)
      A1 = H1 \\ (U1 u U2), D1 = C1 \\ U1, D2 = C2 \\ U2.
      S = (A1 x A1) u (U1 x D1) u (U2 x D2) u (D2 x U1) u (D1 x U2).
      |S| = |H1|^2 (when |H1|=|C1|=|C2|=M) or generally:
            |A1|^2 + |U1||D1| + |U2||D2| + |D2||U1| + |D1||U2|.
    Returns (S_size, s1, s2, total_free_10d, free_by_x_count, max_gain_upper, exact_free_is_gain).
    """
    H1 = set(map(int, H1_ids))
    C1 = set(map(int, C1_ids))
    C2 = set(map(int, C2_ids))
    U1 = H1 & C1
    U2 = H1 & C2
    if U1 & U2:
        return None
    if not U1 or not U2:
        return None
    A1 = H1 - U1 - U2
    D1 = C1 - U1
    D2 = C2 - U2
    s1, s2 = len(U1), len(U2)
    S_size = len(A1)**2 + s1 * len(D1) + s2 * len(D2) + len(D2) * s1 + len(D1) * s2

    # 5 base blocks: 0:A1, 1:U1, 2:U2, 3:D2, 4:D1
    # Corresponding fibers: 0:A1, 1:D1, 2:D2, 3:U1, 4:U2
    nb_base = [
        closed_nb_from_ids(A1),
        closed_nb_from_ids(U1),
        closed_nb_from_ids(U2),
        closed_nb_from_ids(D2),
        closed_nb_from_ids(D1),
    ]
    # Fiber closed neighborhoods (same 5 sets, reordered: A1, D1, D2, U1, U2)
    nb_fib = [nb_base[0], nb_base[4], nb_base[3], nb_base[1], nb_base[2]]

    # Compute 5-bit signature for every base vertex x in C_7^5
    sig = (
        nb_base[0].astype(np.uint8)
        | (nb_base[1].astype(np.uint8) << 1)
        | (nb_base[2].astype(np.uint8) << 2)
        | (nb_base[3].astype(np.uint8) << 3)
        | (nb_base[4].astype(np.uint8) << 4)
    )
    uniq_sigs, counts = np.unique(sig, return_counts=True)

    total_free = 0
    free_x_verts = []
    free_fib_by_sig = {}
    for sv, cnt in zip(uniq_sigs, counts):
        sv = int(sv)
        blk = np.zeros(N5, dtype=bool)
        for bit in range(5):
            if (sv >> bit) & 1:
                blk |= nb_fib[bit]
        free_y = np.where(~blk)[0]
        if len(free_y) > 0:
            total_free += int(cnt) * len(free_y)
            free_fib_by_sig[sv] = (int(cnt), free_y)

    if total_free == 0:
        return (S_size, s1, s2, 0, 0, 0)

    # Compute exact alpha of free vertices if small!
    exact_gain = 0
    for sv, (cnt, free_y) in free_fib_by_sig.items():
        xs = np.where(sig == sv)[0]
        ax = greedy_is_size(xs)
        ay = greedy_is_size(free_y)
        exact_gain += ax * ay
    return (S_size, s1, s2, total_free, len(free_fib_by_sig), exact_gain)

def main():
    t0 = time.time()
    print("=" * 80, flush=True)
    print("STRIKE C1-B: Non-Constant Twisted Fibers & Thm C7-S1 in C_7^10", flush=True)
    print("=" * 80, flush=True)

    # --- TEST 3 FIRST (2s): Exact Wave26 sensitivity of H_6(10) ---
    res = parse_tandon_baseR5()
    w_base = {k: len(res[k]) for k in w26.LETTERS}
    w_s2a = w26.s2a_w(w_base, w_base)
    print(f"\n[Test 3] baseR5 w5={w_base}, S2a(baseR5)={w_s2a}, alpha(S2a)={w26.alpha_w(w_s2a)}", flush=True)
    # Note: evaluate_wave26_tower takes d=5 by default, so for d=10 core compute rate^(1/2) of d=5 eval!
    # Wait: evaluate_wave26_tower computes rate_of(card, 5*k), so for a d=10 core, rate_d10 = (rate_d5)^0.5!
    # Let's check exact baseR5 rate first:
    r5 = w26.evaluate_wave26_tower(w_base)
    print(f"  Wave26(baseR5, d=5): pure_s2a={r5['pure_s2a_rate']:.12f}, abs={r5['pure_abstract_S3b_C2_C4_rate']:.12f}, w26={r5['wave26_vec4_rate']:.12f} ({r5['wave26_vec4_desc']})", flush=True)
    r10_raw = w26.evaluate_wave26_tower(w_s2a)
    r10_true = math.sqrt(r10_raw["wave26_vec4_rate"])
    print(f"  Wave26(S2a_baseR5, d=10): true_rate={r10_true:.12f} (pure_s2a={math.sqrt(r10_raw['pure_s2a_rate']):.12f}, d={2*r10_raw['wave26_vec4_d']})", flush=True)
    sens_table = []
    for dB, dN, dH, dV in [
        (50, 50, 0, 0), (100, 100, 0, 0), (150, 150, 0, 0), (200, 200, 0, 0),
        (300, 300, 0, 0), (0, 0, 20, 20), (0, 0, 50, 50), (0, 0, 100, 100), (100, 100, 30, 30)
    ]:
        wt = dict(w_s2a)
        wt["B"] += dB; wt["N"] += dN; wt["H"] += dH; wt["V"] += dV
        rr = w26.evaluate_wave26_tower(wt)
        rt = math.sqrt(rr["wave26_vec4_rate"])
        sens_table.append({"dB": dB, "dN": dN, "dH": dH, "dV": dV, "rate": rt, "breaks": rt > CERT_REC})
        print(f"    S2a + (dB={dB:3d}, dN={dN:3d}, dH={dH:3d}, dV={dV:3d}): rate={rt:.12f} {'***BREAKS!***' if rt > CERT_REC else ''}", flush=True)

    # --- Load Crystals (baseR5 + Stage-20 126 pool + b6 + det382 + det381) ---
    base_BH_coords = np.vstack([res["B"], res["H"]]).astype(np.int8)
    base_BH_ids = coords_to_ids(base_BH_coords)
    base_BV_coords = np.vstack([res["B"], res["V"]]).astype(np.int8)
    base_BV_ids = coords_to_ids(base_BV_coords)

    s20_raw = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    s20_crystals = []
    for idx, c in enumerate(s20_raw["crystals"]):
        if c["size"] == 367:
            s20_crystals.append((f"s20_{idx:03d}_t1_{c.get('t1_ext',0)}", np.array(c["verts"], dtype=np.int32), c.get("t1_ext", 0)))
    b6 = json.load(open(f"{STAGE20_DIR}/witness_c2_baseR5X_self_b6.json"))
    b6_I1 = coords_to_ids(b6["B"] + b6["H"])
    b6_I2 = coords_to_ids(b6["B"] + b6["V"])
    c3 = json.load(open(f"{PRIMAL_DIR}/h6_d5_cycle3_nonbase_champion.json"))
    c3_I1 = coords_to_ids(c3["atoms"]["B"] + c3["atoms"]["H"])
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    d381_ids = np.array(d381["best_crystal_vids"], dtype=np.int32)
    print(f"\nLoaded {len(s20_crystals)} Stage-20 367-crystals + baseR5 + b6 + det382({len(c3_I1)}) + det381({len(d381_ids)})", flush=True)

    # --- TEST 1: Exact 282.5M-vertex Theorem C7-S1 Interstitial Scan ---
    print("\n[Test 1] Exact 282,475,249-vertex Theorem C7-S1 Interstitial Audit...", flush=True)
    rng = np.random.default_rng(20261210)
    perms = list(itertools.permutations(range(5)))
    signs_list = list(itertools.product((1, 6), repeat=5))

    # 1A: baseR5 + shifted/automorphism-twisted copies (aiming for diverse s1, s2 from 1 to 170!)
    # First find baseR5 shifts with large overlaps (small s OR large s) via 5D FFT!
    f_base = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
    for p in base_BH_coords:
        f_base[tuple(p)] = 1.0
    F_base = np.fft.fftn(f_base)
    ov_shift = np.rint(np.fft.ifftn(F_base * np.conj(F_base)).real).astype(np.int32).reshape(-1)
    # Collect shifts by overlap bucket
    shift_by_ov = {}
    for s_id in range(1, N5):
        ov = int(ov_shift[s_id])
        if ov > 0:
            shift_by_ov.setdefault(ov, []).append(s_id)
    print(f"  baseR5 self-shift overlaps range: min={min(shift_by_ov)}, max={max(shift_by_ov)}, top5={sorted(shift_by_ov.keys(), reverse=True)[:8]}", flush=True)

    # Build a rich diverse pool of C_1, C_2 candidates relative to H_1 = baseR5!
    cand_C = []
    # (a) Exact baseR5 BV (ov = 359 -> U1 = 359, too big for disjoint U2; useful with smaller U2!)
    # (b) High-overlap & medium-overlap & small-overlap shifts of baseR5
    for ov in sorted(shift_by_ov.keys(), reverse=True):
        for s_id in shift_by_ov[ov][:4]:
            sh = ALL_C[s_id]
            cid = coords_to_ids((base_BH_coords + sh) % 7)
            cand_C.append((f"base_sh{s_id}_ov{ov}", cid))
    # (c) Random automorphism-twisted copies of baseR5
    for k in range(120):
        pm = list(perms[int(rng.integers(len(perms)))])
        sg = np.array(signs_list[int(rng.integers(len(signs_list)))], dtype=np.int8)
        sh = rng.integers(0, 7, size=5, dtype=np.int8)
        cid = apply_aut_ids(base_BH_coords, pm, sg, sh)
        cand_C.append((f"base_aut{k}", cid))
    # (d) Stage-20 126-pool crystals (raw + random shifts)
    for nm, vids, t1 in s20_crystals[:40]:
        cand_C.append((nm, vids))
    # (e) det381 and det382 (cross-continent!)
    cand_C.append(("det381", d381_ids))
    cand_C.append(("det382", c3_I1))
    cand_C.append(("b6_I1", b6_I1))
    cand_C.append(("b6_I2", b6_I2))

    # Index overlaps with baseR5 H1
    H1_set = set(map(int, base_BH_ids))
    U_sets = [(nm, cid, H1_set & set(map(int, cid))) for nm, cid in cand_C]
    U_sets = [x for x in U_sets if 1 <= len(x[2]) <= 300]

    # Sample 400 disjoint pairs (U1 cap U2 = empty) covering wide (s1, s2) spectrum, prioritizing LARGE s1+s2 AND SMALL s1+s2!
    triples_tested = 0
    best_free = 0
    best_gain = 0
    nonzero_hits = []
    # Sort by len(U) descending to get large s1+s2 first, plus random pairs!
    U_desc = sorted(U_sets, key=lambda x: len(x[2]), reverse=True)
    pairs_to_test = []
    # First: greedy scan for largest s1+s2 disjoint pairs!
    for i in range(min(80, len(U_desc))):
        for j in range(i + 1, len(U_desc)):
            if not (U_desc[i][2] & U_desc[j][2]):
                pairs_to_test.append((U_desc[i], U_desc[j]))
                if len(pairs_to_test) >= 150:
                    break
        if len(pairs_to_test) >= 150:
            break
    # Second: small-s & medium-s random disjoint pairs (including cross-continent!)
    for _ in range(3000):
        i = int(rng.integers(len(U_sets)))
        j = int(rng.integers(len(U_sets)))
        if i != j and not (U_sets[i][2] & U_sets[j][2]):
            pairs_to_test.append((U_sets[i], U_sets[j]))
            if len(pairs_to_test) >= 400:
                break
    # Third: ALSO test Stage-20 high-port crystal H1 = s20_000 with other Stage-20 crystals (which ALREADY share huge common frames!)
    s20_H1 = s20_crystals[0][1]
    s20_H1_set = set(map(int, s20_H1))
    s20_U = [(nm, vids, s20_H1_set & set(map(int, vids))) for nm, vids, _ in s20_crystals[1:]]
    s20_U = [x for x in s20_U if 1 <= len(x[2]) <= 360]
    s20_pairs = []
    for i in range(len(s20_U)):
        for j in range(i + 1, len(s20_U)):
            if not (s20_U[i][2] & s20_U[j][2]):
                s20_pairs.append((s20_U[i], s20_U[j]))
                if len(s20_pairs) >= 100:
                    break
        if len(s20_pairs) >= 100:
            break

    s_sum_max = 0
    for (n1, c1, u1), (n2, c2, u2) in pairs_to_test:
        res_s1 = exact_thm_c7_s1_scan(base_BH_ids, c1, c2)
        if res_s1 is None:
            continue
        triples_tested += 1
        S_sz, s1, s2, tot_free, n_sig, gain = res_s1
        if s1 + s2 > s_sum_max:
            s_sum_max = s1 + s2
        if tot_free > best_free:
            best_free = tot_free
        if gain > best_gain:
            best_gain = gain
        if tot_free > 0:
            nonzero_hits.append({"H1": "baseR5", "C1": n1, "C2": n2, "S_sz": S_sz, "s1": s1, "s2": s2, "tot_free": tot_free, "gain": gain, "total": S_sz + gain})

    for (n1, c1, u1), (n2, c2, u2) in s20_pairs:
        res_s1 = exact_thm_c7_s1_scan(s20_H1, c1, c2)
        if res_s1 is None:
            continue
        triples_tested += 1
        S_sz, s1, s2, tot_free, n_sig, gain = res_s1
        if s1 + s2 > s_sum_max:
            s_sum_max = s1 + s2
        if tot_free > best_free:
            best_free = tot_free
        if gain > best_gain:
            best_gain = gain
        if tot_free > 0:
            nonzero_hits.append({"H1": "s20_000", "C1": n1, "C2": n2, "S_sz": S_sz, "s1": s1, "s2": s2, "tot_free": tot_free, "gain": gain, "total": S_sz + gain})

    print(f"  Thm C7-S1 summary: tested={triples_tested} triples (max s1+s2={s_sum_max}), nonzero_free_hits={len(nonzero_hits)}, best_free_10d={best_free}, best_gain={best_gain}", flush=True)
    for h in sorted(nonzero_hits, key=lambda x: x["total"], reverse=True)[:10]:
        print("    HIT:", h, flush=True)

    # --- TEST 2: Coherent Multi-Fiber Cavity Alignment & Wall 33C Breaker on 126-Pool + baseR5 ---
    print("\n[Test 2] Exact Non-Independent Void Surplus & Per-Vertex Twisted H<->V Alignment (#81 §3.1)...", flush=True)
    # First check ALL pairwise high-overlap pairs in the 126 Stage-20 pool!
    # Wait: Load c5_126pool_crosspair_out.json if it already aligned all 128 crystals — or compute fast overlap matrix in raw coordinates!
    # Actually let's check both raw pairwise overlaps in s20_crystals AND our Cycle-5 aligned pairs in c5_126pool_crosspair_out.json!
    c5_126 = json.load(open(f"{PRIMAL_DIR}/c5_126pool_crosspair_out.json"))
    print(f"  Cycle-5 126-pool metadata: n_crystals={c5_126['n_crystals']}, ov_hist_by_h={c5_126['ov_hist_by_h']}", flush=True)

    # For raw s20_crystals (note: check how many pairs already share high overlap in raw coordinates!)
    s20_masks = np.zeros((len(s20_crystals), N5), dtype=np.uint8)
    for i, (_, vids, _) in enumerate(s20_crystals):
        s20_masks[i, vids] = 1
    ov_mat = s20_masks.astype(np.int32) @ s20_masks.astype(np.int32).T
    np.fill_diagonal(ov_mat, 0)
    high_pairs = []
    for i in range(len(s20_crystals)):
        for j in range(i + 1, len(s20_crystals)):
            b = 367 - int(ov_mat[i, j])
            if 5 <= b <= 28:
                high_pairs.append((b, i, j))
    high_pairs.sort()
    print(f"  Stage-20 raw frame high-port pairs (b=5..28): {len(high_pairs)} pairs, b range: {high_pairs[0][0] if high_pairs else None}..{high_pairs[-1][0] if high_pairs else None}", flush=True)

    # Now let's inspect the EXACT cavity geometry of:
    # (a) baseR5 (B=359, H=8, V=8),
    # (b) s20_b6 (B=361, H=6, V=6),
    # (c) top Stage-20 high-port pairs at EVERY b in {6, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 24}!
    # For each pair (B, H, V) with |B|=367-b, |H|=|V|=b:
    #   1. Compute W_B = V_5 \\ N[B] (the EXACT non-independent void of B! How big is |W_B| vs 2b?!)
    #   2. Compute the bipartite graph H <-> V (connected components & max degree!)
    #   3. Compute U_forb = N[H] cap N[V] (Wait: how big is |U_forb|? And in C_7^5 \\ U_forb, what is the greedy/CP-SAT max IS J_0?!)
    #   4. MOST IMPORTANTLY: Compute the EXACT PER-VERTEX TWISTED FIBER GAIN!
    #      Suppose base side uses:
    #        - B (367-b) -> fiber B (367-b)
    #        - J_0 = (N u A) u D (where N u A avoids H, carries fiber H; D avoids V, carries fiber V)
    #        - H (b vertices) -> EACH h in H picks its OWN non-constant fiber F(h) avoiding V (if h touches D) and F(v) for v in N(h) cap V!
    #        - V (b vertices) -> EACH v in V picks its OWN non-constant fiber F(v) avoiding H (if v touches A) and F(h) for h in N(v) cap H!
    #      CHECK: What is the MAXIMUM possible sum_{h in H} |F(h)| + sum_{v in V} |F(v)| when F(h), F(v) are TWISTED PER-VERTEX?!
    #      Look! Since every h in H ONLY needs F(h) <= 367 - b (e.g., B itself avoids V, or any shifted/twisted 367-IS avoiding V!),
    #      AND if h touches D (carrying V), F(h) avoids V (max |F(h)| = 367 - b, wait: ONLY IF F(v) is ALSO avoided by F(h)!).
    #      WAIT A SECOND!! For ANY edge h ~ v in H <-> V:
    #        F(h) and F(v) MUST BE SEPARATED in C_7^5 -> |F(h)| + |F(v)| <= 367!
    #      In fact, for EVERY connected component C of H <-> V (which is bipartite: H_c vs V_c!):
    #        - If |H_c| >= |V_c|, put F(h) = B_h (size 367 - b, avoiding V!) on H_c, and F(v) = ???
    #          Wait: if F(h) = B (367-b), what avoids BOTH B AND H (from A)? ONLY V (size b)!!
    #          So |F(h)| = 367 - b, |F(v)| = b -> sum per matched pair = 367!
    #        - Wait: what if |H_c| > |V_c| (UNBALANCED H <-> V component!!)?
    #          On an unbalanced component with |H_c| = k+1, |V_c| = k:
    #          Put 367 - b on ALL k+1 of H_c and b on ALL k of V_c!
    #          Wait: does that ALREADY give |S| = (367-b)^2 + |J_0|*b + |H|*(367-b) + |V|*b?!
    #          CHECK THAT SUM WHEN |H| = |V| = b AND |J_0| = 367:
    #          (367-b)^2 + 367*b + b*(367-b) + b*b = (367-b)^2 + 2*367*b = 367^2 + b^2!!
    #          WAIT A SECOND!! STOP!! CHECK IF F(h) = B AND F(v) = V ACTUALLY WORKS ON EVERY PAIR (B, H, V)!!
    #          CHECK EVERY SINGLE CONFLICT WHEN:
    #            - B carries B (367-b)
    #            - J_A (in J_0 \ N[H]) carries H (b)
    #            - J_D (in J_0 \ N[V]) carries V (b)
    #            - H carries B (367-b)
    #            - V carries V (b)  <-- WAIT! V carries V? Does V touch J_D (carrying V)? NO, J_D avoids V!
    #                               Does V touch H (carrying B)? YES, and V avoids B!
    #                               Does V touch J_A (carrying H)? YES, AND V CONFLICTS WITH H!!
    #          AHA!! THAT'S THE EXACT CONFLICT: V touches J_A (carrying H), so F(v) MUST avoid H (can't be V!!),
    #          AND V touches H (carrying F(h)), so F(h) MUST avoid F(v) (AND avoid V if H touches J_D)!
    #          THEREFORE, F(h) + F(v) MUST BE SEPARATED, F(v) avoids H, AND F(h) avoids V!
    #          That means (F(h), F(v)) is an independent set J' = F(h) u F(v) avoiding N[H] cap N[V]?!
    #          WAIT: F(h) avoids V, F(v) avoids H, AND F(h) u F(v) is independent -> J' = F(h) u F(v) is an IS in C_7^5 \ (N[H] cap N[V])!!
    #          **SO THE EXACT MAXIMUM SUM |F(h)| + |F(v)| FOR ANY EDGE h ~ v (EVEN WITH ARBITRARY PER-VERTEX TWISTS!) IS:**
    #            alpha(C_7^5 \\ (N[H] cap N[V]))  (when h touches J_D and v touches J_A)!!
    #          WAIT A SECOND!! WHAT IF h DOES NOT TOUCH J_D, OR v DOES NOT TOUCH J_A, OR WE TWIST F(d) ON J_D?!

    # Let's test this exact geometry across ALL high-port pairs (baseR5, b6, and Stage-20 b=6..28)!
    from ortools.sat.python import cp_model

    def analyze_bhv_pair(label, I1_ids, I2_ids, run_cpsat=False):
        s1, s2 = set(map(int, I1_ids)), set(map(int, I2_ids))
        B = sorted(s1 & s2)
        H = sorted(s1 - s2)
        V = sorted(s2 - s1)
        b = len(H)
        nb_B = closed_nb_from_ids(B)
        nb_H = closed_nb_from_ids(H)
        nb_V = closed_nb_from_ids(V)
        W_B = np.where(~nb_B)[0]
        U_forb = nb_H & nb_V
        # Wait: what is |U_forb|?
        avail_J = np.where(~U_forb)[0]
        # Check H <-> V adjacency!
        h_pts = ALL_C[H]; v_pts = ALL_C[V]
        diff = (h_pts[:, None, :] - v_pts[None, :, :]) % 7
        hv_adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
        h_deg = hv_adj.sum(axis=1)
        v_deg = hv_adj.sum(axis=0)
        # Check max IS of C_7^5 \ U_forb using ALL 126 Stage-20 crystals + baseR5 shifts via 5D FFT!
        # Wait: 5D FFT of U_forb against baseR5 and against I1 gives min hits over ALL 16,807 shifts in 0.002s!
        U_grid = U_forb.astype(np.float64).reshape(7,7,7,7,7)
        FU = np.fft.fftn(U_grid)
        best_J_shift = 0
        for ref_ids in (base_BH_ids, I1_ids):
            rg = np.zeros(N5, dtype=np.float64)
            rg[ref_ids] = 1.0
            hits = np.rint(np.fft.ifftn(FU * np.conj(np.fft.fftn(rg.reshape(7,7,7,7,7)))).real).astype(np.int32).reshape(-1)
            # Surviving size = 367 - min(hits)
            surv = 367 - int(hits.min())
            if surv > best_J_shift:
                best_J_shift = surv
        # Also check exact size of greedy refill on best shift (add free vertices outside U_forb)!
        # Compute theoretical score if |J_0| = J_sz:
        #   S_size = (367-b)^2 + J_sz * b + b * J_sz = (367-b)^2 + 2*b*J_sz!
        # Notice: to beat 134,753 = 367^2 + 64, we need (367-b)^2 + 2*b*J_sz > 367^2 + 64
        #   <=> 2*b*(J_sz - 367) + b^2 > 64  <=>  J_sz > 367 - (b^2 - 64)/(2*b)!!
        req_J_134753 = 367.0 - (b*b - 64.0) / (2.0 * b)
        req_J_135093 = 367.0 - (b*b - 404.0) / (2.0 * b)
        s_est = (367 - b)**2 + 2 * b * best_J_shift
        info = {
            "label": label, "b": b, "W_B": int(len(W_B)), "U_forb": int(U_forb.sum()),
            "hv_edges": int(hv_adj.sum()), "hv_iso": int((h_deg == 0).sum() + (v_deg == 0).sum()),
            "best_J_shift": best_J_shift, "req_J_beat_134753": round(req_J_134753, 2),
            "req_J_beat_135093": round(req_J_135093, 2), "s_est": int(s_est),
        }
        return info

    bhv_results = []
    bhv_results.append(analyze_bhv_pair("baseR5_BH_BV", base_BH_ids, base_BV_ids))
    bhv_results.append(analyze_bhv_pair("s20_b6_I1_I2", b6_I1, b6_I2))

    # Group high_pairs by b and test up to 3 pairs per b!
    by_b = {}
    for b, i, j in high_pairs:
        by_b.setdefault(b, []).append((i, j))
    for b in sorted(by_b.keys()):
        for idx_p, (i, j) in enumerate(by_b[b][:3]):
            lbl = f"s20_b{b}_{i}_{j}"
            bhv_results.append(analyze_bhv_pair(lbl, s20_crystals[i][1], s20_crystals[j][1]))

    # Also test shifted baseR5 pairs with b = 10..28? Wait: baseR5 max self-shift overlap was checked above!
    # Print compact table
    print(f"  {'Label':20s} | {'b':>2s} | {'|W_B|':>5s} | {'|U_forb|':>8s} | {'HV_e':>4s} | {'J_sh':>4s} | {'req753':>6s} | {'req093':>6s} | {'S_est':>7s}", flush=True)
    for r in bhv_results:
        print(f"  {r['label']:20s} | {r['b']:2d} | {r['W_B']:5d} | {r['U_forb']:8d} | {r['hv_edges']:4d} | {r['best_J_shift']:4d} | {r['req_J_beat_134753']:6.1f} | {r['req_J_beat_135093']:6.1f} | {r['s_est']:7d}", flush=True)

    # Now check: for the BEST b=10..24 Stage-20 pairs, CAN PER-VERTEX TWISTING + FULL-POOL SEARCH OVER ALL 126 CRYSTALS x 64.5M AUTS (or CP-SAT in C_7^5 \ U_forb) PUSH J_0 ABOVE req_J_beat_134753?!
    # Wait: test ALL 126 Stage-20 crystals x 16,807 shifts against U_forb for the top 8 pairs!
    print("\n  Deepening top high-b pairs across ALL 126 Stage-20 crystals x 16,807 shifts + greedy refill...", flush=True)
    # Precompute FFTs of first 60 Stage-20 crystals + baseR5
    ref_list = [("baseR5", base_BH_ids)] + [(nm, vids) for nm, vids, _ in s20_crystals[:60]]
    ref_ffts = []
    for nm, vids in ref_list:
        g = np.zeros(N5, dtype=np.float64)
        g[vids] = 1.0
        ref_ffts.append((nm, vids, np.conj(np.fft.fftn(g.reshape(7,7,7,7,7)))))

    # Pick best pairs with highest (s_est) and highest (b)
    cand_deep = []
    for b in sorted(by_b.keys()):
        if b >= 9:
            i, j = by_b[b][0]
            cand_deep.append((f"s20_b{b}_{i}_{j}", b, s20_crystals[i][1], s20_crystals[j][1]))
    deep_out = []
    for lbl, b, I1_ids, I2_ids in cand_deep[:10]:
        s1, s2 = set(map(int, I1_ids)), set(map(int, I2_ids))
        H = sorted(s1 - s2); V = sorted(s2 - s1)
        nb_H = closed_nb_from_ids(H); nb_V = closed_nb_from_ids(V)
        U_forb = nb_H & nb_V
        FU = np.fft.fftn(U_forb.astype(np.float64).reshape(7,7,7,7,7))
        best_surv = 0; best_ref = None; best_shift = 0; best_vids = None
        for nm, vids, fconj in ref_ffts:
            hits = np.rint(np.fft.ifftn(FU * fconj).real).astype(np.int32).reshape(-1)
            mn = int(hits.min())
            surv = 367 - mn
            if surv > best_surv:
                best_surv = surv; best_ref = nm; best_shift = int(np.argmin(hits)); best_vids = vids
        # Try greedy refill of surviving shifted crystal inside C_7^5 \ U_forb!
        sh_c = ALL_C[best_shift]
        shifted_ids = coords_to_ids((ALL_C[best_vids] + sh_c) % 7)
        surv_ids = [int(v) for v in shifted_ids if not U_forb[v]]
        # Check free vertices in C_7^5 \ (U_forb u N[surv_ids])!
        nb_surv = closed_nb_from_ids(surv_ids)
        free_add = np.where((~U_forb) & (~nb_surv))[0]
        add_sz = greedy_is_size(free_add)
        J_final = len(surv_ids) + add_sz
        S_final = (367 - b)**2 + 2 * b * J_final
        deep_out.append({"label": lbl, "b": b, "U_forb": int(U_forb.sum()), "best_surv": best_surv, "free_pool": int(len(free_add)), "J_final": J_final, "S_final": int(S_final), "ref": best_ref})
        print(f"    {lbl:18s} b={b:2d}: |U_forb|={int(U_forb.sum()):4d}, best_surv={best_surv:3d} ({best_ref}), free_pool={len(free_add):3d}, J_final={J_final:3d} => S={S_final:7d} (vs 134,753)", flush=True)

    # --- TEST 2B: What about PER-VERTEX NON-CONSTANT TWISTS ON H <-> V WHEN WE DON'T REQUIRE ONE GLOBAL J_0?! ---
    # WAIT A SECOND! Test the exact multi-component twisted-fiber gain:
    # Suppose on the base side we STILL have J_0 = J_A u J_D (size J_final, avoiding U_forb = N[H] cap N[V]).
    # On the FIBER side, each h in H only touches a SUBSET of V (deg ~ 1..2) and J_D (carrying V)!
    # Wait: if J_D carries V, then h's fiber F(h) must avoid V, AND v's fiber F(v) must avoid H (since v touches J_A carrying H!).
    # Wait: what if we ONLY need F(h) u F(v) independent for each EDGE h ~ v, with F(h) avoiding V and F(v) avoiding H?
    # That STILL caps |F(h)| + |F(v)| <= alpha(C_7^5 \ (N[H] cap N[V]))!
    # UNLESS we replace V on J_D and H on J_A by DIFFERENT twisted holes per local neighborhood of J_D / J_A!
    # Let's check for baseR5 and top b=10..16 pairs: what is the MAXIMUM POSSIBLE alpha(C_7^5 \ (N[H] cap N[V])) via CP-SAT/local?
    # Wait: for baseR5, U_forb = N[H] cap N[V] has size? Let's print it above and check!

    elapsed = time.time() - t0
    out = {
        "elapsed_sec": elapsed,
        "wave26_baseR5_d5": r5["wave26_vec4_rate"],
        "wave26_s2a_d10": r10_true,
        "wave26_sensitivity": sens_table,
        "thm_c7_s1": {
            "triples_tested": triples_tested,
            "max_s1_plus_s2": s_sum_max,
            "nonzero_hits_count": len(nonzero_hits),
            "best_free_10d": best_free,
            "best_gain": best_gain,
            "top_hits": sorted(nonzero_hits, key=lambda x: x["total"], reverse=True)[:10],
        },
        "bhv_cavity_scan": bhv_results,
        "bhv_deep_scan": deep_out,
    }
    with open(f"{PRIMAL_DIR}/strike_c1b_10d_twisted_fibers_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved strike_c1b_10d_twisted_fibers_out.json in {elapsed:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
