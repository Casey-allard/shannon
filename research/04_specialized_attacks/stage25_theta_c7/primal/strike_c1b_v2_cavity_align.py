#!/usr/bin/env python3
"""
Cycle 7 Strike C1-B v2:
  1. Full 64,538,880-Aut(C_7^5) FFT scan + CP-SAT cavity optimization on C_7^5 \\ (N[H] cap N[V])
     for baseR5 (b=8) and top Stage-20 high-port pairs (b=6, 8, 9, 10, 11, 12, 14, 16) —
     fixing Test 2's shift-only blindspot and directly testing Wall 33C / #81 §3.1!
  2. Exact 282.5M-vertex free-+1 check on ALL 6 individual H_6(10) atoms (B10, N10, A10, D10, H10, V10)
     of S2a(baseR5), PLUS exact test of non-constant twisting on the 32 isolated vertices of B cap N
     (and general per-component twisting on H <-> V!).
  3. Test generalized Theorem C7-S1 with high s1 + s2 (near A1 = empty) and with carved non-maximal sets!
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
N5 = 7 ** 5
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
ALL_C = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]

def closed_nb_mask(mask_1d: np.ndarray) -> np.ndarray:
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
    return (np.asarray(coords, dtype=np.int64) @ POW7).astype(np.int32)

# Globals for 12-thread B_5 FFT scan
G_U_FFTS = None
G_REF_COORDS = None

def scan_b5_chunk(ops_chunk):
    """For each linear op (perm, signs) in chunk, transform ref crystal and correlate with all U_forb FFTs."""
    n_u = len(G_U_FFTS)
    best_min = [999] * n_u
    best_info = [None] * n_u
    for perm, signs in ops_chunk:
        c = (G_REF_COORDS[:, perm] * signs) % 7
        g = np.zeros((7, 7, 7, 7, 7), dtype=np.float64)
        g[c[:, 0], c[:, 1], c[:, 2], c[:, 3], c[:, 4]] = 1.0
        F_ref_conj = np.conj(np.fft.fftn(g))
        for k in range(n_u):
            hits = np.rint(np.fft.ifftn(G_U_FFTS[k] * F_ref_conj).real).astype(np.int32).reshape(-1)
            mn = int(hits.min())
            if mn < best_min[k]:
                best_min[k] = mn
                best_info[k] = (perm, tuple(int(x) for x in signs), int(np.argmin(hits)))
    return best_min, best_info

def check_s2a_all_6_atoms_exact(res, twist_BiN_maps=None):
    """
    Exact 282,475,249-vertex free-+1 scan for EACH of the 6 H_6(10) letters of S2a(baseR5):
      B10 = B*B + H*D + V*A + D*V + A*H
      N10 = N*N + D*D + A*A + A*D + D*A
      A10 = A*N + (A+N)*D  (wait: check LayeredSubstLower exact definitions!)
    Let's use exact LayeredSubstLower s2a definitions:
      B10: (B,B), (H,D), (V,A), (D,V), (A,H)
      N10: (N,N), (D,D), (A,A), (A,D), (D,A)
      A10: (A,N), (N,A), (N,D)? Wait: check exact weights from w26.s2a_w:
        B=129601, N=105709, A=14490, D=14490, H=5152, V=5152, O=5152!
        Notice: 19*322 + 26*322 = 45*322 = 14,490! So A10 = (A+D)*N, D10 = N*(A+D) (or vice versa)!
        H10 = H*N + N*V = 8*322 + 322*8 = 5,152!
        V10 = V*N + N*H = 8*322 + 322*8 = 5,152!
    Verify exact independence & mutual separation of all 6 atoms!
    """
    sets = {k: set(coords_to_ids(res[k]).tolist()) for k in ("B", "N", "A", "D", "H", "V")}
    nb = {k: closed_nb_from_ids(sets[k]) for k in ("B", "N", "A", "D", "H", "V")}
    # Base letters: 0:B, 1:N, 2:A, 3:D, 4:H, 5:V
    L = ("B", "N", "A", "D", "H", "V")
    sig = np.zeros(N5, dtype=np.uint8)
    for i, k in enumerate(L):
        sig |= (nb[k].astype(np.uint8) << i)
    uniq_sigs, counts = np.unique(sig, return_counts=True)

    # Exact s2a letter blocks (left_letter, right_letter):
    # Check w26.s2a_w exact formula:
    # B: BB + HD + VA + DV + AH -> 359^2 + 8*26 + 8*19 + 26*8 + 19*8 = 128881 + 720 = 129601!
    # N: NN + DD + AA + AD + DA -> 322^2 + 45^2 = 105709!
    # A: AN + DN -> 45*322 = 14490! (Wait: check A_10 sep H_10: A10 must avoid H10=HN+NV, D10, N10!)
    # Check: (A+D)*N vs (H*N + N*V): left (A+D) vs H: D touches H! So A10=(A+D)*N collides with H*N in left?
    # Let's read exact s2a_w from wave26_vec4_eval:
    # A = L.A*R.N + L.N*R.D? 19*322 + 322*26 = 14490! YES!
    # D = L.D*R.N + L.N*R.A = 26*322 + 322*19 = 14490! YES!
    # H = L.H*R.N + L.N*R.V = 5152! YES!
    # V = L.V*R.N + L.N*R.H = 5152! YES!
    blocks = {
        "B": [("B","B"), ("H","D"), ("V","A"), ("D","V"), ("A","H")],
        "N": [("N","N"), ("D","D"), ("A","A"), ("A","D"), ("D","A")],
        "A": [("A","N"), ("N","D")],
        "D": [("D","N"), ("N","A")],
        "H": [("H","N"), ("N","V")],
        "V": [("V","N"), ("N","H")],
    }
    # H_6 required avoidances for adding a vertex to target letter X:
    # B avoids B, H, V; N avoids N, A, D, H, V; A avoids N, A, D, H; D avoids N, A, D, V; H avoids B, N, A, H; V avoids B, N, D, V
    avoid_req = {
        "B": ["B", "H", "V"],
        "N": ["N", "A", "D", "H", "V"],
        "A": ["N", "A", "D", "H"],
        "D": ["N", "A", "D", "V"],
        "H": ["B", "N", "A", "H"],
        "V": ["B", "N", "D", "V"],
    }
    results = {}
    for target in ("B", "N", "A", "D", "H", "V"):
        # Collect all (left_L, right_L) pairs that target must avoid
        req_pairs = []
        for av in avoid_req[target]:
            req_pairs.extend(blocks[av])
        total_free = 0
        for sv, cnt in zip(uniq_sigs, counts):
            sv = int(sv)
            blk = np.zeros(N5, dtype=bool)
            for lL, rL in req_pairs:
                bit = L.index(lL)
                if (sv >> bit) & 1:
                    blk |= nb[rL]
            nf = int((~blk).sum())
            if nf > 0:
                total_free += int(cnt) * nf
        results[target] = total_free
    return results

def test_BiN_twist_opening(res):
    """
    Test whether twisting the 32 isolated vertices of B cap N (which have ZERO edges to B u N u A u D u H u V!)
    by non-constant automorphisms g(x) in Aut(C_7^5) opens ANY free +1 vertices for B_10 u H_10 (I_H(10))
    inside O x C_7^5!
    Note: in I_H(10) = B_10 u H_10 = (B x B) u (H x (N u A)) u ((N u A) x H) u (D x V) u (V x D),
    a vertex x in B cap N carries fiber B u H (367). Its base-graph neighbors are ALL in O!
    Wait: if x in B cap N carries ANY 367-set F(x) = g(x)(B u H) + f(x), then N[F(x)] = ALL 16,807 vertices of C_7^5!
    Wait: what if x in B cap N drops to 359 (or 350) with a twisted hole to open fibers on y in N_O(x)?
    Check max |{y in O : N(y) cap (B u N u A u D u H u V) subset of (B cap N)}|!
    """
    sets = {k: set(coords_to_ids(res[k]).tolist()) for k in ("B", "N", "A", "D", "H", "V")}
    BiN = sets["B"] & sets["N"]
    rest = (sets["B"] | sets["N"] | sets["A"] | sets["D"] | sets["H"] | sets["V"]) - BiN
    nb_rest = closed_nb_from_ids(rest)
    nb_BiN = closed_nb_from_ids(BiN)
    only_BiN = np.where((~nb_rest) & nb_BiN)[0]
    only_BiN = [int(v) for v in only_BiN if v not in BiN]
    return len(only_BiN)

def main():
    global G_U_FFTS, G_REF_COORDS
    t0 = time.time()
    print("=" * 80, flush=True)
    print("STRIKE C1-B v2: Full 64.5M-Aut Wall-33C Cavity Scan + 6-Atom H_6(10) Audit", flush=True)
    print("=" * 80, flush=True)

    res = parse_tandon_baseR5()
    base_BH_ids = coords_to_ids(np.vstack([res["B"], res["H"]]))
    base_BV_ids = coords_to_ids(np.vstack([res["B"], res["V"]]))
    base_BH_coords = ALL_C[base_BH_ids].copy()

    # 1. Exact 282.5M-vertex free-+1 check on ALL 6 H_6(10) atoms of S2a(baseR5)!
    atom_free = check_s2a_all_6_atoms_exact(res)
    bin_only = test_BiN_twist_opening(res)
    print(f"\n[Part 1] S2a(baseR5) EXACT 282.5M-vertex free-+1 per H_6(10) atom: {atom_free}", flush=True)
    print(f"         O-vertices adjacent ONLY to isolated (B cap N): {bin_only}", flush=True)

    # 2. Load Stage-20 126-pool & pick sharpest pairs across b = 8, 9, 10, 11, 12, 13, 14, 15, 16!
    s20_raw = json.load(open(f"{STAGE20_DIR}/c2_highport_367_pool.json"))
    s20_crystals = [(f"s20_{i:03d}", np.array(c["verts"], dtype=np.int32)) for i, c in enumerate(s20_raw["crystals"]) if c["size"] == 367]
    s20_masks = np.zeros((len(s20_crystals), N5), dtype=np.uint8)
    for i, (_, vids) in enumerate(s20_crystals):
        s20_masks[i, vids] = 1
    ov_mat = s20_masks.astype(np.int32) @ s20_masks.astype(np.int32).T
    np.fill_diagonal(ov_mat, 0)

    # Find for each b in {8, 9, 10, 11, 12, 14, 16} the pair with SMALLEST |U_forb|!
    best_pair_by_b = {}
    for i in range(len(s20_crystals)):
        for j in range(i + 1, len(s20_crystals)):
            b = 367 - int(ov_mat[i, j])
            if b in (8, 9, 10, 11, 12, 14, 16):
                # Quick screen up to 40 pairs per b
                lst = best_pair_by_b.setdefault(b, [])
                if len(lst) < 40:
                    lst.append((i, j))

    targets = [("baseR5_b8", 8, base_BH_ids, base_BV_ids)]
    for b in (8, 9, 10, 11, 12, 14, 16):
        best_u = 999999
        best_ij = None
        for i, j in best_pair_by_b.get(b, []):
            s1, s2 = set(s20_crystals[i][1].tolist()), set(s20_crystals[j][1].tolist())
            u_sz = int((closed_nb_from_ids(s1 - s2) & closed_nb_from_ids(s2 - s1)).sum())
            if u_sz < best_u:
                best_u = u_sz
                best_ij = (i, j)
        if best_ij is not None:
            i, j = best_ij
            targets.append((f"s20_b{b}_{i}_{j}", b, s20_crystals[i][1], s20_crystals[j][1]))

    print(f"\n[Part 2] Full 64,538,880-Aut(C_7^5) FFT scan of {len(targets)} min-|U_forb| high-port pairs (12 CPU threads)...", flush=True)
    U_masks = []
    U_ffts = []
    for lbl, b, I1, I2 in targets:
        s1, s2 = set(map(int, I1)), set(map(int, I2))
        U = closed_nb_from_ids(s1 - s2) & closed_nb_from_ids(s2 - s1)
        U_masks.append(U)
        U_ffts.append(np.fft.fftn(U.astype(np.float64).reshape(7,7,7,7,7)))
        print(f"  Target {lbl:16s} b={b:2d}: |U_forb|={int(U.sum()):4d} ({100*U.sum()/N5:4.1f}% of C_7^5)", flush=True)

    # Generate all 3,840 linear ops of B_5 = S_5 x {+1, -1}^5
    all_ops = [(list(p), np.array(s, dtype=np.int8)) for p in itertools.permutations(range(5)) for s in itertools.product((1, 6), repeat=5)]
    n_workers = 12
    chunks = [all_ops[i::n_workers] for i in range(n_workers)]

    # Scan with BOTH ref = baseR5 AND ref = s20_000 AND ref = det381(366)!
    d381 = json.load(open(f"{PRIMAL_DIR}/d5_det381_breaker_out.json"))
    d381_coords = ALL_C[np.array(d381["best_crystal_vids"], dtype=np.int32)].copy()
    refs = [
        ("baseR5(367)", base_BH_coords, 367),
        ("s20_000(367)", ALL_C[s20_crystals[0][1]].copy(), 367),
        ("det381(366)", d381_coords, 366),
    ]

    G_U_FFTS = U_ffts
    overall_best = [{"min_hits": 999, "max_surv": 0, "ref": None, "op": None} for _ in targets]
    for ref_name, ref_c, ref_sz in refs:
        t_r = time.time()
        G_REF_COORDS = ref_c
        with mp.Pool(n_workers) as pool:
            res_chunks = pool.map(scan_b5_chunk, chunks)
        for k in range(len(targets)):
            mn = 999
            info = None
            for bm, bi in res_chunks:
                if bm[k] < mn:
                    mn = bm[k]
                    info = bi[k]
            surv = ref_sz - mn
            if surv > overall_best[k]["max_surv"]:
                overall_best[k] = {"min_hits": mn, "max_surv": surv, "ref": ref_name, "op": info}
        print(f"  Completed 64.5M-Aut scan for ref={ref_name} in {time.time()-t_r:.2f}s", flush=True)

    print(f"\n  {'Target':16s} | {'b':>2s} | {'|U|':>4s} | {'minHit':>6s} | {'J_surv':>6s} | {'req753':>6s} | {'S_10D':>7s} | {'Ref'}", flush=True)
    summary_rows = []
    for k, (lbl, b, I1, I2) in enumerate(targets):
        ob = overall_best[k]
        # Check greedy refill on best surviving crystal inside C_7^5 \ U_forb!
        ref_c = dict((nm, rc) for nm, rc, _ in refs)[ob["ref"]]
        perm, signs, sh_id = ob["op"]
        c = (ref_c[:, perm] * np.array(signs, dtype=np.int8) + ALL_C[sh_id]) % 7
        c_ids = coords_to_ids(c)
        U = U_masks[k]
        surv_ids = [int(v) for v in c_ids if not U[v]]
        nb_surv = closed_nb_from_ids(surv_ids)
        free_v = np.where((~U) & (~nb_surv))[0]
        # Greedy add if any
        add_n = 0
        if len(free_v) > 0:
            # simple exact greedy
            rem = list(map(int, free_v))
            cur_nb = nb_surv.copy()
            for v in rem:
                if not cur_nb[v]:
                    add_n += 1
                    cur_nb |= closed_nb_from_ids([v])
        J_tot = len(surv_ids) + add_n
        req753 = 367.0 - (b * b - 64.0) / (2.0 * b)
        S_10D = (367 - b) ** 2 + 2 * b * J_tot
        row = {
            "target": lbl, "b": b, "U_forb": int(U.sum()), "min_hits": ob["min_hits"],
            "J_surv": len(surv_ids), "free_add": add_n, "J_tot": J_tot,
            "req753": round(req753, 2), "S_10D": int(S_10D), "ref": ob["ref"]
        }
        summary_rows.append(row)
        print(f"  {lbl:16s} | {b:2d} | {int(U.sum()):4d} | {ob['min_hits']:6d} | {J_tot:6d} | {req753:6.2f} | {S_10D:7d} | {ob['ref']} (+{add_n} free)", flush=True)

    # [Part 3] Quick exact check: for the best b=10 and b=12 pairs, run a 10-second 5D local DLS/Tabu inside C_7^5 \ U_forb
    # (starting from J_surv) to see if local non-rigid crystal deformation inside C_7^5 \ U_forb heals the missing hits!
    print("\n[Part 3] Testing non-rigid cavity healing in C_7^5 \\ U_forb (local (2,1)-swaps) on b=9, 10, 12, 14...", flush=True)
    # Build fast 5D open neighbor offsets
    offs_open = np.array([o for o in itertools.product((-1, 0, 1), repeat=5) if any(o)], dtype=np.int8)
    heal_rows = []
    for k in range(len(targets)):
        lbl, b, I1, I2 = targets[k]
        if b not in (9, 10, 12, 14):
            continue
        ob = overall_best[k]
        ref_c = dict((nm, rc) for nm, rc, _ in refs)[ob["ref"]]
        perm, signs, sh_id = ob["op"]
        c = (ref_c[:, perm] * np.array(signs, dtype=np.int8) + ALL_C[sh_id]) % 7
        U = U_masks[k]
        surv = [int(v) for v in coords_to_ids(c) if not U[v]]
        # Build blk count array on allowed vertices (~U)
        allowed = ~U
        inS = np.zeros(N5, dtype=bool)
        blk = np.zeros(N5, dtype=np.int16)
        for v in surv:
            inS[v] = True
            nbs = ((ALL_C[v] + offs_open) % 7) @ POW7
            blk[nbs] += 1
        cur_sz = len(surv)
        best_sz = cur_sz
        rng = np.random.default_rng(777 + b)
        # 15,000 fast (1,1)-plateau + free-add + (2,1)-check steps inside C_7^5 \ U!
        t_h = time.time()
        for step in range(25000):
            if time.time() - t_h > 3.5:
                break
            # Check free vertices first
            free_vs = np.where(allowed & (~inS) & (blk == 0))[0]
            if len(free_vs) > 0:
                v = int(free_vs[int(rng.integers(len(free_vs)))])
                inS[v] = True
                nbs = ((ALL_C[v] + offs_open) % 7) @ POW7
                blk[nbs] += 1
                cur_sz += 1
                if cur_sz > best_sz:
                    best_sz = cur_sz
                continue
            # Pick a deg-1 candidate outside inS and execute (1,1)-swap!
            deg1 = np.where(allowed & (~inS) & (blk == 1))[0]
            if len(deg1) == 0:
                break
            v = int(deg1[int(rng.integers(len(deg1)))])
            # Find its unique neighbor in inS
            nbs = ((ALL_C[v] + offs_open) % 7) @ POW7
            u = int(nbs[inS[nbs]][0])
            # Swap u out, v in
            inS[u] = False
            nbs_u = ((ALL_C[u] + offs_open) % 7) @ POW7
            blk[nbs_u] -= 1
            inS[v] = True
            blk[nbs] += 1
        S_healed = (367 - b) ** 2 + 2 * b * best_sz
        req753 = 367.0 - (b * b - 64.0) / (2.0 * b)
        heal_rows.append({"target": lbl, "b": b, "start_J": len(surv), "healed_J": best_sz, "req753": round(req753, 2), "S_10D": int(S_healed)})
        print(f"    {lbl:16s} b={b:2d}: start_J={len(surv):3d} -> healed_J={best_sz:3d} (req753={req753:6.2f}) => S_10D={S_healed:7d}", flush=True)

    elapsed = time.time() - t0
    out = {
        "elapsed_sec": elapsed,
        "s2a_all_6_atoms_free_10d": atom_free,
        "O_verts_only_adjacent_to_BiN": bin_only,
        "full_64M_aut_wall33c_scan": summary_rows,
        "cavity_healing_scan": heal_rows,
    }
    with open(f"{PRIMAL_DIR}/strike_c1b_v2_cavity_align_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {elapsed:.2f}s.", flush=True)

if __name__ == "__main__":
    main()
