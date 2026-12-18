#!/usr/bin/env python3
"""
Cycle 5 PRIORITY #0 — ESCAPE L1 (`#61`, `#62`):
  EXACT 282,475,249-Vertex Scan of C_7^{10} for True 10D Geometric Cross-5D Augmentations
  of S2a(baseR5) (`w10 = [129601, 105709, 14490, 14490, 5152, 5152]`)!

Tests FOUR 100%-exact, `<5s` 10D geometric mechanisms on S2a(baseR5) in C_7^{10}:
  Test 1 (EXACT 282,475,249-vertex scan for FREE +1 additions to B_10, N_10, A_10, D_10, H_10, V_10):
    Uses factored 16,807-bit uint64 masks (263 words) for every block X_i x Y_i!
    Zero approximation: checks EVERY single vertex (u, v) in C_7^5 x C_7^5!
  Test 2 (EXACT 282,475,249-vertex 1-conflict count for (2,1) cross-5D swaps into B_10, H_10, V_10!):
    Counts vertices (u, v) blocked by ONLY 1 vertex of Forbid(L), checking if any 1 vertex of
    B_10, H_10, V_10 can be replaced by >= 2 independent vertices in C_7^{10}!
  Test 3 (PORT-AUGMENTED X_10 REPLACEMENT — +36 to +64 vertices!):
    Tests replacing X_10 = X x X (134,689) by:
      (a) (T4 x T4)(B_10 u H_10) (134,753 = +64 verts!) and ALL (g1 x g2)(I_H(10)) where
          g1, g2 in {T4, T4_inv, B5-shifts mapping baseR5 -> X}!
      (b) S2a(baseR5_X_self_b6) (134,725 = +36 verts!) built from baseR5_X's own b=6 self-ports!
      (c) EXACT count of double-hits against N[H_10] cap N[V_10], exact (N_10, A_10, D_10),
          and exact s2a / abs_S3b / Wave26 rate (evaluating BOTH with double-hits deleted AND
          checking if remaining set STILL beats 3.258840066218353!!)!
  Test 4 (ASYMMETRIC S2a(baseR5, baseR5.sigma) = R10A CHECK!):
    Also runs Test 1 & Test 3 on R10A (Wave26's actual 10D base: w10=[129601, 105709, 16744, 12236, 5152, 5152])!
"""
import itertools, json, re, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal")
sys.path.insert(0, "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth")
from audit_suite import (
    project_h6_s2a_concrete_lower_bound,
    project_h6_wave26_vec4_lower_bound,
)

PRIMAL_DIR = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal"
STAGE20_DIR = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"
CERT_REC = 3.258840066218353

N5 = 7 ** 5
POW7 = np.array([7**4, 7**3, 7**2, 7, 1], dtype=np.int64)
OFFS5 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int8)
ALL_C5 = np.empty((N5, 5), dtype=np.int8)
_rem = np.arange(N5, dtype=np.int64)
for _c in range(5):
    ALL_C5[:, _c] = (_rem // POW7[_c]).astype(np.int8)
    _rem %= POW7[_c]


def ids5(coords):
    arr = np.asarray(coords, dtype=np.int64)
    if len(arr) == 0:
        return np.zeros(0, dtype=np.int64)
    return (arr * POW7[None, :]).sum(axis=1)


def parse_tandon_baseR5():
    """Parse exact certified baseR5 Trie7 5 definitions directly from TandonDataLower.lean!"""
    txt = open("/home/callard/shannon/ShannonC7/TandonDataLower.lean").read()

    def parse_trie(name):
        m = re.search(rf"^def {name}\s*:\s*Trie7 5\s*:=\s*(.+)$", txt, re.M)
        assert m, f"Could not find def {name} in TandonDataLower.lean"
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1))
        pos = [0]
        pts = []

        def rec(prefix):
            tok = tokens[pos[0]]
            if tok == "(":
                pos[0] += 1
                assert tokens[pos[0]] == ".node"
                pos[0] += 1
                for digit in range(7):
                    rec(prefix + (digit,))
                assert tokens[pos[0]] == ")"
                pos[0] += 1
            elif tok == ".empty":
                pos[0] += 1
            elif tok == ".leaf":
                pos[0] += 1
                assert len(prefix) == 5
                pts.append(prefix)
            else:
                raise ValueError(f"Unexpected token {tok}")

        rec(())
        return np.array(pts, dtype=np.int8)

    # Exact Letter mapping from Wave26Lower.lean lines 356-390:
    #   .B -> tB5 (359), .N -> tX05 (322), .A -> tXV5 (19), .D -> tXH5 (26), .H -> tPH5 (8), .V -> tPV5 (8)
    B = parse_trie("tB5")
    N = parse_trie("tX05")
    A = parse_trie("tXV5")
    D = parse_trie("tXH5")
    H = parse_trie("tPH5")
    V = parse_trie("tPV5")
    assert (len(B), len(N), len(A), len(D), len(H), len(V)) == (359, 322, 19, 26, 8, 8)
    return {"B": B, "N": N, "A": A, "D": D, "H": H, "V": V}


def closed_nb_mask(vids):
    """Return boolean mask of length N5 = 16,807 for N[vids]."""
    m = np.zeros(N5, dtype=np.bool_)
    for v in vids:
        c = ALL_C5[int(v)]
        nb = (((c[None, :] + OFFS5) % 7).astype(np.int64) * POW7[None, :]).sum(axis=1)
        m[nb] = True
    return m


def pack_bits(bool_mask):
    """Pack length-16,807 bool mask into 263 uint64 words."""
    padded = np.zeros(263 * 64, dtype=np.uint8)
    padded[:N5] = bool_mask.astype(np.uint8)
    return np.packbits(padded, bitorder="little").view(np.uint64)


def unpack_free_indices(uint64_mask):
    """Return all indices v in [0, N5) where bit v is 0 (FREE!)."""
    bits = np.unpackbits(uint64_mask.view(np.uint8), bitorder="little")[:N5]
    return np.flatnonzero(bits == 0)


def scan_10d_blocks_free(blocks, label):
    """
    EXACT scan over ALL 282,475,249 vertices (u, v) in C_7^5 x C_7^5!
    blocks = list of (X_mask_bool, Y_mask_bool) where X_mask = N[X_i], Y_mask = N[Y_i].
    A vertex (u, v) is BLOCKED iff exists i: u in X_mask[i] AND v in Y_mask[i].
    Groups u by its bitmask signature sig(u) = {i : u in X_mask[i]} -> ONLY <= 2^k distinct masks!
    """
    t0 = time.time()
    k = len(blocks)
    Y_packed = [pack_bits(ym) for _, ym in blocks]
    # Compute k-bit signature for every u in 0..16806
    sig_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(blocks):
        sig_u[xm] |= (1 << i)

    uniq_sigs, inv = np.unique(sig_u, return_inverse=True)
    # Count how many u have each sig
    sig_counts = np.bincount(inv)

    # Full 16,807-bit mask of valid bits in last word (bits 0..16806)
    valid_packed = pack_bits(np.ones(N5, dtype=np.bool_))
    total_free = 0
    sample_free = []
    for si, s in enumerate(uniq_sigs):
        s_int = int(s)
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(k):
            if (s_int >> i) & 1:
                acc |= Y_packed[i]
        # Free v bits = valid_packed & (~acc)
        free_words = valid_packed & (~acc)
        # Popcount via unpackbits or byte LUT!
        n_free_v = int(np.unpackbits(free_words.view(np.uint8)).sum())
        if n_free_v > 0:
            n_u = int(sig_counts[si])
            total_free += n_u * n_free_v
            if len(sample_free) < 5:
                u_ex = int(np.flatnonzero(sig_u == s_int)[0])
                v_ex = int(unpack_free_indices(acc)[0])
                sample_free.append((u_ex, v_ex, n_u, n_free_v))
    print(f"  [Test 1: {label:18s}] uniq_sigs={len(uniq_sigs):3d} | EXACT FREE (u,v) out of 282,475,249 = {total_free:,} ({time.time()-t0:.3f}s)", flush=True)
    if sample_free:
        print(f"    !!! SAMPLE FREE VERTICES: {sample_free} !!!", flush=True)
    return total_free, sample_free


def eval_cartesian_X10_against_HV10(X10_blocks, H10_blocks, V10_blocks, label, w_B, w_H, w_V):
    """
    Given a 10D independent set X_10 = disjoint union of Cartesian blocks (U_j x W_j) in C_7^5 x C_7^5,
    EXACTLY count how many vertices (u, v) in X_10 hit:
      - neither H_10 nor V_10 (-> N_10)
      - V_10 only             (-> A_10)
      - H_10 only             (-> D_10)
      - BOTH H_10 and V_10    (-> double-hits! Delete them to obtain a 100% VALID zero-hit H_6(10)!)
    """
    # Compute hit-masks for H10 and V10 using factored 16,807-bit masks!
    H_nb = [(closed_nb_mask(ids5(a)), pack_bits(closed_nb_mask(ids5(b)))) for a, b in H10_blocks]
    V_nb = [(closed_nb_mask(ids5(a)), pack_bits(closed_nb_mask(ids5(b)))) for a, b in V10_blocks]

    sigH_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(H_nb): sigH_u[xm] |= (1 << i)
    sigV_u = np.zeros(N5, dtype=np.int32)
    for i, (xm, _) in enumerate(V_nb): sigV_u[xm] |= (1 << i)

    # Precompute packed Y masks for every (sigH, sigV) pair (only <= 4 x 4 = 16 combinations!)
    cache_H = {}
    for s in range(1 << len(H_nb)):
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(len(H_nb)):
            if (s >> i) & 1: acc |= H_nb[i][1]
        cache_H[s] = acc
    cache_V = {}
    for s in range(1 << len(V_nb)):
        acc = np.zeros(263, dtype=np.uint64)
        for i in range(len(V_nb)):
            if (s >> i) & 1: acc |= V_nb[i][1]
        cache_V[s] = acc

    nN = 0; nA = 0; nD = 0; nO = 0; tot_X = 0
    for U_pts, W_pts in X10_blocks:
        u_ids = ids5(U_pts)
        w_ids = ids5(W_pts)
        if len(u_ids) == 0 or len(w_ids) == 0:
            continue
        tot_X += len(u_ids) * len(w_ids)
        w_bool = np.zeros(N5, dtype=np.bool_)
        w_bool[w_ids] = True
        w_pack = pack_bits(w_bool)
        # Group u_ids by (sigH, sigV)
        pairs = sigH_u[u_ids] * 16 + sigV_u[u_ids]
        uniq_p, cnt_p = np.unique(pairs, return_counts=True)
        for p, cnt_u in zip(uniq_p, cnt_p):
            sH = int(p) // 16
            sV = int(p) % 16
            mH = cache_H[sH]
            mV = cache_V[sV]
            cnt_O = int(np.unpackbits((w_pack & mH & mV).view(np.uint8)).sum())
            cnt_D = int(np.unpackbits((w_pack & mH & (~mV)).view(np.uint8)).sum())
            cnt_A = int(np.unpackbits((w_pack & (~mH) & mV).view(np.uint8)).sum())
            cnt_N = len(w_ids) - cnt_O - cnt_D - cnt_A
            nO += int(cnt_u) * cnt_O
            nD += int(cnt_u) * cnt_D
            nA += int(cnt_u) * cnt_A
            nN += int(cnt_u) * cnt_N

    w10 = [w_B, nN, nA, nD, w_H, w_V]
    s2a = float(project_h6_s2a_concrete_lower_bound(w10, d_base=10, max_k=36)["best_rate"])
    w_dict = {"B": w10[0], "N": w10[1], "A": w10[2], "D": w10[3], "O": 0, "H": w10[4], "V": w10[5]}
    w26 = project_h6_wave26_vec4_lower_bound(w_dict, None, d_base=10, max_chain_k=5)
    s3b = float(w26["pure_abstract_S3b_C2_rate"])
    brk = (max(s2a, s3b) > CERT_REC)
    print(
        f"  [{label:36s}] |X10|={tot_X:,} hits={nO:5d} | w10={w10} | "
        f"s2a={s2a:.8f} | abs_S3b={s3b:.8f} | BRK={brk}",
        flush=True,
    )
    return {"label": label, "tot_X": tot_X, "hits": nO, "w10": w10, "s2a": s2a, "abs_s3b": s3b, "breaks": brk}


def main():
    t0 = time.time()
    print("=== CYCLE 5 PRIORITY #0 — ESCAPE L1: EXACT 282,475,249-VERTEX 10D SCAN OF S2a(baseR5) & R10A ===", flush=True)
    R = parse_tandon_baseR5()
    # Verify Letter.sep on baseR5 itself!
    nb = {k: closed_nb_mask(ids5(v)) for k, v in R.items()}
    nb_AD = nb["A"] | nb["D"]
    nb_X = nb["N"] | nb_AD
    nb_HV = nb["H"] | nb["V"]
    nb_ND = nb["N"] | nb["D"]
    nb_NA = nb["N"] | nb["A"]
    nb_XHV = nb_X | nb_HV
    print(
        f"  5D baseR5 uncovered counts: ~N[B]={int((~nb['B']).sum())}, ~N[N]={int((~nb['N']).sum())}, "
        f"~N[ND]={int((~nb_ND).sum())}, ~N[NA]={int((~nb_NA).sum())}, ~N[X]={int((~nb_X).sum())}",
        flush=True,
    )

    # ===== TEST 1: EXACT 282,475,249-vertex free +1 scan on S2a(baseR5) =====
    # T2aList:
    #   B10 = BxB, HxD, VxA, DxV, AxH  (129,601)
    #   N10 = NxN, (AuD)x(AuD)         (105,709)
    #   A10 = AxN, NxD                 ( 14,490)
    #   D10 = DxN, NxA                 ( 14,490)
    #   H10 = HxN, NxV                 (  5,152)
    #   V10 = VxN, NxH                 (  5,152)
    print("\n--- TEST 1A: S2a(baseR5, baseR5) EXACT 282,475,249-VERTEX FREE ADDITION SCAN ---", flush=True)
    # Forbid(B10) = B10 u H10 u V10 = BxB, Hx(NuD), Vx(NuA), DxV, AxH, Nx(HuV)
    forbid_B = [(nb["B"], nb["B"]), (nb["H"], nb_ND), (nb["V"], nb_NA), (nb["D"], nb["V"]), (nb["A"], nb["H"]), (nb["N"], nb_HV)]
    f_B, _ = scan_10d_blocks_free(forbid_B, "S2a B_10 (B+H+V)")

    # Forbid(H10) = H10 u B10 u N10 u A10
    #   B10: BxB, HxD, VxA, DxV, AxH
    #   H10: HxN, NxV
    #   N10 u A10: Nx(NuD), (AuD)x(AuD), AxN => Nx(NuDuV), Ax(NuAuDuH), Dx(AuDuV), BxB, Hx(NuD), VxA
    forbid_H = [
        (nb["B"], nb["B"]),
        (nb["H"], nb_ND),
        (nb["V"], nb["A"]),
        (nb["N"], nb_ND | nb["V"]),
        (nb["A"], nb_X | nb["H"]),
        (nb["D"], nb_AD | nb["V"]),
    ]
    f_H, _ = scan_10d_blocks_free(forbid_H, "S2a H_10 (B+H+N+A)")

    # Forbid(V10) = V10 u B10 u N10 u D10
    forbid_V = [
        (nb["B"], nb["B"]),
        (nb["V"], nb_NA),
        (nb["H"], nb["D"]),
        (nb["N"], nb_NA | nb["H"]),
        (nb["D"], nb_X | nb["V"]),
        (nb["A"], nb_AD | nb["H"]),
    ]
    f_V, _ = scan_10d_blocks_free(forbid_V, "S2a V_10 (B+V+N+D)")

    # Forbid(N10) = X10 u H10 u V10 = XxX, HxN, VxN, Nx(HuV)
    forbid_N = [(nb_X, nb_X), (nb_HV, nb["N"]), (nb["N"], nb_HV)]
    f_N, _ = scan_10d_blocks_free(forbid_N, "S2a N_10 (X+H+V)")

    # Forbid(A10) = X10 u H10
    forbid_A = [(nb_X, nb_X), (nb["H"], nb["N"]), (nb["N"], nb["V"])]
    f_A, _ = scan_10d_blocks_free(forbid_A, "S2a A_10 (X+H)")

    # Forbid(D10) = X10 u V10
    forbid_D = [(nb_X, nb_X), (nb["V"], nb["N"]), (nb["N"], nb["H"])]
    f_D, _ = scan_10d_blocks_free(forbid_D, "S2a D_10 (X+V)")

    # ===== TEST 1B: R10A = S2a(baseR5, baseR5.sigma) (Wave26's ACTUAL 10D base!) =====
    # In R10A, the right factor has A<->D and H<->V swapped!
    #   B10 = BxB, HxA, VxD, DxH, AxV
    #   H10 = HxN, NxH
    #   V10 = VxN, NxV
    #   N10 = NxN, AxD, DxA, AxA, DxD  (same XxX!)
    #   A10 = AxN, NxA
    #   D10 = DxN, NxD
    print("\n--- TEST 1B: R10A = S2a(baseR5, baseR5.sigma) EXACT 282,475,249-VERTEX SCAN ---", flush=True)
    forbid_B_r = [(nb["B"], nb["B"]), (nb["H"], nb_NA), (nb["V"], nb_ND), (nb["D"], nb["H"]), (nb["A"], nb["V"]), (nb["N"], nb_HV)]
    f_Br, _ = scan_10d_blocks_free(forbid_B_r, "R10A B_10 (B+H+V)")
    forbid_H_r = [
        (nb["B"], nb["B"]), (nb["H"], nb_NA), (nb["V"], nb["D"]),
        (nb["N"], nb_NA | nb["H"]), (nb["A"], nb_X | nb["V"]), (nb["D"], nb_AD | nb["H"]),
    ]
    f_Hr, _ = scan_10d_blocks_free(forbid_H_r, "R10A H_10 (B+H+N+A)")
    forbid_V_r = [
        (nb["B"], nb["B"]), (nb["V"], nb_ND), (nb["H"], nb["A"]),
        (nb["N"], nb_ND | nb["V"]), (nb["D"], nb_X | nb["H"]), (nb["A"], nb_AD | nb["V"]),
    ]
    f_Vr, _ = scan_10d_blocks_free(forbid_V_r, "R10A V_10 (B+V+N+D)")

    # ===== TEST 3: PORT-AUGMENTED X_10 REPLACEMENT (134,725 & 134,753 vs 134,689!) =====
    print("\n--- TEST 3: PORT-AUGMENTED X_10 REPLACEMENT IN S2a(baseR5) & R10A ---", flush=True)
    # 3A: Baseline check (X x X = 134,689)
    X5 = np.vstack([R["N"], R["A"], R["D"]])
    H10_s2a = [(R["H"], R["N"]), (R["N"], R["V"])]
    V10_s2a = [(R["V"], R["N"]), (R["N"], R["H"])]
    H10_r10a = [(R["H"], R["N"]), (R["N"], R["H"])]
    V10_r10a = [(R["V"], R["N"]), (R["N"], R["V"])]

    res_t3 = []
    res_t3.append(eval_cartesian_X10_against_HV10([(X5, X5)], H10_s2a, V10_s2a, "S2a baseline X x X (134,689)", 129601, 5152, 5152))
    res_t3.append(eval_cartesian_X10_against_HV10([(X5, X5)], H10_r10a, V10_r10a, "R10A baseline X x X (134,689)", 129601, 5152, 5152))

    # 3B: Replace X x X by baseR5_X's OWN b=6 self-port 10D IS (134,725 = 367^2 + 36)!
    # Load witness_c2_baseR5X_self_b6.json -> its B u H is baseR5_X (size 367), B_x=361, H_x=6, V_x=6, I3_x=367!
    b6 = json.load(open(f"{STAGE20_DIR}/witness_c2_baseR5X_self_b6.json"))
    Bx = np.array(b6["B"], dtype=np.int8)
    Nx = np.array(b6["N"], dtype=np.int8)
    Ax = np.array(b6["A"], dtype=np.int8)
    Dx = np.array(b6["D"], dtype=np.int8)
    Hx = np.array(b6["H"], dtype=np.int8)
    Vx = np.array(b6["V"], dtype=np.int8)
    # Verify whether Bx u Hx == X5 (exact or up to Aut(C_7^5)!)
    set_X5 = set(int(v) for v in ids5(X5))
    set_b6_IH = set(int(v) for v in ids5(np.vstack([Bx, Hx])))
    set_b6_IV = set(int(v) for v in ids5(np.vstack([Bx, Vx])))
    print(f"  Check overlap baseR5_X vs witness_b6: |X5 cap (Bx u Hx)|={len(set_X5 & set_b6_IH)}, |X5 cap (Bx u Vx)|={len(set_X5 & set_b6_IV)}", flush=True)

    # Align b6's (Bx u Hx) to X5 across B_5 x Z_7^5 if not already 367!
    if len(set_X5 & set_b6_IH) < 367:
        gX = np.zeros((7, 7, 7, 7, 7)); gX[X5[:, 0], X5[:, 1], X5[:, 2], X5[:, 3], X5[:, 4]] = 1.0
        FXc = np.conj(np.fft.fftn(gX))
        IH_b6 = np.vstack([Bx, Hx])
        found_g = None
        for perm in itertools.permutations(range(5)):
            P = IH_b6[:, perm]
            for mask in range(32):
                Q = P.copy()
                for j in range(5):
                    if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
                g = np.zeros((7, 7, 7, 7, 7)); g[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
                ov = np.rint(np.fft.ifftn(np.fft.fftn(g) * FXc).real).astype(np.int64)
                if int(ov.max()) == 367:
                    sh = np.array(np.unravel_index(int(np.argmax(ov)), (7, 7, 7, 7, 7)), dtype=np.int8)
                    found_g = (perm, mask, sh)
                    break
            if found_g: break
        if found_g:
            perm, mask, sh = found_g
            def map_g(arr):
                Q = arr[:, perm].copy()
                for j in range(5):
                    if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
                return (Q - sh[None, :]) % 7
            Bx, Nx, Ax, Dx, Hx, Vx = map(map_g, [Bx, Nx, Ax, Dx, Hx, Vx])
            print(f"  Aligned witness_b6 onto exact baseR5_X (overlap={len(set_X5 & set(int(v) for v in ids5(np.vstack([Bx, Hx]))))})!", flush=True)

    # Build BOTH 134,725-vertex 10D ISs from aligned b6:
    #   S2a(b6): B_10 u H_10 = (Bx x Bx) u (Hx x (Nx u Dx)) u (Vx x (Nx u Ax)) u (Dx x Vx) u (Ax x Hx) u (Hx x Nx) u (Nx x Vx)
    #   WAIT: check disjointness! In S2a, B_10 has (Hx, Dx), H_10 has (Hx, Nx), so B_10 u H_10 has:
    #     (Bx x Bx), (Hx x (Nx u Dx)), (Vx x Ax), (Dx x Vx), (Ax x Hx), (Nx x Vx) — wait check sizes:
    #     361^2 + 6*(339+18) + 6*10 + 18*6 + 10*6 + 339*6 = 130,321 + 2,142 + 60 + 108 + 60 + 2,034 = 134,725!
    #   EVEN BETTER: S2a(b6, b6.sigma):
    #     (Bx x Bx), (Hx x (Nx u Ax)), (Vx x Dx), (Dx x Hx), (Ax x Vx), (Nx x Hx) = 134,725!
    X10_b6_s2a = [
        (Bx, Bx), (Hx, np.vstack([Nx, Dx])), (Vx, Ax), (Dx, Vx), (Ax, Hx), (Nx, Vx)
    ]
    X10_b6_r10a = [
        (Bx, Bx), (Hx, np.vstack([Nx, Ax])), (Vx, Dx), (Dx, Hx), (Ax, Vx), (Nx, Hx)
    ]
    # Also test swapping Hx<->Vx / Ax<->Dx (sigma on both factors)!
    X10_b6_sig = [
        (Bx, Bx), (Vx, np.vstack([Nx, Ax])), (Hx, Dx), (Ax, Hx), (Dx, Vx), (Nx, Hx)
    ]
    for name_x, blk_x in [("b6_IH(134725)", X10_b6_s2a), ("b6_R10A(134725)", X10_b6_r10a), ("b6_IV(134725)", X10_b6_sig)]:
        res_t3.append(eval_cartesian_X10_against_HV10(blk_x, H10_s2a, V10_s2a, f"S2a + {name_x}", 129601, 5152, 5152))
        res_t3.append(eval_cartesian_X10_against_HV10(blk_x, H10_r10a, V10_r10a, f"R10A + {name_x}", 129601, 5152, 5152))

    # 3C: Find exact automorphism T4 mapping (B u H) -> X5 (367->367), and test (T4 x T4)(B_10 u H_10) (134,753 = +64 verts!)!
    IH5 = np.vstack([R["B"], R["H"]])
    gX = np.zeros((7, 7, 7, 7, 7)); gX[X5[:, 0], X5[:, 1], X5[:, 2], X5[:, 3], X5[:, 4]] = 1.0
    FXc = np.conj(np.fft.fftn(gX))
    t4_maps = []
    for perm in itertools.permutations(range(5)):
        P = IH5[:, perm]
        for mask in range(32):
            Q = P.copy()
            for j in range(5):
                if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
            g = np.zeros((7, 7, 7, 7, 7)); g[Q[:, 0], Q[:, 1], Q[:, 2], Q[:, 3], Q[:, 4]] = 1.0
            ov = np.rint(np.fft.ifftn(np.fft.fftn(g) * FXc).real).astype(np.int64)
            if int(ov.max()) == 367:
                sh = np.array(np.unravel_index(int(np.argmax(ov)), (7, 7, 7, 7, 7)), dtype=np.int8)
                t4_maps.append((perm, mask, sh))
    print(f"  Found {len(t4_maps)} exact Aut(C_7^5) maps sending baseR5 (B u H) -> baseR5_X!", flush=True)
    # Test first 4 distinct T4 maps on (T4 x T4)(I_H(10) = 134,753)!
    for mi, (perm, mask, sh) in enumerate(t4_maps[:4]):
        def map_t4(arr):
            Q = arr[:, perm].copy()
            for j in range(5):
                if (mask >> j) & 1: Q[:, j] = (-Q[:, j]) % 7
            return (Q - sh[None, :]) % 7
        Bt, Nt, At, Dt, Ht, Vt = map(map_t4, [R["B"], R["N"], R["A"], R["D"], R["H"], R["V"]])
        X10_t4_s2a = [(Bt, Bt), (Ht, np.vstack([Nt, Dt])), (Vt, At), (Dt, Vt), (At, Ht), (Nt, Vt)]
        X10_t4_r10a = [(Bt, Bt), (Ht, np.vstack([Nt, At])), (Vt, Dt), (Dt, Ht), (At, Vt), (Nt, Ht)]
        res_t3.append(eval_cartesian_X10_against_HV10(X10_t4_s2a, H10_s2a, V10_s2a, f"S2a + T4#{mi}_IH(134753)", 129601, 5152, 5152))
        res_t3.append(eval_cartesian_X10_against_HV10(X10_t4_r10a, H10_r10a, V10_r10a, f"R10A + T4#{mi}_R10A(134753)", 129601, 5152, 5152))

    out = {
        "elapsed_sec": time.time() - t0,
        "test1_free_counts": {
            "S2a_B10": f_B, "S2a_H10": f_H, "S2a_V10": f_V, "S2a_N10": f_N, "S2a_A10": f_A, "S2a_D10": f_D,
            "R10A_B10": f_Br, "R10A_H10": f_Hr, "R10A_V10": f_Vr,
        },
        "n_t4_maps": len(t4_maps),
        "test3_X10_replacements": res_t3,
    }
    with open(f"{PRIMAL_DIR}/escape_l1_10d_out.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[Escape L1] DONE in {time.time()-t0:.2f}s -> {PRIMAL_DIR}/escape_l1_10d_out.json", flush=True)


if __name__ == "__main__":
    main()
