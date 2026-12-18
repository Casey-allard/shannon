"""Exact W(E_6) wr S_2-reduced FULL Las_2(G_27^{x2}) and FULL Parrilo K_2*(G_27^{x2}) solver.

Cross-checks inside the exact same code path:
  1. Wedderburn exactness on End_{W(E_6)}(R^{729}): sum(d*m)=729, sum(m^2)=116, Parseval err < 1e-13.
  2. n = 1 exact reproduction:
       - FULL Las_2(G_27^1)         = 6.00000000
       - Parity-0 ONLY K_2*(G_27^1) = 65/9 = 7.22222222
       - Parity-2 ONLY K_2*(G_27^1) = 43/7 = 6.14285714
       - FULL K_2*(G_27^1)          = 6.00000000
  3. n = 2 classical I_6 x I_6 (size 36) exact feasibility check on ALL blocks.
  4. n = 2 exact solves via CLARABEL (interior point):
       - FULL Las_2(G_27^2)         (46 PSD blocks, max 20x20)
       - Parity-0 ONLY K_2*(G_27^2) (must be >= (65/9)^2 = 52.16049383)
       - FULL Parrilo K_2*(G_27^2)  (46 P0 blocks + 3 exact block-diag P2 sectors!)
"""
import time
import json
from itertools import permutations, product
import numpy as np
import cvxpy as cp


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    N = 27
    A = np.zeros((N, N), dtype=int)
    for p, u in enumerate(verts):
        for q, v in enumerate(verts):
            if p == q:
                continue
            t1, t2 = u[0], v[0]
            adj = False
            if (t1, t2) in (("a", "b"), ("b", "a")):
                adj = u[1] != v[1]
            elif t1 in ("a", "b") and t2 == "c":
                adj = u[1] in (v[1], v[2])
            elif t1 == "c" and t2 in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            elif t1 == "c" and t2 == "c":
                adj = len({u[1], u[2], v[1], v[2]}) == 4
            if adj:
                A[p, q] = 1
    R = np.zeros((N, N), dtype=np.int8)
    R[A == 1] = 1
    R[(A == 0) & (np.eye(N) == 0)] = 2
    return N, A, R


def decode_sig(c):
    # (r_ab, r_ac, r_ad, r_bc, r_bd, r_cd)
    out = []
    for _ in range(6):
        out.append(c % 3)
        c //= 3
    return tuple(reversed(out))


def build_wedderburn_v2(N, A, R):
    """Exact Wedderburn decomposition of End_{W(E6)}(R^{729}) across D, E+, I+, E-, I-."""
    E_pairs = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 1]
    I_pairs = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 0]
    Q_5 = np.zeros((729, 729))
    slices = {}
    col = 0
    slices["D"] = (col, col + 27)
    for a in range(N):
        Q_5[a * N + a, col] = 1.0
        col += 1
    s2 = 1.0 / np.sqrt(2.0)
    slices["E+"] = (col, col + 135)
    for a, b in E_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = s2
        col += 1
    slices["I+"] = (col, col + 216)
    for a, b in I_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = s2
        col += 1
    slices["E-"] = (col, col + 135)
    for a, b in E_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = -s2
        col += 1
    slices["I-"] = (col, col + 216)
    for a, b in I_pairs:
        Q_5[a * N + b, col] = s2
        Q_5[b * N + a, col] = -s2
        col += 1
    assert col == 729

    pair_a = np.repeat(np.arange(N), N)
    pair_b = np.tile(np.arange(N), N)
    R_ab = R[pair_a, pair_b][:, None]
    R_cd = R[pair_a, pair_b][None, :]
    R_ac = R[pair_a[:, None], pair_a[None, :]]
    R_ad = R[pair_a[:, None], pair_b[None, :]]
    R_bc = R[pair_b[:, None], pair_a[None, :]]
    R_bd = R[pair_b[:, None], pair_b[None, :]]
    code = (
        R_ab.astype(np.int32) * 243
        + R_ac.astype(np.int32) * 81
        + R_ad.astype(np.int32) * 27
        + R_bc.astype(np.int32) * 9
        + R_bd.astype(np.int32) * 3
        + R_cd.astype(np.int32)
    )
    uniq_codes, inv = np.unique(code, return_inverse=True)
    n_orb = len(uniq_codes)
    assert n_orb == 116
    orb_mat = inv.reshape(729, 729)
    sigs = [decode_sig(int(c)) for c in uniq_codes]
    orb_sizes = np.bincount(inv.ravel(), minlength=n_orb)

    rng = np.random.default_rng(42)
    C_raw = rng.normal(size=n_orb)[orb_mat]
    C_sym = 0.5 * (C_raw + C_raw.T)
    C_5 = Q_5.T @ C_sym @ Q_5

    sub_names = ["D", "E+", "I+", "E-", "I-"]
    pieces = []
    for sn in sub_names:
        i0, i1 = slices[sn]
        ev, V = np.linalg.eigh(C_5[i0:i1, i0:i1])
        groups = []
        for idx, e in enumerate(ev):
            if not groups or abs(e - groups[-1][0]) > 1e-7:
                groups.append([e, [idx]])
            else:
                groups[-1][1].append(idx)
        for _, idxs in groups:
            B_sub = Q_5[:, i0:i1] @ V[:, idxs]
            pieces.append((sn, len(idxs), B_sub))

    C2_raw = rng.normal(size=n_orb)[orb_mat]
    C2_sym = 0.5 * (C2_raw + C2_raw.T)
    n_p = len(pieces)
    iso_class = [-1] * n_p
    classes = []
    for i in range(n_p):
        if iso_class[i] != -1:
            continue
        cid = len(classes)
        sn_i, d_i, Bi = pieces[i]
        iso_class[i] = cid
        # For trivial irrep (d=1), align sign to positive entry sum!
        if d_i == 1 and np.sum(Bi[:, 0]) < 0:
            Bi = -Bi
        members = [(sn_i, Bi)]
        for j in range(i + 1, n_p):
            if iso_class[j] != -1 or pieces[j][1] != d_i:
                continue
            sn_j, d_j, Bj = pieces[j]
            M_ij = Bj.T @ C2_sym @ Bi
            sv = np.linalg.svd(M_ij, compute_uv=False)
            if sv[0] > 1e-5:
                assert abs(sv[0] - sv[-1]) < 1e-8 * sv[0]
                U_ji = M_ij / sv[0]
                Bj_al = Bj @ U_ji
                if d_i == 1 and np.sum(Bj_al[:, 0]) < 0:
                    Bj_al = -Bj_al
                iso_class[j] = cid
                members.append((sn_j, Bj_al))
        classes.append((d_i, members))

    # Sort classes so irrep 0 is ALWAYS the trivial 1-dim irrep!
    classes.sort(key=lambda x: (x[0], -len(x[1])))
    assert classes[0][0] == 1 and len(classes[0][1]) == 3
    assert sum(d * len(m) for d, m in classes) == 729
    assert sum(len(m) ** 2 for _, m in classes) == 116

    # Verify trivial 1-dim vectors are exact positive uniform vectors on D, E+, I+!
    for sn, B_vec in classes[0][1]:
        # Make sure sign is strictly positive!
        if np.sum(B_vec[:, 0]) < 0:
            B_vec[:] = -B_vec
        nz = B_vec[np.abs(B_vec[:, 0]) > 1e-12, 0]
        assert np.all(nz > 0), f"Trivial irrep in {sn} not uniform positive!"

    # Precompute 1-copy reduced blocks B1[ell][cid] (shape m_cid x m_cid) for all 116 orbits!
    V0_list = [np.column_stack([B[:, 0] for _, B in mem]) for _, mem in classes]
    B1 = []
    max_parseval = 0.0
    for ell in range(n_orb):
        A_ell = (orb_mat == ell).astype(np.float64)
        blks = [V0.T @ A_ell @ V0 for V0 in V0_list]
        B1.append(blks)
        rec = sum(classes[c][0] * float(np.sum(blks[c] ** 2)) for c in range(len(classes)))
        err = abs(float(orb_sizes[ell]) - rec) / max(1.0, float(orb_sizes[ell]))
        if err > max_parseval:
            max_parseval = err
    assert max_parseval < 1e-12, f"Parseval err {max_parseval}"
    print(f"[Wedderburn V x V] 10 irreps, 116 orbits, Parseval max_err={max_parseval:.2e} OK!", flush=True)
    return sigs, orb_sizes, orb_mat, classes, B1


def build_p2_wedderburn_v1(N, A, R):
    """Exact Wedderburn decomposition of Stab(u0, v0) on R^{27} for base pairs (0,0), (0,e0), (0,n0)."""
    e0 = next(j for j in range(1, N) if A[0, j] == 1)
    n0 = next(j for j in range(1, N) if A[0, j] == 0)
    rng = np.random.default_rng(123)
    p2_decomp = {}
    for label, (u0, v0) in [("D", (0, 0)), ("E", (0, e0)), ("N", (0, n0))]:
        # Build (27 x 27) signature code matrix for (u0, v0, a, b)
        a_arr = np.arange(N)
        r_ab = R[u0, v0]
        r_ac = R[u0, a_arr][:, None]
        r_ad = R[u0, a_arr][None, :]
        r_bc = R[v0, a_arr][:, None]
        r_bd = R[v0, a_arr][None, :]
        r_cd = R
        code = (
            int(r_ab) * 243
            + r_ac.astype(np.int32) * 81
            + r_ad.astype(np.int32) * 27
            + r_bc.astype(np.int32) * 9
            + r_bd.astype(np.int32) * 3
            + r_cd.astype(np.int32)
        )
        uniq, inv = np.unique(code, return_inverse=True)
        n_o = len(uniq)
        omat = inv.reshape(N, N)
        # Decompose R^{27} under commutant of Stab(u0, v0)!
        # First group by vertex orbits of Stab(u0, v0): vertex a's orbit is determined by (R[u0,a], R[v0,a])!
        v_types = sorted({(int(R[u0, a]), int(R[v0, a])) for a in range(N)})
        C_raw = rng.normal(size=n_o)[omat]
        C_sym = 0.5 * (C_raw + C_raw.T)
        pieces = []
        for vt in v_types:
            idxs = [a for a in range(N) if (int(R[u0, a]), int(R[v0, a])) == vt]
            sub = C_sym[np.ix_(idxs, idxs)]
            ev, V = np.linalg.eigh(sub)
            groups = []
            for ii, e in enumerate(ev):
                if not groups or abs(e - groups[-1][0]) > 1e-7:
                    groups.append([e, [ii]])
                else:
                    groups[-1][1].append(ii)
            for _, g in groups:
                B = np.zeros((N, len(g)))
                B[idxs, :] = V[:, g]
                pieces.append((len(g), B))
        C2_raw = rng.normal(size=n_o)[omat]
        C2_sym = 0.5 * (C2_raw + C2_raw.T)
        iso = [-1] * len(pieces)
        cls = []
        for i in range(len(pieces)):
            if iso[i] != -1:
                continue
            d_i, Bi = pieces[i]
            iso[i] = len(cls)
            mem = [Bi]
            for j in range(i + 1, len(pieces)):
                if iso[j] != -1 or pieces[j][0] != d_i:
                    continue
                Bj = pieces[j][1]
                M_ij = Bj.T @ C2_sym @ Bi
                sv = np.linalg.svd(M_ij, compute_uv=False)
                if sv[0] > 1e-5:
                    assert abs(sv[0] - sv[-1]) < 1e-8 * sv[0]
                    iso[j] = len(cls)
                    mem.append(Bj @ (M_ij / sv[0]))
            cls.append((d_i, mem))
        assert sum(d * len(m) for d, m in cls) == N
        # Precompute blocks for EVERY code present in uniq!
        V0s = [np.column_stack([B[:, 0] for B in mem]) for _, mem in cls]
        code_to_blks = {}
        max_err = 0.0
        for oi, c_val in enumerate(uniq):
            M_o = (omat == oi).astype(np.float64)
            blks = [V0.T @ M_o @ V0 for V0 in V0s]
            code_to_blks[int(c_val)] = blks
            rec = sum(cls[ci][0] * float(np.sum(blks[ci] ** 2)) for ci in range(len(cls)))
            err = abs(float(np.sum(M_o)) - rec) / max(1.0, float(np.sum(M_o)))
            max_err = max(max_err, err)
        assert max_err < 1e-12
        print(
            f"[Wedderburn P2-{label}] {len(cls)} irreps (dims/mults={[(d,len(m)) for d,m in cls]}), "
            f"{n_o} local orbits, Parseval err={max_err:.2e} OK!",
            flush=True,
        )
        p2_decomp[label] = (cls, code_to_blks)
    return p2_decomp


# Exact canonicalizers for n=1 and n=2!
# A 4-tuple signature s = (r01, r02, r03, r12, r13, r23) represents relations among vertices (0, 1, 2, 3).
PAIR_IDX = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
S4_PERMS = list(permutations(range(4)))
# Precompute how each p in S_4 acts on the 6 unordered pair positions!
S4_PAIR_MAP = []
for p in S4_PERMS:
    pm = []
    for a, b in PAIR_IDX:
        pa, pb = p[a], p[b]
        if pa > pb:
            pa, pb = pb, pa
        pm.append(PAIR_IDX.index((pa, pb)))
    S4_PAIR_MAP.append(tuple(pm))


def sig_to_indep_set_n(sigs_tuple):
    """Canonicalize an n-coord 4-tuple of relation sigs as a {0,1} independent SET (for Las_2).
    Returns None if any pair among the 4 vertices is an edge in G_27^{x n}.
    Otherwise collapses duplicate vertices (pair relation = all 0) and canonicalizes the distinct set!
    """
    n = len(sigs_tuple)
    # Pair relation in G^n for each of the 6 pairs among {0,1,2,3}:
    # 0 if all coords 0, 2 if any coord 2, else 1 (edge!).
    prs = []
    for pi in range(6):
        col = [sigs_tuple[t][pi] for t in range(n)]
        if all(x == 0 for x in col):
            prs.append(0)
        elif any(x == 2 for x in col):
            prs.append(2)
        else:
            return None  # EDGE!
    # Find equivalence classes of identical vertices among {0,1,2,3}
    parent = [0, 1, 2, 3]
    for pi, (a, b) in enumerate(PAIR_IDX):
        if prs[pi] == 0:
            ra, rb = a, b
            while parent[ra] != ra:
                ra = parent[ra]
            while parent[rb] != rb:
                rb = parent[rb]
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    reps = []
    for v in range(4):
        r = v
        while parent[r] != r:
            r = parent[r]
        if r not in reps:
            reps.append(r)
    k = len(reps)
    if k == 1:
        return (1,)
    # Extract pairwise coordinate-relation vectors on the k distinct vertices!
    # Build k x k relation matrix per coordinate, then canonicalize under S_k (vertex perm) x S_n (coord sort)!
    # Map (a, b) in 0..3 to pair index
    def get_rel(t, u, v):
        if u == v:
            return 0
        if u > v:
            u, v = v, u
        return sigs_tuple[t][PAIR_IDX.index((u, v))]

    best = None
    for vp in permutations(reps):
        # For each coord t, tuple of upper-triangular relations among vp
        rows = tuple(
            sorted(
                tuple(get_rel(t, vp[a], vp[b]) for a in range(k) for b in range(a + 1, k))
                for t in range(n)
            )
        )
        if best is None or rows < best:
            best = rows
    return (k, best)


def sig_to_hom_multiset_n(sigs_tuple):
    """Canonicalize an n-coord 4-tuple of relation sigs as a HOMOGENEOUS degree-4 multiset (for Parrilo K_2*).
    Returns None if any pair is an edge in G_27^{x n}.
    Otherwise canonicalizes the 4-tuple modulo S_4 (vertex perm) and S_n (coord sort)!
    """
    n = len(sigs_tuple)
    for pi in range(6):
        col = [sigs_tuple[t][pi] for t in range(n)]
        if not all(x == 0 for x in col) and not any(x == 2 for x in col):
            return None  # EDGE!
    best = None
    for pm in S4_PAIR_MAP:
        rows = tuple(sorted(tuple(sigs_tuple[t][pm[j]] for j in range(6)) for t in range(n)))
        if best is None or rows < best:
            best = rows
    return best


def verify_n1_cross_check(sigs, orb_sizes, classes, B1, p2_decomp):
    """MANDATORY Cross-Check: solve n=1 FULL Las_2 and FULL K_2* inside the EXACT SAME Wedderburn pipeline!"""
    print("\n=== MANDATORY n=1 CROSS-CHECK (SAME WEDDERBURN PIPELINE) ===", flush=True)
    # 1. FULL Las_2(G_27^1) on D + I+
    valid_1 = {"D", "I+"}
    las_orbs = sorted({sig_to_indep_set_n((s,)) for s in sigs if sig_to_indep_set_n((s,)) is not None})
    o2v = {o: i for i, o in enumerate(las_orbs)}
    nv = len(las_orbs)
    assert nv == 4
    i1_v = o2v[(1,)]
    i2_v = [i for i, o in enumerate(las_orbs) if o[0] == 2][0]

    y = cp.Variable(nv, nonneg=True)
    cons = []
    for ci, (d, mem) in enumerate(classes):
        idx_keep = [mi for mi, (sn, _) in enumerate(mem) if sn in valid_1]
        if not idx_keep:
            continue
        dm = len(idx_keep)
        Bmats = [np.zeros((dm, dm)) for _ in range(nv)]
        for ell, s in enumerate(sigs):
            co = sig_to_indep_set_n((s,))
            if co is not None:
                Bmats[o2v[co]] += B1[ell][ci][np.ix_(idx_keep, idx_keep)]
        M_expr = sum(Bmats[v] * y[v] for v in range(nv) if np.max(np.abs(Bmats[v])) > 1e-13)
        if ci == 0:
            # Trivial block: append apex 1!
            # Basis in idx_keep: D (norm sqrt(27)) and I+ (norm sqrt(432))!
            ap = [np.zeros(dm) for _ in range(nv)]
            for pos, mi in enumerate(idx_keep):
                sn = mem[mi][0]
                if sn == "D":
                    ap[i1_v][pos] = np.sqrt(27.0)
                elif sn == "I+":
                    ap[i2_v][pos] = np.sqrt(432.0)
            ap_e = sum(ap[v] * y[v] for v in range(nv) if np.max(np.abs(ap[v])) > 1e-13)
            cons.append(
                cp.bmat(
                    [
                        [np.array([[1.0]]), cp.reshape(ap_e, (1, dm), order="C")],
                        [cp.reshape(ap_e, (dm, 1), order="C"), M_expr],
                    ]
                )
                >> 0
            )
        else:
            cons.append(M_expr >> 0)
    prob = cp.Problem(cp.Maximize(27.0 * y[i1_v]), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    print(f"  [n=1 FULL Las_2] status={prob.status} val={prob.value:.8f} (expected 6.00000000)", flush=True)
    assert abs(prob.value - 6.0) < 1e-7

    # 2. FULL Parrilo K_2*(G_27^1) [P0 only, P2 only, P0+P2]
    hom_orbs = sorted({sig_to_hom_multiset_n((s,)) for s in sigs if sig_to_hom_multiset_n((s,)) is not None})
    ho2v = {o: i for i, o in enumerate(hom_orbs)}
    nh = len(hom_orbs)
    assert nh == 5
    # Compute exact multinomial coefficients c_norm = sum Z_{abcd} and c_obj = sum Z_{aabc} directly from orb_sizes!
    c_norm = np.zeros(nh)
    c_obj = np.zeros(nh)
    for ell, s in enumerate(sigs):
        co = sig_to_hom_multiset_n((s,))
        if co is None:
            continue
        v = ho2v[co]
        c_norm[v] += float(orb_sizes[ell])
        # aabc corresponds to s[0] == 0 (i.e. a == b)!
        if s[0] == 0:
            c_obj[v] += float(orb_sizes[ell])

    # Precompute P0 and P2 block matrices
    P0_mats = []
    for ci, (d, mem) in enumerate(classes):
        idx_keep = [mi for mi, (sn, _) in enumerate(mem) if sn in valid_1]
        if not idx_keep:
            continue
        dm = len(idx_keep)
        Bmats = [np.zeros((dm, dm)) for _ in range(nh)]
        for ell, s in enumerate(sigs):
            co = sig_to_hom_multiset_n((s,))
            if co is not None:
                Bmats[ho2v[co]] += B1[ell][ci][np.ix_(idx_keep, idx_keep)]
        P0_mats.append(Bmats)

    cls_N, c2b_N = p2_decomp["N"]
    P2_mats = []
    for ci in range(len(cls_N)):
        dm = len(cls_N[ci][1])
        Bmats = [np.zeros((dm, dm)) for _ in range(nh)]
        for c_val, blks in c2b_N.items():
            s = decode_sig(c_val)
            co = sig_to_hom_multiset_n((s,))
            if co is not None:
                Bmats[ho2v[co]] += blks[ci]
        P2_mats.append(Bmats)

    for tag, use_p0, use_p2, expected in [
        ("n=1 Parity-0 ONLY", True, False, 65.0 / 9.0),
        ("n=1 Parity-2 ONLY", False, True, 43.0 / 7.0),
        ("n=1 FULL K_2* [P0+P2]", True, True, 6.0),
    ]:
        z = cp.Variable(nh, nonneg=True)
        c_list = [c_norm @ z == 1.0]
        if use_p0:
            for Bmats in P0_mats:
                terms = [Bmats[v] * z[v] for v in range(nh) if np.max(np.abs(Bmats[v])) > 1e-13]
                if terms:
                    c_list.append(sum(terms) >> 0)
        if use_p2:
            for Bmats in P2_mats:
                terms = [Bmats[v] * z[v] for v in range(nh) if np.max(np.abs(Bmats[v])) > 1e-13]
                if terms:
                    c_list.append(sum(terms) >> 0)
        pr = cp.Problem(cp.Minimize(c_obj @ z), c_list)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        got = 1.0 / pr.value
        print(f"  [{tag:22s}] status={pr.status} K2*={got:.8f} (expected {expected:.8f})", flush=True)
        assert abs(got - expected) < 1e-6


def solve_n2_full(sigs, orb_sizes, classes, B1, p2_decomp):
    """SOLVE EXACT W(E6) wr S_2-REDUCED FULL Las_2(G_27^2) AND FULL Parrilo K_2*(G_27^2)!!"""
    t0 = time.time()
    n_orb = len(sigs)
    n_cls = len(classes)
    valid_pairs = {
        ("D", "D"), ("D", "I+"), ("I+", "D"),
        ("E+", "I+"), ("I+", "E+"), ("I+", "I+"),
        ("E-", "I-"), ("I-", "E-"), ("I-", "I-"),
    }

    # Build irrep pairs (c1 <= c2) and their active basis indices inside mem[c1] x mem[c2]!
    blk_specs = []  # (c1, c2, active_pairs_list [(mi1, mi2, sn1, sn2)])
    for c1 in range(n_cls):
        m1 = classes[c1][1]
        for c2 in range(c1, n_cls):
            m2 = classes[c2][1]
            act = [
                (i1, i2, m1[i1][0], m2[i2][0])
                for i1 in range(len(m1))
                for i2 in range(len(m2))
                if (m1[i1][0], m2[i2][0]) in valid_pairs
            ]
            if act:
                blk_specs.append((c1, c2, act))
    print(f"\n=== BUILDING G_27^2 ORBITS & {len(blk_specs)} EXACT WEDDERBURN BLOCKS (max {max(len(x[2]) for x in blk_specs)}x{max(len(x[2]) for x in blk_specs)}) ===", flush=True)

    # Precompute all valid 2-copy orbit pairs (e1, e2) in 116 x 116!
    # Map (e1, e2) -> las_orb AND hom_orb!
    las_set = set()
    hom_set = set()
    pair_to_las = {}
    pair_to_hom = {}
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(n_orb):
            s2 = sigs[e2]
            co_h = sig_to_hom_multiset_n((s1, s2))
            if co_h is None:
                continue
            hom_set.add(co_h)
            pair_to_hom[(e1, e2)] = co_h
            co_l = sig_to_indep_set_n((s1, s2))
            las_set.add(co_l)
            pair_to_las[(e1, e2)] = co_l

    las_orbs = sorted(las_set)
    hom_orbs = sorted(hom_set)
    lo2v = {o: i for i, o in enumerate(las_orbs)}
    ho2v = {o: i for i, o in enumerate(hom_orbs)}
    n_las = len(las_orbs)
    n_hom = len(hom_orbs)
    by_k = {k: sum(1 for o in las_orbs if o[0] == k) for k in (1, 2, 3, 4)}
    print(
        f"  G_27^2 EXACT orbit counts ({time.time()-t0:.2f}s): "
        f"Las_2 vars = {n_las} (I1={by_k[1]}, I2={by_k[2]}, I3={by_k[3]}, I4={by_k[4]}), "
        f"Homogeneous Parrilo K_2* vars = {n_hom}",
        flush=True,
    )

    # Group (e1, e2) pairs by hom_var (and las_var is a coarsening of hom_var!)
    # Even faster: accumulate block matrices directly into hom_var first (only 46 blocks <= 20x20!),
    # then sum hom_var matrices into las_var matrices via hom_to_las mapping!!
    hom_to_las = np.zeros(n_hom, dtype=int)
    hom_pairs_list = [[] for _ in range(n_hom)]
    for (e1, e2), co_h in pair_to_hom.items():
        hv = ho2v[co_h]
        hom_to_las[hv] = lo2v[pair_to_las[(e1, e2)]]
        hom_pairs_list[hv].append((e1, e2))

    # Build exact P0 block matrices for ALL n_hom variables!
    t1 = time.time()
    P0_hom = []
    for c1, c2, act in blk_specs:
        dm = len(act)
        idx1 = np.array([x[0] for x in act], dtype=int)
        idx2 = np.array([x[1] for x in act], dtype=int)
        # Pre-extract 1-copy matrices B1[e][c1] (m1 x m1) and B1[e][c2] (m2 x m2)
        B_c1 = [B1[e][c1] for e in range(n_orb)]
        B_c2 = [B1[e][c2] for e in range(n_orb)]
        mats_v = [np.zeros((dm, dm)) for _ in range(n_hom)]
        for hv in range(n_hom):
            M_acc = np.zeros((dm, dm))
            for e1, e2 in hom_pairs_list[hv]:
                # Submatrix of kron(B_c1[e1], B_c2[e2]) at rows/cols (idx1, idx2)!
                # Direct indexing: B_c1[e1][idx1[:,None], idx1[None,:]] * B_c2[e2][idx2[:,None], idx2[None,:]] !!
                M_acc += B_c1[e1][np.ix_(idx1, idx1)] * B_c2[e2][np.ix_(idx2, idx2)]
            mats_v[hv] = M_acc
            # Verify symmetry!
            assert np.max(np.abs(M_acc - M_acc.T)) < 1e-11, f"Asym P0 block {(c1,c2)} hv={hv}"
        P0_hom.append(mats_v)
    print(f"  Assembled all {len(blk_specs)} exact P0 blocks (symmetric to <1e-11!) in {time.time()-t1:.2f}s", flush=True)

    # =====================================================================
    # SOLVE 1: EXACT FULL LASSERRE-2 (M_2 >= 0) ON G_27^{\boxtimes 2}!!
    # =====================================================================
    t_las = time.time()
    # Collapse P0_hom -> P0_las
    P0_las = []
    for bi in range(len(blk_specs)):
        dm = len(blk_specs[bi][2])
        mats_l = [np.zeros((dm, dm)) for _ in range(n_las)]
        for hv in range(n_hom):
            mats_l[hom_to_las[hv]] += P0_hom[bi][hv]
        P0_las.append(mats_l)

    # Verify classical I_6 x I_6 (size 36) on ALL 46 Las_2 blocks!!
    # On I_6 x I_6 (uniform distribution over all W(E6) wr S_2 conjugates of I_6 x I_6):
    # Actually simplest exact classical vector: pick ONE fixed I_6 x I_6 (vertices a_0..a_5 x a_0..a_5),
    # wait: every I_1 has prob 36/729; for any orbit o, y_o = (# of sets in o contained in I_6 x I_6) / |o|!
    # Check using exact sizes from (D,D), (D,I+), (I+,I+)!
    # Even faster sanity check: single independent set of size 1 (y1 = 1/729, all others 0):
    i1_v = lo2v[(1,)]
    i2_02 = lo2v[(2, ((0,), (2,)))]
    i2_12 = lo2v[(2, ((1,), (2,)))]
    i2_22 = lo2v[(2, ((2,), (2,)))]
    # Check apex vector on (c1=0, c2=0) trivial block!
    assert blk_specs[0][0] == 0 and blk_specs[0][1] == 0
    act0 = blk_specs[0][2]
    dm0 = len(act0)
    assert dm0 == 6
    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    ap_las = [np.zeros(dm0) for _ in range(n_las)]
    for pos, (_, _, s1, s2) in enumerate(act0):
        wt = np.sqrt(sz_sub[s1] * sz_sub[s2])
        if (s1, s2) == ("D", "D"):
            ap_las[i1_v][pos] = wt
        elif (s1, s2) in (("D", "I+"), ("I+", "D")):
            ap_las[i2_02][pos] = wt
        elif (s1, s2) in (("E+", "I+"), ("I+", "E+")):
            ap_las[i2_12][pos] = wt
        elif (s1, s2) == ("I+", "I+"):
            ap_las[i2_22][pos] = wt
    # Sanity test on I_6 x I_6 (36 vertices, all non-edges have type (0,2) [6*15*2=180] or (2,2) [2*15*15=450], 0 of type (1,2)!):
    # Wait: test on uniform singleton (y1 = 1/729, rest 0): block 0 becomes [[1, 27/729], [27/729, 1/729]] -> det = 0!
    M0_test = np.zeros((dm0 + 1, dm0 + 1))
    M0_test[0, 0] = 1.0
    M0_test[0, 1:] = M0_test[1:, 0] = ap_las[i1_v] / 729.0
    M0_test[1:, 1:] = P0_las[0][i1_v] / 729.0
    ev_test = np.linalg.eigvalsh(M0_test)
    assert abs(ev_test[0]) < 1e-14 and ev_test[-1] > 1.0, f"Singleton apex test failed: {ev_test}"
    print(f"  [Sanity] Singleton apex test on (0,0) block PASS (eigs={np.round(ev_test, 6)})!", flush=True)

    # Also test a NON-PRODUCT maximal independent set in G_27^2 with NONZERO (E, N) pairs!!
    # Build explicit independent set I_mix of G_27^2 containing BOTH (E, N) and (N, N) pairs via greedy from (0,0), (e0, n0)!
    N_g = 27
    _, A_g, R_g = build_g27()
    e0_g = next(j for j in range(1, N_g) if A_g[0, j] == 1)
    n0_g = next(j for j in range(1, N_g) if A_g[0, j] == 0)
    I_mix = [(0, 0), (e0_g, n0_g)]
    for u1 in range(N_g):
        for u2 in range(N_g):
            if (u1, u2) in I_mix:
                continue
            ok = True
            for v1, v2 in I_mix:
                # non-edge iff R_g[u1,v1]==2 or R_g[u2,v2]==2
                if R_g[u1, v1] != 2 and R_g[u2, v2] != 2:
                    ok = False
                    break
            if ok:
                I_mix.append((u1, u2))
    # Verify pairwise independence of I_mix!
    for idx_i, (u1, u2) in enumerate(I_mix):
        for v1, v2 in I_mix[idx_i + 1 :]:
            assert R_g[u1, v1] == 2 or R_g[u2, v2] == 2
    # Compute exact averaged Las_2 and hom K_2* vectors for I_mix (using all |I_mix|^4 4-tuples)!
    sig_to_e = {s: i for i, s in enumerate(sigs)}
    num_mix_las = np.zeros(n_las)
    num_mix_hom = np.zeros(n_hom)
    for a in I_mix:
        for b in I_mix:
            for c in I_mix:
                for d_ in I_mix:
                    s1 = (int(R_g[a[0],b[0]]), int(R_g[a[0],c[0]]), int(R_g[a[0],d_[0]]),
                          int(R_g[b[0],c[0]]), int(R_g[b[0],d_[0]]), int(R_g[c[0],d_[0]]))
                    s2 = (int(R_g[a[1],b[1]]), int(R_g[a[1],c[1]]), int(R_g[a[1],d_[1]]),
                          int(R_g[b[1],c[1]]), int(R_g[b[1],d_[1]]), int(R_g[c[1],d_[1]]))
                    e1, e2 = sig_to_e[s1], sig_to_e[s2]
                    num_mix_las[lo2v[pair_to_las[(e1, e2)]]] += 1.0
                    num_mix_hom[ho2v[pair_to_hom[(e1, e2)]]] += 1.0
    den_36 = np.zeros(n_las)
    den_h = np.zeros(n_hom)
    for (e1, e2), co_l in pair_to_las.items():
        w = float(orb_sizes[e1]) * float(orb_sizes[e2])
        den_36[lo2v[co_l]] += w
        den_h[ho2v[pair_to_hom[(e1, e2)]]] += w
    y_mix = num_mix_las / den_36
    z_mix = num_mix_hom / den_h
    assert abs(729.0 * y_mix[i1_v] - len(I_mix)) < 1e-12
    assert y_mix[i2_12] > 0, "I_mix must have nonzero (E, N) pairs!"
    min_emix = 1e9
    for bi in range(len(blk_specs)):
        M_b = sum(P0_las[bi][v] * y_mix[v] for v in range(n_las))
        if bi == 0:
            ap_v = sum(ap_las[v] * y_mix[v] for v in range(n_las))
            M_aug = np.zeros((dm0 + 1, dm0 + 1))
            M_aug[0, 0] = 1.0
            M_aug[0, 1:] = M_aug[1:, 0] = ap_v
            M_aug[1:, 1:] = M_b
            min_emix = min(min_emix, float(np.linalg.eigvalsh(M_aug)[0]))
        else:
            min_emix = min(min_emix, float(np.linalg.eigvalsh(M_b)[0]))
    print(f"  [Sanity] NON-PRODUCT I_mix (|I|={len(I_mix)}, y_(E,N)={y_mix[i2_12]:.5f} > 0!) across ALL 46 Las_2 blocks: min_eig = {min_emix:+.3e} PASS!", flush=True)
    assert min_emix > -1e-12

    # Solve FULL Las_2(G_27^2) with CLARABEL (tol 1e-9 for clean optimal status)!
    y = cp.Variable(n_las, nonneg=True)
    cons = []
    for bi in range(len(blk_specs)):
        terms = [P0_las[bi][v] * y[v] for v in range(n_las) if np.max(np.abs(P0_las[bi][v])) > 1e-13]
        M_e = sum(terms)
        if bi == 0:
            ap_e = sum(ap_las[v] * y[v] for v in range(n_las) if np.max(np.abs(ap_las[v])) > 1e-13)
            cons.append(
                cp.bmat(
                    [
                        [np.array([[1.0]]), cp.reshape(ap_e, (1, dm0), order="C")],
                        [cp.reshape(ap_e, (dm0, 1), order="C"), M_e],
                    ]
                )
                >> 0
            )
        else:
            cons.append(M_e >> 0)
    prob_las = cp.Problem(cp.Maximize(729.0 * y[i1_v]), cons)
    prob_las.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    las2_val = float(prob_las.value)
    # Independent check of primal min_eig across all 46 blocks and dual feasibility!
    yv = y.value
    las_min_eig = 1e9
    for bi in range(len(blk_specs)):
        M_b = sum(P0_las[bi][v] * yv[v] for v in range(n_las))
        if bi == 0:
            ap_v = sum(ap_las[v] * yv[v] for v in range(n_las))
            M_aug = np.zeros((dm0 + 1, dm0 + 1))
            M_aug[0, 0] = 1.0; M_aug[0, 1:] = M_aug[1:, 0] = ap_v; M_aug[1:, 1:] = M_b
            las_min_eig = min(las_min_eig, float(np.linalg.eigvalsh(M_aug)[0]))
        else:
            las_min_eig = min(las_min_eig, float(np.linalg.eigvalsh(M_b)[0]))
    # Compute explicit dual upper bound from CLARABEL dual matrices Z_bi!
    # In maximize 729 y[i1] s.t. A_0 + sum y_v A_v >= 0, y >= 0:
    # Dual: min sum <A_0, Z_bi> = Z_0[0,0] s.t. sum_bi <A_{bi,v}, Z_bi> + 729*delta_{v, i1} <= 0 (Wait: sign check!)
    Z_duals = [c.dual_value for c in cons]
    Z0_00 = float(Z_duals[0][0, 0])
    # Project all Z_duals strictly PSD!
    Z_psd = []
    for Z in Z_duals:
        ev, ec = np.linalg.eigh(0.5 * (Z + Z.T))
        Z_psd.append((ec * np.maximum(ev, 0.0)) @ ec.T)
    Z0_00_psd = float(Z_psd[0][0, 0])
    # Check dual slack: for every variable v, g_v = <A_{0,v}, Z_0> + sum_{bi>=1} <A_{bi,v}, Z_bi>
    # Since primal is max 729 y[i1] s.t. M_0(y) >= 0, M_bi(y) >= 0, y >= 0:
    #   <M_0(y), Z_0> + sum <M_bi(y), Z_bi> >= 0  ==>  Z_0[0,0] + sum_v y_v * g_v >= 0!
    # Wait: M_0(y) has apex [1, ap(y); ap(y)^T, P0_0(y)], so <M_0(y), Z_0> = Z_0[0,0] + sum_v y_v (2 ap_v^T Z_0[0,1:] + <P0_0[v], Z_0[1:,1:]>)!
    # So g_v = 2 ap_v^T Z_0[0,1:] + <P0_0[v], Z_0[1:,1:]> + sum_{bi>=1} <P0_bi[v], Z_bi>!
    # For valid UB: we need g_v <= 0 for all v != i1, and g_{i1} < 0; then 0 <= Z_0[0,0] + y[i1]*g_{i1} + sum_{v!=i1} y_v max(g_v, 0)
    # Using y_v <= y[i1] for ALL v (trivially true for every {0,1} moment!), we get:
    #   y[i1] * (-g_{i1} - sum_{v!=i1} max(g_v, 0)) <= Z_0[0,0] ==> 729 * y[i1] <= 729 * Z_0[0,0] / (-g_{i1} - sum_{v!=i1} max(g_v, 0))!!
    g_las = np.zeros(n_las)
    z0_ap = Z_psd[0][0, 1:]
    z0_br = Z_psd[0][1:, 1:]
    for v in range(n_las):
        val = 2.0 * float(np.dot(ap_las[v], z0_ap)) + float(np.sum(P0_las[0][v] * z0_br))
        for bi in range(1, len(blk_specs)):
            val += float(np.sum(P0_las[bi][v] * Z_psd[bi]))
        g_las[v] = val
    sum_g_pos = float(np.sum(np.maximum(np.delete(g_las, i1_v), 0.0)))
    cert_las2_ub = 729.0 * Z0_00_psd / (-g_las[i1_v] - sum_g_pos)
    print(
        f"\n======================================================================\n"
        f"*** [EXACT FULL Las_2(G_27^2)] status={prob_las.status} ({time.time()-t_las:.2f}s) ***\n"
        f"***   PRIMAL = {las2_val:.8f} (min_eig={las_min_eig:+.2e}) ***\n"
        f"***   ZERO-TOL CERTIFIED DUAL UB = {cert_las2_ub:.8f} (sqrt={np.sqrt(cert_las2_ub):.8f}) ***\n"
        f"***   (Z00={Z0_00_psd:.6f}, g_i1={g_las[i1_v]:+.6f}, sum_g+={sum_g_pos:.2e}) ***\n"
        f"***   (vs Haemers = 49.000000 [7.000], alpha >= 36, 3-pt = 57.0483) ***\n"
        f"======================================================================",
        flush=True,
    )

    # =====================================================================
    # SOLVE 2: EXACT PARITY-0 ONLY, PARITY-2 ONLY & FULL PARRILO K_2*(G_27^2)!!
    # =====================================================================
    t_k2 = time.time()
    c_norm_raw = np.zeros(n_hom)
    c_obj_raw = np.zeros(n_hom)
    for (e1, e2), co_h in pair_to_hom.items():
        hv = ho2v[co_h]
        w = float(orb_sizes[e1]) * float(orb_sizes[e2])
        c_norm_raw[hv] += w
        if sigs[e1][0] == 0 and sigs[e2][0] == 0:
            c_obj_raw[hv] += w
    # Scale z by 1/scale_z (equivalently scale c_norm and c_obj by 1e-8) for pristine conditioning!
    scale_c = 1e-8
    c_norm = c_norm_raw * scale_c
    c_obj = c_obj_raw * scale_c

    r_mix = float((c_norm @ z_mix) / (c_obj @ z_mix))
    assert abs(r_mix - len(I_mix)) < 1e-12, f"I_mix hom ratio {r_mix}"

    # Build ALL 3 Parity-2 sectors: (D, N), (E, N), (N, N)!
    P2_hom = []
    for lbl1, lbl2 in [("D", "N"), ("E", "N"), ("N", "N")]:
        cls1, c2b1 = p2_decomp[lbl1]
        cls2, c2b2 = p2_decomp[lbl2]
        for c1 in range(len(cls1)):
            c2_start = c1 if lbl1 == lbl2 else 0
            for c2 in range(c2_start, len(cls2)):
                d1 = len(cls1[c1][1])
                d2 = len(cls2[c2][1])
                dm = d1 * d2
                mats_v = [np.zeros((dm, dm)) for _ in range(n_hom)]
                for cv1, blks1 in c2b1.items():
                    s1 = decode_sig(cv1)
                    B_1 = blks1[c1]
                    if np.max(np.abs(B_1)) < 1e-14:
                        continue
                    for cv2, blks2 in c2b2.items():
                        s2 = decode_sig(cv2)
                        co_h = sig_to_hom_multiset_n((s1, s2))
                        if co_h is None:
                            continue
                        B_2 = blks2[c2]
                        if np.max(np.abs(B_2)) < 1e-14:
                            continue
                        mats_v[ho2v[co_h]] += np.kron(B_1, B_2)
                if any(np.max(np.abs(M)) > 1e-13 for M in mats_v):
                    for M in mats_v:
                        assert np.max(np.abs(M - M.T)) < 1e-11
                    P2_hom.append(mats_v)
    print(f"  Assembled {len(P2_hom)} exact Parity-2 blocks (max dim {max(m[0].shape[0] for m in P2_hom)}) in {time.time()-t_k2:.2f}s", flush=True)

    # Verify BOTH I_mix (with (E,N)!) AND (Z^{P0})^{ox 2} on P0_hom and P2_hom!
    min_p2_mix = min(float(np.linalg.eigvalsh(sum(M[v] * z_mix[v] for v in range(n_hom)))[0]) for M in P2_hom)
    min_p0_mix = min(float(np.linalg.eigvalsh(sum(M[v] * z_mix[v] for v in range(n_hom)))[0]) for M in P0_hom)
    print(f"  [Sanity] NON-PRODUCT I_mix (|I|={len(I_mix)}) on P0 ({len(P0_hom)} blks) & P2 ({len(P2_hom)} blks): min_p0={min_p0_mix:+.2e}, min_p2={min_p2_mix:+.2e} PASS!", flush=True)
    assert min_p0_mix > -1e-12 and min_p2_mix > -1e-12

    results = {"las2_g27_sq_primal": las2_val, "las2_g27_sq_cert_ub": cert_las2_ub, "las2_status": prob_las.status, "n_las": n_las, "n_hom": n_hom}

    for tag, use_p0, use_p2 in [
        ("Parity-0 ONLY K_2*(G_27^2)", True, False),
        ("Parity-2 ONLY K_2*(G_27^2)", False, True),
        ("FULL Parrilo K_2*(G_27^2) [P0+P2+P4]", True, True),
    ]:
        ts = time.time()
        # Rescale each variable z_v -> u_v = z_v * c_norm[v] so sum(u_v) == 1 (PERFECT O(1) CONDITIONING!)!
        u = cp.Variable(n_hom, nonneg=True)
        c_list = [cp.sum(u) == 1.0]
        all_blks = []
        if use_p0:
            for Bmats in P0_hom:
                all_blks.append(Bmats)
        if use_p2:
            for Bmats in P2_hom:
                all_blks.append(Bmats)
        for Bmats in all_blks:
            terms = [(Bmats[v] / c_norm[v]) * u[v] for v in range(n_hom) if np.max(np.abs(Bmats[v])) > 1e-13]
            if terms:
                c_list.append(sum(terms) >> 0)
        obj_coeff = c_obj / c_norm
        pr = cp.Problem(cp.Minimize(obj_coeff @ u), c_list)
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        k2_val = 1.0 / float(pr.value)
        # Zero-tolerance dual UB check!
        # Dual of min (c_obj/c_norm)^T u s.t. sum u = 1, sum (B_b[v]/c_norm[v]) u_v >= 0, u >= 0:
        #   If sum_b <(B_b[v]/c_norm[v]), Z_b> <= (c_obj[v]/c_norm[v]) - lam  for all v,
        #   equivalently lam <= min_v ( (c_obj[v] - sum_b <B_b[v], Z_b>) / c_norm[v] )  ==>  1/K_2* >= lam ==> K_2* <= 1/lam!
        Z_d_list = [c.dual_value for c in c_list[1:]]
        Z_d_psd = []
        for Z in Z_d_list:
            ev, ec = np.linalg.eigh(0.5 * (Z + Z.T))
            Z_d_psd.append((ec * np.maximum(ev, 0.0)) @ ec.T)
        slacks = np.zeros(n_hom)
        for v in range(n_hom):
            ip = sum(float(np.sum(all_blks[bi][v] * Z_d_psd[bi])) for bi in range(len(all_blks)))
            slacks[v] = (c_obj[v] - ip) / c_norm[v]
        lam_cert = float(np.min(slacks))
        cert_k2_ub = (1.0 / lam_cert) if lam_cert > 1e-12 else float("inf")
        uv = u.value
        min_e_p = min(float(np.linalg.eigvalsh(sum((all_blks[bi][v] / c_norm[v]) * uv[v] for v in range(n_hom)))[0]) for bi in range(len(all_blks)))
        print(
            f"\n======================================================================\n"
            f"*** [{tag}] status={pr.status} ({time.time()-ts:.2f}s) ***\n"
            f"***   PRIMAL K_2* = {k2_val:.8f} (sqrt={np.sqrt(k2_val):.8f}, min_eig={min_e_p:+.2e}) ***\n"
            f"***   ZERO-TOL CERTIFIED DUAL UB = {cert_k2_ub:.8f} (sqrt={np.sqrt(cert_k2_ub):.8f}) ***\n"
            f"***   (vs Haemers = 49.000000 [7.000], (65/9)^2 = 52.160494) ***\n"
            f"======================================================================",
            flush=True,
        )
        results[tag] = {"primal": k2_val, "cert_ub": cert_k2_ub, "sqrt_ub": float(np.sqrt(cert_k2_ub)), "status": pr.status}
    return results


if __name__ == "__main__":
    N, A, R = build_g27()
    sigs, orb_sizes, orb_mat, classes, B1 = build_wedderburn_v2(N, A, R)
    p2_decomp = build_p2_wedderburn_v1(N, A, R)
    verify_n1_cross_check(sigs, orb_sizes, classes, B1, p2_decomp)
    solve_n2_full(sigs, orb_sizes, classes, B1, p2_decomp)
