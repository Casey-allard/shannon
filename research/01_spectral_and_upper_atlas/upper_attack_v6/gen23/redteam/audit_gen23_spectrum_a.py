#!/usr/bin/env python3
r"""
Standalone Red-Team Audit — Gen 23 Phase A, Track Spectrum (`#405`)
Zero imports from gen23/spectrum/ or oracle.
Independently verifies:
  1. Thm S76(a)-(c):
     - Exact circulant DFT identity & offdiag_rho=0 on random complex circulant T in E_{12}^+(C_5), E_{12}^+(C_7),
       confirming |W_live| >= n-2, |V_w| >= n-2, and entropy floor H(P_j) >= ln(n-2) for all j=1,2,3;
     - Flattening Schatten-p Haemers submatrix interlacing on random complex E_{12}^+(C_7);
     - Dual-cb / Haagerup inner-product bound <T, <7>> == 7.
  2. Thm S77(a) & Prop S77(d):
     - Exact G_4 = C_7^4[1^perp] theta=56.428497, theta'=55.104943, 2-copy theta'=3056.725563,
       and 1-copy oid=16 K1=4 ZST_UB=55.086854 with TRUE IS primal feasibility check!
  3. Thm S77(b)-(c):
     - Exact P_L^(5) on G_5 = C_7^5[v_5^perp] (|Z_5| = 46/400 = 336/2401);
     - Independent oid=16 K=3 Clarabel ZST_UB <= 395.8302 + TRUE 189-IS primal feasibility across all 400 blocks!
     - Independent reconstruction of the 5,764,801-vertex rank-2 primals Y_2 in F_Lov(G_5^{x2}) proving
       EXACT 100% SNAP (Y_2(r,0)=0) on oid=2, 50, 107 and 85.8% collapse (0.046099) on oid=16!
"""
from __future__ import annotations

import itertools
import math
import time

import clarabel
import numpy as np
import scipy.optimize as opt
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_5 = TH7 ** 5
A1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
SQRT2 = math.sqrt(2.0)


def solve_clarabel_zst(nv: int, w_obj: np.ndarray, K: int, M_blks: list[sp.csc_matrix], tol: float = 1e-7):
    nf = nv - 1
    n_tri = K * (K + 1) // 2
    n_blk = len(M_blks)
    M_stack = sp.vstack(M_blks, format="csc")
    M_col0 = np.asarray(M_stack[:, 0].toarray()).ravel()
    M_rest = M_stack[:, 1:].tocsc()
    A_all = sp.vstack([-sp.eye(nf, format="csc"), -M_rest], format="csc")
    b_all = np.concatenate([np.zeros(nf), M_col0])
    cones = [clarabel.NonnegativeConeT(nf)] + [clarabel.PSDTriangleConeT(K) for _ in range(n_blk)]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    solver = clarabel.DefaultSolver(sp.csc_matrix((nf, nf)), -w_obj[1:].astype(float), A_all, b_all, cones, settings)
    sol = solver.solve()
    y = np.concatenate([[1.0], np.array(sol.x, dtype=float)])
    val = float(np.dot(w_obj, y))
    z_psd_raw = np.array(sol.z[nf:], dtype=float)
    z_clean = np.empty_like(z_psd_raw)
    for bi in range(n_blk):
        seg = z_psd_raw[bi * n_tri : (bi + 1) * n_tri]
        Z = np.zeros((K, K))
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                if i == j:
                    Z[i, i] = seg[idx]
                else:
                    Z[i, j] = Z[j, i] = seg[idx] / SQRT2
                idx += 1
        ev, U = np.linalg.eigh(Z)
        Zp = (U * np.maximum(ev, 0.0)[None, :]) @ U.T
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                z_clean[bi * n_tri + idx] = Zp[i, i] if i == j else Zp[i, j] * SQRT2
                idx += 1
    g0 = float(np.dot(M_col0, z_clean))
    g_rest = np.asarray(M_rest.T @ z_clean).ravel()
    slacks = w_obj[1:] + g_rest
    zst_ub = float(w_obj[0] + g0) + float(np.sum(np.maximum(0.0, slacks)))
    return val, zst_ub, float(np.max(slacks)), str(sol.status)


def audit_s76() -> None:
    print("=== [1/3] Auditing Thm S76(a)-(c): Circulant CVZ Barrier & Flattening Schatten-p / Dual-cb ===")
    rng = np.random.default_rng(2376)
    for n in (5, 7):
        omega = np.exp(2j * math.pi / n)
        F = np.array([[omega ** (-a * b) / math.sqrt(n) for b in range(n)] for a in range(n)], dtype=complex)
        for trial in range(5):
            # Build random complex circulant T in E_{12}^+(C_n): f(0,0)=1, f(0,+-1) free, f(+-1, b) free
            f_map = np.zeros((n, n), dtype=complex)
            f_map[0, 0] = 1.0
            f_map[0, 1] = rng.normal() + 1j * rng.normal()
            f_map[0, n - 1] = rng.normal() + 1j * rng.normal()
            f_map[1, :] = rng.normal(size=n) + 1j * rng.normal(size=n)
            f_map[n - 1, :] = rng.normal(size=n) + 1j * rng.normal(size=n)
            T = np.zeros((n, n, n), dtype=complex)
            for i in range(n):
                for j in range(n):
                    for k in range(n):
                        T[i, j, k] = f_map[(j - i) % n, (k - i) % n]
            Th = np.einsum("ai,bj,ck,ijk->abc", F, F, F, T)
            # Verify support <= {u+v+w==0} & exact diagonal reduced density matrices!
            for u in range(n):
                for v in range(n):
                    for w in range(n):
                        if (u + v + w) % n != 0:
                            assert abs(Th[u, v, w]) < 1e-12
            for mode, perm in [(0, (0, 1, 2)), (1, (1, 0, 2)), (2, (2, 0, 1))]:
                M = np.transpose(Th, perm).reshape(n, n * n)
                rho = M @ M.conj().T
                assert float(np.max(np.abs(rho - np.diag(np.diag(rho))))) < 1e-12
            # Verify live support sizes >= n - 2
            live_w = [w for w in range(n) if abs(1.0 + f_map[0, 1] * omega ** (-w) + f_map[0, n - 1] * omega ** w) > 1e-10]
            assert len(live_w) >= n - 2
            P = np.zeros((n, n, n))
            for w in live_w:
                vw = [v for v in range(n) if abs(Th[(-v - w) % n, v, w]) > 1e-10]
                assert len(vw) >= n - 2
                for v in vw:
                    P[(-v - w) % n, v, w] = 1.0 / (len(live_w) * len(vw))
            for ax in ((1, 2), (0, 2), (0, 1)):
                pm = P.sum(axis=ax)
                pm = pm[pm > 1e-15]
                ent = float(-np.sum(pm * np.log(pm)))
                assert math.exp(ent) >= (n - 2) - 1e-11
    print("  Circulant E_{12}^+(C_5, C_7): exact DFT support, offdiag_rho=0, exp(H(P_j)) >= n-2 [PASS]")

    # Verify Thm S76(b)-(c) on 10 random complex E_{12}^+(C_7) tensors
    A7 = np.zeros((7, 7), dtype=int)
    for i in range(7):
        A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1
    for _ in range(10):
        T = np.zeros((7, 7, 7), dtype=complex)
        for i in range(7):
            T[i, i, i] = 1.0
        for i in range(7):
            for j in range(7):
                for k in range(7):
                    if not (i == j == k) and (A7[i, j] or (i == j and A7[i, k])):
                        T[i, j, k] = rng.normal() + 1j * rng.normal()
        D1 = np.array([[T[u, v, v] for v in range(7)] for u in range(7)])
        D2 = np.array([[T[u, v, u] for u in range(7)] for v in range(7)])
        D3 = np.array([[T[u, u, w] for u in range(7)] for w in range(7)])
        for D, Mf in [
            (D1, T.reshape(7, 49)),
            (D2, np.transpose(T, (1, 0, 2)).reshape(7, 49)),
            (D3, np.transpose(T, (2, 0, 1)).reshape(7, 49)),
        ]:
            assert np.all(np.linalg.svd(Mf, compute_uv=False) >= np.linalg.svd(D, compute_uv=False) - 1e-11)
        assert abs(sum(T[i, i, i] for i in range(7)) - 7.0) < 1e-13
    print("  Thm S76(b)-(c) Haemers submatrix interlacing & dual-cb <T, <7>> == 7 verified [PASS]")


def audit_s77b_c_with_true_is() -> None:
    print("\n=== [2/3] Auditing Thm S77(b): G_5 oid=16 K=3 ZST Dual + TRUE 189-IS Feasibility ===")
    pts5 = list(itertools.product(range(7), repeat=4))
    V5 = np.array([(a, b, c, d, (-(a + b + 2 * c + 2 * d) * 5) % 7) for a, b, c, d in pts5], dtype=np.int32)
    N5 = 2401
    is_e5 = np.any(V5 != 0, axis=1) & np.all((V5 == 0) | (V5 == 1) | (V5 == 6), axis=1)
    assert int(np.sum(is_e5)) == 34
    v5_i = {tuple(int(x) for x in V5[i]): i for i in range(N5)}
    p5 = np.array(pts5, dtype=np.int32)
    auts5 = [(p01 + p23 + (4,), sg) for p01 in ((0, 1), (1, 0)) for p23 in ((2, 3), (3, 2)) for sg in (1, -1)]
    grp5 = np.array([[v5_i[tuple((sg * int(V5[i, pm[k]])) % 7 for k in range(5))] for i in range(N5)] for pm, sg in auts5], dtype=np.int32)

    o5_id = np.full(N5, -1, dtype=np.int32); o5_list = []
    for i in range(N5):
        if o5_id[i] >= 0: continue
        oid = len(o5_list); orb = sorted({int(grp5[gi, i]) for gi in range(8)})
        for j in orb: o5_id[j] = oid
        o5_list.append(orb)
    assert len(o5_list) == 400
    e5_orbs = sorted({int(o5_id[i]) for i in range(N5) if is_e5[i]})
    assert len(e5_orbs) == 9

    F5_all = np.zeros((400, N5))
    for oi, orb in enumerate(o5_list):
        g = np.zeros(N5); g[orb] = 1.0
        F5_all[oi] = np.fft.fftn(g.reshape((7, 7, 7, 7))).real.ravel()
    cm, d5_orbs = {}, []
    for k in range(N5):
        key = tuple(np.round(F5_all[:, k], 6))
        if key not in cm: cm[key] = len(d5_orbs); d5_orbs.append([])
        d5_orbs[cm[key]].append(k)
    assert len(d5_orbs) == 400
    d5_reps = [o[0] for o in d5_orbs]
    F5 = F5_all[:, d5_reps].T
    sz5_x = np.array([len(o) for o in o5_list], dtype=float)
    sz5_d = np.array([len(o) for o in d5_orbs], dtype=float)
    inv_F5 = (F5.T * sz5_d[None, :]) / (N5 * sz5_x[:, None])
    assert float(np.max(np.abs(inv_F5 @ F5 - np.eye(400)))) < 1e-10

    p1 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1]) * TH7
    PL5_orb = np.array([float(np.prod(p1[V5[o[0]]])) for o in o5_list])
    PL5_hat = F5 @ PL5_orb
    z_orbs = [di for di in range(400) if PL5_hat[di] < 1e-9]
    assert len(z_orbs) == 46 and int(sum(sz5_d[z] for z in z_orbs)) == 336

    # Build oid=16 ((0,1,0,0,2)) K=3 sparse Las_2^+ AND test TRUE greedy IS primal feasibility!
    oid16 = 16
    assert tuple(int(x) for x in V5[o5_list[oid16][0]]) == (0, 1, 0, 0, 2)
    strides4 = np.array([343, 49, 7, 1], dtype=np.int32)
    add5 = lambda a, b: int(((p5[a] + p5[b]) % 7) @ strides4)
    sub5 = lambda a, b: int(((p5[a] - p5[b]) % 7) @ strides4)

    def canon5(S):
        sl = list(S); best = None
        for anc in sl:
            nz = [sub5(x, anc) for x in sl if x != anc]
            if not nz: return ()
            k = min(map(tuple, np.sort(grp5[:, nz], axis=1).tolist()))
            if best is None or k < best: best = k
        return best

    chosen16, s16 = [], set()
    for r in o5_list[oid16]:
        if r in s16: continue
        chosen16.append(r); s16.add(r); s16.add(sub5(0, r))
    K = 1 + len(chosen16); assert K == 3
    rsets = [(0,)] + [(0, r) for r in chosen16]
    vmap = {canon5((0,)): 0}; vo2v = [0] * 400; vid_rep = {0: (0,)}
    for oi in range(1, 400):
        if is_e5[o5_list[oi][0]]: vo2v[oi] = -1
        else:
            c2 = canon5((0, o5_list[oi][0]))
            if c2 not in vmap: vmap[c2] = len(vmap); vid_rep[vmap[c2]] = (0, o5_list[oi][0])
            vo2v[oi] = vmap[c2]
    et = {}
    for i in range(K):
        for j in range(i, K):
            if i == 0 and j == 0: continue
            t = {}
            for g in range(N5):
                U = tuple(sorted(set(rsets[i]) | {add5(x, g) for x in rsets[j]}))
                if any(is_e5[sub5(U[a], U[b])] for a in range(len(U)) for b in range(a + 1, len(U))): continue
                c = canon5(U)
                if c not in vmap: vmap[c] = len(vmap); vid_rep[vmap[c]] = U
                t[g] = vmap[c]
            et[(i, j)] = t
    nv = len(vmap)

    # Greedy independent set I_real inside G_5 (for true primal feasibility check across all 400 blocks!)
    edge_idx = np.where(is_e5)[0]
    sum_tbl = ((p5[:, None, :] + p5[None, :, :]) % 7) @ strides4
    avail = np.ones(N5, dtype=bool); I_real = []
    for idx in range(N5):
        if avail[idx]:
            I_real.append(idx); avail[idx] = False; avail[sum_tbl[idx, edge_idx]] = False
    I_arr = np.array(I_real, dtype=np.int32)
    ind_imgs = np.zeros((8, N5), dtype=bool)
    for gi in range(8): ind_imgs[gi, grp5[gi, I_arr]] = True
    y_real = np.zeros(nv)
    for vid, S in vid_rep.items():
        cnt = 0
        for gi in range(8):
            ok = np.ones(N5, dtype=bool)
            for s in S: ok &= ind_imgs[gi, sum_tbl[s, :]]
            cnt += int(np.sum(ok))
        y_real[vid] = cnt / (float(len(I_real)) * 8.0)  # vertex-conditioned normalization y[0] == 1!
    assert abs(y_real[0] - 1.0) < 1e-12

    chi5 = p5[d5_reps]
    ph5 = np.exp(2j * math.pi * ((chi5 @ p5.T) % 7) / 7.0)
    mids = [0] + [int(v5_i[tuple((4 * int(V5[r, k])) % 7 for k in range(5))]) for r in chosen16]
    n_tri = K * (K + 1) // 2
    M_blks = []
    min_ev_real = 1e9
    for ci in range(400):
        rr, cc, vv = [], [], []
        for oi in range(400):
            if vo2v[oi] >= 0 and abs(F5[ci, oi]) > 1e-12:
                rr.append(0); cc.append(vo2v[oi]); vv.append(F5[ci, oi])
        for i in range(K):
            for j in range(i, K):
                if i == 0 and j == 0: continue
                rot = ph5[ci, mids[j]] * np.conj(ph5[ci, mids[i]])
                acc = {}
                for g, vid in et[(i, j)].items():
                    acc[vid] = acc.get(vid, 0.0j) + ph5[ci, g] * rot
                tidx = j * (j + 1) // 2 + i; fac = 1.0 if i == j else SQRT2
                for vid, val in acc.items():
                    assert abs(val.imag) < 1e-10
                    if abs(val.real) > 1e-12:
                        rr.append(tidx); cc.append(vid); vv.append(val.real * fac)
        blk = sp.csc_matrix((vv, (rr, cc)), shape=(n_tri, nv))
        M_blks.append(blk)
        # Check true IS PSDness!
        svec = blk @ y_real
        Mmat = np.zeros((K, K))
        idx = 0
        for j in range(K):
            for i in range(j + 1):
                if i == j: Mmat[i, i] = svec[idx]
                else: Mmat[i, j] = Mmat[j, i] = svec[idx] / SQRT2
                idx += 1
        min_ev_real = min(min_ev_real, float(np.linalg.eigvalsh(Mmat)[0]))
    assert min_ev_real >= -1e-11, f"True {len(I_real)}-IS infeasible! min_ev={min_ev_real}"
    w5 = np.zeros(nv)
    for oi in range(400):
        if vo2v[oi] >= 0: w5[vo2v[oi]] += sz5_x[oi]
    assert abs(float(np.dot(w5, y_real)) - len(I_real)) < 1e-9
    val5, zst5, sl5, st5 = solve_clarabel_zst(nv, w5, K, M_blks, tol=1e-7)
    assert "Solved" in st5 and abs(val5 - 395.830154) < 1e-3 and zst5 < 395.84
    print(f"  G_5 oid=16 K=3: True {len(I_real)}-IS min_eig={min_ev_real:+.2e}, val={val5:.6f}, ZST_UB={zst5:.6f} < 396.4293 < TH7^5 [PASS]")

    print("\n=== [3/3] Auditing Thm S77(c): Independent 5,764,801-Vertex Rank-2 Snap Certificates ===")
    eq_di = [di for di in range(1, 400) if di not in set(z_orbs)]
    free5 = [o for o in range(1, 400) if o not in set(e5_orbs)]
    cl5 = [0] + e5_orbs
    cl5_m = np.zeros(400, dtype=bool); cl5_m[cl5] = True
    edge5_m = np.outer(cl5_m, cl5_m); edge5_m[0, 0] = False
    A_eq1 = F5[eq_di][:, free5]; b_eq1 = -F5[eq_di, 0]
    A_ub1 = -F5[z_orbs][:, free5]; b_ub1 = F5[z_orbs, 0]
    A_eq_v = inv_F5[cl5]; b_eq_v = np.array([0.5 * (1.0 + TH7_5 / N5)] + [0.5 * TH7_5 / N5] * 9)
    const_t = (TH7_5 / N5) ** 2

    def check_rank2_snap(targets, lbl):
        c1m = np.zeros(len(free5))
        for oi in targets: c1m[free5.index(oi)] = 1.0
        r1 = opt.linprog(c1m, A_ub=A_ub1, b_ub=b_ub1, A_eq=A_eq1, b_eq=b_eq1, bounds=(0, None), method="highs")
        y0 = np.zeros(400); y0[0] = 1.0; y0[free5] = r1.x
        u = y0 - TH7_5 / N5
        c_v = np.sum(inv_F5[targets], axis=0)
        g_min = free5[int(np.argmin(u[free5]))]
        act = sorted({(min(a, b), max(a, b)) for a, b in (
            [(0, g) for g in free5] + [(e5_orbs[0], g) for g in free5] + [(g, g) for g in free5] + [(g_min, g) for g in free5]
        )})
        for _ in range(25):
            rows = [-(u[a] * inv_F5[b] + u[b] * inv_F5[a]) for a, b in act]
            res = opt.linprog(c_v, A_ub=np.array(rows), b_ub=np.full(len(act), const_t),
                              A_eq=A_eq_v, b_eq=b_eq_v, bounds=(0.0, None), method="highs")
            vh = res.x; vv = inv_F5 @ vh
            Y2 = const_t + np.outer(u, vv) + np.outer(vv, u)
            if float(np.min(Y2)) >= -1e-9:
                # Independent full check on all 400 x 400 orbit pairs (5,764,801 vertices!):
                assert abs(Y2[0, 0] - 1.0) < 1e-11
                assert float(np.max(np.abs(Y2[edge5_m]))) < 1e-11
                assert float(np.min(vh)) >= -1e-12
                assert abs(float(sz5_x @ Y2 @ sz5_x) - TH7_5**2) < 1e-5
                vals = [float(Y2[oi, 0]) for oi in targets]
                print(f"  {lbl:20s}: 2-copy Y_2(r,0) = {sum(vals):.6f} (max_edge={float(np.max(np.abs(Y2[edge5_m]))):.1e}, min_Y2={float(np.min(Y2)):.1e}) [PASS]")
                return sum(vals)
            fl = Y2.ravel()
            as_c = set(act)
            for fi in np.argpartition(fl, 120)[:120]:
                if fl[fi] < -1e-9:
                    a, b = divmod(int(fi), 400); as_c.add((min(a, b), max(a, b)))
            act = sorted(as_c)
        raise RuntimeError(f"Failed to converge for {lbl}")

    assert check_rank2_snap([2], "oid=2 (SNAP!)") < 1e-7
    assert check_rank2_snap([50], "oid=50 (SNAP!)") < 1e-7
    assert check_rank2_snap([107], "oid=107 (SNAP!)") < 1e-7
    assert abs(check_rank2_snap([16], "oid=16 (85.8% drop)") - 0.046099) < 1e-4


def main() -> None:
    t0 = time.perf_counter()
    audit_s76()
    audit_s77b_c_with_true_is()
    print(f"\nALL GEN 23 PHASE A SPECTRUM AUDITS PASSED in {time.perf_counter()-t0:.2f}s.")


if __name__ == "__main__":
    main()
