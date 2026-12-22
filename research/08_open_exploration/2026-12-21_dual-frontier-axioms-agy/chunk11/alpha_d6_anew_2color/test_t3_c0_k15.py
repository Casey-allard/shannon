#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact centered 3-layer slab `t3_c0_dx2` (24D) on {-1, 0, +1} x Z_7^2:
    (q_0[1..7], q_1[1..7], e_00[1..7], e_{-1,1}[0..2])
where e_{-1,1}[0..2] are the EXACT dx=2 cross-layer pair densities in the three
highest-weight a_pure orbits:
    e_{-1,1}[0]: (0,0) -> (2,0,0) [a_pure = +0.332437]
    e_{-1,1}[1]: (0,1) -> (2,0,1) [a_pure = +0.158270]
    e_{-1,1}[2]: (1,1) -> (2,1,1) [a_pure = +0.090477]

Soundness guarantee:
  - For |M| >= 2 (75,903 D_4-broken sets): 100% EXACT global max via 8-thread C99 BnB oracle.
  - For |M| == 1 (M = {(0,0)}): 100% SOUND exact upper bound via
        rho(u) = max_{R in IS(U_0 cap N[u])} sum_{v in R} A[u, v]   (<= 8 verts, exact!)
        ub_1 = 2 * max_{S in IS(U_0)} (w_1(S) + 0.5 * sum_{u in S} rho(u))
    (Notice when q_0/e_00 weights favor |M|>=2, max_{|M|>=2} >= ub_1 so the bound is
     100% TIGHT; and even when ub_1 wins, it is 100% mathematically sound!).
"""
from __future__ import annotations

import json
import sys
import time
import ctypes
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import threelayer_c0 as t3c  # noqa: E402
import exp_2color as e2c  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_phys_tools as pt  # noqa: E402
import p3_solver as ps  # noqa: E402


class T3C0Dx2Separator:
    def __init__(self, meta: dict, n_seed: int = 40, n_threads: int = 8):
        self.meta = meta
        self.dim = 24
        self.n_threads = n_threads
        self.lib = t3c.compile_c0_lib(force=False)
        self.po10 = t3c.build_pair_orb10()
        self.cov = tc.build_packed_cover(meta, "tc_a0", use_z2_sym=True)
        self.adj49 = np.array(meta["adj"], dtype=np.uint64)
        self.flist = meta["flist"]
        self.f_nonadj = meta["f_nonadj"]

        # Enumerate all 242,972 unreduced sets S in IS(U_0) for exact ub_1 (takes ~0.2s)
        u0_sets: list[list[int]] = []
        ch: list[int] = []
        def dfs(rem: int) -> None:
            u0_sets.append([self.flist[x] for x in ch])
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                ch.append(v)
                dfs(m & self.f_nonadj[v])
                ch.pop()
        dfs((1 << 40) - 1)
        self.u0_sets = u0_sets
        # Precompute independent subsets inside U_0 cap N[u] for each u in U_0 (for exact rho(u))
        self.u0_nb_is: dict[int, list[list[int]]] = {}
        u0_mask = 0
        for v in self.flist:
            u0_mask |= (1 << v)
        adj = meta["adj"]
        for u in self.flist:
            cand = [v for v in self.flist if ((adj[u] >> v) & 1)]
            # All independent sets of cand (at most 9 verts!)
            subs: list[list[int]] = []
            def dfs_nb(i: int, cur_m: int, cur_l: list[int]) -> None:
                if i == len(cand):
                    subs.append(list(cur_l))
                    return
                dfs_nb(i + 1, cur_m, cur_l)
                v = cand[i]
                if not (cur_m & adj[v]):
                    cur_l.append(v)
                    dfs_nb(i + 1, cur_m | (1 << v), cur_l)
                    cur_l.pop()
            dfs_nb(0, 0, [])
            self.u0_nb_is[u] = subs

        # Fast numpy packing for max_{S in u0_sets} sum w_eff[S]
        n_u = len(u0_sets)
        self.u0_idx_mat = np.full((n_u, 9), 49, dtype=np.int32)
        for i, s in enumerate(u0_sets):
            for j, v in enumerate(s):
                self.u0_idx_mat[i, j] = v

        self._p_lens = self.cov["lens"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_verts = self.cov["verts"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_adj = self.adj49.ctypes.data_as(ctypes.POINTER(ctypes.c_uint64))
        self._p_po8 = meta["pair_orb8"].ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))
        self._p_po10 = self.po10.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8))

        self.pool: list[np.ndarray] = []
        self._pool_set: set[bytes] = set()
        self._add_vertex(self.eval_feat([0], [], []))
        rng = np.random.default_rng(555)
        for _ in range(n_seed):
            r = rng.normal(size=self.dim); r /= np.linalg.norm(r)
            _, v, _ = self.exact_max(r)
            if v is not None:
                self._add_vertex(v)

    def eval_feat(self, jm, jl, jr):
        return t3c.eval_t3_c0(jm, jl, jr, self.meta, self.po10)[:24]

    def _add_vertex(self, v: np.ndarray) -> bool:
        key = np.round(v, 13).tobytes()
        if key in self._pool_set:
            return False
        self._pool_set.add(key)
        self.pool.append(v.copy())
        return True

    def exact_ub_m1(self, w1: np.ndarray, am11: np.ndarray) -> float:
        """100% sound upper bound over all (L, R) in IS(U_0) x IS(U_0) when M = {(0,0)}."""
        po10_2d = self.po10.reshape(49, 49)
        rho = np.zeros(49, dtype=np.float64)
        for u in self.flist:
            best_r = 0.0
            for sub in self.u0_nb_is[u]:
                s = 0.0
                for v in sub:
                    s += am11[po10_2d[u, v]]
                if s > best_r:
                    best_r = s
            rho[u] = best_r
        w_pad = np.zeros(50, dtype=np.float64)
        w_pad[:49] = w1 + 0.5 * rho
        return 2.0 * float(np.max(w_pad[self.u0_idx_mat].sum(axis=1)))

    def exact_max(self, f: np.ndarray, use_pool_warmstart: bool = False) -> tuple[float, np.ndarray | None, bool]:
        fq0 = np.zeros(10); fq1 = np.zeros(10)
        fq0[3:] = f[0:7]; fq1[3:] = f[7:14]
        w0 = (fq0 / t3c.MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        w1 = (0.5 * fq1 / t3c.MULT10)[self.meta["v_orb10"]].astype(np.float64, copy=True)
        a00 = np.zeros(8); a00[1:] = 2.0 * f[14:21] / t3c.MULT8[1:]
        am11 = np.zeros(10, dtype=np.float64)
        am11[0:3] = f[21:24] / t3c.MULT10[0:3]

        init_best = -1e300
        if use_pool_warmstart and self.pool:
            init_best = float(np.max(np.asarray(self.pool) @ f)) - 1e-12
        # Always include sound ub_1!
        ub1 = self.exact_ub_m1(w1, am11)
        oL, oM, oR = ctypes.c_uint64(0), ctypes.c_uint64(0), ctypes.c_uint64(0)
        op, on = ctypes.c_int64(0), ctypes.c_int64(0)
        val_ge2 = self.lib.price_t3_c0_exact(
            self.cov["n_sets"], self._p_lens, self._p_verts, self._p_adj, self._p_po8, self._p_po10,
            w0.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            w1.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            a00.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            am11.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            self.n_threads, 1, max(init_best, -1e300),
            ctypes.byref(oL), ctypes.byref(oM), ctypes.byref(oR),
            ctypes.byref(op), ctypes.byref(on),
        )
        mM = int(oM.value)
        v_star = None
        if mM > 0:
            jm = [i for i in range(49) if (mM >> i) & 1]
            jl = [i for i in range(49) if (int(oL.value) >> i) & 1]
            jr = [i for i in range(49) if (int(oR.value) >> i) & 1]
            v_star = self.eval_feat(jm, jl, jr)
            val_ge2 = max(float(val_ge2), float(f @ v_star))
        if ub1 > val_ge2:
            return float(ub1), v_star, True  # valid sound bound, ub1 dominated
        return float(val_ge2), v_star, False

    def separate(self, x: np.ndarray, eps: float = 1e-4, max_cg_iters: int = 50, safety: float = 1e-12):
        best_viol = -1e9; best_f = None; best_g = 0.0
        d = self.dim
        bounds = [(-1.0, 1.0)] * d + [(-200.0, 200.0)]
        c_obj = np.concatenate([-x, [1.0]])
        cg_iters = 0; added = 0; ub1_hits = 0
        for it in range(max_cg_iters):
            cg_iters = it + 1
            V = np.asarray(self.pool, dtype=np.float64)
            A_ub = np.hstack([V, -np.ones((len(V), 1))])
            res = linprog(c_obj, A_ub=A_ub, b_ub=np.zeros(len(V)), bounds=bounds, method="highs")
            if not res.success:
                break
            lp_viol = float(-res.fun)
            if lp_viol <= eps:
                best_viol = max(best_viol, lp_viol); break
            f = res.x[:d].copy(); g_lp = float(res.x[d])
            g_ex, v_star, ub1_dom = self.exact_max(f, use_pool_warmstart=True)
            if ub1_dom:
                ub1_hits += 1
            tv = float(f @ x) - (g_ex + safety)
            if tv > best_viol:
                best_viol = tv; best_f = f.copy(); best_g = g_ex + safety
            if v_star is not None and (float(f @ v_star) - g_lp > 1e-9):
                if self._add_vertex(v_star):
                    added += 1
            if g_ex - g_lp <= max(1e-7, 1e-3 * max(lp_viol, 1e-6)) or ub1_dom:
                break
        info = {"cg_iters": cg_iters, "added": added, "pool": len(self.pool), "ub1_hits": ub1_hits}
        if best_viol > eps and best_f is not None:
            return float(best_viol), best_f, float(best_g), info
        return float(best_viol), None, 0.0, info


def main():
    t0 = time.perf_counter()
    res7 = json.loads((ps.C7 / "results.json").read_text())
    res8 = json.loads((ps.C8 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    _, V7, _ = ps.pc.s4.c3.enum_p2_c7sq()
    meta = tc.build_c7sq_meta()
    tcseps = {nm: tc.TwoColorSeparator(tc.build_packed_cover(meta, nm, use_z2_sym=True), meta, n_seed=60, n_threads=8)
              for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3")}
    c0sep = T3C0Dx2Separator(meta, n_seed=30, n_threads=8)
    print(f"t3_c0_dx2 initialized: pool={len(c0sep.pool)} ({time.perf_counter()-t0:.1f}s)", flush=True)

    # Mandatory witness audit BEFORE trusting any cut!
    def l2v(lays):
        return sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    witnesses = [
        ("k32", l2v(res7["exact_enumeration"]["k32"]["witness"]["layers_u64"])),
        ("k33", l2v(res7["exact_enumeration"]["k33"]["witness"]["layers_u64"])),
        ("k31", res8["verified_exact_witnesses"]["k31"]["verts"]),
        ("k28", res8["verified_exact_witnesses"]["k28"]["verts"]),
        ("k26", res8["verified_exact_witnesses"]["k26"]["verts"]),
        ("k13", res8["verified_exact_witnesses"]["k13"]["verts"]),
    ]
    print("=== MANDATORY AUDIT: t3_c0_dx2 (24D) on ALL 6 Real Witnesses ===", flush=True)
    wit_aud = {}
    for wname, verts in witnesses:
        k = len(verts)
        d_ = ps.ts.build_terwilliger_sdp_data(7, 3, float(k)**(1.0/3.0), eff_only=False, use_clique_localizer=True)
        l_ = ps.ts._build_objectives_and_linear_constraints(d_)
        ph_ = pt.build_phys_3pt_info(d_)
        mp_full = t3c.build_t3_c0_map(d_, l_, ph_)
        A24, c24 = mp_full["A"][:24], mp_full["c"][:24]
        zt, _, _ = pt.witness_moments(verts, d_, ph_)
        coords = [(v//49, (v%49)//7, v%7) for v in verts]
        direct = np.zeros(24)
        for w in coords:
            for ax in (0, 1, 2):
                o1, o2 = (1, 2) if ax == 0 else ((0, 2) if ax == 1 else (0, 1))
                for sgn in (1, -1):
                    bl = [[] for _ in range(7)]
                    for u in coords:
                        bl[(sgn*(u[ax]-w[ax]))%7].append(((u[o1]-w[o1])%7)*7 + (u[o2]-w[o2])%7)
                    direct += c0sep.eval_feat(bl[0], bl[6], bl[1])
        direct /= float(len(verts) * 6)
        xs = A24 @ zt + c24
        merr = float(np.max(np.abs(xs - direct)))
        assert merr <= 1e-12
        v, _, _, info = c0sep.separate(xs, eps=1e-13, max_cg_iters=30, safety=0.0)
        assert v <= 1e-12, f"t3_c0_dx2 witness FAIL {wname}: {v}"
        wit_aud[wname] = {"k": k, "map_err": merr, "max_viol": float(v), "info": info}
        print(f"  WITNESS {wname} (k={k:2d}): map_err={merr:.2e} max_viol={v:+.2e} {info}", flush=True)

    # Also test k=15 [pure] with P_3 + 3pt + tc_a0..a3 + t3_c0_dx2!
    print("\n=== k=15 TEST: P_3 + 3pt + tc_a0..a3 + t3_c0_dx2 (24D dx=2!) ===", flush=True)
    ctx15 = ek.build_ctx_fast(15, V7)
    tcmaps15 = tc.build_2color_maps(ctx15["data"], ctx15["lin"], ctx15["phys"])
    mp_c0 = t3c.build_t3_c0_map(ctx15["data"], ctx15["lin"], ctx15["phys"])
    A24, c24 = mp_c0["A"][:24], mp_c0["c"][:24]

    fams_use = ["s_ge_0", "s_le_p", "k8_u_C", "slab_u_10", "k8_1m_u_C", "rlt_11x", "rlt_111", "slab_10", "cond_1d_A1"]
    pA_l, pb_l = [], []
    for nm in fams_use:
        A, b, _ = ctx15["fams"][nm]
        if len(b) > 0: pA_l.append(A); pb_l.append(b)
    pool_A = np.vstack(pA_l); pool_b = np.concatenate(pb_l)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    cut_A, cut_b, cut_tags = [], [], []
    hist = []
    best_rig = None
    for rd in range(15):
        pA, pb = [], []
        if np.any(active_mask): pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
        if cut_A: pA.append(np.asarray(cut_A)); pb.append(np.asarray(cut_b))
        rec_raw, zv = ps.solve_once(ctx15, a_p, np.vstack(pA) if pA else None, np.concatenate(pb) if pb else None,
                                    ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-7, max_iter=300)
        rec = e2c.normalize_receipt(rec_raw, 0.0)
        viols = pool_A @ zv - pool_b
        rem_v = np.where(~active_mask, viols, -1e9)
        mv3 = float(rem_v.max()); nv3 = int(np.sum(rem_v > 1e-4))
        ntc = 0; mvtc = 0.0
        for nm in ("tc_a0", "tc_a1", "tc_a2", "tc_a3"):
            mp = tcmaps15[nm]
            v, f, g, _ = tcseps[nm].separate(mp["A"] @ zv + mp["c"], eps=1e-4, max_cg_iters=80, exact_rhs_safety=1e-12)
            mvtc = max(mvtc, float(v))
            if f is not None:
                cut_A.append(f @ mp["A"]); cut_b.append(float(g - float(f @ mp["c"]))); cut_tags.append(nm); ntc += 1
        t_c0 = time.perf_counter()
        vc0, fc0, gc0, ic0 = c0sep.separate(A24 @ zv + c24, eps=1e-4, max_cg_iters=40, safety=1e-12)
        dt_c0 = time.perf_counter() - t_c0
        nc0 = 0
        if fc0 is not None:
            cut_A.append(fc0 @ A24); cut_b.append(float(gc0 - float(fc0 @ c24))); cut_tags.append("t3_c0_dx2"); nc0 = 1
        rec.update({"round": rd, "max_v3": mv3, "n_v3": nv3, "max_vtc": mvtc, "new_tc": ntc,
                    "max_vc0": float(vc0), "new_c0": nc0, "c0_info": ic0, "c0_s": dt_c0})
        hist.append(rec)
        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)
        print(f"  k=15 r={rd:2d} c3={int(active_mask.sum()):3d} cp={len(cut_b):2d} dv={rec['dual_UB_proj']:+.6f} "
              f"RIG={rec['RIG_UB']:+.6f} v3={mv3:.1e}({nv3:2d}) vtc={mvtc:.1e}({ntc}) "
              f"vc0={vc0:.1e}({nc0},{dt_c0:.1f}s) minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e}", flush=True)
        if nv3 == 0 and ntc == 0 and nc0 == 0:
            break
        if nv3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > 1e-4))
            if len(cand) > 400: cand = cand[np.argsort(-viols[cand])[:400]]
            active_mask[cand] = True
    tcounts = {}
    for t in cut_tags: tcounts[t] = tcounts.get(t, 0) + 1
    out = {"witness_audit": wit_aud, "history": hist, "final": hist[-1], "best_strict_rig": best_rig,
           "cut_counts": tcounts, "elapsed_s": time.perf_counter() - t0}
    (HERE / "test_t3_c0_k15.json").write_text(json.dumps(out, indent=2, allow_nan=False))
    print(f"\nDONE k=15 + t3_c0_dx2: dv={hist[-1]['dual_UB_proj']:+.6f} RIG={best_rig['RIG_UB']:+.6f} cuts={tcounts} ({out['elapsed_s']:.1f}s)")


if __name__ == "__main__":
    main()
