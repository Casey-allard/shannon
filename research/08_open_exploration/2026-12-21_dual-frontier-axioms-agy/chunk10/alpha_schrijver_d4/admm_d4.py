#!/usr/bin/env python3
"""Exact B_d-orthogonal ADMM for Schrijver theta'(C_7^d \\ N[0]) with ALL non-edge
orbits enforced simultaneously (9,010 non-edge orbits at d = 4!).

Key mathematical identity verified to diff == 0 for d = 1..4:
  dim End_{B_d}^{sym}(R^{V_H}) = n_diag + n_E + n_NE
  (d=2: 7+23+89=119; d=3: 16+124+1121=1261; d=4: 30+474+9010=9514).

Hence in the Frobenius inner product ||X_full||_F^2 = sum_bi d_ir ||Xblk_bi||_F^2:
  - The projection onto {tr(X)=1, X_E=0, X_NE>=0} is EXACT & CLOSED-FORM in O(1) per orbit!
  - The projection onto K_PSD = {Xblk_bi >= 0} is 19 small eigh calls (max dim 58)!
  - Every iteration yields a RIGOROUS dual upper bound:
      theta'(H) <= max_{bi} lambda_max((J - W + Y)_bi)
    where W is supported on edges and Y >= 0 on ALL 9,010 non-edge orbits!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from script import BdCondModel, canonical_pair_key, cyc_dist, pack_sym, pair_geom_features, unpack_sym, vartheta_cn

OUT_PATH = os.path.join(BASE_DIR, "admm_d4_results.json")


class ExactOrbitTransform:
    """Fast exact Frobenius-isometric transform between:
      - block space: u in R^{tot_vars}, u_bi = sqrt(d_ir) * pack_sym(Xblk_bi)
      - pair-orbit space: (diag[n_d], edge[n_e], nonedge[n_ne]) holding LITERAL matrix entries X_{uv}!
    """

    def __init__(self, model: BdCondModel):
        t0 = time.time()
        self.model = model
        n, d = model.n, model.d
        self.n_d = len(model.reps)
        self.n_e = model.n_edges
        self.n_ne = model.n_non
        assert self.n_d + self.n_e + self.n_ne == model.tot_vars

        # Exact diagonal orbit sizes
        v_counts = Counter(tuple(sorted(min(x, n - x) for x in v)) for v in model.Vlist)
        self.d_counts = np.array(
            [v_counts[tuple(sorted(min(x, n - x) for x in u))] for u in model.reps], dtype=np.float64
        )
        self.e_counts = model.edge_counts
        self.ne_counts = model.nonedge_counts
        assert int(np.sum(self.d_counts)) == model.n_V

        # Precompute block scaling vectors sqrt(d_ir) and inverse
        sq_d = np.empty(model.tot_vars, dtype=np.float64)
        for bi, blk in enumerate(model.blocks):
            m = blk["m"]
            off = model.var_offsets[bi]
            sq_d[off : off + m * (m + 1) // 2] = math.sqrt(blk["d_ir"])
        self.sq_d = sq_d
        self.inv_sq_d = 1.0 / sq_d

        # Unit-norm objective J_hat in scaled block space: <J_hat, u> = <J, X_full>
        self.j_hat = -model.c_obj * self.inv_sq_d
        # Unit-norm trace vector tr_hat in scaled block space: <tr_hat, u> = tr(X_full)
        self.tr_hat = model.tr_row * self.inv_sq_d

        # Precompute EXACT vectorized eval lookup for ALL orbits (diag + edge + nonedge)
        # grouped by sector a!
        # diag index: 0..n_d-1; edge index: n_d..n_d+n_e-1; nonedge index: n_d+n_e..tot-1
        self.n_all = model.tot_vars
        self.all_counts = np.concatenate([self.d_counts, self.e_counts, self.ne_counts])
        all_reps: list[tuple[tuple[int, ...], tuple[int, ...]]] = (
            [(u, u) for u in model.reps] + list(model.edge_reps) + list(model.nonedge_reps)
        )
        s_idx_by_a = {a: model.blocks[bis[0]]["s_idx"] for (a, _), bis in model.ab_groups.items()}

        # Build forward map (X_sec[a] -> orbit_vals) AND exact adjoint map (orbit_vals -> X_sec[a])
        # Wait: for EXACT adjoint of forward(u) = orbit_vals, notice:
        #   orbit_vals[k] = sum_a sum_{e: o_e=k} w_e * X_sec[a][si_e, ti_e]
        #   where X_sec[a] = (1/|G_a|) sum_{pi} pi (sum_{bi} d_ir/C(d,a) U_bi Xblk_bi U_bi^T) pi^T
        #   In scaled coords u_bi = sqrt(d_ir) pack(Xblk_bi), we have Xblk_bi = (1/sqrt(d_ir)) unpack(u_bi).
        #   Let <c * g, orbit_vals> = sum_k c_k g_k orbit_vals[k] = <adjoint_u(g), u>!
        #   Even better: because the pair-orbit basis is ORTHOGONAL in the Frobenius norm:
        #     adjoint_u(g) IS LITERALLY the block representation of the matrix G with entries g_k!!
        #     i.e. <G, X>_F = sum_k c_k g_k X_k = <u_G, u_X>_2!
        #     So inverse(g) === adjoint_u(c * g)!!
        # Let's store (o_idx, si, ti, w) per sector a for ALL orbits!
        tmp_o = {a: [] for a in range(d + 1)}
        tmp_si = {a: [] for a in range(d + 1)}
        tmp_ti = {a: [] for a in range(d + 1)}
        tmp_w = {a: [] for a in range(d + 1)}
        for k, (u, v) in enumerate(all_reps):
            au = tuple(min(x, n - x) for x in u)
            av = tuple(min(x, n - x) for x in v)
            su = 1 << sum(1 for x in au if x > 0)
            sv = 1 << sum(1 for x in av if x > 0)
            inv_rt = 1.0 / math.sqrt(su * sv)
            for a, perm, Ic in model._subsets:
                if any(au[j] == 0 or av[j] == 0 for j in Ic):
                    continue
                sgn = 1.0
                for j in Ic:
                    if u[j] > n - u[j]:
                        sgn = -sgn
                    if v[j] > n - v[j]:
                        sgn = -sgn
                ps = tuple(au[j] for j in perm)
                pt = tuple(av[j] for j in perm)
                tmp_o[a].append(k)
                tmp_si[a].append(s_idx_by_a[a][ps])
                tmp_ti[a].append(s_idx_by_a[a][pt])
                tmp_w[a].append(sgn * inv_rt)

        # Precompute flat linear indices into X_sec[a] for ultra-fast scatter/gather!
        self.sec_info = {}
        for (a, b), bis in model.ab_groups.items():
            m_w = len(model.blocks[bis[0]]["s_list"])
            o_arr = np.array(tmp_o[a], dtype=np.int32)
            si_arr = np.array(tmp_si[a], dtype=np.int32)
            ti_arr = np.array(tmp_ti[a], dtype=np.int32)
            w_arr = np.array(tmp_w[a], dtype=np.float64)
            # For adjoint, accumulate into (m_w * m_w) flat buffer
            flat_idx = si_arr * m_w + ti_arr
            # Also precompute inverse permutations for fast adjoint averaging
            perms = model._ab_perms[a]
            self.sec_info[a] = (m_w, bis, o_arr, flat_idx, w_arr, perms)

        # Verify forward/inverse on random vector!
        rng = np.random.default_rng(42)
        u_rand = rng.standard_normal(model.tot_vars)
        g = self.u_to_orbits(u_rand)
        u_back = self.orbits_to_u(g)
        err_inv = float(np.max(np.abs(u_rand - u_back)))
        # Also verify exact Frobenius isometry: ||u||^2 == sum_k c_k g_k^2
        n_u = float(np.dot(u_rand, u_rand))
        n_g = float(np.sum(self.all_counts * (g * g)))
        err_iso = abs(n_u - n_g) / n_u
        # Verify J_hat matches all-ones orbit vector
        u_j = self.orbits_to_u(np.ones(self.n_all, dtype=np.float64))
        err_j = float(np.max(np.abs(u_j - self.j_hat)))
        print(
            f"  [ExactOrbitTransform C_{n}^{d}] built in {time.time()-t0:.2f}s | "
            f"inv_err={err_inv:.2e} iso_err={err_iso:.2e} J_err={err_j:.2e}",
            flush=True,
        )
        assert err_inv < 1e-12 and err_iso < 1e-12 and err_j < 1e-12

    def u_to_orbits(self, u: np.ndarray) -> np.ndarray:
        """Exact forward transform: scaled block vector u -> literal matrix entries g[k] on all orbits."""
        model = self.model
        g = np.zeros(self.n_all, dtype=np.float64)
        for a, (m_w, bis, o_arr, flat_idx, w_arr, perms) in self.sec_info.items():
            X_raw = np.zeros((m_w, m_w), dtype=np.float64)
            for bi in bis:
                blk = model.blocks[bi]
                m = blk["m"]
                off = model.var_offsets[bi]
                Xblk = unpack_sym(u[off : off + m * (m + 1) // 2] * self.inv_sq_d[off], m)
                U = blk["U"]
                X_raw += blk["sym_dim_prod"] * (U @ Xblk @ U.T)
            X_sec = np.zeros((m_w, m_w), dtype=np.float64)
            for pidx in perms:
                X_sec += X_raw[np.ix_(pidx, pidx)]
            X_sec /= float(len(perms))
            np.add.at(g, o_arr, w_arr * X_sec.ravel()[flat_idx])
        return g

    def orbits_to_u(self, g: np.ndarray) -> np.ndarray:
        """Exact inverse transform: literal matrix entries g[k] -> scaled block vector u.
        By orthogonality, this is literally the Frobenius adjoint applied to all_counts * g!
        """
        model = self.model
        cg = self.all_counts * g
        u = np.zeros(model.tot_vars, dtype=np.float64)
        for a, (m_w, bis, o_arr, flat_idx, w_arr, perms) in self.sec_info.items():
            # Build raw sector gradient G_raw of shape (m_w, m_w)
            G_flat = np.zeros(m_w * m_w, dtype=np.float64)
            np.add.at(G_flat, flat_idx, w_arr * cg[o_arr])
            G_mat = G_flat.reshape((m_w, m_w))
            G_mat = 0.5 * (G_mat + G_mat.T)
            # Symmetrize over S_a x S_b (transpose of averaging = averaging!)
            G_sym = np.zeros((m_w, m_w), dtype=np.float64)
            for pidx in perms:
                G_sym += G_mat[np.ix_(pidx, pidx)]
            G_sym /= float(len(perms))
            # Project onto each block bi in bis
            for bi in bis:
                blk = model.blocks[bi]
                m = blk["m"]
                off = model.var_offsets[bi]
                U = blk["U"]
                # Note: Xblk factor in forward was (sym_dim_prod / sqrt(d_ir))
                fac = blk["sym_dim_prod"] / math.sqrt(blk["d_ir"])
                blk_mat = fac * (U.T @ G_sym @ U)
                u[off : off + m * (m + 1) // 2] = pack_sym(0.5 * (blk_mat + blk_mat.T))
        return u

    def prox_psd(self, u: np.ndarray, tr1: bool = False) -> tuple[np.ndarray, float]:
        """Exact Euclidean projection onto K_PSD = {Xblk_bi >= 0} (optionally intersected with tr(X) = 1)."""
        model = self.model
        if not tr1:
            out = np.empty_like(u)
            min_ev = 1e9
            for bi, blk in enumerate(model.blocks):
                m = blk["m"]
                off = model.var_offsets[bi]
                sz = m * (m + 1) // 2
                M = unpack_sym(u[off : off + sz], m)
                ev, ec = np.linalg.eigh(M)
                if ev[0] < min_ev:
                    min_ev = float(ev[0])
                ev_p = np.maximum(0.0, ev)
                M_p = (ec * ev_p) @ ec.T
                out[off : off + sz] = pack_sym(0.5 * (M_p + M_p.T))
            return out, min_ev

        # Unscaled blocks Xblk_bi = unpack_sym(u_bi) / sqrt(d_ir)
        # Solve sum_{bi, j} d_ir * max(0, ev_{bi,j} - tau) == 1.0 (exact!)
        eigs_list = []
        vecs_list = []
        all_ev = []
        all_wt = []
        min_ev = 1e9
        for bi, blk in enumerate(model.blocks):
            m = blk["m"]
            off = model.var_offsets[bi]
            sz = m * (m + 1) // 2
            M = unpack_sym(u[off : off + sz] * self.inv_sq_d[off], m)
            ev, ec = np.linalg.eigh(M)
            if ev[0] < min_ev:
                min_ev = float(ev[0])
            eigs_list.append(ev)
            vecs_list.append(ec)
            all_ev.append(ev)
            all_wt.append(np.full(m, float(blk["d_ir"]), dtype=np.float64))
        ev_cat = np.concatenate(all_ev)
        wt_cat = np.concatenate(all_wt)
        order = np.argsort(-ev_cat)
        ev_s = ev_cat[order]
        wt_s = wt_cat[order]
        cum_w = np.cumsum(wt_s)
        cum_we = np.cumsum(wt_s * ev_s)
        # Find largest index k where ev_s[k] - (cum_we[k] - 1) / cum_w[k] > 0
        taus = (cum_we - 1.0) / cum_w
        valid = np.nonzero(ev_s > taus)[0]
        tau = float(taus[valid[-1]]) if len(valid) else 0.0
        out = np.empty_like(u)
        for bi, blk in enumerate(model.blocks):
            m = blk["m"]
            off = model.var_offsets[bi]
            sz = m * (m + 1) // 2
            ev_p = np.maximum(0.0, eigs_list[bi] - tau)
            ec = vecs_list[bi]
            M_p = (ec * ev_p) @ ec.T
            out[off : off + sz] = pack_sym(0.5 * (M_p + M_p.T)) * self.sq_d[off]
        return out, min_ev

    def min_and_max_eig(self, u: np.ndarray) -> tuple[float, float]:
        """Returns exact (min_eig, max_eig) of the FULL matrix X_full corresponding to u."""
        model = self.model
        min_ev = 1e9
        max_ev = -1e9
        for bi, blk in enumerate(model.blocks):
            m = blk["m"]
            off = model.var_offsets[bi]
            sz = m * (m + 1) // 2
            M = unpack_sym(u[off : off + sz] * self.inv_sq_d[off], m)
            ev = np.linalg.eigvalsh(M)
            min_ev = min(min_ev, float(ev[0]))
            max_ev = max(max_ev, float(ev[-1]))
        return min_ev, max_ev

    def project_orbits_tr_e_ne(self, g: np.ndarray) -> np.ndarray:
        """Exact weighted-Frobenius projection of orbit vector g onto:
          {tr(X) = 1, X_E = 0, X_NE >= 0}
        """
        out = g.copy()
        # Diagonal: shift uniformly so sum(d_counts * out[:n_d]) == 1.0
        tr = float(np.dot(self.d_counts, out[: self.n_d]))
        out[: self.n_d] += (1.0 - tr) / float(self.model.n_V)
        # Edges: exact 0
        out[self.n_d : self.n_d + self.n_e] = 0.0
        # Non-edges: exact >= 0
        out[self.n_d + self.n_e :] = np.maximum(0.0, out[self.n_d + self.n_e :])
        return out

    def rigorous_dual_upper_bound(self, dual_g: np.ndarray) -> dict:
        """Given ANY candidate dual matrix Z in orbit space (free on edges, <= 0 on non-edges,
        actually S = t*I + W - Y - J >= 0 where W on edges, Y >= 0 on non-edges):
        Extract W = Z_E, Y = max(0, -Z_NE), t = mean(diag(Z)) (or optimize t shift),
        compute exact min_eig(t*I + W - Y - J) over ALL 19 blocks!
        By weak duality, for ANY feasible X (tr=1, X_E=0, X_NE>=0, X>=0):
          <J, X> <= t - min_eig(t*I + W - Y - J) = max_eig(J - W + Y)!
        Wait: since t*I - (J - W + Y) >= 0 <=> t >= max_eig(J - W + Y),
        THE TIGHTEST RIGOROUS UPPER BOUND FOR ANY (W, Y >= 0) IS:
          UB = max_{bi} lambda_max((J - W + Y)_bi)!!
        """
        # In our ADMM, the dual of the affine+nonneg constraint is lam in orbit space:
        #   lam_d = t (uniform scalar on diagonal!), lam_e = w_e (free on edges), lam_ne = -y_k <= 0 (on non-edges).
        # Wait: lam_d should be uniform, and even if non-uniform, setting W on edges and Y = max(0, -lam_ne) on non-edges
        # gives a 100% VALID dual certificate for ANY matrix lam!
        g_cert = np.zeros(self.n_all, dtype=np.float64)
        # J = 1 on all entries!
        g_cert[: self.n_d] = 1.0  # diagonal of J
        g_cert[self.n_d : self.n_d + self.n_e] = 1.0 - dual_g[self.n_d : self.n_d + self.n_e]  # J - W
        y_ne = np.maximum(0.0, -dual_g[self.n_d + self.n_e :])
        g_cert[self.n_d + self.n_e :] = 1.0 + y_ne  # J + Y
        u_cert = self.orbits_to_u(g_cert)
        _, lam_max = self.min_and_max_eig(u_cert)
        return {
            "rigorous_upper_bound": lam_max,
            "n_y_gt_1e4": int(np.sum(y_ne > 1e-4)),
            "n_y_gt_1e6": int(np.sum(y_ne > 1e-6)),
            "n_y_gt_1e3": int(np.sum(y_ne > 1e-3)),
            "sum_y_w": float(np.dot(self.ne_counts, y_ne)),
            "y_ne": y_ne,
        }


def solve_admm_schrijver(
    n: int,
    d: int,
    max_iters: int = 8000,
    rho: float = 1.0,
    alpha: float = 1.6,
    check_every: int = 200,
    target_gap: float = 1e-5,
    adaptive_rho: bool = True,
) -> dict:
    """Over-relaxed ADMM in scaled Frobenius space for exact Schrijver theta'(C_n^d \\ N[0]):
      min  - <j_hat, x> + I_PSD(x) + I_{tr=1, E=0, NE>=0}(z)   s.t. x = z.
    """
    t0 = time.time()
    model = BdCondModel(n, d)
    trf = ExactOrbitTransform(model)
    tot = model.tot_vars
    j_hat = trf.j_hat
    n_d, n_e = trf.n_d, trf.n_e

    # Initialize
    x = np.zeros(tot, dtype=np.float64)
    z = np.zeros(tot, dtype=np.float64)
    # Start z at (1/|V|) * I
    g_init = np.zeros(trf.n_all, dtype=np.float64)
    g_init[:n_d] = 1.0 / model.n_V
    z = trf.orbits_to_u(g_init)
    x = z.copy()
    w = np.zeros(tot, dtype=np.float64)  # scaled dual: lambda = rho * w

    best_ub = float("inf")
    best_lb = -float("inf")
    best_info = None
    history = []
    vd_minus_1 = vartheta_cn(n) ** d - 1.0

    # Wait: scale rho appropriately! Note at d=4, theta ~ 120, |V|=2320, entries ~ 5e-4
    print(f"=== ADMM theta'(C_{n}^{d}\\N[0]) [n_V={model.n_V}, vars={tot}, nE={n_e}, nNE={trf.n_ne}, rho={rho:.2e}, alpha={alpha}] ===", flush=True)
    for it in range(1, max_iters + 1):
        # x-update: exact Fantope/spectrahedron projection onto {X >= 0, tr(X) = 1}!
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)

        # Over-relaxation
        x_hat = alpha * x + (1.0 - alpha) * z

        # z-update: exact projection onto {tr=1, E=0, NE>=0} in orbit space!
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = trf.project_orbits_tr_e_ne(g_in)
        z = trf.orbits_to_u(g_z)

        # Scaled dual update
        w = w + (x_hat - z)

        if it % check_every == 0 or it == 1:
            # Dual certificate from lambda = rho * w in orbit space
            # Check stationarity: in ADMM, z-update satisfies:
            #   rho * (z - (x_hat + w_prev)) = -rho * w_new in N_{C}(z)!
            #   So lambda_vec = rho * w lives in N_{C}(z)!
            #   Wait: let's double check sign!
            #   min -<j, x> + I_PSD(x) + I_C(z) s.t. x - z = 0
            #   L = -<j, x> + <lam, x - z> + (rho/2)||x - z||^2
            #   dL/dx = -j + lam + rho(x - z) = 0  => lam - j in -K_PSD^* => j - lam in K_PSD
            #   dL/dz = -lam - rho(x - z) = 0      => lam in N_C(z)
            #   With w = lam / rho:
            #     x-update minimizes (rho/2)||x - (z - w + j/rho)||^2  -> d/dx = -j + rho(x-z+w) = 0 -> lam = rho*w
            #     z-update minimizes (rho/2)||z - (x_hat + w)||^2 -> -rho(z - x_hat - w) in N_C(z) -> rho*w_new in N_C(z)!
            #   Since C = {tr=1, E=0, NE>=0}, N_C(z) = { t*I + W - Y : Y >= 0, <Y, z_NE>=0 }!
            #   So dual_g = rho * u_to_orbits(w) HAS:
            #     dual_g_E = W, dual_g_NE = -Y <= 0, and -j + dual_g in -K_PSD <=> j - dual_g in K_PSD!
            #     i.e. t*I + W - Y - J >= 0  <=>  t >= max_eig(J - W + Y)!!
            #   Wait: flip sign check!
            #   L = -<j, x> + <lam, x - z> => x-min gives lam - j in K_PSD^* = PSD => lam - j >= 0!!
            #   YES!! lam - j = t*I + W - Y - J >= 0  =>  t >= max_eig(J - W + Y)!!
            #   Wait: if lam = rho * w, and z_update gives z - (x_hat + w_prev) = -w_new,
            #   for a box constraint z_k >= 0, when z_k = 0 and x_hat_k + w_prev_k < 0:
            #     w_new_k = x_hat_k + w_prev_k < 0!
            #   So lam_k = rho * w_k <= 0 on active non-edges! Therefore Y_k = -lam_k >= 0!
            #   And on diagonal: tr = 1 -> lam_d = t (positive ~ theta')!
            #   So g_cert = J - W + Y = J - lam_E - lam_NE (Wait: lam_NE = -Y, so +Y = -lam_NE)!
            #   And lam_max(J - lam_E + Y_NE) >= theta'(H)!
            #   Let's check sign of W: W = +lam_E, so lam_d I + lam_E - Y - J >= 0 => lam_d >= max_eig(J - lam_E + Y)!
            dual_g = rho * trf.u_to_orbits(w)
            cert = trf.rigorous_dual_upper_bound(dual_g)
            ub = cert["rigorous_upper_bound"]

            # Primal metrics from x (which is ALWAYS exactly PSD!)
            g_x = trf.u_to_orbits(x)
            tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :]))
            neg_mass_w = float(np.sum(trf.ne_counts * np.maximum(0.0, -g_x[n_d + n_e :])))
            p_val = float(np.dot(j_hat, x)) / tr_x
            r_pri = float(np.linalg.norm(x - z))
            r_dua = float(rho * np.linalg.norm(z - z_prev))

            # ALSO compute a 100% STRICT feasible primal lower bound from z?
            # z has exact tr=1, E=0, NE>=0; shift z by eps*I to make it PSD:
            min_ez, _ = trf.min_and_max_eig(z)
            if min_ez < 0:
                g_z_feas = g_z.copy()
                shift = -min_ez + 1e-12
                g_z_feas[:n_d] += shift
                g_z_feas /= (1.0 + model.n_V * shift)
                lb = float(np.dot(trf.all_counts, g_z_feas))
            else:
                lb = float(np.dot(j_hat, z))

            if ub < best_ub:
                best_ub = ub
                best_info = {
                    "iter": it,
                    "ub": ub,
                    "lb": lb,
                    "p_val": p_val,
                    "e_res": e_res,
                    "min_ne": min_ne,
                    "neg_mass_w": neg_mass_w,
                    "n_y_gt_1e3": cert["n_y_gt_1e3"],
                    "n_y_gt_1e4": cert["n_y_gt_1e4"],
                    "n_y_gt_1e6": cert["n_y_gt_1e6"],
                    "sum_y_w": cert["sum_y_w"],
                    "y_ne": cert["y_ne"],
                    "r_pri": r_pri,
                    "r_dua": r_dua,
                }
            if lb > best_lb:
                best_lb = lb

            gap = best_ub - best_lb
            rec = {
                "iter": it,
                "p_val": p_val,
                "lb_feas": lb,
                "ub_cert": ub,
                "best_lb": best_lb,
                "best_ub": best_ub,
                "gap": gap,
                "e_res": e_res,
                "min_ne": min_ne,
                "min_eig_z": min_ez,
                "neg_mass_w": neg_mass_w,
                "r_pri": r_pri,
                "r_dua": r_dua,
                "rho": rho,
                "n_y_gt_1e4": cert["n_y_gt_1e4"],
                "sum_y_w": cert["sum_y_w"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            history.append(rec)
            print(
                f"  [it={it:5d}] p={p_val:.7f} LB={best_lb:.7f} UB={best_ub:.7f} gap={gap:.2e} "
                f"e={e_res:.1e} minNE={min_ne:+.1e} evZ={min_ez:+.1e} rp={r_pri:.1e} rd={r_dua:.1e} "
                f"y>1e-4={cert['n_y_gt_1e4']:4d} sumY={cert['sum_y_w']:.2f} rho={rho:.1e} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if gap < target_gap:
                break
            # Gentle adaptive rho balancing
            if adaptive_rho and it >= 200:
                if r_pri > 10.0 * r_dua and rho < 1e6:
                    rho *= 2.0
                    w /= 2.0
                elif r_dua > 10.0 * r_pri and rho > 1e-2:
                    rho /= 2.0
                    w *= 2.0

    # Extract top active dual orbits from best_info!
    y_best = best_info["y_ne"]
    top_y = []
    order_y = np.argsort(-y_best)
    for k in order_y[:40]:
        if y_best[k] <= 1e-6:
            break
        u_rep, v_rep = model.nonedge_reps[int(k)]
        feat = pair_geom_features(u_rep, v_rep, n)
        feat["orbit_idx"] = int(k)
        feat["count"] = int(trf.ne_counts[int(k)])
        feat["y_uv"] = float(y_best[int(k)])
        feat["y_total_weight"] = float(y_best[int(k)] * trf.ne_counts[int(k)])
        top_y.append(feat)

    # Also save active orbit indices for Clarabel verification!
    active_1e4 = [int(k) for k in np.nonzero(y_best > 1e-4)[0]]
    active_1e5 = [int(k) for k in np.nonzero(y_best > 1e-5)[0]]
    active_1e3 = [int(k) for k in np.nonzero(y_best > 1e-3)[0]]

    # Also compute gap relative to v^d - 1!
    return {
        "n": n,
        "d": d,
        "n_V": model.n_V,
        "tot_vars": tot,
        "n_diag": n_d,
        "n_edges": n_e,
        "n_nonedges": trf.n_ne,
        "vd_minus_1": vd_minus_1,
        "best_lb": best_lb,
        "best_ub": best_ub,
        "certified_gap": best_ub - best_lb,
        "ub_minus_vd_minus_1": best_ub - vd_minus_1,
        "lb_minus_vd_minus_1": best_lb - vd_minus_1,
        "best_iter": best_info["iter"],
        "n_y_gt_1e3": len(active_1e3),
        "n_y_gt_1e4": len(active_1e4),
        "n_y_gt_1e5": len(active_1e5),
        "sum_y_w": best_info["sum_y_w"],
        "top_dual_y": top_y,
        "active_indices_1e3": active_1e3,
        "active_indices_1e4": active_1e4,
        "history": history,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["cal", "d4", "both"], default="both")
    parser.add_argument("--iters", type=int, default=8000)
    parser.add_argument("--rho", type=float, default=200.0)
    args = parser.parse_args()

    out = {}
    if os.path.exists(OUT_PATH):
        with open(OUT_PATH, "r", encoding="utf-8") as f:
            out = json.load(f)

    if args.mode in ("cal", "both"):
        r2 = solve_admm_schrijver(7, 2, max_iters=3000, rho=10.0, check_every=200, target_gap=1e-6)
        r3 = solve_admm_schrijver(7, 3, max_iters=4000, rho=50.0, check_every=200, target_gap=1e-5)
        out["cal_d2"] = r2
        out["cal_d3"] = r3
        with open(OUT_PATH, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, allow_nan=False)

    if args.mode in ("d4", "both"):
        r4 = solve_admm_schrijver(7, 4, max_iters=args.iters, rho=args.rho, check_every=200, target_gap=1e-5)
        out["d4"] = r4
        with open(OUT_PATH, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
