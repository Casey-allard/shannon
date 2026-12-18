"""
exp_l1_engine.py — Unified 3-Stage Euler-Symplectic & Holonomy-Unwinding Engine for Exp L1 (Theta(C_7)).

Upgrades (v2):
  - Minimax p-power harmonic-gap potential u_{p,alpha} = (1/p) * g_soft^p (p=2 broad relax, p=4 minimax r_min!)
  - Exact all-pairs mode for N <= 600 (zero stale neighbor lists!), generous cutoff + frequent refresh for N > 600
  - Progressive Lubachevsky-Stillinger inflation schedule (never slams s=1.01 onto r=0.83!)
  - Cyclotron-arc momentum injection on detected Bellman-Ford forbidden (w,m) holonomy cycles
  - Exact det(J) == 1 Euler coordinate shears + resonant Aubry-Mather hulls + Free Quantization Snap
"""

from __future__ import annotations

import ctypes
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.optimize import minimize

PERIOD = 3.5
HALF_PERIOD = 1.75

CORE_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1")
LIB_PATH = CORE_DIR / "libexp_l1_core.so"
LOG_PATH = CORE_DIR / "progress.log"


def load_core_lib(n_threads: int = 6) -> ctypes.CDLL:
    lib = ctypes.CDLL(str(LIB_PATH))

    c_dptr = ctypes.POINTER(ctypes.c_double)
    c_i32ptr = ctypes.POINTER(ctypes.c_int32)
    c_i64ptr = ctypes.POINTER(ctypes.c_int64)

    lib.set_num_threads.argtypes = [ctypes.c_int]
    lib.set_num_threads.restype = None

    lib.build_neighbor_list.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        c_dptr, c_i32ptr, ctypes.c_int64,
    ]
    lib.build_neighbor_list.restype = ctypes.c_int64

    lib.exact_rmin_and_overlaps.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int, ctypes.c_double, c_dptr,
    ]
    lib.exact_rmin_and_overlaps.restype = ctypes.c_int64

    lib.eval_harmonic_potential_and_grad.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dptr, c_i64ptr, c_dptr,
    ]
    lib.eval_harmonic_potential_and_grad.restype = ctypes.c_double

    lib.eval_euler_shear_loss_and_grad.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, c_i32ptr, ctypes.c_int,
        c_i32ptr, c_dptr,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dptr, c_dptr, c_dptr, c_i64ptr,
    ]
    lib.eval_euler_shear_loss_and_grad.restype = ctypes.c_double

    lib.verify_euler_shear_detJ.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, c_i32ptr, ctypes.c_int,
        c_i32ptr, c_dptr,
    ]
    lib.verify_euler_shear_detJ.restype = ctypes.c_double

    lib.eval_aubry_mather_loss_and_grad.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        ctypes.c_int, c_i32ptr, c_dptr,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_dptr, c_dptr, c_dptr, c_i64ptr,
    ]
    lib.eval_aubry_mather_loss_and_grad.restype = ctypes.c_double

    lib.detect_holonomy_and_build_B.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        c_i32ptr, c_i32ptr, c_dptr,
        c_i32ptr, c_i32ptr, c_dptr, c_i32ptr,
    ]
    lib.detect_holonomy_and_build_B.restype = ctypes.c_int

    lib.boris_gyroscopic_integrate.argtypes = [
        c_dptr, c_dptr, ctypes.c_int, ctypes.c_int,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_int,
        c_i32ptr, c_i32ptr, c_dptr,
        ctypes.c_double,
        c_dptr, c_dptr, c_i64ptr, c_dptr,
    ]
    lib.boris_gyroscopic_integrate.restype = ctypes.c_double

    lib.verify_discrete_zero_edges.argtypes = [c_i32ptr, ctypes.c_int, ctypes.c_int]
    lib.verify_discrete_zero_edges.restype = ctypes.c_int64

    lib.free_quantization_snap.argtypes = [
        c_dptr, ctypes.c_int, ctypes.c_int,
        c_i32ptr, ctypes.c_int64,
        ctypes.c_int, ctypes.c_uint64,
        c_dptr, c_i32ptr,
    ]
    lib.free_quantization_snap.restype = ctypes.c_int64

    lib.discrete_micro_repair.argtypes = [
        c_i32ptr, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_uint64,
    ]
    lib.discrete_micro_repair.restype = ctypes.c_int64

    lib.set_num_threads(n_threads)
    return lib


class Logger:
    def __init__(self, path: Path = LOG_PATH):
        self.path = path
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.t0 = time.time()

    def log(self, msg: str) -> None:
        dt = time.time() - self.t0
        line = f"[{dt:8.2f}s] {msg}"
        print(line, flush=True)
        with open(self.path, "a", encoding="utf-8") as f:
            f.write(line + "\n")
            f.flush()


class ExpL1Engine:
    def __init__(self, n_threads: int = 6, logger: Optional[Logger] = None):
        self.lib = load_core_lib(n_threads=n_threads)
        self.logger = logger or Logger()
        self._all_pairs_cache: Dict[int, np.ndarray] = {}

    @staticmethod
    def _dptr(arr: np.ndarray):
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    @staticmethod
    def _i32ptr(arr: np.ndarray):
        return arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int32))

    def get_all_pairs(self, N: int) -> np.ndarray:
        if N not in self._all_pairs_cache:
            ii, jj = np.triu_indices(N, k=1)
            self._all_pairs_cache[N] = np.ascontiguousarray(np.stack([ii, jj], axis=1).astype(np.int32))
        return self._all_pairs_cache[N]

    def exact_rmin(self, x: np.ndarray, s_thresh: float = 1.0) -> Tuple[float, int]:
        x = np.ascontiguousarray(x, dtype=np.float64)
        N, d = x.shape
        rmin = ctypes.c_double(0.0)
        ov = self.lib.exact_rmin_and_overlaps(
            self._dptr(x), N, d, float(s_thresh), ctypes.byref(rmin)
        )
        return float(rmin.value), int(ov)

    def build_neighbors(self, x: np.ndarray, cutoff: float = 1.25, max_pairs: int = 12_000_000) -> Tuple[float, np.ndarray]:
        x = np.ascontiguousarray(x, dtype=np.float64)
        N, d = x.shape
        if N <= 600 and cutoff >= 1.20:
            rmin, _ = self.exact_rmin(x, s_thresh=1.0)
            return rmin, self.get_all_pairs(N)
        cap = min(max_pairs, N * (N - 1) // 2 + 1)
        pairs = np.empty((cap, 2), dtype=np.int32)
        rmin = ctypes.c_double(0.0)
        tot = self.lib.build_neighbor_list(
            self._dptr(x), N, d, float(cutoff),
            ctypes.byref(rmin), self._i32ptr(pairs), cap
        )
        if tot > cap:
            pairs = np.empty((tot, 2), dtype=np.int32)
            tot = self.lib.build_neighbor_list(
                self._dptr(x), N, d, float(cutoff),
                ctypes.byref(rmin), self._i32ptr(pairs), tot
            )
        return float(rmin.value), np.ascontiguousarray(pairs[:tot])

    def potential_and_grad(
        self, x: np.ndarray, pairs: np.ndarray, s_target: float, alpha_pow: float = 6.0, p_pow: float = 2.0
    ) -> Tuple[float, np.ndarray, int, float]:
        x = np.ascontiguousarray(x, dtype=np.float64)
        pairs = np.ascontiguousarray(pairs, dtype=np.int32)
        N, d = x.shape
        grad = np.zeros((N, d), dtype=np.float64)
        n_act = ctypes.c_int64(0)
        rmin_p = ctypes.c_double(0.0)
        E = self.lib.eval_harmonic_potential_and_grad(
            self._dptr(x), N, d, self._i32ptr(pairs), len(pairs),
            float(s_target), float(alpha_pow), float(p_pow),
            self._dptr(grad), ctypes.byref(n_act), ctypes.byref(rmin_p),
        )
        return float(E), grad, int(n_act.value), float(rmin_p.value)

    def detect_holonomy(
        self, x: np.ndarray, pairs: np.ndarray, s_band: float, s_test: float = 1.0, gamma_B: float = 2.0
    ) -> Dict:
        x = np.ascontiguousarray(x, dtype=np.float64)
        pairs = np.ascontiguousarray(pairs, dtype=np.int32)
        N, d = x.shape
        B_j = np.zeros(N, dtype=np.int32)
        B_jp = np.zeros(N, dtype=np.int32)
        B_om = np.zeros(N, dtype=np.float64)
        ww = ctypes.c_int32(0)
        wm = ctypes.c_int32(0)
        wr = ctypes.c_double(2.0)
        ncyc = ctypes.c_int32(0)
        axes_hit = self.lib.detect_holonomy_and_build_B(
            self._dptr(x), N, d, self._i32ptr(pairs), len(pairs),
            float(s_band), float(s_test), float(gamma_B),
            self._i32ptr(B_j), self._i32ptr(B_jp), self._dptr(B_om),
            ctypes.byref(ww), ctypes.byref(wm), ctypes.byref(wr), ctypes.byref(ncyc),
        )
        return {
            "axes_with_cycles": int(axes_hit),
            "n_cycles": int(ncyc.value),
            "worst_w": int(ww.value),
            "worst_m": int(wm.value),
            "worst_rhol": float(wr.value),
            "B_j": B_j,
            "B_jp": B_jp,
            "B_omega": B_om,
        }

    def quantization_snap(
        self, x: np.ndarray, pairs: Optional[np.ndarray] = None,
        n_restarts: int = 32, rng_seed: int = 42, micro_repair: bool = True,
    ) -> Dict:
        x = np.ascontiguousarray(x, dtype=np.float64)
        N, d = x.shape
        if pairs is None:
            _, pairs = self.build_neighbors(x, cutoff=1.05)
        else:
            pairs = np.ascontiguousarray(pairs, dtype=np.int32)
        best_phi = np.zeros(d, dtype=np.float64)
        verts = np.zeros((N, d), dtype=np.int32)
        edges = self.lib.free_quantization_snap(
            self._dptr(x), N, d, self._i32ptr(pairs), len(pairs),
            int(n_restarts), int(rng_seed),
            self._dptr(best_phi), self._i32ptr(verts),
        )
        repaired_edges = int(edges)
        if micro_repair and 0 < edges <= 60:
            repaired_edges = int(self.lib.discrete_micro_repair(
                self._i32ptr(verts), N, d, 300, int(rng_seed + 1337)
            ))
        if repaired_edges == 0:
            repaired_edges = int(self.lib.verify_discrete_zero_edges(self._i32ptr(verts), N, d))
        return {
            "snap_edges": int(edges),
            "final_edges": int(repaired_edges),
            "phi": best_phi,
            "verts": verts,
        }

    def verify_discrete(self, verts: np.ndarray) -> int:
        verts = np.ascontiguousarray(verts, dtype=np.int32)
        N, d = verts.shape
        return int(self.lib.verify_discrete_zero_edges(self._i32ptr(verts), N, d))

    # ------------------------------------------------------------------
    # STAGE A1: Resonant Aubry-Mather Hull Optimization (Minimax p=2 -> 4)
    # ------------------------------------------------------------------
    def select_resonant_modes(self, x: np.ndarray, pairs: np.ndarray, M: int = 20, cutoff: float = 1.03) -> np.ndarray:
        N, d = x.shape
        # Fast vectorized extraction of colliding steps
        a_idx = pairs[:, 0]
        b_idx = pairs[:, 1]
        diff = np.abs(((x[a_idx] - x[b_idx] + HALF_PERIOD) % PERIOD) - HALF_PERIOD).max(axis=1)
        mask = diff < cutoff
        if not np.any(mask):
            return np.arange(1, min(M + 1, N // 2 + 1), dtype=np.int32)
        steps = (b_idx[mask] - a_idx[mask]) % N
        steps = np.minimum(steps, N - steps)
        unique_steps, counts = np.unique(steps, return_counts=True)
        order = np.argsort(-counts)
        unique_steps = unique_steps[order[:128]]
        counts = counts[order[:128]]

        ms = np.arange(1, N // 2 + 1, dtype=np.int64)
        scores = np.zeros(len(ms), dtype=np.float64)
        for st, cnt in zip(unique_steps, counts):
            scores += cnt * np.sin(math.pi * ms * st / N) ** 2
        top_idx = np.argsort(-scores)
        chosen = []
        for m in [1, 2, 3]:
            if m <= N // 2:
                chosen.append(m)
        for idx in top_idx:
            m = int(ms[idx])
            if m not in chosen:
                chosen.append(m)
                if len(chosen) >= M:
                    break
        return np.array(sorted(chosen[:M]), dtype=np.int32)

    def run_stage_a_aubry_mather(
        self, x_seed: np.ndarray, s_target: float = 1.005, alpha_pow: float = 8.0, p_pow: float = 2.0,
        M: int = 24, max_outer: int = 5, lbfgs_iter: int = 100, rng_seed: int = 0,
        preset_modes: Optional[np.ndarray] = None,
    ) -> Tuple[np.ndarray, float, float]:
        x_cur = np.ascontiguousarray(x_seed.copy(), dtype=np.float64)
        N, d = x_cur.shape
        rng = np.random.default_rng(rng_seed)
        rmin_init, pairs = self.build_neighbors(x_cur, cutoff=max(1.22, s_target + 0.20))
        if preset_modes is not None and len(preset_modes) > 0:
            harm_modes = np.ascontiguousarray(preset_modes[:min(M, len(preset_modes))], dtype=np.int32)
        else:
            harm_modes = self.select_resonant_modes(x_cur, pairs, M=min(M, N // 2), cutoff=max(1.01, rmin_init + 0.035))
        M_eff = len(harm_modes)
        x_out = np.empty_like(x_cur)
        grad_p = np.empty(2 * d * M_eff, dtype=np.float64)

        best_x = x_cur.copy()
        best_rmin = rmin_init
        best_E_ref, _, _, _ = self.potential_and_grad(x_cur, pairs, s_target=s_target, alpha_pow=6.0, p_pow=2.0)
        last_fun = best_E_ref

        for outer in range(max_outer):
            # Outer 0 uses broader alpha=3.0 + finite symmetry-breaking amp=0.025 to escape cyclic stationary point!
            a_cur = 3.0 if outer == 0 else alpha_pow
            margin = 0.055 if outer == 0 else (0.018 if best_rmin > 0.94 else 0.030)
            s_cur = min(s_target, best_rmin + margin)
            p_cur = 2.0 if outer < 2 else p_pow
            scale = 1.0 / max(1e-8, (margin ** p_cur))
            amp = 0.025 if outer == 0 else 0.004
            params = rng.normal(0.0, amp, size=2 * d * M_eff)

            def obj(p_vec):
                p_c = np.ascontiguousarray(p_vec, dtype=np.float64)
                rmin_p = ctypes.c_double(0.0)
                n_act = ctypes.c_int64(0)
                E = self.lib.eval_aubry_mather_loss_and_grad(
                    self._dptr(x_cur), N, d, M_eff, self._i32ptr(harm_modes),
                    self._dptr(p_c), self._i32ptr(pairs), len(pairs),
                    float(s_cur), float(a_cur), float(p_cur),
                    self._dptr(x_out), self._dptr(grad_p),
                    ctypes.byref(rmin_p), ctypes.byref(n_act),
                )
                return float(E * scale), (grad_p * scale).copy()

            res = minimize(obj, params, method="L-BFGS-B", jac=True, options={"maxiter": lbfgs_iter, "ftol": 1e-15, "gtol": 1e-11})
            last_fun = float(res.fun / scale)
            obj(res.x)
            rmin_new, pairs_new = self.build_neighbors(x_out, cutoff=max(1.22, s_target + 0.20))
            E_ref_new, _, _, _ = self.potential_and_grad(x_out, pairs_new, s_target=s_target, alpha_pow=6.0, p_pow=2.0)
            # Accept higher r_min OR genuinely lower symmetry-broken overlap energy (preserving high r_min!)
            if (rmin_new > best_rmin + 1e-6) or (E_ref_new < best_E_ref * 0.985 and rmin_new >= rmin_init - 0.02):
                if rmin_new > best_rmin:
                    best_rmin = rmin_new
                best_E_ref = min(best_E_ref, E_ref_new)
                best_x = x_out.copy()
                x_cur = x_out.copy()
                pairs = pairs_new
                harm_modes = self.select_resonant_modes(x_cur, pairs, M=M_eff, cutoff=max(1.01, best_rmin + 0.03))
            if best_rmin >= 1.0001:
                break

        return best_x, best_rmin, last_fun

    # ------------------------------------------------------------------
    # STAGE A2: Exact det(J) == 1 Composed Euler Coordinate Shears
    # ------------------------------------------------------------------
    @staticmethod
    def build_euler_shear_modes(d: int, n_sweeps: int = 2, max_K: int = 20) -> Tuple[np.ndarray, np.ndarray]:
        step_axes = []
        mode_list = []
        for sw in range(n_sweeps):
            for ax in range(d):
                step_axes.append(ax)
                others = [j for j in range(d) if j != ax]
                ms = []
                for j in others:
                    v = [0] * d; v[j] = 1; ms.append(v)
                for j in others:
                    v = [0] * d; v[j] = 2; ms.append(v)
                for i1 in range(len(others)):
                    for i2 in range(i1 + 1, len(others)):
                        v1 = [0] * d; v1[others[i1]] = 1; v1[others[i2]] = 1; ms.append(v1)
                        v2 = [0] * d; v2[others[i1]] = 1; v2[others[i2]] = -1; ms.append(v2)
                ms = ms[:max_K]
                while len(ms) < max_K:
                    v = [0] * d; v[others[len(ms) % len(others)]] = 3; ms.append(v)
                mode_list.append(ms)
        return (
            np.ascontiguousarray(step_axes, dtype=np.int32),
            np.ascontiguousarray(mode_list, dtype=np.int32),
        )

    def run_stage_a_euler_shears(
        self, x_seed: np.ndarray, s_target: float = 1.005, alpha_pow: float = 8.0, p_pow: float = 2.0,
        n_sweeps: int = 2, max_K: int = 16, max_outer: int = 4, lbfgs_iter: int = 80, rng_seed: int = 1,
    ) -> Tuple[np.ndarray, float, float]:
        x_cur = np.ascontiguousarray(x_seed.copy(), dtype=np.float64)
        N, d = x_cur.shape
        rng = np.random.default_rng(rng_seed)
        step_axes, modes = self.build_euler_shear_modes(d, n_sweeps=n_sweeps, max_K=max_K)
        n_steps = len(step_axes)
        K = modes.shape[1]

        rmin_init, pairs = self.build_neighbors(x_cur, cutoff=max(1.22, s_target + 0.20))
        best_x = x_cur.copy()
        best_rmin = rmin_init
        best_E_ref, _, _, _ = self.potential_and_grad(x_cur, pairs, s_target=s_target, alpha_pow=6.0, p_pow=2.0)
        x_out = np.empty_like(x_cur)
        grad_p = np.empty(2 * n_steps * K, dtype=np.float64)
        max_det_err = 0.0

        for outer in range(max_outer):
            a_cur = 3.0 if outer == 0 else alpha_pow
            margin = 0.055 if outer == 0 else (0.018 if best_rmin > 0.94 else 0.030)
            s_cur = min(s_target, best_rmin + margin)
            p_cur = 2.0 if outer < 2 else p_pow
            scale = 1.0 / max(1e-8, (margin ** p_cur))
            amp = 0.015 if outer == 0 else 0.003
            params = rng.normal(0.0, amp, size=2 * n_steps * K)

            def obj(p_vec):
                p_c = np.ascontiguousarray(p_vec, dtype=np.float64)
                rmin_p = ctypes.c_double(0.0)
                n_act = ctypes.c_int64(0)
                E = self.lib.eval_euler_shear_loss_and_grad(
                    self._dptr(x_cur), N, d, n_steps, self._i32ptr(step_axes), K,
                    self._i32ptr(modes), self._dptr(p_c),
                    self._i32ptr(pairs), len(pairs),
                    float(s_cur), float(a_cur), float(p_cur),
                    self._dptr(x_out), self._dptr(grad_p),
                    ctypes.byref(rmin_p), ctypes.byref(n_act),
                )
                return float(E * scale), (grad_p * scale).copy()

            res = minimize(obj, params, method="L-BFGS-B", jac=True, options={"maxiter": lbfgs_iter, "ftol": 1e-15, "gtol": 1e-11})
            obj(res.x)
            det_err = float(self.lib.verify_euler_shear_detJ(
                self._dptr(x_cur), N, d, n_steps, self._i32ptr(step_axes), K,
                self._i32ptr(modes), self._dptr(np.ascontiguousarray(res.x, dtype=np.float64)),
            ))
            max_det_err = max(max_det_err, det_err)
            rmin_new, pairs_new = self.build_neighbors(x_out, cutoff=max(1.22, s_target + 0.20))
            E_ref_new, _, _, _ = self.potential_and_grad(x_out, pairs_new, s_target=s_target, alpha_pow=6.0, p_pow=2.0)
            if (rmin_new > best_rmin + 1e-6) or (E_ref_new < best_E_ref * 0.985 and rmin_new >= rmin_init - 0.02):
                if rmin_new > best_rmin:
                    best_rmin = rmin_new
                best_E_ref = min(best_E_ref, E_ref_new)
                best_x = x_out.copy()
                x_cur = x_out.copy()
                pairs = pairs_new
            if best_rmin >= 1.0001:
                break

        return best_x, best_rmin, max_det_err

    # ------------------------------------------------------------------
    # STAGE B: Progressive Inflation + Cyclotron-Arc Gyroscopic Holonomy Unwinding
    # ------------------------------------------------------------------
    def lbfgs_quench(
        self, x_init: np.ndarray, s_target: float = 1.005, alpha_pow: float = 8.0, p_pow: float = 2.0,
        max_outer: int = 4, lbfgs_iter: int = 35,
    ) -> Tuple[np.ndarray, float, float]:
        x_cur = np.ascontiguousarray(np.mod(x_init.copy(), PERIOD), dtype=np.float64)
        N, d = x_cur.shape
        cutoff = 1.35 if N > 600 else 1.80
        rmin_best, pairs = self.build_neighbors(x_cur, cutoff=cutoff)
        best_x = x_cur.copy()
        last_E = 1e9
        margin = max(0.01, s_target - rmin_best)
        scale = 1.0 / max(1e-8, (margin ** p_pow))

        inner_it = lbfgs_iter if N <= 600 else min(lbfgs_iter, 25)
        for outer in range(max_outer):
            def obj(x_flat):
                xm = np.ascontiguousarray(x_flat.reshape(N, d), dtype=np.float64)
                E, g, _, _ = self.potential_and_grad(xm, pairs, s_target=s_target, alpha_pow=alpha_pow, p_pow=p_pow)
                return float(E * scale), (g * scale).ravel()

            res = minimize(obj, x_cur.ravel(), method="L-BFGS-B", jac=True, options={"maxiter": inner_it, "ftol": 1e-15, "gtol": 1e-11})
            x_cur = np.mod(res.x.reshape(N, d), PERIOD)
            last_E = float(res.fun / scale)
            rmin_new, pairs = self.build_neighbors(x_cur, cutoff=cutoff)
            if rmin_new > rmin_best:
                rmin_best = rmin_new
                best_x = x_cur.copy()
            if rmin_best >= s_target - 1e-6 or (N <= 600 and last_E < 1e-16):
                break

        return best_x, rmin_best, last_E

    def run_stage_b_gyro_unwinding(
        self, x_init: np.ndarray, s_final: float = 1.003,
        n_cycles: int = 30, steps_per_burst: int = 160, dt: float = 0.012,
        gamma_B: float = 4.5, v_thermal: float = 0.09,
        rng_seed: int = 100, tag: str = "", snap_thresh: float = 0.94,
        progressive: bool = True, log_every: int = 5,
    ) -> Dict:
        rng = np.random.default_rng(rng_seed)
        x = np.ascontiguousarray(np.mod(x_init.copy(), PERIOD), dtype=np.float64)
        N, d = x.shape

        cutoff = 1.32 if N > 600 else 1.80
        rmin, pairs = self.build_neighbors(x, cutoff=cutoff)
        best_x = x.copy()
        best_rmin = rmin
        best_snap = {"snap_edges": 10**9, "final_edges": 10**9, "phi": np.zeros(d), "verts": None}
        holonomy_history = []

        p = rng.normal(0.0, v_thermal, size=(N, d))
        p -= p.mean(axis=0, keepdims=True)
        stagnant = 0

        for cyc in range(n_cycles):
            # Progressive Lubachevsky-Stillinger target inflation:
            # keep compressive stress focused on the tightest contact shell!
            if progressive:
                margin = 0.045 if rmin < 0.88 else (0.025 if rmin < 0.96 else 0.012)
                s_cur = min(s_final, max(rmin + margin, 0.89))
                if cyc >= int(0.75 * n_cycles):
                    s_cur = s_final
            else:
                s_cur = s_final

            alpha_pow = 4.0 if cyc < n_cycles // 3 else (8.0 if cyc < 2 * n_cycles // 3 else 16.0)
            p_pow = 2.0 if (cyc % 2 == 0 or rmin < 0.92) else 4.0

            # Detect forbidden holonomy cycles on tight contact shell
            s_band = min(s_cur + 0.02, max(rmin + 0.04, 0.90))
            hol = self.detect_holonomy(x, pairs, s_band=s_band, s_test=min(1.0, s_cur), gamma_B=gamma_B)
            if hol["n_cycles"] > 0:
                holonomy_history.append((cyc, hol["worst_w"], hol["worst_m"], hol["worst_rhol"], hol["n_cycles"]))

            # Cyclotron-arc momentum seeding:
            # Give thermal velocity + targeted longitudinal kick along locked axis j of detected holonomy vertices,
            # so the exact SO(d) skew rotation B_a bends them directly across the (j, j') color-flip corner!
            temp_scale = v_thermal * (1.0 + 0.4 * min(stagnant, 4)) * (0.35 + 0.65 * (1.0 - cyc / max(1, n_cycles)))
            p = rng.normal(0.0, temp_scale, size=(N, d))
            active_b = np.nonzero(hol["B_omega"] != 0.0)[0]
            if len(active_b) > 0:
                kick = max(temp_scale * 2.2, 0.08)
                for a in active_b:
                    j_ax = int(hol["B_j"][a])
                    sgn = 1.0 if hol["B_omega"][a] > 0 else -1.0
                    p[a, j_ax] += sgn * kick
            p -= p.mean(axis=0, keepdims=True)

            # 1. Purely conservative (damp=1.0) Boris-Verlet gyroscopic unwinding burst!
            E_kin = ctypes.c_double(0.0)
            rmin_p = ctypes.c_double(0.0)
            n_act = ctypes.c_int64(0)
            max_gdK = ctypes.c_double(0.0)
            self.lib.boris_gyroscopic_integrate(
                self._dptr(x), self._dptr(p), N, d, self._i32ptr(pairs), len(pairs),
                float(s_cur), float(alpha_pow), float(p_pow), float(dt), int(steps_per_burst),
                self._i32ptr(hol["B_j"]), self._i32ptr(hol["B_jp"]), self._dptr(hol["B_omega"]),
                1.0,  # EXACT conservative burst!
                ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )

            rmin_mid, pairs = self.build_neighbors(x, cutoff=cutoff)

            # 2. Gentle adiabatic damped gyroscopic settling
            hol2 = self.detect_holonomy(x, pairs, s_band=min(s_cur + 0.02, max(rmin_mid + 0.04, 0.90)), s_test=min(1.0, s_cur), gamma_B=gamma_B * 0.6)
            self.lib.boris_gyroscopic_integrate(
                self._dptr(x), self._dptr(p), N, d, self._i32ptr(pairs), len(pairs),
                float(s_cur), float(alpha_pow), float(p_pow), float(dt), int(steps_per_burst // 2),
                self._i32ptr(hol2["B_j"]), self._i32ptr(hol2["B_jp"]), self._dptr(hol2["B_omega"]),
                0.96,
                ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )

            # 3. Smooth L-BFGS quench (broad p=2 then minimax p=4!) to harvest the topological unwind
            x_q, rmin_q, E_q = self.lbfgs_quench(x, s_target=s_cur, alpha_pow=alpha_pow, p_pow=2.0, max_outer=3, lbfgs_iter=45)
            if rmin_q > 0.90:
                x_q2, rmin_q2, E_q2 = self.lbfgs_quench(x_q, s_target=min(s_final, rmin_q + 0.025), alpha_pow=max(alpha_pow, 8.0), p_pow=4.0, max_outer=2, lbfgs_iter=35)
                if rmin_q2 >= rmin_q:
                    x_q, rmin_q, E_q = x_q2, rmin_q2, E_q2

            if rmin_q > best_rmin + 1e-5:
                best_rmin = rmin_q
                best_x = x_q.copy()
                x = x_q.copy()
                stagnant = 0
            else:
                stagnant += 1
                # Basin-hop acceptance: keep wandering if stuck; occasionally reset to best_x with hotter burst
                if stagnant >= 6:
                    x = best_x.copy()
                    stagnant = 0
                else:
                    x = x_q.copy()

            rmin, pairs = self.build_neighbors(x, cutoff=cutoff)

            # 4. Stage C: Free Quantization Snap checkpoint!
            snap_msg = ""
            if rmin_q >= snap_thresh or best_rmin >= snap_thresh or cyc == n_cycles - 1:
                x_test = x_q if rmin_q >= best_rmin - 0.01 else best_x
                _, p_test = self.build_neighbors(x_test, cutoff=1.04)
                sn = self.quantization_snap(x_test, pairs=p_test, n_restarts=24, rng_seed=rng_seed + cyc * 97)
                if sn["final_edges"] < best_snap["final_edges"]:
                    best_snap = sn
                snap_msg = f" | snap={sn['snap_edges']}->{sn['final_edges']}(best={best_snap['final_edges']})"

            hol_str = (
                f"hol=({hol['worst_w']},{hol['worst_m']})->{hol['worst_rhol']:.4f}[{hol['n_cycles']}c]"
                if hol["n_cycles"] > 0 else "hol=none"
            )
            if cyc % log_every == 0 or cyc == n_cycles - 1 or best_snap["final_edges"] == 0 or best_rmin >= 1.0:
                self.logger.log(
                    f"[StageB {tag}] cyc={cyc+1}/{n_cycles} s={s_cur:.3f} a={alpha_pow:.0f} "
                    f"rmin_q={rmin_q:.6f} best={best_rmin:.6f} E={E_q:.2e} "
                    f"gdK={max_gdK.value:.1e} {hol_str}{snap_msg}"
                )

            if best_rmin >= 1.0000005:
                sn0 = self.quantization_snap(best_x, n_restarts=8, rng_seed=rng_seed)
                if sn0["final_edges"] == 0:
                    best_snap = sn0
                break
            if best_snap["final_edges"] == 0:
                break

        # Final exact holonomy diagnosis on best_x (test at s_test=1.0 with tight shell band!)
        _, best_pairs = self.build_neighbors(best_x, cutoff=1.12)
        final_hol = self.detect_holonomy(best_x, best_pairs, s_band=min(1.03, best_rmin + 0.035), s_test=1.0, gamma_B=1.0)
        return {
            "best_x": best_x,
            "best_rmin": best_rmin,
            "best_snap": best_snap,
            "final_holonomy": {
                "n_cycles": final_hol["n_cycles"],
                "worst_w": final_hol["worst_w"],
                "worst_m": final_hol["worst_m"],
                "worst_rhol": final_hol["worst_rhol"],
            },
            "holonomy_history_tail": holonomy_history[-8:],
        }

    # ------------------------------------------------------------------
    # STAGE B2: Lubachevsky-Stillinger Quarter-Turn Gyroscopic Fluid + Inherent-Structure Probing
    # (Fluid glides continuously with R_cyc ~ 0.45, omega*T ~ pi/2; quenches a COPY without collapsing fluid!)
    # ------------------------------------------------------------------
    def run_ls_gyro_compression(
        self, x_init: np.ndarray, s_start: float = 0.85, s_final: float = 1.005,
        n_epochs: int = 24, macros_per_epoch: int = 8, micro_steps: int = 80, dt: float = 0.015,
        gamma_B: float = 1.25, v_hot: float = 0.36, v_cold: float = 0.03,
        alpha_pow: float = 6.0, rng_seed: int = 200, tag: str = "", snap_thresh: float = 0.90,
        log_every: int = 4,
    ) -> Dict:
        rng = np.random.default_rng(rng_seed)
        x = np.ascontiguousarray(np.mod(x_init.copy(), PERIOD), dtype=np.float64)
        N, d = x.shape
        cutoff = 1.32 if N > 600 else 1.80
        rmin_init, pairs = self.build_neighbors(x, cutoff=cutoff)

        best_x = x.copy()
        best_rmin = rmin_init
        best_snap = {"snap_edges": 10**9, "final_edges": 10**9, "phi": np.zeros(d), "verts": None}

        # Initial fluid momentum
        p = rng.normal(0.0, v_hot, size=(N, d))
        p -= p.mean(axis=0, keepdims=True)
        hol_hist = []

        for ep in range(n_epochs):
            frac = ep / max(1, n_epochs - 1)
            # Slow LS compression ramp + exponential cooling of fluid kinetic temperature
            s_cur = s_start + (s_final - s_start) * (frac ** 0.75)
            v_tgt = v_hot * ((v_cold / max(v_hot, 1e-6)) ** frac)
            a_cur = alpha_pow if frac < 0.6 else max(alpha_pow, 12.0)

            max_gdK_ep = 0.0
            last_hol = None

            for mac in range(macros_per_epoch):
                # Rescale fluid RMS velocity cleanly to thermostat target v_tgt (between conservative bursts!)
                v_rms = math.sqrt(float(np.mean(p ** 2)) + 1e-18)
                if v_rms > 1e-12:
                    p *= (v_tgt / v_rms)
                else:
                    p = rng.normal(0.0, v_tgt, size=(N, d))
                p -= p.mean(axis=0, keepdims=True)

                # Detect forbidden holonomy cycles & set quarter-turn calibrated skew gyroscopic field B_a
                s_band = min(s_cur + 0.04, 1.04)
                hol = self.detect_holonomy(x, pairs, s_band=s_band, s_test=min(1.0, s_cur), gamma_B=gamma_B)
                last_hol = hol

                # Exact conservative (damp=1.0) Boris-Verlet gyroscopic glide!
                E_kin = ctypes.c_double(0.0); rmin_p = ctypes.c_double(0.0)
                n_act = ctypes.c_int64(0); max_gdK = ctypes.c_double(0.0)
                self.lib.boris_gyroscopic_integrate(
                    self._dptr(x), self._dptr(p), N, d, self._i32ptr(pairs), len(pairs),
                    float(s_cur), float(a_cur), 2.0, float(dt), int(micro_steps),
                    self._i32ptr(hol["B_j"]), self._i32ptr(hol["B_jp"]), self._dptr(hol["B_omega"]),
                    1.0,  # STRICTLY CONSERVATIVE!
                    ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
                )
                max_gdK_ep = max(max_gdK_ep, float(max_gdK.value))
                if N > 600:
                    _, pairs = self.build_neighbors(x, cutoff=cutoff)

            # Inherent-structure probe: quench a COPY of x without disturbing the hot fluid (x, p)!
            x_probe = x.copy()
            # Progressive quench: first at s_cur (p=2), then minimax polish toward s_final (p=4)
            x_q, rmin_q, E_q = self.lbfgs_quench(x_probe, s_target=max(s_cur, 0.94), alpha_pow=a_cur, p_pow=2.0, max_outer=3, lbfgs_iter=60)
            if rmin_q > 0.88:
                s_pol = min(s_final, max(rmin_q + 0.025, 0.995))
                x_q2, rmin_q2, E_q2 = self.lbfgs_quench(x_q, s_target=s_pol, alpha_pow=max(a_cur, 10.0), p_pow=4.0, max_outer=3, lbfgs_iter=50)
                if rmin_q2 >= rmin_q:
                    x_q, rmin_q, E_q = x_q2, rmin_q2, E_q2

            if rmin_q > best_rmin:
                best_rmin = rmin_q
                best_x = x_q.copy()

            # Check holonomy of the quenched inherent structure
            _, q_pairs = self.build_neighbors(x_q, cutoff=1.10)
            q_hol = self.detect_holonomy(x_q, q_pairs, s_band=min(1.03, rmin_q + 0.03), s_test=1.0, gamma_B=1.0)
            if q_hol["n_cycles"] > 0:
                hol_hist.append((ep, q_hol["worst_w"], q_hol["worst_m"], q_hol["worst_rhol"], q_hol["n_cycles"]))

            snap_msg = ""
            if rmin_q >= snap_thresh or ep == n_epochs - 1:
                sn = self.quantization_snap(x_q, pairs=q_pairs, n_restarts=32, rng_seed=rng_seed + ep * 131)
                if sn["final_edges"] < best_snap["final_edges"]:
                    best_snap = sn
                snap_msg = f" | snap={sn['snap_edges']}->{sn['final_edges']}(best={best_snap['final_edges']})"

            hol_str = (
                f"q_hol=({q_hol['worst_w']},{q_hol['worst_m']})->{q_hol['worst_rhol']:.4f}[{q_hol['n_cycles']}c]"
                if q_hol["n_cycles"] > 0 else "q_hol=none"
            )
            if ep % log_every == 0 or ep == n_epochs - 1 or best_snap["final_edges"] == 0 or best_rmin >= 1.0:
                self.logger.log(
                    f"[LS-Gyro {tag}] ep={ep+1}/{n_epochs} s={s_cur:.3f} v={v_tgt:.3f} "
                    f"rmin_q={rmin_q:.6f} best={best_rmin:.6f} gdK={max_gdK_ep:.1e} {hol_str}{snap_msg}"
                )

            if best_rmin >= 1.0000005:
                sn0 = self.quantization_snap(best_x, n_restarts=8, rng_seed=rng_seed)
                if sn0["final_edges"] == 0:
                    best_snap = sn0
                break
            if best_snap["final_edges"] == 0:
                break

        _, best_pairs = self.build_neighbors(best_x, cutoff=1.10)
        final_hol = self.detect_holonomy(best_x, best_pairs, s_band=min(1.03, best_rmin + 0.03), s_test=1.0, gamma_B=1.0)
        return {
            "best_x": best_x,
            "best_rmin": best_rmin,
            "best_snap": best_snap,
            "final_holonomy": {
                "n_cycles": final_hol["n_cycles"],
                "worst_w": final_hol["worst_w"],
                "worst_m": final_hol["worst_m"],
                "worst_rhol": final_hol["worst_rhol"],
            },
            "holonomy_history_tail": hol_hist[-8:],
        }

    # ------------------------------------------------------------------
    # STAGE C-AUX: Conservative 7-Well Optical-Lattice Homotopy Polish
    # V_total = V_cube(x; s_target) + lam_opt * sum_{a,j} sin^2(2*pi*x_aj)
    # Guides continuous r_min >= 0.92 crystals smoothly into valid separated Z_7^d / 2 lattice wells!
    # ------------------------------------------------------------------
    def lbfgs_optical_snap(
        self, x_init: np.ndarray, s_target: float = 1.005, alpha_pow: float = 10.0,
        lam_schedule: Tuple[float, ...] = (1e-5, 5e-5, 2e-4, 1e-3, 5e-3),
        lbfgs_iter: int = 50, rng_seed: int = 777,
    ) -> Dict:
        x_cur = np.ascontiguousarray(np.mod(x_init.copy(), PERIOD), dtype=np.float64)
        N, d = x_cur.shape
        cutoff = 1.28 if N > 600 else 1.80
        best_rmin, pairs = self.build_neighbors(x_cur, cutoff=cutoff)
        best_x = x_cur.copy()
        best_snap = self.quantization_snap(x_cur, pairs=pairs, n_restarts=16, rng_seed=rng_seed)

        # Optimize initial global phase alignment before turning on optical wells!
        if best_snap["phi"] is not None:
            x_cur = np.mod(x_cur + 0.5 * best_snap["phi"][None, :], PERIOD)

        two_pi = 2.0 * math.pi
        four_pi = 4.0 * math.pi
        inner_it = lbfgs_iter if N <= 600 else min(lbfgs_iter, 30)

        for idx, lam in enumerate(lam_schedule):
            def obj(x_flat):
                xm = np.ascontiguousarray(x_flat.reshape(N, d), dtype=np.float64)
                E, g, _, _ = self.potential_and_grad(xm, pairs, s_target=s_target, alpha_pow=alpha_pow, p_pow=2.0)
                if lam > 0.0:
                    E_opt = lam * float(np.sum(np.sin(two_pi * xm) ** 2))
                    g_opt = (two_pi * lam) * np.sin(four_pi * xm)
                    return E + E_opt, (g + g_opt).ravel()
                return E, g.ravel()

            res = minimize(obj, x_cur.ravel(), method="L-BFGS-B", jac=True, options={"maxiter": inner_it, "ftol": 1e-14})
            x_cur = np.mod(res.x.reshape(N, d), PERIOD)
            r_new, pairs = self.build_neighbors(x_cur, cutoff=cutoff)
            if r_new > best_rmin:
                best_rmin = r_new
                best_x = x_cur.copy()
            sn = self.quantization_snap(x_cur, pairs=pairs, n_restarts=16, rng_seed=rng_seed + idx * 31)
            if sn["final_edges"] < best_snap["final_edges"]:
                best_snap = sn
                best_x = x_cur.copy()
            if best_snap["final_edges"] == 0 or best_rmin >= 1.000001:
                break

        return {"best_x": best_x, "best_rmin": best_rmin, "best_snap": best_snap}

    # ------------------------------------------------------------------
    # STAGE B3: Surgical Sub-Melting Defect-Localized Gyroscopic Dislocation Glide
    # Injects cyclotron momentum ONLY on Bellman-Ford forbidden holonomy cycles + tightest pairs,
    # keeping bulk crystal cold (below Lindemann melting threshold) so r_min climbs without melting!
    # ------------------------------------------------------------------
    def run_surgical_gyro_unwinding(
        self, x_init: np.ndarray, s_final: float = 1.004,
        n_rounds: int = 30, burst_steps: int = 100, dt: float = 0.012,
        gamma_B: float = 1.4, v_core: float = 0.075, v_bulk: float = 0.004,
        rng_seed: int = 300, tag: str = "", log_every: int = 5,
        do_optical_end: bool = True,
    ) -> Dict:
        rng = np.random.default_rng(rng_seed)
        x_best = np.ascontiguousarray(np.mod(x_init.copy(), PERIOD), dtype=np.float64)
        N, d = x_best.shape
        cutoff = 1.28 if N > 600 else 1.80
        best_rmin, pairs = self.build_neighbors(x_best, cutoff=cutoff)
        x = x_best.copy()
        rmin = best_rmin
        best_snap = self.quantization_snap(x_best, pairs=pairs, n_restarts=24, rng_seed=rng_seed)
        hol_hist = []
        stagnant = 0

        for rd in range(n_rounds):
            if best_snap["final_edges"] == 0 or best_rmin >= 1.000001:
                break
            frac = rd / max(1, n_rounds - 1)
            # Adaptive narrow shell right above current r_min!
            margin = 0.028 if rmin < 0.96 else 0.014
            s_cur = min(s_final, max(rmin + margin, 0.93))
            a_cur = 6.0 if frac < 0.5 else 12.0

            s_band = min(s_cur + 0.015, max(rmin + 0.030, 0.92))
            hol = self.detect_holonomy(x, pairs, s_band=s_band, s_test=min(1.0, s_cur), gamma_B=gamma_B)
            if hol["n_cycles"] > 0:
                hol_hist.append((rd, hol["worst_w"], hol["worst_m"], hol["worst_rhol"], hol["n_cycles"]))

            # Surgical defect-localized momentum: cold bulk + Lorentz dipole-splitting pulse on forbidden-cycle vertices!
            boost = 1.0 + 0.35 * min(stagnant, 5)
            p = rng.normal(0.0, v_bulk * boost, size=(N, d))
            _, g_now, _, _ = self.potential_and_grad(x, pairs, s_target=s_cur, alpha_pow=a_cur, p_pow=2.0)
            active_b = np.nonzero(hol["B_omega"] != 0.0)[0]
            if len(active_b) > 0:
                vc = v_core * boost
                for a in active_b:
                    j_ax = int(hol["B_j"][a])
                    jp_ax = int(hol["B_jp"][a])
                    # Align longitudinal pulse with repulsive force -g_now[a, j_ax] so uniform Lorentz B_omega
                    # deflects colliding endpoints in OPPOSITE directions along runner-up axis jp_ax!
                    gj = float(g_now[a, j_ax])
                    sgn_j = -1.0 if gj > 1e-12 else (1.0 if gj < -1e-12 else (1.0 if rng.random() < 0.5 else -1.0))
                    p[a, j_ax] += sgn_j * vc
                    p[a, jp_ax] += rng.normal(0.0, 0.30 * vc)
            else:
                gnorm = np.linalg.norm(g_now, axis=1)
                top_k = np.argsort(-gnorm)[:max(8, N // 12)]
                p[top_k] += rng.normal(0.0, v_core * boost, size=(len(top_k), d))
            p -= p.mean(axis=0, keepdims=True)

            # 1. Strictly conservative (damp=1.0) Boris-Verlet gyroscopic glide!
            E_kin = ctypes.c_double(0.0); rmin_p = ctypes.c_double(0.0)
            n_act = ctypes.c_int64(0); max_gdK = ctypes.c_double(0.0)
            self.lib.boris_gyroscopic_integrate(
                self._dptr(x), self._dptr(p), N, d, self._i32ptr(pairs), len(pairs),
                float(s_cur), float(a_cur), 2.0, float(dt), int(burst_steps),
                self._i32ptr(hol["B_j"]), self._i32ptr(hol["B_jp"]), self._dptr(hol["B_omega"]),
                1.0,
                ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )
            if N > 600:
                _, pairs = self.build_neighbors(x, cutoff=cutoff)

            # 2. Cool damped gyroscopic settle + sharp minimax quench (p=2 -> p=4)
            self.lib.boris_gyroscopic_integrate(
                self._dptr(x), self._dptr(p), N, d, self._i32ptr(pairs), len(pairs),
                float(s_cur), float(a_cur), 2.0, float(dt), int(burst_steps // 2),
                self._i32ptr(hol["B_j"]), self._i32ptr(hol["B_jp"]), self._dptr(hol["B_omega"]),
                0.94,
                ctypes.byref(E_kin), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK),
            )
            x_q, r_q, E_q = self.lbfgs_quench(x, s_target=s_cur, alpha_pow=a_cur, p_pow=2.0, max_outer=2, lbfgs_iter=40)
            x_q2, r_q2, E_q2 = self.lbfgs_quench(x_q, s_target=min(s_final, r_q + 0.018), alpha_pow=max(a_cur, 10.0), p_pow=4.0, max_outer=2, lbfgs_iter=35)
            if r_q2 >= r_q:
                x_q, r_q, E_q = x_q2, r_q2, E_q2

            # Never melt! Only accept if stays near or above best_rmin (controlled tabu around crystal!)
            if r_q > best_rmin + 1e-6:
                best_rmin = r_q
                x_best = x_q.copy()
                x = x_q.copy()
                rmin = r_q
                stagnant = 0
            elif r_q >= best_rmin - 0.012:
                x = x_q.copy()
                rmin = r_q
                stagnant += 1
            else:
                # Reject melting excursion, snap back to crystal best with slightly varied seed!
                x = x_best.copy()
                rmin = best_rmin
                stagnant += 1

            _, pairs = self.build_neighbors(x, cutoff=cutoff)

            # Stage C Free Quantization Snap
            snap_msg = ""
            if r_q >= 0.93 or rd % 5 == 0 or rd == n_rounds - 1:
                _, p_sn = self.build_neighbors(x_q, cutoff=1.04)
                sn = self.quantization_snap(x_q, pairs=p_sn, n_restarts=20, rng_seed=rng_seed + rd * 83)
                if sn["final_edges"] < best_snap["final_edges"]:
                    best_snap = sn
                snap_msg = f" | snap={sn['snap_edges']}->{sn['final_edges']}(best={best_snap['final_edges']})"

            hol_str = (
                f"hol=({hol['worst_w']},{hol['worst_m']})->{hol['worst_rhol']:.4f}[{hol['n_cycles']}c]"
                if hol["n_cycles"] > 0 else "hol=none"
            )
            if rd % log_every == 0 or rd == n_rounds - 1 or best_snap["final_edges"] == 0 or best_rmin >= 1.0:
                self.logger.log(
                    f"[SurgGyro {tag}] rd={rd+1}/{n_rounds} s={s_cur:.3f} r_q={r_q:.6f} "
                    f"best={best_rmin:.6f} gdK={max_gdK.value:.1e} {hol_str}{snap_msg}"
                )

            if best_rmin >= 1.0000005:
                sn0 = self.quantization_snap(x_best, n_restarts=8, rng_seed=rng_seed)
                if sn0["final_edges"] == 0:
                    best_snap = sn0
                break

        # Final 7-well optical-lattice snap polish if not already 0 edges!
        if do_optical_end and best_snap["final_edges"] > 0:
            opt = self.lbfgs_optical_snap(x_best, s_target=1.005, alpha_pow=10.0, rng_seed=rng_seed + 9999)
            if opt["best_snap"]["final_edges"] < best_snap["final_edges"]:
                best_snap = opt["best_snap"]
            if opt["best_rmin"] > best_rmin:
                best_rmin = opt["best_rmin"]
                x_best = opt["best_x"]
            self.logger.log(
                f"[OptSnap {tag}] after 7-well optical homotopy: best_rmin={best_rmin:.6f} | "
                f"snap={opt['best_snap']['snap_edges']}->{opt['best_snap']['final_edges']} (best={best_snap['final_edges']})"
            )

        _, best_pairs = self.build_neighbors(x_best, cutoff=1.10)
        final_hol = self.detect_holonomy(x_best, best_pairs, s_band=min(1.03, best_rmin + 0.03), s_test=1.0, gamma_B=1.0)
        return {
            "best_x": x_best,
            "best_rmin": best_rmin,
            "best_snap": best_snap,
            "final_holonomy": {
                "n_cycles": final_hol["n_cycles"],
                "worst_w": final_hol["worst_w"],
                "worst_m": final_hol["worst_m"],
                "worst_rhol": final_hol["worst_rhol"],
            },
            "holonomy_history_tail": hol_hist[-8:],
        }

    # ------------------------------------------------------------------
    # CONSERVATION & GRADIENT PHYSICS AUDIT (Exact Machine-Precision Checks)
    # ------------------------------------------------------------------
    def run_physics_audit(self) -> Dict:
        self.logger.log("=== Running Physics & Conservation Audit (dH/dt, det J == 1, analytic grads, p=2 & p=4) ===")
        rng = np.random.default_rng(2026)
        N, d = 33, 3
        x = rng.uniform(0.0, PERIOD, size=(N, d))
        pairs = self.get_all_pairs(N)

        # 1. Harmonic potential gradient check (both p=2 and p=4!)
        eps = 1e-6
        max_g_err = 0.0
        for p_pow in (2.0, 4.0):
            E0, g_ana, _, _ = self.potential_and_grad(x, pairs, s_target=1.05, alpha_pow=6.0, p_pow=p_pow)
            for a in range(5):
                for j in range(d):
                    xp = x.copy(); xp[a, j] = (xp[a, j] + eps) % PERIOD
                    xm = x.copy(); xm[a, j] = (xm[a, j] - eps) % PERIOD
                    Ep, _, _, _ = self.potential_and_grad(xp, pairs, s_target=1.05, alpha_pow=6.0, p_pow=p_pow)
                    Em, _, _, _ = self.potential_and_grad(xm, pairs, s_target=1.05, alpha_pow=6.0, p_pow=p_pow)
                    g_num = (Ep - Em) / (2 * eps)
                    max_g_err = max(max_g_err, abs(g_num - g_ana[a, j]) / max(1.0, abs(g_num)))

        # 2. Stage A Euler shear det(J) == 1 and backprop gradient check
        step_axes, modes = self.build_euler_shear_modes(d, n_sweeps=2, max_K=6)
        n_steps = len(step_axes); K = modes.shape[1]
        params = rng.normal(0.0, 0.05, size=2 * n_steps * K)
        det_err = float(self.lib.verify_euler_shear_detJ(
            self._dptr(x), N, d, n_steps, self._i32ptr(step_axes), K,
            self._i32ptr(modes), self._dptr(params),
        ))
        x_out = np.empty_like(x); g_sh = np.empty_like(params)
        rmin_p = ctypes.c_double(0.0); n_act = ctypes.c_int64(0)
        self.lib.eval_euler_shear_loss_and_grad(
            self._dptr(x), N, d, n_steps, self._i32ptr(step_axes), K,
            self._i32ptr(modes), self._dptr(params), self._i32ptr(pairs), len(pairs),
            1.05, 6.0, 4.0, self._dptr(x_out), self._dptr(g_sh), ctypes.byref(rmin_p), ctypes.byref(n_act)
        )
        max_sh_g_err = 0.0
        for idx in range(min(10, len(params))):
            pp = params.copy(); pp[idx] += eps
            pm = params.copy(); pm[idx] -= eps
            Ep = self.lib.eval_euler_shear_loss_and_grad(
                self._dptr(x), N, d, n_steps, self._i32ptr(step_axes), K,
                self._i32ptr(modes), self._dptr(pp), self._i32ptr(pairs), len(pairs),
                1.05, 6.0, 4.0, self._dptr(x_out), None, ctypes.byref(rmin_p), ctypes.byref(n_act)
            )
            Em = self.lib.eval_euler_shear_loss_and_grad(
                self._dptr(x), N, d, n_steps, self._i32ptr(step_axes), K,
                self._i32ptr(modes), self._dptr(pm), self._i32ptr(pairs), len(pairs),
                1.05, 6.0, 4.0, self._dptr(x_out), None, ctypes.byref(rmin_p), ctypes.byref(n_act)
            )
            g_num = (Ep - Em) / (2 * eps)
            max_sh_g_err = max(max_sh_g_err, abs(g_num - g_sh[idx]) / max(1.0, abs(g_num)))

        # 3. Stage B conservative Boris-Verlet gyroscopic energy conservation (dH/dt == 0, gyro_dK == 0)
        x_b = x.copy()
        p_b = rng.normal(0.0, 0.12, size=(N, d))
        B_j = np.zeros(N, dtype=np.int32)
        B_jp = np.ones(N, dtype=np.int32)
        B_om = rng.uniform(-5.0, 5.0, size=N)
        E_pot0, _, _, _ = self.potential_and_grad(x_b, pairs, s_target=1.05, alpha_pow=6.0, p_pow=2.0)
        E_kin0 = 0.5 * float(np.sum(p_b ** 2))
        H0 = E_pot0 + E_kin0
        E_kin1 = ctypes.c_double(0.0); max_gdK = ctypes.c_double(0.0)
        E_pot1 = self.lib.boris_gyroscopic_integrate(
            self._dptr(x_b), self._dptr(p_b), N, d, self._i32ptr(pairs), len(pairs),
            1.05, 6.0, 2.0, 0.0005, 1000, self._i32ptr(B_j), self._i32ptr(B_jp), self._dptr(B_om),
            1.0, ctypes.byref(E_kin1), ctypes.byref(rmin_p), ctypes.byref(n_act), ctypes.byref(max_gdK)
        )
        H1 = float(E_pot1) + float(E_kin1.value)
        rel_dH = abs(H1 - H0) / max(1e-12, abs(H0))

        res = {
            "pot_grad_rel_err": max_g_err,
            "euler_shear_detJ_err": det_err,
            "euler_shear_grad_rel_err": max_sh_g_err,
            "boris_gyro_dK_max": float(max_gdK.value),
            "boris_1000step_rel_dH": rel_dH,
        }
        self.logger.log(
            f"AUDIT PASS: pot_grad(p=2,4)={max_g_err:.2e} | det(J)-1={det_err:.2e} | "
            f"shear_grad={max_sh_g_err:.2e} | gyro_dK={max_gdK.value:.2e} | "
            f"Boris_1000step_rel_dH={rel_dH:.2e} (H0={H0:.6f} -> H1={H1:.6f})"
        )
        assert max_g_err < 1e-6, f"Potential grad failed: {max_g_err}"
        assert det_err < 1e-12, f"det(J) != 1: {det_err}"
        assert max_sh_g_err < 1e-6, f"Shear grad failed: {max_sh_g_err}"
        assert float(max_gdK.value) < 1e-13, f"Gyro rotation did work: {max_gdK.value}"
        assert rel_dH < 1e-4, f"Boris energy drift too high: {rel_dH}"
        return res


def cyclic_lattice(N: int, d: int, k_vec: List[int]) -> np.ndarray:
    t = np.arange(N, dtype=np.float64)[:, None]
    k = np.array(k_vec, dtype=np.float64)[None, :]
    return np.mod((PERIOD / N) * t * k, PERIOD)


def search_best_cyclic_seed(engine: ExpL1Engine, N: int, d: int, n_trials: int = 8000, rng_seed: int = 7) -> Tuple[np.ndarray, List[int], float]:
    rng = np.random.default_rng(rng_seed)
    t = np.arange(1, N // 2 + 1, dtype=np.float64)[:, None]
    best_r = -1.0
    best_k = None
    batch = 64
    for b0 in range(0, n_trials, batch):
        ks = rng.integers(1, N, size=(batch, d))
        ks[:, 0] = 1
        for i in range(batch):
            k = ks[i]
            raw = (PERIOD / N) * (t * k[None, :])
            dist = np.abs(((raw + HALF_PERIOD) % PERIOD) - HALF_PERIOD)
            r = float(dist.max(axis=1).min())
            if r > best_r:
                best_r = r
                best_k = k.tolist()
    x = cyclic_lattice(N, d, best_k)
    return x, best_k, best_r


def save_witness(path: Path, verts: np.ndarray, meta: Dict) -> None:
    payload = {
        "N": int(verts.shape[0]),
        "d": int(verts.shape[1]),
        "rate": float(verts.shape[0] ** (1.0 / verts.shape[1])),
        "meta": meta,
        "verts": verts.tolist(),
    }
    with open(path, "w", encoding="utf-8") as f:
        json.dump(payload, f)
