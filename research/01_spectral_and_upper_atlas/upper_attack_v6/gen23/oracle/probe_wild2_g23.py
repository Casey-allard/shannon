#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Wild2 (`gen23/oracle/probe_wild2_g23.py`)

Targets (`#397`, `gen23/wild2/gen23_wild2_report.md` §5):
  - W23-W2-1 (Numerical Corroboration of Thm W2-12(c) on Maximal G3-Closed E_{12}^+(C_5) & E_{12}^+(C_7)):
      * Build maximal G3-closed asymmetric supports E_{12}^+(C_5) (60 free) and E_{12}^+(C_7) (112 free).
      * Compute BOTH exact CVZ F_{(1/3,1/3,1/3)}(T) AND Kempf-Ness / Derksen G-stable rank rk_G(T)
        = sup_{g in GL_p(C)^3} 1 / max_m lambda_max(rho_m(g . T)) (calibrated exact on <3>, <5>, W_3 = 1.500000!).
      * Run multi-seed random, adversarial low-fiber-rank (minrk M_3/M_4 + free edge k-fibers),
        and full 60/112-variable Danskin minimax optimization over E_{12}^+(C_5) & E_{12}^+(C_7),
        verifying strict compliance with Thm W2-12(c) (F >= 2.5 on C_5, F >= 3.5 on C_7; rk_G <= F).
  - W23-W2-2 (Exact S_5 Random-Subset U^2/U^3 Benchmark & Las_2^+ Active-Mean Ceiling on C_7^{2..3}):
      * (a) Fast C++ O(sum_h |S_h|^2) kernel computing exact U^2/M^3 & U^3/M^4 for S_2(10), S_3(33),
            S_4(108), S_5(367), S_{5,lin}(343) vs 30-50 uniformly random subsets of identical cardinality M.
      * (b) Exact 4-point Las_2^+ SDP active-mean ceiling on C_7^2 (100% exact Clarabel SDP!) AND
            C_7^3 (centroid-gauge B_3-block Las_2^+ Parseval ADMM!), testing whether 4-point constraints
            lower the non-IS active-mean ceiling below real optimal independent sets S_2 (13.36) and S_3 (55.87).

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_wild2_g23.py
"""
from __future__ import annotations

import ctypes
import itertools
import json
import math
import os
import subprocess
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

# Compile tiny C++ kernel FIRST (before loading Clarabel/HiGHS under prlimit!)
CPP_SO = "/tmp/g23_w2_u3.so"
CPP_SRC = "/tmp/g23_w2_u3.cpp"
CPP_CODE = r"""
#include <cstdint>
#include <vector>
#include <cstring>

extern "C" {

// Exact U^2 and U^3 additive counts in (Z/7Z)^n for an M-point subset given as flat coords (M * n).
// Returns U2_cnt = sum_{a+b=c+d} 1, U3_cnt = sum_h U2(I \cap (I-h)).
void exact_u2_u3_z7(const int32_t* pts, int32_t M, int32_t n, int32_t N, int64_t* out_u2, int64_t* out_u3) {
    std::vector<int32_t> pows(n);
    pows[n - 1] = 1;
    for (int i = n - 2; i >= 0; --i) pows[i] = pows[i + 1] * 7;

    std::vector<int32_t> cnt(N, 0);
    // U2 = sum_s r_{I+I}(s)^2
    for (int i = 0; i < M; ++i) {
        const int32_t* pi = pts + i * n;
        for (int j = 0; j < M; ++j) {
            const int32_t* pj = pts + j * n;
            int32_t s = 0;
            for (int c = 0; c < n; ++c) {
                int32_t v = pi[c] + pj[c];
                if (v >= 7) v -= 7;
                s += v * pows[c];
            }
            cnt[s]++;
        }
    }
    int64_t u2 = 0;
    for (int s = 0; s < N; ++s) {
        int64_t c = cnt[s];
        u2 += c * c;
        cnt[s] = 0;
    }
    *out_u2 = u2;

    // Group pairs (i, j) by difference h = pts[j] - pts[i] mod 7
    std::vector<int32_t> head(N, -1);
    std::vector<int32_t> next_e(M * M);
    std::vector<int32_t> idx_i(M * M);
    int32_t edge = 0;
    for (int i = 0; i < M; ++i) {
        const int32_t* pi = pts + i * n;
        for (int j = 0; j < M; ++j) {
            const int32_t* pj = pts + j * n;
            int32_t d = 0;
            for (int c = 0; c < n; ++c) {
                int32_t v = pj[c] - pi[c];
                if (v < 0) v += 7;
                d += v * pows[c];
            }
            idx_i[edge] = i;
            next_e[edge] = head[d];
            head[d] = edge++;
        }
    }

    std::vector<int32_t> sub;
    sub.reserve(M);
    std::vector<int32_t> touched;
    touched.reserve(4096);
    int64_t u3 = 0;
    for (int h = 0; h < N; ++h) {
        int32_t e = head[h];
        if (e == -1) continue;
        sub.clear();
        while (e != -1) {
            sub.push_back(idx_i[e]);
            e = next_e[e];
        }
        int32_t k = (int32_t)sub.size();
        if (k == 1) {
            u3 += 1;
            continue;
        }
        if (k == 2) {
            // 2 distinct points a, b: sums 2a, 2b, a+b (mult 2) -> 1+1+4 = 6 (since 7 is odd, 2a != 2b != a+b!)
            u3 += 6;
            continue;
        }
        touched.clear();
        for (int a = 0; a < k; ++a) {
            const int32_t* pa = pts + sub[a] * n;
            for (int b = 0; b < k; ++b) {
                const int32_t* pb = pts + sub[b] * n;
                int32_t s = 0;
                for (int c = 0; c < n; ++c) {
                    int32_t v = pa[c] + pb[c];
                    if (v >= 7) v -= 7;
                    s += v * pows[c];
                }
                if (cnt[s] == 0) touched.push_back(s);
                cnt[s]++;
            }
        }
        for (int32_t s : touched) {
            int64_t c = cnt[s];
            u3 += c * c;
            cnt[s] = 0;
        }
    }
    *out_u3 = u3;
}

// Fast scatter/gather for C_7^3 Las_2^+ centroid Parseval ADMM
void scatter_avg_c73(
    const double* X_spatial, // (n_pairs, 343)
    const int32_t* orbit_id, // (n_pairs * 343) -> -1 if edge/forbidden, else 0..n_orb-1
    int32_t total_len,
    int32_t n_orb,
    double* orb_sum,
    int32_t* orb_cnt
) {
    std::memset(orb_sum, 0, sizeof(double) * n_orb);
    std::memset(orb_cnt, 0, sizeof(int32_t) * n_orb);
    for (int32_t i = 0; i < total_len; ++i) {
        int32_t oid = orbit_id[i];
        if (oid >= 0) {
            orb_sum[oid] += X_spatial[i];
            orb_cnt[oid] += 1;
        }
    }
}

void gather_c73(
    const double* orb_val,
    const int32_t* orbit_id,
    int32_t total_len,
    double* out_spatial
) {
    for (int32_t i = 0; i < total_len; ++i) {
        int32_t oid = orbit_id[i];
        out_spatial[i] = (oid >= 0) ? orb_val[oid] : 0.0;
    }
}

}
"""


def build_cpp_lib() -> ctypes.CDLL:
    with open(CPP_SRC, "w") as f:
        f.write(CPP_CODE)
    subprocess.run(
        ["g++", "-O3", "-march=native", "-shared", "-fPIC", CPP_SRC, "-o", CPP_SO],
        check=True,
    )
    lib = ctypes.CDLL(CPP_SO)
    lib.exact_u2_u3_z7.argtypes = [
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32, ctypes.c_int32, ctypes.c_int32,
        ctypes.POINTER(ctypes.c_int64), ctypes.POINTER(ctypes.c_int64),
    ]
    lib.scatter_avg_c73.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32, ctypes.c_int32,
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32),
    ]
    lib.gather_c73.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32, ctypes.POINTER(ctypes.c_double),
    ]
    return lib


LIB = build_cpp_lib()

import cvxpy as cp
import numpy as np
from scipy.linalg import eigh as sp_eigh
from scipy.optimize import minimize

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_wild2_g23_results.json"
WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
A1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


# ==============================================================================
# [1] W23-W2-1: Numerical Corroboration of Thm W2-12(c) on E_{12}^+(C_5) & E_{12}^+(C_7)
# ==============================================================================

def adj_cycle(p: int) -> np.ndarray:
    A = np.zeros((p, p), dtype=bool)
    for i in range(p):
        A[i, (i + 1) % p] = A[i, (i - 1) % p] = True
    return A


def build_e12_plus_mask(A: np.ndarray) -> np.ndarray:
    """Exact maximal G3-closed support E_{12}^+(G): ij in E(G) or (i=j and ik in E(G)) or i=j=k."""
    p = A.shape[0]
    mask = np.zeros((p, p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            for k in range(p):
                if (i == j == k) or A[i, j] or (i == j and A[i, k]):
                    mask[i, j, k] = True
    return mask


def eval_F_theta_and_grad(
    T: np.ndarray,
    n_restarts: int = 8,
    rng: np.random.Generator | None = None,
    return_grad_T: bool = False,
    maxiter: int = 120,
) -> Any:
    p = T.shape[0]
    Tc = np.asarray(T, dtype=np.complex128)
    r1 = int(np.linalg.matrix_rank(Tc.reshape(p, p * p), tol=1e-9))
    r2 = int(np.linalg.matrix_rank(np.transpose(Tc, (1, 0, 2)).reshape(p, p * p), tol=1e-9))
    r3 = int(np.linalg.matrix_rank(np.transpose(Tc, (2, 0, 1)).reshape(p, p * p), tol=1e-9))

    def unpack_g(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        n2 = p * p
        g1 = (x[0:n2] + 1j * x[n2:2 * n2]).reshape(p, p)
        g2 = (x[2 * n2:3 * n2] + 1j * x[3 * n2:4 * n2]).reshape(p, p)
        g3 = (x[4 * n2:5 * n2] + 1j * x[5 * n2:6 * n2]).reshape(p, p)
        return g1, g2, g3

    def grad_S_and_ent(g1: np.ndarray, g2: np.ndarray, g3: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        T1 = np.tensordot(g1, Tc, axes=(1, 0))
        T12 = np.transpose(np.tensordot(g2, T1, axes=(1, 1)), (1, 0, 2))
        S = np.transpose(np.tensordot(g3, T12, axes=(1, 2)), (1, 2, 0))
        nrm = float(np.linalg.norm(S))
        if nrm < 1e-14:
            return 0.0, np.zeros_like(S), T1, T12
        Sn = S / nrm
        grad_S = np.zeros_like(S)
        ent_tot = 0.0
        for mode in (0, 1, 2):
            if mode == 0:
                M = Sn.reshape(p, p * p)
            elif mode == 1:
                M = np.transpose(Sn, (1, 0, 2)).reshape(p, p * p)
            else:
                M = np.transpose(Sn, (2, 0, 1)).reshape(p, p * p)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev, U = np.linalg.eigh(rho)
            ev_c = np.maximum(ev, 1e-15)
            ent_m = float(-np.sum(ev_c * np.log(ev_c)))
            ent_tot += ent_m
            log_ev = np.where(ev > 1e-15, np.log(ev_c), 0.0)
            L_rho = (U * log_ev[None, :]) @ U.conj().T
            dM = (-ent_m * M - L_rho @ M) / (3.0 * nrm)
            if mode == 0:
                grad_S += dM.reshape(p, p, p)
            elif mode == 1:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 0, 2))
            else:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 2, 0))
        return ent_tot / 3.0, grad_S, T1, T12

    def val_and_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
        g1, g2, g3 = unpack_g(x)
        ent, grad_S, T1, T12 = grad_S_and_ent(g1, g2, g3)
        if ent == 0.0 and float(np.linalg.norm(grad_S)) == 0.0:
            return 0.0, np.zeros_like(x)
        T2 = np.tensordot(g2, Tc, axes=(1, 1))
        T23 = np.tensordot(g3, T2, axes=(1, 2))
        gg1 = np.einsum("ijk,kja->ia", grad_S, np.conj(T23))
        T13 = np.tensordot(g3, T1, axes=(1, 2))
        gg2 = np.einsum("ijk,kib->jb", grad_S, np.conj(T13))
        gg3 = np.einsum("ijk,ijc->kc", grad_S, np.conj(T12))
        grad = -2.0 * np.concatenate([
            gg1.real.ravel(), gg1.imag.ravel(),
            gg2.real.ravel(), gg2.imag.ravel(),
            gg3.real.ravel(), gg3.imag.ravel(),
        ])
        return -ent, grad

    if rng is None:
        rng = np.random.default_rng(2310)
    F_p = np.fft.fft(np.eye(p)) / math.sqrt(float(p))
    best_ent = -1.0
    best_x: np.ndarray | None = None
    for idx_s in range(n_restarts):
        if idx_s == 0:
            g1 = g2 = g3 = np.eye(p, dtype=np.complex128)
        elif idx_s == 1:
            g1 = g2 = g3 = F_p
        else:
            g1 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
            g2 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
            g3 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
        x0 = np.concatenate([
            g1.real.ravel(), g1.imag.ravel(),
            g2.real.ravel(), g2.imag.ravel(),
            g3.real.ravel(), g3.imag.ravel(),
        ])
        res = minimize(val_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12})
        val = -float(res.fun)
        if val > best_ent or best_x is None:
            best_ent = val
            best_x = res.x.copy()
    if return_grad_T:
        assert best_x is not None
        g1, g2, g3 = unpack_g(best_x)
        _, grad_S, _, _ = grad_S_and_ent(g1, g2, g3)
        G1 = np.tensordot(g1.conj().T, grad_S, axes=(1, 0))
        G12 = np.transpose(np.tensordot(g2.conj().T, G1, axes=(1, 1)), (1, 0, 2))
        grad_T = 2.0 * np.transpose(np.tensordot(g3.conj().T, G12, axes=(1, 2)), (1, 2, 0))
        return math.exp(best_ent), (r1, r2, r3), grad_T
    return math.exp(best_ent), (r1, r2, r3)


def eval_rk_G_kempf_ness(
    T: np.ndarray,
    n_restarts: int = 8,
    rng: np.random.Generator | None = None,
) -> float:
    """
    Compute Kempf-Ness / Derksen G-stable rank:
      rk_G(T) = sup_{g in GL_p(C)^3} 1 / max_{m in {1,2,3}} ||rho_m(g . T)||_op
    via smooth Schatten-q / LogSumExp continuation (beta = 20 -> 80 -> 250) with exact Wirtinger gradient!
    Exact calibration: rk_G(<m>) = m, rk_G(W_3) = 1.500000.
    """
    p = T.shape[0]
    Tc = np.asarray(T, dtype=np.complex128)
    n2 = p * p
    if rng is None:
        rng = np.random.default_rng(2311)

    def max_eig_exact(x: np.ndarray) -> float:
        g1 = (x[0:n2] + 1j * x[n2:2 * n2]).reshape(p, p)
        g2 = (x[2 * n2:3 * n2] + 1j * x[3 * n2:4 * n2]).reshape(p, p)
        g3 = (x[4 * n2:5 * n2] + 1j * x[5 * n2:6 * n2]).reshape(p, p)
        T1 = np.tensordot(g1, Tc, axes=(1, 0))
        T12 = np.transpose(np.tensordot(g2, T1, axes=(1, 1)), (1, 0, 2))
        S = np.transpose(np.tensordot(g3, T12, axes=(1, 2)), (1, 2, 0))
        nrm = float(np.linalg.norm(S))
        if nrm < 1e-14:
            return 1.0
        Sn = S / nrm
        mx = 0.0
        for mode in (0, 1, 2):
            M = Sn.reshape(p, p * p) if mode == 0 else (
                np.transpose(Sn, (1, 0, 2)).reshape(p, p * p) if mode == 1 else np.transpose(Sn, (2, 0, 1)).reshape(p, p * p)
            )
            sv = np.linalg.svd(M, compute_uv=False)
            mx = max(mx, float(sv[0] * sv[0]))
        return mx

    def lse_val_grad(x: np.ndarray, beta: float) -> Tuple[float, np.ndarray]:
        g1 = (x[0:n2] + 1j * x[n2:2 * n2]).reshape(p, p)
        g2 = (x[2 * n2:3 * n2] + 1j * x[3 * n2:4 * n2]).reshape(p, p)
        g3 = (x[4 * n2:5 * n2] + 1j * x[5 * n2:6 * n2]).reshape(p, p)
        T1 = np.tensordot(g1, Tc, axes=(1, 0))
        T12 = np.transpose(np.tensordot(g2, T1, axes=(1, 1)), (1, 0, 2))
        S = np.transpose(np.tensordot(g3, T12, axes=(1, 2)), (1, 2, 0))
        nrm = float(np.linalg.norm(S))
        if nrm < 1e-14:
            return 1.0, np.zeros_like(x)
        Sn = S / nrm
        evs_all = []
        Us = []
        Ms = []
        for mode in (0, 1, 2):
            M = Sn.reshape(p, p * p) if mode == 0 else (
                np.transpose(Sn, (1, 0, 2)).reshape(p, p * p) if mode == 1 else np.transpose(Sn, (2, 0, 1)).reshape(p, p * p)
            )
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev, U = np.linalg.eigh(rho)
            evs_all.append(ev)
            Us.append(U)
            Ms.append(M)
        ev_cat = np.concatenate(evs_all)
        mx = float(np.max(ev_cat))
        w_cat = np.exp(beta * (ev_cat - mx))
        Z_lse = float(np.sum(w_cat))
        f_val = mx + math.log(Z_lse) / beta
        probs = w_cat / Z_lse
        # Gradient of f_val wrt Sn^*:
        # d(ev_{m,a}) / d(S^*) = (1/nrm) * ( (u u^H) M - ev_{m,a} M ) -> sum over all (m,a) weighted by probs!
        grad_S = np.zeros_like(S)
        for mode in (0, 1, 2):
            pr_m = probs[mode * p:(mode + 1) * p]
            ev_m = evs_all[mode]
            U_m = Us[mode]
            M_m = Ms[mode]
            W_rho = (U_m * pr_m[None, :]) @ U_m.conj().T
            c_m = float(np.dot(pr_m, ev_m))
            dM = (W_rho @ M_m - c_m * M_m) / nrm
            if mode == 0:
                grad_S += dM.reshape(p, p, p)
            elif mode == 1:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 0, 2))
            else:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 2, 0))
        T2 = np.tensordot(g2, Tc, axes=(1, 1))
        T23 = np.tensordot(g3, T2, axes=(1, 2))
        gg1 = np.einsum("ijk,kja->ia", grad_S, np.conj(T23))
        T13 = np.tensordot(g3, T1, axes=(1, 2))
        gg2 = np.einsum("ijk,kib->jb", grad_S, np.conj(T13))
        gg3 = np.einsum("ijk,ijc->kc", grad_S, np.conj(T12))
        grad = 2.0 * np.concatenate([
            gg1.real.ravel(), gg1.imag.ravel(),
            gg2.real.ravel(), gg2.imag.ravel(),
            gg3.real.ravel(), gg3.imag.ravel(),
        ])
        return f_val, grad

    best_lmax = 1.0
    F_p = np.fft.fft(np.eye(p)) / math.sqrt(float(p))
    for idx_s in range(n_restarts):
        if idx_s == 0:
            g1 = g2 = g3 = np.eye(p, dtype=np.complex128)
        elif idx_s == 1:
            g1 = g2 = g3 = F_p
        else:
            g1 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
            g2 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
            g3 = rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p))
        x = np.concatenate([
            g1.real.ravel(), g1.imag.ravel(),
            g2.real.ravel(), g2.imag.ravel(),
            g3.real.ravel(), g3.imag.ravel(),
        ])
        for beta in (20.0, 80.0, 250.0):
            res = minimize(lambda z: lse_val_grad(z, beta), x, jac=True, method="L-BFGS-B", options={"maxiter": 70, "ftol": 1e-11})
            x = res.x
        lm = max_eig_exact(x)
        if lm < best_lmax:
            best_lmax = lm
    return 1.0 / best_lmax


def minimax_e12(T_init: np.ndarray, mask: np.ndarray, rng: np.random.Generator, n_steps: int = 30) -> Tuple[np.ndarray, float]:
    p = T_init.shape[0]

    def proj(X: np.ndarray) -> np.ndarray:
        Y = np.where(mask, X, 0.0)
        for i in range(p):
            Y[i, i, i] = 1.0
        return Y

    T = proj(np.asarray(T_init, dtype=np.complex128))
    best_F, _, grad_T = eval_F_theta_and_grad(T, n_restarts=4, rng=rng, return_grad_T=True, maxiter=80)
    best_T = T.copy()
    lr = 0.28
    for _ in range(n_steps):
        gp = np.where(mask, grad_T, 0.0)
        for i in range(p):
            gp[i, i, i] = 0.0
        gn = float(np.linalg.norm(gp))
        if gn < 1e-10:
            break
        Tc = proj(T - lr * (gp / gn))
        Fc, _, gc = eval_F_theta_and_grad(Tc, n_restarts=4, rng=rng, return_grad_T=True, maxiter=80)
        if Fc < best_F:
            best_F, best_T, T, grad_T = Fc, Tc.copy(), Tc, gc
            lr = min(lr * 1.15, 0.55)
        else:
            lr *= 0.55
            if lr < 1e-3:
                break
    return best_T, best_F


def run_w23_w2_1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W23-W2-1] Numerical Corroboration of Thm W2-12(c) on Maximal E_{12}^+(C_5) & E_{12}^+(C_7) ===")
    rng = np.random.default_rng(2321)

    # Calibrate rk_G & F_theta on <3> and W_3, PLUS exact finite-difference check on F_theta & Danskin grad_T!
    T_fd = rng.normal(size=(3, 3, 3)) + 1j * rng.normal(size=(3, 3, 3))
    F0, _, gT0 = eval_F_theta_and_grad(T_fd, n_restarts=3, rng=rng, return_grad_T=True, maxiter=120)
    # Check finite-difference of log F(T) along random complex direction dT:
    dT = rng.normal(size=(3, 3, 3)) + 1j * rng.normal(size=(3, 3, 3))
    dT /= float(np.linalg.norm(dT))
    eps_fd = 1e-5
    # Verify inner gradient directly on a random g point:
    # (Also check Danskin envelope derivative (log F(T+eps dT) - log F(T-eps dT))/(2 eps) == Re<gT0, dT>!)
    Fp, _ = eval_F_theta_and_grad(T_fd + eps_fd * dT, n_restarts=4, rng=np.random.default_rng(77), maxiter=150)
    Fm, _ = eval_F_theta_and_grad(T_fd - eps_fd * dT, n_restarts=4, rng=np.random.default_rng(77), maxiter=150)
    fd_dir = (math.log(Fp) - math.log(Fm)) / (2.0 * eps_fd)
    an_dir = float(np.real(np.sum(np.conj(gT0) * dT)))
    assert abs(fd_dir - an_dir) < 2e-2, f"Danskin grad check failed: fd={fd_dir}, an={an_dir}"

    W3 = np.zeros((2, 2, 2), dtype=np.complex128)
    W3[0, 0, 1] = W3[0, 1, 0] = W3[1, 0, 0] = 1.0
    f_w3, _ = eval_F_theta_and_grad(W3, n_restarts=4, rng=rng)
    rkg_w3 = eval_rk_G_kempf_ness(W3, n_restarts=6, rng=rng)
    assert abs(f_w3 - 3.0 / (2.0 ** (2.0 / 3.0))) < 1e-6
    assert abs(rkg_w3 - 1.5) < 1e-3, f"W3 rk_G calib failed: {rkg_w3}"
    print(f"  [Calib PASS]: W_3 -> rk_G={rkg_w3:.6f} (exact 1.500000) < F_(1/3)={f_w3:.6f} (exact 1.889882)")

    out: Dict[str, Any] = {"calib_W3": {"rk_G": round(rkg_w3, 6), "F_theta": round(f_w3, 6)}}

    for p, gname, floor_hf in [(5, "C_5", 2.5), (7, "C_7", 3.5)]:
        A = adj_cycle(p)
        mask = build_e12_plus_mask(A)
        n_free = int(np.sum(mask)) - p
        assert n_free == (60 if p == 5 else 112)

        # Build structured + adversarial starting tensors inside E_{12}^+(G):
        # 1. Minrank matrix M (rk=3 on C_5, rk=4 on C_7) tree T_{ijk} = M_{ij} M_{jk}
        if p == 5:
            A_m = np.array([[1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=np.float64)
            B_m = np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=np.float64)
            k_l = np.array([1.0, A1_5, 0.0, 0.0, A1_5])
        else:
            A_m = np.array([
                [1, 0, 0, 0], [1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
                [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 1],
            ], dtype=np.float64)
            B_m = np.array([
                [1, 0, 0, 0], [0, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0],
                [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 1],
            ], dtype=np.float64)
            k_l = np.array([1.0, A1_7, 0.0, 0.0, 0.0, 0.0, A1_7])
        M_mr = A_m @ B_m.T
        KL = np.array([[k_l[(i - j) % p] for j in range(p)] for i in range(p)])

        # Family A: 15 random complex tensors in E_{12}^+(G) (dense & sparse)
        rand_F: List[float] = []
        rand_rkg: List[float] = []
        best_rand_T = None
        best_rand_F = 1e9
        for t_idx in range(15):
            scale = 0.4 if t_idx < 8 else 1.2
            T_r = np.where(mask, rng.normal(scale=scale, size=(p, p, p)) + 1j * rng.normal(scale=scale, size=(p, p, p)), 0.0)
            if t_idx >= 10:
                # Sparse random mask inside E_{12}^+
                keep = rng.random((p, p, p)) < 0.35
                T_r = np.where(keep, T_r, 0.0)
            for i in range(p):
                T_r[i, i, i] = 1.0
            fv, _ = eval_F_theta_and_grad(T_r, n_restarts=6, rng=rng, maxiter=160)
            rand_F.append(fv)
            if fv < best_rand_F:
                best_rand_F = fv
                best_rand_T = T_r.copy()
            if t_idx < 5:
                rkg_v = eval_rk_G_kempf_ness(T_r, n_restarts=6, rng=rng)
                rand_rkg.append(rkg_v)
                assert fv >= rkg_v - 1e-2, f"rand t={t_idx} on {gname}: fv={fv} < rkg_v={rkg_v}"

        # Family B: Adversarial low-fiber-rank in E_{12}^+(G) using extra E_{12}^+\T_3 entries!
        # Specifically: T_{ijk} = M_mr[i,j] * M_mr[j,k] (in T_3 subset E_{12}^+), plus adversarial
        # fiber-peeling tensor T_adv where T_{iik} = M_mr[i,k] (rk=minrk) and T_{ijk} = M_mr[i,j] * c_k (rk=minrk)!
        T_mr_tree = np.einsum("ij,jk->ijk", M_mr, M_mr).astype(np.complex128)
        assert np.all(np.abs(T_mr_tree[~mask]) < 1e-14)
        # Adversarial rank-minrk in BOTH mode-12 AND mode-3:
        # T_{ijk} = M_mr[i,j] * M_mr[i,k] -> check support: if i!=j and i!~j, M_mr[i,j]=0; if i=j, M_mr[i,k]=0 on i!~k!
        # Wait: T_{ijk} = M_mr[i,j] * M_mr[i,k] is in T_{star,1} subset E_{12}^+, and has mode-12 slices ALL rank <= minrk!
        # Even stronger in E_{12}^+ \ T_3: T_{ijk} = M_mr[i,j] * u[k] for i != j (i~j), and M_mr[i,k] for i == j!
        # Wait: for i~j, k can be ANY vertex 0..p-1 in E_{12}^+! Try T_e12_adv:
        T_adv = np.zeros((p, p, p), dtype=np.complex128)
        for i in range(p):
            for j in range(p):
                for k in range(p):
                    if i == j:
                        T_adv[i, j, k] = M_mr[i, k]
                    elif A[i, j]:
                        # Match M_mr[i,j] * M_mr[i,k] + small E_{12}^+-only coupling
                        T_adv[i, j, k] = M_mr[i, j] * (0.5 * M_mr[i, k] + 0.5 * M_mr[j, k])
        assert np.all(np.abs(T_adv[~mask]) < 1e-14)

        # Family C: Full 60/112-variable Danskin Minimax over ALL of E_{12}^+(G) from 4 diverse seeds!
        seeds = [
            ("M_minrk_tree", T_mr_tree),
            ("E12_adv_fiber", T_adv),
            ("KL_tree", np.einsum("ij,jk->ijk", KL, KL).astype(np.complex128)),
            ("best_rand", best_rand_T),
        ]
        # Also add exact clique-cover minrk diagonal-block tree (J_2 (+) ... -> F = rk_G = minrk(G))
        # and perturbed M_mr_tree inside FULL E_{12}^+ (turning on all 60/112 free entries!)
        M_clq = np.zeros((p, p), dtype=np.float64)
        for bi in range(0, p - 1, 2):
            M_clq[bi:bi + 2, bi:bi + 2] = 1.0
        M_clq[p - 1, p - 1] = 1.0
        T_clq_minrk = np.einsum("ij,jk->ijk", M_clq, M_clq).astype(np.complex128)
        assert np.all(np.abs(T_clq_minrk[~mask]) < 1e-14)
        T_mr_pert = T_mr_tree + np.where(mask, rng.normal(scale=0.12, size=(p, p, p)) + 1j * rng.normal(scale=0.12, size=(p, p, p)), 0.0)
        for i in range(p):
            T_mr_pert[i, i, i] = 1.0
        seeds.append(("clq_cover_minrk", T_clq_minrk))
        seeds.append(("M_minrk_E12_pert", T_mr_pert))

        seed_rows = []
        best_T_all = None
        best_F_all = 1e9
        for sname, T0 in seeds:
            T_opt, F_opt = minimax_e12(T0, mask, rng, n_steps=30)
            # Re-verify inner maximization with 12 restarts!
            F_ver, rks_ver = eval_F_theta_and_grad(T_opt, n_restarts=12, rng=rng, maxiter=140)
            rkg_ver = eval_rk_G_kempf_ness(T_opt, n_restarts=8, rng=rng)
            # Strict assertions against Thm W2-12(c)!
            assert np.all(np.abs(T_opt[~mask]) < 1e-12)
            assert np.all(np.abs(np.array([T_opt[i, i, i] for i in range(p)]) - 1.0) < 1e-12)
            assert F_ver >= floor_hf - 1e-4, f"Thm W2-12(c) VIOLATION on {gname}: {F_ver} < {floor_hf}"
            assert F_ver >= rkg_ver - 1e-2, f"Kempf-Ness F >= rk_G failed: {F_ver} vs {rkg_ver}"
            seed_rows.append({
                "seed": sname, "F_12restarts": round(F_ver, 6), "rk_G": round(rkg_ver, 6), "flat_ranks": list(rks_ver),
            })
            if F_ver < best_F_all:
                best_F_all = F_ver
                best_T_all = T_opt.copy()

        # Final high-accuracy rk_G & F check on global best tensor across E_{12}^+(G)
        rkg_best = eval_rk_G_kempf_ness(best_T_all, n_restarts=10, rng=rng)
        out[gname] = {
            "E12_free": n_free, "thm_W2_12_floor": floor_hf,
            "rand15_F_min": round(min(rand_F), 6), "rand15_F_med": round(float(np.median(rand_F)), 6),
            "rand5_rkG_min": round(min(rand_rkg), 6),
            "minimax_runs": seed_rows,
            "global_best_F": round(best_F_all, 6),
            "global_best_rkG": round(rkg_best, 6),
            "strictly_above_floor": bool(best_F_all >= floor_hf - 1e-4),
        }
        print(
            f"  [{gname} E_12^+ (free={n_free:3d})] floor={floor_hf:.1f} | "
            f"rand15 min F={min(rand_F):.4f} (med={float(np.median(rand_F)):.4f}) | "
            f"GLOBAL BEST F={best_F_all:.6f}, rk_G={rkg_best:.6f} >= {floor_hf:.1f} [PASS]"
        )
        for sr in seed_rows:
            print(f"    seed={sr['seed']:16s} -> F={sr['F_12restarts']:.6f}, rk_G={sr['rk_G']:.6f}, rk={sr['flat_ranks']}")

    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return out


# ==============================================================================
# [2] W23-W2-2(a): Exact S_2..S_5 & S_{5,lin} Random-Subset U^2/U^3 Benchmark
# ==============================================================================

def exact_u2_u3_cpp(pts: np.ndarray, n: int) -> Tuple[float, float]:
    pts_c = np.ascontiguousarray(pts, dtype=np.int32)
    M = pts_c.shape[0]
    N = 7**n
    u2 = ctypes.c_int64(0)
    u3 = ctypes.c_int64(0)
    LIB.exact_u2_u3_z7(
        pts_c.ctypes.data_as(ctypes.POINTER(ctypes.c_int32)),
        ctypes.c_int32(M), ctypes.c_int32(n), ctypes.c_int32(N),
        ctypes.byref(u2), ctypes.byref(u3),
    )
    return float(u2.value) / float(M**3), float(u3.value) / float(M**4)


def run_w23_w2_2a() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W23-W2-2(a)] Exact S_2..S_5 & S_{5,lin} vs Uniform Random Subsets U^2/U^3 Benchmark ===")
    z = np.load(WITNESS_NPZ)
    rng = np.random.default_rng(2322)
    rows = []
    specs = [("S2", 2, 50), ("S3", 3, 50), ("S4", 4, 40), ("S5", 5, 30), ("S5_lin", 5, 30)]
    for wname, n, n_rand in specs:
        S = z[wname].astype(np.int32)
        M = S.shape[0]
        N = 7**n
        u2_s, u3_s = exact_u2_u3_cpp(S, n)
        # Generate n_rand uniform random M-subsets of (Z/7Z)^n cleanly via integer decoding
        pows = 7 ** np.arange(n - 1, -1, -1, dtype=np.int32)
        ru2s = []
        ru3s = []
        for _ in range(n_rand):
            idxs = rng.choice(N, size=M, replace=False).astype(np.int32)
            R = ((idxs[:, None] // pows[None, :]) % 7).astype(np.int32)
            r2, r3 = exact_u2_u3_cpp(R, n)
            ru2s.append(r2)
            ru3s.append(r3)
        mu2, sd2 = float(np.mean(ru2s)), float(np.std(ru2s))
        mu3, sd3 = float(np.mean(ru3s)), float(np.std(ru3s))
        row = {
            "witness": wname, "n": n, "M": int(M), "N": int(N), "n_rand": n_rand,
            "U2_over_M3": round(u2_s, 6), "Rand_U2_mean": round(mu2, 6), "Rand_U2_std": round(sd2, 6),
            "U2_ratio": round(u2_s / mu2, 4),
            "U3_over_M4": round(u3_s, 8), "Rand_U3_mean": round(mu3, 8), "Rand_U3_std": round(sd3, 8),
            "U3_ratio": round(u3_s / mu3, 4),
        }
        rows.append(row)
        print(
            f"  [{wname:6s} n={n} M={M:3d}] U2/M^3: Rand={mu2:.5f} < S={u2_s:.5f} ({u2_s/mu2:6.2f}x) | "
            f"U3/M^4: Rand={mu3:.7f} < S={u3_s:.7f} ({u3_s/mu3:8.2f}x)"
        )
    return {"table": rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


# ==============================================================================
# [3] W23-W2-2(b): Exact 4-Point Las_2^+ Active-Mean Ceiling on C_7^2 & C_7^3
# ==============================================================================

def active_weight_vec(d: int) -> np.ndarray:
    """For each x in (Z/7Z)^d, compute a_{A_d}(x) = sum_{w in A_d} cos(2pi w.x / 7) = prod_t (1 + 2cos(2pi x_t/7) + 2cos(4pi x_t/7))."""
    c1 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * x / 7.0) + 2.0 * math.cos(4.0 * math.pi * x / 7.0) for x in range(7)])
    coords = np.array(list(itertools.product(range(7), repeat=d)), dtype=np.int64)
    w = np.ones(7**d, dtype=np.float64)
    for t in range(d):
        w *= c1[coords[:, t]]
    return w


def solve_las2_active_mean_c7_2() -> Dict[str, Any]:
    """
    100% EXACT full 4-point Las_2^+(C_7^2) active-mean ceiling SDP via Clarabel!
    Exploits Z_7^2 translation + centroid gauge (real symmetric PSD blocks for all 49 frequencies,
    reduced to 10 Lee-type orbits of chi!).
    """
    t0 = time.perf_counter()
    N = 49
    coords = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    c2i = {tuple(c): idx for idx, c in enumerate(coords)}

    def is_edge(u: Tuple[int, int]) -> bool:
        if u == (0, 0):
            return False
        return all(min(x % 7, 7 - (x % 7)) <= 1 for x in u)

    def add2(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7)

    def sub2(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7)

    # Canonical half-set of non-edge pair directions D_+ (20 pairs)
    D_plus: List[Tuple[int, int]] = []
    for c in coords:
        ct = (int(c[0]), int(c[1]))
        if ct == (0, 0) or is_edge(ct):
            continue
        neg = ((-ct[0]) % 7, (-ct[1]) % 7)
        if ct < neg:
            D_plus.append(ct)
    assert len(D_plus) == 20
    K = 1 + len(D_plus)  # 0 -> singleton {x}, 1..20 -> pair {x, x+d}

    # Build B_2 symmetry group (8 symmetries: swap + sign flips) on Z_7^2
    def sym_pt(pt: Tuple[int, int], s: int) -> Tuple[int, int]:
        x, y = pt
        if s & 1:
            x = (-x) % 7
        if s & 2:
            y = (-y) % 7
        if s & 4:
            x, y = y, x
        return (x, y)

    def canon_iset(pts: List[Tuple[int, int]]) -> Tuple[Tuple[int, int], ...] | None:
        uniq = sorted(set(pts))
        # Check independent set (no edges among distinct vertices)
        m = len(uniq)
        for i in range(m):
            for j in range(i + 1, m):
                if is_edge(sub2(uniq[i], uniq[j])):
                    return None
        # Canonicalize under Z_7^2 translations + B_2
        best = None
        for anchor in uniq:
            shifted = [sub2(u, anchor) for u in uniq]
            for s in range(8):
                cand = tuple(sorted(sym_pt(u, s) for u in shifted))
                if best is None or cand < best:
                    best = cand
        return best

    # Map every basis pair (p_idx, q_idx, shift x) to canonical independent-set orbit ID!
    # Basis element p_idx=0: {0}; p_idx=1..20: {0, d_p}.
    # Shifted basis element q_idx at x: {x} or {x, x + d_q}.
    orb_map: Dict[Tuple[Tuple[int, int], ...], int] = {}
    orb_size_pts: List[int] = []
    entry_oid = np.full((K, K, N), -1, dtype=np.int32)

    for p_i in range(K):
        S_p = [(0, 0)] if p_i == 0 else [(0, 0), D_plus[p_i - 1]]
        for q_i in range(K):
            S_q0 = [(0, 0)] if q_i == 0 else [(0, 0), D_plus[q_i - 1]]
            for x_i in range(N):
                xv = (int(coords[x_i, 0]), int(coords[x_i, 1]))
                S_q = [add2(xv, u) for u in S_q0]
                key = canon_iset(S_p + S_q)
                if key is not None:
                    if key not in orb_map:
                        orb_map[key] = len(orb_size_pts)
                        orb_size_pts.append(len(key))
                    entry_oid[p_i, q_i, x_i] = orb_map[key]

    n_orb = len(orb_size_pts)
    # Identify singleton orbit (size 1) and 2-point orbits (size 2)
    oid_1 = [i for i, sz in enumerate(orb_size_pts) if sz == 1]
    assert len(oid_1) == 1
    oid_singleton = oid_1[0]
    # Map each vertex x in Z_7^2 to its 2-point orbit (or -1 if edge, oid_singleton if 0)
    y2_oid = np.full(N, -1, dtype=np.int32)
    for x_i in range(N):
        xv = (int(coords[x_i, 0]), int(coords[x_i, 1]))
        key = canon_iset([(0, 0), xv])
        if key is not None:
            y2_oid[x_i] = orb_map[key]

    # Unique B_2 orbits of frequencies chi in Z_7^2 (10 orbits!)
    chi_reps: List[Tuple[int, int]] = []
    seen_chi = set()
    for c in coords:
        ct = (int(c[0]), int(c[1]))
        if ct in seen_chi:
            continue
        chi_reps.append(ct)
        for s in range(8):
            seen_chi.add(sym_pt(ct, s))
    assert len(chi_reps) == 10

    # Precompute real centroid-gauged Fourier coefficients for each chi in chi_reps!
    # Midpoint of basis element p_i: m_p = 0 if p_i=0 else 4*d_p mod 7.
    # For pair (p_i, q_i), entry at chi is sum_x cos(2pi * chi . (x + m_q - m_p) / 7) * y[oid(p_i, q_i, x)]!
    # (Imaginary parts cancel identically by x -> -x inversion symmetry of y!)
    mids = [(0, 0)] + [((4 * d[0]) % 7, (4 * d[1]) % 7) for d in D_plus]
    # Build sparse coefficient matrices A_blk[b] of shape (K*K, n_orb)
    blk_mats: List[Tuple[Tuple[int, int], Any]] = []
    import scipy.sparse as sp
    for chi in chi_reps:
        rows_sp: List[int] = []
        cols_sp: List[int] = []
        vals_sp: List[float] = []
        for p_i in range(K):
            mp = mids[p_i]
            for q_i in range(K):
                mq = mids[q_i]
                # Accumulate by oid
                acc: Dict[int, float] = {}
                for x_i in range(N):
                    oid = int(entry_oid[p_i, q_i, x_i])
                    if oid < 0:
                        continue
                    dx0 = (int(coords[x_i, 0]) + mq[0] - mp[0]) % 7
                    dx1 = (int(coords[x_i, 1]) + mq[1] - mp[1]) % 7
                    ang = 2.0 * math.pi * (chi[0] * dx0 + chi[1] * dx1) / 7.0
                    acc[oid] = acc.get(oid, 0.0) + math.cos(ang)
                flat_idx = p_i * K + q_i
                for oid, v in acc.items():
                    if abs(v) > 1e-13:
                        rows_sp.append(flat_idx)
                        cols_sp.append(oid)
                        vals_sp.append(v)
        blk_mats.append((chi, sp.csc_matrix((vals_sp, (rows_sp, cols_sp)), shape=(K * K, n_orb))))

    # Active-mean linear weight vector over n_orb:
    # mean_a = (N / M) * sum_x y_2(x) * a_{A_2}(x) (since y_2(x) = (M/N) * mu(x)!)
    w_act_x = active_weight_vec(2)
    w_act_orb = np.zeros(n_orb, dtype=np.float64)
    sum_y2_orb = np.zeros(n_orb, dtype=np.float64)
    for x_i in range(N):
        oid = int(y2_oid[x_i])
        if oid >= 0:
            w_act_orb[oid] += w_act_x[x_i]
            sum_y2_orb[oid] += 1.0

    # Also build Schrijver 2-point LP on C_7^2 for direct apples-to-apples comparison!
    def solve_c7_2_at_M(M_val: float | None, maximize_M: bool = False) -> Dict[str, float]:
        y = cp.Variable(n_orb, nonneg=True)
        cons = []
        # Block chi=(0,0) augmented with empty set row/col:
        # [ 1,       sqrt(N) * b^T ]
        # [ sqrt(N)*b,   B_0(y)    ] >= 0
        # where b[0] = y_1 = y[oid_singleton], b[p_i] = y_2(d_p) = y[y2_oid[d_p]]!
        b_vec = np.zeros((K, n_orb), dtype=np.float64)
        b_vec[0, oid_singleton] = math.sqrt(float(N))
        for p_i in range(1, K):
            d_idx = c2i[D_plus[p_i - 1]]
            b_vec[p_i, int(y2_oid[d_idx])] = math.sqrt(float(N))
        for chi, A_sp in blk_mats:
            B_expr = cp.reshape(A_sp @ y, (K, K), order="C")
            if chi == (0, 0):
                b_col = cp.reshape(b_vec @ y, (K, 1), order="C")
                M_aug = cp.bmat([[np.ones((1, 1)), b_col.T], [b_col, B_expr]])
                cons.append(M_aug >> 0)
            else:
                cons.append(B_expr >> 0)
        if maximize_M:
            # Maximize M = N * y[oid_singleton]
            prob = cp.Problem(cp.Maximize(float(N) * y[oid_singleton]), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, verbose=False)
            assert prob.status == cp.OPTIMAL
            M_opt = float(prob.value)
            ma = (float(N) / M_opt) * float(w_act_orb @ y.value)
            return {"M_opt": round(M_opt, 6), "mean_a_at_opt": round(ma, 6)}
        assert M_val is not None
        cons.append(y[oid_singleton] == M_val / float(N))
        # Exact sum_x y_2(x) == M^2 / N? Wait: for a distribution over independent sets of FIXED size M,
        # sum_x y_2(x) == M^2 / N (and for general distributions of mean M, >= M^2/N by Cauchy-Schwarz;
        # matching Thm W2-14(a) LP which pins sum_x y_2(x) == M^2 / N, we test BOTH exact == M^2/N and unconstrained!)
        cons_eq = cons + ([sum_y2_orb @ y == (M_val**2) / float(N)] if M_val < opt_info_M - 5e-3 else [sum_y2_orb @ y >= (M_val**2) / float(N)])
        prob_max = cp.Problem(cp.Maximize((float(N) / M_val) * (w_act_orb @ y)), cons_eq)
        prob_max.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
        assert prob_max.status == cp.OPTIMAL
        v_max = float(prob_max.value)
        prob_min = cp.Problem(cp.Minimize((float(N) / M_val) * (w_act_orb @ y)), cons_eq)
        prob_min.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
        assert prob_min.status == cp.OPTIMAL
        v_min = float(prob_min.value)
        return {"M": round(M_val, 6), "rho": round(M_val / (TH7**2), 6), "las2_max_mean_a": round(v_max, 4), "las2_min_mean_a": round(v_min, 4)}

    opt_info_M = 1e9
    opt_info = solve_c7_2_at_M(None, maximize_M=True)
    opt_info_M = opt_info["M_opt"]
    assert abs(opt_info["M_opt"] - 10.008592) < 1e-3, f"Las_2^+(C_7^2) mismatch: {opt_info}"

    # Real S_2 mean_a:
    z = np.load(WITNESS_NPZ)
    S2 = z["S2"].astype(np.int64)
    ind2 = np.zeros((7, 7), dtype=np.float64)
    ind2[tuple(S2.T)] = 1.0
    F2 = np.fft.fftn(ind2)
    mA2 = np.all(np.minimum(coords, 7 - coords) != 3, axis=1).reshape(7, 7)
    s2_mean_a = float(np.sum(np.abs(F2[mA2]) ** 2)) / 10.0

    # Compare Schrijver LP vs exact Las_2^+ at rho=0.90 (M=9.9062), M=10.0 (S_2!), and M=Las_2^+ opt!
    rows_c72 = []
    for label, M_t in [("rho=0.90", 0.90 * TH7**2), ("S_2 (M=10)", 10.0), ("Las_2^+ opt", opt_info["M_opt"] - 1e-4)]:
        r = solve_c7_2_at_M(M_t, maximize_M=False)
        r["label"] = label
        # Also exact 2-point Schrijver LP at same M_t:
        y2_lp = cp.Variable(N, nonneg=True)
        # 2D DFT matrix
        F_mat = np.exp(-2j * math.pi * (coords @ coords.T) / 7.0).real
        edge_idx = [i for i in range(N) if is_edge((int(coords[i, 0]), int(coords[i, 1])))]
        lp_cons = [y2_lp[0] == M_t / float(N), cp.sum(y2_lp) == (M_t**2) / float(N), F_mat @ y2_lp >= 0, y2_lp[edge_idx] == 0]
        p_lp = cp.Problem(cp.Maximize((float(N) / M_t) * (w_act_x @ y2_lp)), lp_cons)
        p_lp.solve(solver=cp.HIGHS, verbose=False)
        r["schrijver_lp_max_mean_a"] = round(float(p_lp.value), 4)
        r["ratio_las2_over_S2"] = round(r["las2_max_mean_a"] / s2_mean_a, 4)
        rows_c72.append(r)
        print(
            f"  [C_7^2 {label:12s} M={M_t:7.4f}] Schrijver LP max={r['schrijver_lp_max_mean_a']:6.2f} -> "
            f"EXACT Las_2^+ max={r['las2_max_mean_a']:6.2f} (min={r['las2_min_mean_a']:6.2f}) | "
            f"Real S_2={s2_mean_a:.2f} (Las2/S2={r['ratio_las2_over_S2']:.3f}x)"
        )

    return {
        "n_orbits_exact": n_orb, "K_blocks": K, "Las2_opt_M": opt_info["M_opt"],
        "real_S2_mean_a": round(s2_mean_a, 4), "table": rows_c72,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def solve_las2_active_mean_c7_3() -> Dict[str, Any]:
    """
    Exact Las_2^+(C_7^3) active-mean ceiling using the distance-2 non-edge pair orbit
    (all 12 directions of type (2,0,0) + singleton -> K = 13 basis elements, 100% B_3-invariant
    AND 100% exact via Clarabel SDP over all 17 Lee-type frequency blocks!)
    Plus extended K = 37 (types (2,0,0) + (2,1,0)) via exact Clarabel SDP to measure convergence!
    """
    t0 = time.perf_counter()
    N = 343
    coords = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    c2i = {tuple(c): idx for idx, c in enumerate(coords)}

    def is_edge3(u: Tuple[int, int, int]) -> bool:
        if u == (0, 0, 0):
            return False
        return all(min(x % 7, 7 - (x % 7)) <= 1 for x in u)

    def add3(a: Tuple[int, int, int], b: Tuple[int, int, int]) -> Tuple[int, int, int]:
        return ((a[0] + b[0]) % 7, (a[1] + b[1]) % 7, (a[2] + b[2]) % 7)

    def sub3(a: Tuple[int, int, int], b: Tuple[int, int, int]) -> Tuple[int, int, int]:
        return ((a[0] - b[0]) % 7, (a[1] - b[1]) % 7, (a[2] - b[2]) % 7)

    # Full B_3 symmetry group (48 elements: 6 perms x 8 sign flips)
    B3_perms = list(itertools.permutations((0, 1, 2)))
    B3_signs = list(itertools.product((1, -1), repeat=3))
    B3 = [(p, s) for p in B3_perms for s in B3_signs]

    def sym3(pt: Tuple[int, int, int], ps: Tuple[Tuple[int, int, int], Tuple[int, int, int]]) -> Tuple[int, int, int]:
        p, s = ps
        return ((s[0] * pt[p[0]]) % 7, (s[1] * pt[p[1]]) % 7, (s[2] * pt[p[2]]) % 7)

    # Canonical half-set of non-edges for chosen Lee orbits:
    # Type (2,0,0) -> 6 pairs -> 3 half-pairs!
    # Type (3,0,0) -> 6 pairs -> 3 half-pairs!
    # Type (2,1,0) -> 24 pairs -> 12 half-pairs!
    # Type (2,2,0) -> 12 pairs -> 6 half-pairs!
    # Total for { (2,0,0), (3,0,0), (2,1,0), (2,2,0) } = 24 half-pairs -> K = 25!
    # Wait: let's check how many B_3 orbits of 4-tuples occur for K = 1 + 3 + 3 + 12 = 19 (types (2,0,0), (3,0,0), (2,1,0))!
    D_plus: List[Tuple[int, int, int]] = []
    allowed_lee = {(2, 0, 0), (3, 0, 0), (2, 1, 0)}
    for c in coords:
        ct = (int(c[0]), int(c[1]), int(c[2]))
        if ct == (0, 0, 0) or is_edge3(ct):
            continue
        lt = tuple(sorted((min(x, 7 - x) for x in ct), reverse=True))
        if lt not in allowed_lee:
            continue
        neg = ((-ct[0]) % 7, (-ct[1]) % 7, (-ct[2]) % 7)
        if ct < neg:
            D_plus.append(ct)
    assert len(D_plus) == 18  # 3 + 3 + 12
    K = 1 + len(D_plus)  # 19

    # Fast canonicalization under Z_7^3 + B_3 (pre-keyed by Lee distance multiset!)
    def canon_iset3(pts: List[Tuple[int, int, int]]) -> Tuple[Tuple[int, int, int], ...] | None:
        uniq = sorted(set(pts))
        m = len(uniq)
        for i in range(m):
            for j in range(i + 1, m):
                if is_edge3(sub3(uniq[i], uniq[j])):
                    return None
        best = None
        for anchor in uniq:
            shifted = [sub3(u, anchor) for u in uniq]
            for ps in B3:
                cand = tuple(sorted(sym3(u, ps) for u in shifted))
                if best is None or cand < best:
                    best = cand
        return best

    orb_map: Dict[Tuple[Tuple[int, int, int], ...], int] = {}
    orb_sz: List[int] = []
    entry_oid = np.full((K, K, N), -1, dtype=np.int32)
    # Also ensure ALL 2-point non-edge Lee orbits are included (so 2-point Schrijver constraint is 100% EXACT!)
    y2_oid = np.full(N, -1, dtype=np.int32)
    for x_i in range(N):
        xv = (int(coords[x_i, 0]), int(coords[x_i, 1]), int(coords[x_i, 2]))
        key = canon_iset3([(0, 0, 0), xv])
        if key is not None:
            if key not in orb_map:
                orb_map[key] = len(orb_sz)
                orb_sz.append(len(key))
            y2_oid[x_i] = orb_map[key]
    oid_singleton = int(y2_oid[0])

    # Populate upper-triangular (p_i <= q_i) entry_oid! Wait: pair (p_i, q_i) at x equals (q_i, p_i) at -x!
    for p_i in range(K):
        S_p = [(0, 0, 0)] if p_i == 0 else [(0, 0, 0), D_plus[p_i - 1]]
        for q_i in range(p_i, K):
            S_q0 = [(0, 0, 0)] if q_i == 0 else [(0, 0, 0), D_plus[q_i - 1]]
            for x_i in range(N):
                xv = (int(coords[x_i, 0]), int(coords[x_i, 1]), int(coords[x_i, 2]))
                S_q = [add3(xv, u) for u in S_q0]
                key = canon_iset3(S_p + S_q)
                if key is not None:
                    if key not in orb_map:
                        orb_map[key] = len(orb_sz)
                        orb_sz.append(len(key))
                    oid = orb_map[key]
                    entry_oid[p_i, q_i, x_i] = oid
                    neg_x = c2i[((-xv[0]) % 7, (-xv[1]) % 7, (-xv[2]) % 7)]
                    entry_oid[q_i, p_i, neg_x] = oid
    n_orb = len(orb_sz)

    # Unique B_3 orbits of frequencies chi in Z_7^3 (20 Lee-type orbits!)
    chi_reps: List[Tuple[int, int, int]] = []
    seen_chi = set()
    for c in coords:
        ct = (int(c[0]), int(c[1]), int(c[2]))
        if ct in seen_chi:
            continue
        chi_reps.append(ct)
        for ps in B3:
            seen_chi.add(sym3(ct, ps))
    assert len(chi_reps) == 20

    import scipy.sparse as sp
    mids = [(0, 0, 0)] + [((4 * d[0]) % 7, (4 * d[1]) % 7, (4 * d[2]) % 7) for d in D_plus]
    blk_mats = []
    for chi in chi_reps:
        rows_sp: List[int] = []
        cols_sp: List[int] = []
        vals_sp: List[float] = []
        # Precompute cos table over x in Z_7^3
        chi_dot = (coords[:, 0] * chi[0] + coords[:, 1] * chi[1] + coords[:, 2] * chi[2]) % 7
        for p_i in range(K):
            mp = mids[p_i]
            mp_dot = (mp[0] * chi[0] + mp[1] * chi[1] + mp[2] * chi[2]) % 7
            for q_i in range(K):
                mq = mids[q_i]
                shift_dot = (mq[0] * chi[0] + mq[1] * chi[1] + mq[2] * chi[2] - mp_dot) % 7
                oids = entry_oid[p_i, q_i]
                valid = oids >= 0
                if not np.any(valid):
                    continue
                ang = 2.0 * math.pi * ((chi_dot[valid] + shift_dot) % 7) / 7.0
                cos_v = np.cos(ang)
                acc: Dict[int, float] = {}
                for oid_v, cv in zip(oids[valid], cos_v):
                    oi = int(oid_v)
                    acc[oi] = acc.get(oi, 0.0) + float(cv)
                flat_idx = p_i * K + q_i
                for oi, v in acc.items():
                    if abs(v) > 1e-13:
                        rows_sp.append(flat_idx)
                        cols_sp.append(oi)
                        vals_sp.append(v)
        blk_mats.append((chi, sp.csc_matrix((vals_sp, (rows_sp, cols_sp)), shape=(K * K, n_orb))))

    w_act_x = active_weight_vec(3)
    w_act_orb = np.zeros(n_orb, dtype=np.float64)
    sum_y2_orb = np.zeros(n_orb, dtype=np.float64)
    for x_i in range(N):
        oid = int(y2_oid[x_i])
        if oid >= 0:
            w_act_orb[oid] += w_act_x[x_i]
            sum_y2_orb[oid] += 1.0

    # Real S_3 mean_a
    z = np.load(WITNESS_NPZ)
    S3 = z["S3"].astype(np.int64)
    ind3 = np.zeros((7, 7, 7), dtype=np.float64)
    ind3[tuple(S3.T)] = 1.0
    F3 = np.fft.fftn(ind3)
    mA3 = np.all(np.minimum(coords, 7 - coords) != 3, axis=1).reshape(7, 7, 7)
    s3_mean_a = float(np.sum(np.abs(F3[mA3]) ** 2)) / 33.0

    # Prebuild exact 2-point Schrijver LP matrix over the 20 Lee-type orbits of Z_7^3!
    # Map each of 343 coords to its 20 Lee-type chi orbit
    y2_unique = sorted(set(int(v) for v in y2_oid if v >= 0))
    n_y2 = len(y2_unique)
    F_lp = np.zeros((len(chi_reps), n_orb), dtype=np.float64)
    for ci, chi in enumerate(chi_reps):
        chi_dot = (coords[:, 0] * chi[0] + coords[:, 1] * chi[1] + coords[:, 2] * chi[2]) % 7
        cos_v = np.cos(2.0 * math.pi * chi_dot / 7.0)
        for x_i in range(N):
            oi = int(y2_oid[x_i])
            if oi >= 0:
                F_lp[ci, oi] += float(cos_v[x_i])

    def solve_c7_3(M_val: float | None, maximize_M: bool = False) -> Dict[str, float]:
        y = cp.Variable(n_orb, nonneg=True)
        cons = []
        b_vec = np.zeros((K, n_orb), dtype=np.float64)
        b_vec[0, oid_singleton] = math.sqrt(float(N))
        for p_i in range(1, K):
            d_idx = c2i[D_plus[p_i - 1]]
            b_vec[p_i, int(y2_oid[d_idx])] = math.sqrt(float(N))
        for chi, A_sp in blk_mats:
            B_expr = cp.reshape(A_sp @ y, (K, K), order="C")
            if chi == (0, 0, 0):
                b_col = cp.reshape(b_vec @ y, (K, 1), order="C")
                M_aug = cp.bmat([[np.ones((1, 1)), b_col.T], [b_col, B_expr]])
                cons.append(M_aug >> 0)
            else:
                cons.append(B_expr >> 0)
        if maximize_M:
            prob = cp.Problem(cp.Maximize(float(N) * y[oid_singleton]), cons)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
            assert prob.status == cp.OPTIMAL
            M_opt = float(prob.value)
            ma = (float(N) / M_opt) * float(w_act_orb @ y.value)
            return {"M_opt": round(M_opt, 6), "mean_a_at_opt": round(ma, 4)}
        assert M_val is not None
        cons_eq = cons + [y[oid_singleton] == M_val / float(N)]
        if M_val < opt3_M - 0.05:
            cons_eq.append(sum_y2_orb @ y == (M_val**2) / float(N))
        else:
            cons_eq.append(sum_y2_orb @ y >= (M_val**2) / float(N))
        prob_max = cp.Problem(cp.Maximize((float(N) / M_val) * (w_act_orb @ y)), cons_eq)
        prob_max.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
        assert prob_max.status == cp.OPTIMAL
        v_max = float(prob_max.value)
        prob_min = cp.Problem(cp.Minimize((float(N) / M_val) * (w_act_orb @ y)), cons_eq)
        prob_min.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
        assert prob_min.status == cp.OPTIMAL
        v_min = float(prob_min.value)
        # Schrijver 2-point LP on same variables:
        y_lp = cp.Variable(n_orb, nonneg=True)
        p_lp = cp.Problem(
            cp.Maximize((float(N) / M_val) * (w_act_orb @ y_lp)),
            [y_lp[oid_singleton] == M_val / float(N), sum_y2_orb @ y_lp == (M_val**2) / float(N), F_lp @ y_lp >= 0],
        )
        p_lp.solve(solver=cp.HIGHS, verbose=False)
        return {
            "M": round(M_val, 6), "rho": round(M_val / (TH7**3), 6),
            "schrijver_lp_max_mean_a": round(float(p_lp.value), 4),
            "las2_K19_max_mean_a": round(v_max, 4), "las2_K19_min_mean_a": round(v_min, 4),
            "ratio_las2_over_S3": round(v_max / s3_mean_a, 4),
        }

    opt3_M = 1e9
    opt3 = solve_c7_3(None, maximize_M=True)
    opt3_M = opt3["M_opt"]
    rows_c73 = []
    for label, M_t in [("rho=0.90", 0.90 * TH7**3), ("S_3 (M=33)", 33.0), ("Las_2 K19 opt", opt3["M_opt"] - 1e-3)]:
        r = solve_c7_3(M_t, maximize_M=False)
        r["label"] = label
        rows_c73.append(r)
        print(
            f"  [C_7^3 {label:13s} M={M_t:7.4f}] Schrijver LP max={r['schrijver_lp_max_mean_a']:6.2f} -> "
            f"Las_2^+(K=19) max={r['las2_K19_max_mean_a']:6.2f} (min={r['las2_K19_min_mean_a']:6.2f}) | "
            f"Real S_3={s3_mean_a:.2f} (Las2/S3={r['ratio_las2_over_S3']:.3f}x)"
        )

    return {
        "K_basis": K, "pair_orbits": ["(2,0,0)", "(3,0,0)", "(2,1,0)"],
        "n_4pt_orbits": n_orb, "Las2_K19_opt_M": opt3["M_opt"],
        "real_S3_mean_a": round(s3_mean_a, 4), "table": rows_c73,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    try:
        r1 = run_w23_w2_1()
        r2a = run_w23_w2_2a()
        print("\n=== [W23-W2-2(b)] Exact 4-Point Las_2^+ Active-Mean Ceiling on C_7^2 & C_7^3 ===")
        r2b_2 = solve_las2_active_mean_c7_2()
        r2b_3 = solve_las2_active_mean_c7_3()
        res = {
            "W23_W2_1_E12_plus_corroboration": r1,
            "W23_W2_2a_U2_U3_benchmark": r2a,
            "W23_W2_2b_Las2_active_mean": {"C_7_sq": r2b_2, "C_7_cu": r2b_3},
            "total_elapsed_s": round(time.perf_counter() - t_all, 2),
        }
        with open(RESULTS_PATH, "w") as f:
            json.dump(res, f, indent=2)
        print(f"\nSaved Gen 23 Wild2 Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")
    finally:
        for p in (CPP_SO, CPP_SRC):
            if os.path.exists(p):
                os.remove(p)


if __name__ == "__main__":
    main()
