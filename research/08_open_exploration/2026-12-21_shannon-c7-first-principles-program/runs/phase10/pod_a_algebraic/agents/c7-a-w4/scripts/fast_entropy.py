#!/usr/bin/env python3
"""Matrix-free tensor utilities for W_s^{tensor n}, n up to 5 (7^n up to 16807).

State ordering: flat C-order index = sum_i x_i 7^{n-1-i}, so flat.reshape((7,)*n).
Natural logs. W_s=I+s A(C7), A adjacency of the 7-cycle.
"""
import math
import numpy as np

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def W1(s):
    W = np.eye(7)
    for i in range(7):
        W[i, (i + 1) % 7] = s
        W[i, (i - 1) % 7] = s
    return W


def A1():
    A = np.zeros((7, 7))
    for i in range(7):
        A[i, (i + 1) % 7] = 1.0
        A[i, (i - 1) % 7] = 1.0
    return A


A = A1()


def apply_mat(p, s, n, mat=None, axis_exception=None):
    """Apply W_s along all axes except axis_exception where apply mat (if given)."""
    arr = p.reshape((7,) * n)
    Wm = W1(s)
    for ax in range(n):
        M = mat if (axis_exception is not None and ax == axis_exception) else Wm
        at = np.moveaxis(arr, ax, -1)
        at = at @ M.T
        arr = np.moveaxis(at, -1, ax)
    return arr


def apply_W(p, s, n):
    return apply_mat(p, s, n, mat=None, axis_exception=None)


def energy(p, s, n):
    return float(p @ apply_W(p, s, n).ravel())


def grad_energy(p, s, n):
    return 2.0 * apply_W(p, s, n).ravel()


def dE_ds(p, s, n):
    """sum_i p^T (W (x) ... (x) A (x) ... (x) W) p (A at axis i)."""
    tot = 0.0
    for ax in range(n):
        tot += float(p @ apply_mat(p, s, n, mat=A, axis_exception=ax).ravel())
    return tot


def project_simplex(v):
    v = np.asarray(v, float)
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    ind = np.arange(1, len(v) + 1)
    cond = u - (css - 1.0) / ind > 0
    rho = ind[cond][-1]
    theta = (css[cond][-1] - 1.0) / rho
    return np.maximum(v - theta, 0.0)


def entropy(p):
    p = p[p > 0]
    return float(-(p * np.log(p)).sum())


def features(p, s, n, m=None):
    p = np.asarray(p, float)
    p = np.maximum(p, 0.0)
    p = p / p.sum()
    if m is None:
        m = energy(p, s, n)
    L = -math.log(m)
    H = entropy(p)
    norm2 = float(p @ p)
    qx = norm2 / m
    Eval = s * dE_ds(p, s, n) / m if s > 0 else 0.0
    Lam = Eval / n
    Iq = L - n * Lam * math.log(1.0 / s)
    c = (H - L) / n
    return dict(n=n, s=float(s), m=float(m), L=float(L), H=float(H),
                H2=float(-math.log(norm2)), norm2=norm2, qx=float(qx),
                E=float(Eval), Lambda=float(Lam), Iq=float(Iq),
                c=float(c), gap17=float(H - 17.0 / 16.0 * L),
                gap23=float(H - (2.0 / 3.0) * n * math.log(7.0)),
                norm2_over_m1716=float(norm2 / (m ** (17.0 / 16.0))),
                qx_over_m116=float(qx / (m ** (1.0 / 16.0))),
                c_positive=bool(c > 0),
                entropy_gap_violation=bool(H < 17.0 / 16.0 * L),
                collision_violation=bool(qx > m ** (1.0 / 16.0)))
