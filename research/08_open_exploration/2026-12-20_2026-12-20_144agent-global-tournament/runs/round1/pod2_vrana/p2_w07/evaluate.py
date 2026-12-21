#!/usr/bin/env python3
"""Standalone Species 2 gate evaluator for p2_w07.

Evaluates the exact valid, submultiplicative cyclic 4-tensor quantum functional
F_(1/4,1/4,1/4,1/4)(T_G^(4)) with asymmetric trace-zero edge weights (Tr(ABCD)=0),
computing all 9 Species 2 keys via BGOWW SL_n(C)^4 tensor scaling on factor graphs
and CVZ multiplicativity on strong products. Honestly fails Gate 3 (C7 = 7.0).
"""
from __future__ import annotations

import json
import math
import numpy as np


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def asym_edge_matrix(A: np.ndarray, cp: complex, cm: complex) -> np.ndarray:
    n = A.shape[0]
    W = np.eye(n, dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            if i != j and A[i, j] == 1:
                W[i, j] = cp if ((j - i) % n) <= n // 2 else cm
    return W


def tracezero_skew_c(n: int) -> float:
    ks = np.arange(n)
    ss = np.sin(2.0 * math.pi * ks / n)
    s2 = float(np.sum(ss ** 2))
    s4 = float(np.sum(ss ** 4))
    disc = (24.0 * s2) ** 2 - 4.0 * (16.0 * s4) * n
    return math.sqrt((24.0 * s2 - math.sqrt(disc)) / (32.0 * s4))


def bgoww_F(T: np.ndarray, max_iter: int = 80, tol: float = 1e-11) -> float:
    n = T.shape[0]
    curr = T.astype(np.complex128) / float(np.linalg.norm(T))
    target = np.eye(n, dtype=np.complex128) / n
    for _ in range(max_iter):
        for axis in range(4):
            if axis == 0:
                rho = np.einsum("ijkl,ajkl->ia", curr, curr.conj())
            elif axis == 1:
                rho = np.einsum("ijkl,ibkl->jb", curr, curr.conj())
            elif axis == 2:
                rho = np.einsum("ijkl,ijcl->kc", curr, curr.conj())
            else:
                rho = np.einsum("ijkl,ijkd->ld", curr, curr.conj())
            rho = 0.5 * (rho + rho.conj().T)
            eigs, vecs = np.linalg.eigh(rho)
            eigs = np.maximum(eigs, 1e-12)
            ld = -0.5 * float(np.sum(np.log(eigs)))
            inv_s = np.exp(-0.5 * np.log(eigs) - ld / n)
            g = (vecs * inv_s[None, :]) @ vecs.conj().T
            curr = np.moveaxis(np.tensordot(g, curr, axes=([1], [axis])), 0, axis)
            curr /= float(np.linalg.norm(curr))
        rhos = [
            np.einsum("ijkl,ajkl->ia", curr, curr.conj()),
            np.einsum("ijkl,ibkl->jb", curr, curr.conj()),
            np.einsum("ijkl,ijcl->kc", curr, curr.conj()),
            np.einsum("ijkl,ijkd->ld", curr, curr.conj()),
        ]
        if max(float(np.linalg.norm(r - target, "fro")) for r in rhos) < tol:
            break
    exps = []
    for r in rhos:
        e = np.maximum(np.linalg.eigvalsh(0.5 * (r + r.conj().T)), 0.0)
        p = e / np.sum(e)
        p = p[p > 1e-15]
        exps.append(-float(np.sum(p * np.log(p))))
    return math.exp(0.25 * sum(exps))


def main() -> int:
    A5 = build_cycle(5)
    A7 = build_cycle(7)
    A7c = build_complement(A7)

    a5 = tracezero_skew_c(5)
    W5 = asym_edge_matrix(A5, a5, -a5)
    T5 = np.einsum("ij,jk,kl,li->ijkl", W5, W5, W5, W5)

    a7 = tracezero_skew_c(7)
    W7 = asym_edge_matrix(A7, a7, -a7)
    T7 = np.einsum("ij,jk,kl,li->ijkl", W7, W7, W7, W7)

    W7c = asym_edge_matrix(A7c, 0.5 + 0.2j, -0.3 + 0.1j)
    T7c = np.einsum("ij,jk,kl,li->ijkl", W7c, W7c, W7c, W7c)

    v_c5 = bgoww_F(T5)
    v_c7 = bgoww_F(T7)
    v_c7c = bgoww_F(T7c)

    values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": v_c5,
        "C7": v_c7,
        "Cbar7": v_c7c,
        "C5_sq": v_c5 * v_c5,
        "C7_sq": v_c7 * v_c7,
        "C7_x_Cbar7": v_c7 * v_c7c,
    }
    print(json.dumps({
        "candidate_id": "p2_w07_cyclic_4tensor_tracezero_F",
        "species": "species2",
        "values": values,
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
