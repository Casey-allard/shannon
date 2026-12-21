#!/usr/bin/env python3
"""Phase 2: other symmetries, twisted phases, general d=2 non-circulant G_p, and gauge checks.

Contents
  1. Gauge invariance: diagonal vertex-phase conjugation D M D^{-1} preserves diagonal blocks I_d,
     nonedge zeros and all singular values (any 'twisted boundary/phase' on a single vertex cycle).
  2. Hermitian block-circulant subfamily Bm = Bp^* (includes the clique witness) and reflection
     subfamily Bm = Bp; multistart optimisation for d=2,3.
  3. General (non-circulant) d=2 complex d-representations of C7: 14 free 2x2 blocks on directed
     edges; analytic-gradient L-BFGS multistart. Compare to witness value (7/2) 2^p.  Also few
     general d=3 starts.
"""
import json
import math
import sys

import numpy as np
from scipy.optimize import minimize

W = np.exp(2j * np.pi / 7.0)
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def block_circulant_symbols(Bp, Bm, d):
    I = np.eye(d, dtype=complex)
    return [I + (W ** m) * Bp + (W ** (-m)) * Bm for m in range(7)]


def bc_value(Bp, Bm, d, p, tau=1e-12):
    return sum(float(np.sum(np.linalg.svd(S, compute_uv=False)[np.linalg.svd(S, compute_uv=False) > tau] ** p))
               for S in block_circulant_symbols(Bp, Bm, d)) / d


def bc_grad_full(x, d, p, tau=1e-12):
    Bp = (x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d)
    Bm = (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d)
    tot = 0.0
    Kp = np.zeros((d, d), dtype=complex)
    Km = np.zeros((d, d), dtype=complex)
    for m in range(7):
        S = np.eye(d, dtype=complex) + (W ** m) * Bp + (W ** (-m)) * Bm
        U, s, Vh = np.linalg.svd(S, full_matrices=False)
        mask = s > tau
        tot += float(np.sum(s[mask] ** p))
        w = np.zeros_like(s)
        w[mask] = p * (s[mask] ** (p - 1.0))
        G = (U * w) @ Vh
        Kp += (W ** (-m)) * G
        Km += (W ** m) * G
    return tot / d, np.concatenate([Kp.real.ravel(), Kp.imag.ravel(), Km.real.ravel(), Km.imag.ravel()]) / d


def packed(Bp, Bm):
    d = Bp.shape[0]
    return np.concatenate([Bp.real.ravel(), Bp.imag.ravel(), Bm.real.ravel(), Bm.imag.ravel()])


def unpacked(x, d):
    return ((x[:d * d] + 1j * x[d * d:2 * d * d]).reshape(d, d),
            (x[2 * d * d:3 * d * d] + 1j * x[3 * d * d:]).reshape(d, d))


def optimize_full(d, p, seeds, maxiter=1200, tau=1e-12):
    best = (float("inf"), None, None)
    for x0 in seeds:
        res = minimize(lambda x: bc_grad_full(x, d, p, tau), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-16, gtol=1e-12))
        Bp, Bm = unpacked(res.x, d)
        v = bc_value(Bp, Bm, d, p, tau)
        if v < best[0]:
            best = (v, Bp.copy(), Bm.copy())
    return best


# ---------- Hermitian subfamily Bm = Bp^* ----------
def herm_value(z, d, p, tau=1e-12):
    Bp = z.reshape(d, d)
    return bc_value(Bp, Bp.conj().T, d, p, tau)


def opt_hermitian(d, p, rng, nstarts=8):
    best = (float("inf"), None)
    dd = d * d

    def to_c(t):
        return (t[:dd] + 1j * t[dd:2 * dd]).reshape(d, d)

    def to_r(Bp):
        return np.concatenate([Bp.real.ravel(), Bp.imag.ravel()])

    def fg(t):
        Bp = to_c(t)
        Bm = Bp.conj().T
        x = np.concatenate([to_r(Bp), to_r(Bm)])
        val, g = bc_grad_full(x, d, p)
        gpr, gpi, gmr, gmi = g[:dd], g[dd:2 * dd], g[2 * dd:3 * dd], g[3 * dd:]
        return val, np.concatenate([gpr + gmr, gpi - gmi])

    starts = [np.zeros(2 * dd)]
    if d == 2:
        Bp = np.array([[0, 1], [0, 0]], dtype=complex)
        starts.append(to_r(Bp))
    for _ in range(nstarts):
        B0 = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) * rng.choice([0.1, 0.5, 1.0, 2.0])
        starts.append(to_r(B0))
    for x0 in starts:
        res = minimize(fg, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=1000, ftol=1e-15))
        Bp = to_c(res.x)
        v = bc_value(Bp, Bp.conj().T, d, p)
        if v < best[0]:
            best = (v, Bp.copy())
    return best


# ---------- reflection subfamily Bm = Bp ----------
def opt_reflection(d, p, rng, nstarts=6):
    best = (float("inf"), None)
    def to_c(t):
        return (t[:d * d] + 1j * t[d * d:]).reshape(d, d)

    def to_r(B):
        return np.concatenate([B.real.ravel(), B.imag.ravel()])

    def fg(t):
        Bp = to_c(t)
        Bm = Bp
        x = np.concatenate([to_r(Bp), to_r(Bm)])
        val, g = bc_grad_full(x, d, p)
        dd = d * d
        return val, g[:2 * dd] + g[2 * dd:]

    starts = [np.zeros(2 * d * d)]
    for _ in range(nstarts):
        B0 = (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) * rng.choice([0.1, 0.5, 1.0, 2.0])
        starts.append(to_r(B0))
    for x0 in starts:
        res = minimize(fg, x0, jac=True, method="L-BFGS-B", options=dict(maxiter=1000, ftol=1e-15))
        Bp = to_c(res.x)
        v = bc_value(Bp, Bp, d, p)
        if v < best[0]:
            best = (v, Bp.copy())
    return best


# ---------- general (non-block-circulant) d-representation ----------
def build_general(blocks, d):
    """blocks: complex array shape (2*7, d, d): first 7 E_i = M_{i,i+1}, next 7 F_i = M_{i+1,i}."""
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for v in range(7):
        M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    for i in range(7):
        j = (i + 1) % 7
        M[i * d:(i + 1) * d, j * d:(j + 1) * d] = blocks[i]
        M[j * d:(j + 1) * d, i * d:(i + 1) * d] = blocks[7 + i]
    return M


def general_fg(x, d, p, tau=1e-12):
    blocks = x[:14 * d * d].reshape(14, d, d) + 1j * x[14 * d * d:].reshape(14, d, d)
    M = build_general(blocks, d)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    mask = s > tau
    val = float(np.sum(s[mask] ** p)) / d
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0))
    G = (U * w) @ Vh  # derivative d val = (1/d) Re tr(G^H dM)
    # extract block gradients
    gb = np.zeros((14, d, d), dtype=complex)
    for i in range(7):
        j = (i + 1) % 7
        gb[i] = G[i * d:(i + 1) * d, j * d:(j + 1) * d] / d
        gb[7 + i] = G[j * d:(j + 1) * d, i * d:(i + 1) * d] / d
    # real variable x = [Re(blocks), Im(blocks)]; df = Re sum conj(gb) dblock => grad Re=Re gb, Im=Im gb
    return val, np.concatenate([gb.real.ravel(), gb.imag.ravel()])


def opt_general(d, p, rng, nstarts=6, maxiter=700):
    best = (float("inf"), None)
    starts = []
    # witness padded for even d
    blocks = np.zeros((14, d, d), dtype=complex)
    if d % 2 == 0:
        k = d // 2
        E01 = np.array([[0, 1], [0, 0]], dtype=complex)
        E10 = np.array([[0, 0], [1, 0]], dtype=complex)
        for i in range(7):
            blocks[i] = np.kron(E01, np.eye(k))
            blocks[7 + i] = np.kron(E10, np.eye(k))
        starts.append(np.concatenate([blocks.real.ravel(), blocks.imag.ravel()]))
    # zero start
    starts.append(np.zeros(28 * d * d))
    for _ in range(nstarts):
        sc = rng.choice([0.05, 0.2, 0.5, 1.0])
        blocks = (rng.normal(size=(14, d, d)) + 1j * rng.normal(size=(14, d, d))) * sc
        starts.append(np.concatenate([blocks.real.ravel(), blocks.imag.ravel()]))
    for x0 in starts:
        res = minimize(lambda x: general_fg(x, d, p), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-10))
        blocks = res.x[:14 * d * d].reshape(14, d, d) + 1j * res.x[14 * d * d:].reshape(14, d, d)
        M = build_general(blocks, d)
        s = np.linalg.svd(M, compute_uv=False)
        v = float(np.sum(s[s > 1e-11] ** p)) / d
        if v < best[0]:
            best = (v, res.x.copy())
    return best


def main():
    out = {"theta_C7": THETA}
    rng = np.random.default_rng(12345)
    # 1. gauge invariance check
    d = 2
    Bp = np.array([[0, 1], [0, 0]], dtype=complex)
    Bm = np.array([[0, 0], [1, 0]], dtype=complex)
    M = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        M[2 * i:2 * i + 2, 2 * i:2 * i + 2] = np.eye(2)
        j = (i + 1) % 7
        M[2 * i:2 * i + 2, 2 * j:2 * j + 2] = Bp
        M[2 * j:2 * j + 2, 2 * i:2 * i + 2] = Bm
    phases = np.exp(1j * rng.uniform(0, 2 * np.pi, 7))
    D = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        D[2 * i:2 * i + 2, 2 * i:2 * i + 2] = phases[i] * np.eye(2)
    Mg = D @ M @ D.conj().T
    out["gauge_invariance"] = {
        "max_singular_difference": float(np.max(np.abs(np.linalg.svd(M, compute_uv=False) - np.linalg.svd(Mg, compute_uv=False)))),
        "diag_block_preserved": bool(np.allclose(Mg[0:2, 0:2], np.eye(2))),
    }
    ps = [0.05, 0.1, 0.2, 0.5]
    out["hermitian_subfamily"] = {}
    out["reflection_subfamily"] = {}
    for d in (2, 3):
        out["hermitian_subfamily"][str(d)] = {}
        out["reflection_subfamily"][str(d)] = {}
        for p in ps:
            vh, _ = opt_hermitian(d, p, rng, nstarts=6)
            vr, _ = opt_reflection(d, p, rng, nstarts=4)
            wit = 3.5 * 2 ** p
            out["hermitian_subfamily"][str(d)][str(p)] = {"best": float(vh), "witness": float(wit), "ratio": float(vh / wit)}
            out["reflection_subfamily"][str(d)][str(p)] = {"best": float(vr), "witness": float(wit), "ratio": float(vr / wit)}
            print(f"Hermitian d={d} p={p}: {vh:.8f} (ratio {vh/wit:.6f}); reflection: {vr:.8f}", file=sys.stderr, flush=True)
    # 3. general non-circulant d=2,3
    out["general_d_representations"] = {}
    for d, nstarts in ((2, 10), (3, 4)):
        out["general_d_representations"][str(d)] = {}
        for p in ps:
            vg, x = opt_general(d, p, rng, nstarts=nstarts)
            wit = 3.5 * 2 ** p
            out["general_d_representations"][str(d)][str(p)] = {
                "best": float(vg), "witness": float(wit), "ratio": float(vg / wit),
                "better_than_witness": bool(vg < wit * (1 - 1e-9)),
            }
            print(f"general d={d} p={p}: {vg:.8f} (ratio {vg/wit:.6f})", file=sys.stderr, flush=True)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
