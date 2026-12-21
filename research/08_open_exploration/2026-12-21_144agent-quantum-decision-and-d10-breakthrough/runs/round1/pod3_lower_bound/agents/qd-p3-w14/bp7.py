#!/usr/bin/env python3
"""Twisted-phase (wavevector k0 != 0) global BP / Warning Propagation decimation
on Z_7^7 for the independent-set (strong-product C_7^{\\boxtimes 7}) problem.

Exact constraint: x, y in Z_7^7 conflict iff x != y and |x_i - y_i|_cyc <= 1
for every coordinate i.  Equivalently every translate of the 2^7 box
{b, b+1}^7 (a clique of size 128) contains at most one selected vertex.

Mean-field ("dense-graph cavity") BP on the hard-core model at activity z:

    h_v = log z + eps * tilt_v - sum_{u in N(v)} sigma(h_u)
    sigma(h) = 1 / (1 + exp(-h))

where N(v) = {u : 0 < dist_inf(v,u) <= 1} is the 3^7-1 conflict shell and the
sum over N(v) is evaluated exactly by a separable 3-tap cyclic box convolution
(box3(sigma(h)) - sigma(h)).  The "Bragg" k0=0, eps=0, uniform initialization
is translation invariant.  A nonzero phase tilt

    tilt_v = sum_{j: k0_j != 0} cos(2*pi*k0_j*v_j/7 + phi_j)

(real scheme), or the Bloch initialization h_v(0) = log z + i*(2*pi/7) k0.v
(complex scheme), or the zero-temperature warning propagation
w_v(t+1) = 1[allowed and sum_{u in N(v)} w_u(t) == 0] seeded by the twisted
phase pattern (WP), breaks the k0=0 lock-in from iteration 0.

Decimation: fix the most confident allowed vertices, forbid their closed
neighbourhood N[v] = v + {-1,0,1}^7, optionally re-run the message passing on
the residual allowed set, and finish with a greedy completion.
"""
from __future__ import annotations
import math
import numpy as np

Q = 7


class Grid7:
    def __init__(self, D=7):
        self.D = int(D)
        self.shape = (Q,) * self.D
        self.N = Q ** self.D
        self.strides = np.array([Q ** (self.D - 1 - i) for i in range(self.D)], dtype=np.int64)
        ix = np.arange(Q)
        self.ix3 = [np.array([[(x - 1) % Q, x, (x + 1) % Q] for x in range(Q)], dtype=np.intp)
                    for _ in range(self.D)]

    def flat(self, coords):
        return int(np.asarray(coords, dtype=np.int64) @ self.strides)

    def box3(self, a):
        out = a
        for ax in range(self.D):
            out = np.roll(out, 1, axis=ax) + out + np.roll(out, -1, axis=ax)
        return out

    def forbid(self, allowed, flat):
        c = np.unravel_index(int(flat), self.shape)
        idx = tuple(self.ix3[j][c[j]] for j in range(self.D))
        allowed[np.ix_(*idx)] = False

    def angle(self, k0, phases=None):
        if phases is None:
            phases = [0.0] * self.D
        ang = np.zeros(self.shape, dtype=np.float32)
        for j in range(self.D):
            kj = int(k0[j]) % Q
            if kj:
                x = np.arange(Q, dtype=np.float32) * (2.0 * math.pi / Q) * kj + float(phases[j])
                sh = [Q if k == j else 1 for k in range(self.D)]
                ang = ang + np.broadcast_to(x.reshape(sh), self.shape).astype(np.float32)
        return ang

    def tilt(self, k0, phases=None):
        """Real directional tilt: sum over j with k0_j != 0 of cos(2*pi*k0_j*v_j/7+phi_j)."""
        if phases is None:
            phases = [0.0] * self.D
        t = np.zeros(self.shape, dtype=np.float32)
        for j in range(self.D):
            kj = int(k0[j]) % Q
            if kj:
                x = np.arange(Q, dtype=np.float32) * (2.0 * math.pi / Q) * kj + float(phases[j])
                sh = [Q if k == j else 1 for k in range(self.D)]
                t = t + np.cos(x).reshape(sh).astype(np.float32)
        return t


def _sig_real(h):
    return (1.0 / (1.0 + np.exp(-np.clip(h, -60.0, 60.0)))).astype(np.float32)


def _sig_complex(h):
    hr = np.clip(h.real, -60.0, 60.0)
    z = hr + 1j * h.imag
    return (1.0 / (1.0 + np.exp(-z))).astype(np.complex64)


def run_bp_real(grid, allowed, k0, z=1.0e4, eps=1.0, eta=0.2, iters=60,
                phases=None, noise=0.0, rng=None, h_init=None):
    logz = math.log(float(z))
    tilt = grid.tilt(k0, phases)
    if h_init is None:
        h = np.full(grid.shape, logz, dtype=np.float32) + eps * tilt
        if noise and rng is not None:
            h = h + noise * rng.standard_normal(grid.shape).astype(np.float32)
    else:
        h = h_init.astype(np.float32).copy()
        if noise and rng is not None:
            h = h + noise * rng.standard_normal(grid.shape).astype(np.float32)
    h[~allowed] = -60.0
    for _ in range(iters):
        s = _sig_real(h)
        s[~allowed] = 0.0
        box = grid.box3(s) - s
        new = logz + eps * tilt - box
        h = (1.0 - eta) * h + eta * new
        h[~allowed] = -60.0
    s = _sig_real(h)
    s[~allowed] = 0.0
    return h, s


def run_bp_complex(grid, allowed, k0, z=1.0e4, eps=1.0, eta=0.2, iters=60,
                   phases=None, noise=0.0, rng=None, h_init=None):
    logz = math.log(float(z))
    ang = grid.angle(k0, phases)
    if h_init is None:
        h = (logz + eps * np.exp(1j * ang)).astype(np.complex64)
        if noise and rng is not None:
            h = h + noise * (rng.standard_normal(grid.shape)
                             + 1j * rng.standard_normal(grid.shape)).astype(np.complex64)
    else:
        h = h_init.astype(np.complex64).copy()
        if noise and rng is not None:
            h = h + noise * (rng.standard_normal(grid.shape)
                             + 1j * rng.standard_normal(grid.shape)).astype(np.complex64)
    h[~allowed] = -60.0 + 0.0j
    for _ in range(iters):
        s = _sig_complex(h)
        s[~allowed] = 0.0
        box = grid.box3(s) - s
        new = logz + eps * np.exp(1j * ang) - box
        h = (1.0 - eta) * h + eta * new
        h[~allowed] = -60.0 + 0.0j
    s = _sig_complex(h)
    s[~allowed] = 0.0
    return h, s


def run_wp(grid, allowed, k0, iters=30, phases=None, thresh=0.2, rng=None, noise=0.0):
    """Zero-temperature warning propagation with twisted-phase initialization.

    w_v(t+1) = 1[allowed and sum_{u in N(v)} w_u(t) == 0].
    Returns the time-averaged occupation frequency and the last state.
    """
    tilt = grid.tilt(k0, phases)
    if k0 is None or all(int(x) % Q == 0 for x in k0):
        # k0 = 0 Bragg: uniform seed if eps-free; use small deterministic pattern via phases
        pass
    w = ((tilt > thresh) & allowed).astype(np.float32)
    if rng is not None and noise:
        w = (rng.random(grid.shape) < np.clip(np.abs(tilt) * 0.5 + noise, 0, 1)).astype(np.float32)
        w[~allowed] = 0.0
    acc = np.zeros(grid.shape, dtype=np.float32)
    for _ in range(iters):
        box = grid.box3(w) - w
        w_new = ((box == 0) & allowed).astype(np.float32)
        w = w_new
        acc += w
    return acc / max(iters, 1), w


def decimate(grid, allowed, marginal, rng, batch=8, conf_mode="real", k0=None):
    """Decimate using marginal confidence.  Returns list of flat indices selected."""
    selected = []
    flat = marginal.ravel()
    if conf_mode == "real":
        conf = flat.real
    elif conf_mode == "abs":
        conf = np.abs(flat)
    elif conf_mode == "imag":
        conf = flat.imag
    else:
        conf = flat
    conf = np.where(allowed.ravel(), conf, -np.inf)
    order = np.argsort(-conf)
    for i in order:
        if len(selected) >= batch:
            break
        i = int(i)
        if not allowed.ravel()[i]:
            continue
        selected.append(i)
        grid.forbid(allowed, i)
    return selected


def decimation_run(grid, k0, scheme="real", z=1.0e4, eps=1.0, eta=0.2, iters=45,
                   phases=None, noise=0.05, seed=0, rounds=18, batch=10,
                   batch_growth=1.35, verbose=False):
    """Full twisted-phase BP/WP guided decimation."""
    rng = np.random.default_rng(seed)
    allowed = np.ones(grid.shape, dtype=bool)
    selected = []
    b = float(batch)
    h_prev = None
    for r in range(rounds):
        if not allowed.any():
            break
        if scheme == "real":
            h, p = run_bp_real(grid, allowed, k0, z=z, eps=eps, eta=eta, iters=iters,
                               phases=phases, noise=noise, rng=rng, h_init=h_prev)
            marg = p
            conf_mode = "real"
            h_prev = h
        elif scheme == "complex":
            h, p = run_bp_complex(grid, allowed, k0, z=z, eps=eps, eta=eta, iters=iters,
                                  phases=phases, noise=noise, rng=rng, h_init=h_prev)
            marg = p
            conf_mode = "real"
            h_prev = h
        elif scheme == "wp":
            acc, w = run_wp(grid, allowed, k0, iters=25, phases=phases, thresh=0.15,
                            rng=rng, noise=0.0)
            marg = acc.astype(np.float32)
            conf_mode = "real"
        else:
            raise ValueError(scheme)
        # clamp batch to remaining allowed count
        take = int(min(max(1, round(b)), int(allowed.sum())))
        # pick at most `take` allowed vertices by confidence (may take fewer if
        # confidence is non-positive in the last stages: fall back to any allowed)
        sel = decimate(grid, allowed, marg, rng, batch=take, conf_mode=conf_mode)
        if not sel:
            # fall back: select a random allowed vertex
            rem = np.flatnonzero(allowed.ravel())
            sel = [int(rng.choice(rem))]
            grid.forbid(allowed, sel[0])
        selected.extend(sel)
        b *= batch_growth
        if verbose:
            print(f"  [dec {scheme}] round {r}: selected {len(sel)} (cum {len(selected)}), allowed {int(allowed.sum())}", flush=True)
    # final greedy fill of whatever is still allowed (if BP rounding left any)
    rem = np.flatnonzero(allowed.ravel())
    if len(rem):
        order = rng.permutation(rem)
        for i in order:
            i = int(i)
            if allowed.ravel()[i]:
                selected.append(i)
                grid.forbid(allowed, i)
    # convert flat indices to coordinates
    coords = np.zeros((len(selected), grid.D), dtype=np.int64)
    for k, f in enumerate(selected):
        c = np.unravel_index(f, grid.shape)
        coords[k] = c
    return coords
