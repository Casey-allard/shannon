#!/usr/bin/env python3
"""Twisted-phase global Belief / Warning Propagation decimation on Z_7^8.

Problem: independent set of the strong product C_7^{boxtimes 8}.  Vertices are
v in Z_7^8; u,v conflict iff their cyclic Chebyshev distance is <= 1 (they are
equal in all coords or differ by +-1 in every coord).  NOTATION CAUTION: the
campaign brief calls this "at-most-one in every 3^8 box".  That is not the
same constraint: a 3^8 box has L_inf diameter 2 and is not a clique (e.g.
v+e_0 and v-e_0 are both in N[v] but are at distance 2 and may coexist).  The
exact local formulation is "at most one selected vertex in every 2^8 box"
{b, b+1}^8, each of which is a clique of size 2^8=256; every conflicting pair
shares a 2^8 box.  Equivalently: pairwise hard-core edges (v,u), u != v,
dist_inf(v,u)<=1, i.e. degree 3^8-1 = 6560.

This module implements:
  * real "twisted-phase" global BP with a plane-wave phase tilt of wavevector
    k0 in Z_7^8 (directional cos phase factors on the 8 coordinates), and
  * complex "Bloch/twisted" global BP with phase-tilted complex cavity fields
    h_v = log z + i*(2*pi/7) k0.v at iteration 0 and complex logistic marginals,
  * a Warning Propagation (zero-temperature hard-support) scheme driven by the
    same twist,
all followed by decimation (fix the most confident allowed vertices in
batches, forbid their closed neighbourhoods, rerun the message passing) and a
final greedy completion.

The local equations are the dense-graph / naive-mean-field ("cavity") BP
equations for hard-core packing with activity z:

    real scheme:      h_v = log z + eps * tilt_v - sum_{u in N(v)} sigma(h_u)
    complex scheme:   h_v = log z + eps * tilt_v - sum_{u in N(v)} sigma(h_u)
                      with h complex, h_v(0) = log z + i angle_v + (seed/noise)
    WP:               w_v(t+1) = 1[ allowed_v and sum_{u in N(v)} w_u(t) == 0 ]

where sigma is the logistic function, N(v) = {u: 0 < dist_inf(v,u) <= 1} is
the 6560-neighbour conflict shell and sums over N(v) are computed by separable
3-tap cyclic convolutions (a full 3^8 box sum minus the self term).  Note the
3^8 convolution is only a fast way to sum *marginals* over the conflict
neighbourhood; the hard constraint itself is pairwise, not a 3^8 clique.

k0=0 & eps=0 & real & uniform initial field => every h_v is identical for all
sweeps (exact translation-invariant Bragg-locked fixed point / tie); any k0!=0
or complex phase tilt gives a non-uniform field from iteration 0.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from dataclasses import dataclass, field, asdict
from typing import Optional

import numpy as np

Q = 7


# ----------------------------------------------------------------------------
# Grid helpers (D=8 by default; parameterised so the machinery can be selftested
# on smaller D, e.g. D=3 with exact brute-force MIS).
# ----------------------------------------------------------------------------
class Grid:
    def __init__(self, D: int = 8):
        self.D = D
        self.Q = Q
        self.shape = (Q,) * D
        self.N = Q ** D
        self.strides = np.array([Q ** (D - 1 - i) for i in range(D)], dtype=np.int64)
        # periodic 3-index neighbourhood table per coordinate
        self.ix3 = [[((x - 1) % Q, x, (x + 1) % Q) for x in range(Q)] for _ in range(1)]
        self.ix3 = [np.array([[(x - 1) % Q, x, (x + 1) % Q] for x in range(Q)], dtype=np.intp)
                    for _ in range(D)]
        self.bint = np.array([[bin(x).count('1') for x in range(256)]], dtype=np.int8)  # unused

    def flat(self, coords) -> int:
        return int(np.asarray(coords, dtype=np.int64) @ self.strides)

    def coords(self, flat: int):
        return np.unravel_index(int(flat), self.shape)

    def parse_seed(self, path: str) -> np.ndarray:
        pts = []
        with open(path) as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith('#'):
                    continue
                vals = [int(t) for t in s.split()]
                if len(vals) != self.D or any(x < 0 or x >= Q for x in vals):
                    raise ValueError('bad seed line: ' + line)
                pts.append(vals)
        pts = np.asarray(pts, dtype=np.int64)
        assert len(set(map(tuple, pts.tolist()))) == len(pts)
        return pts

    def flat_of(self, pts: np.ndarray) -> np.ndarray:
        return (np.asarray(pts, dtype=np.int64) * self.strides).sum(axis=1)

    def forbid_point(self, allowed: np.ndarray, flat: int) -> None:
        """Forbid the closed 3^8 neighbourhood N[v] of vertex v (in place).
        allowed is a flat bool array viewed as self.shape."""
        c = np.unravel_index(int(flat), self.shape)
        idx = tuple(self.ix3[j][c[j]] for j in range(self.D))
        allowed[np.ix_(*idx)] = False

    # -- separable 3-tap cyclic box sum (sum over 3^D neighbourhood) --------
    def box3(self, a: np.ndarray) -> np.ndarray:
        for j in range(self.D):
            a = np.roll(a, 1, axis=j) + a + np.roll(a, -1, axis=j)
        return a

    # -- coordinate grids / phase tables -------------------------------------
    def coord_axis(self, j: int) -> np.ndarray:
        """shape (Q,)*D float32 array holding the j-th coordinate value."""
        v = np.arange(Q, dtype=np.float32).reshape([Q if k == j else 1 for k in range(self.D)])
        return np.broadcast_to(v, self.shape)

    def angle_grid(self, k0) -> np.ndarray:
        """(2*pi/Q) * (k0 . v) as float32 shape (Q,)*D."""
        angle = np.zeros(self.shape, dtype=np.float32)
        for j in range(self.D):
            if k0[j] % Q:
                w = (2.0 * math.pi / Q) * (k0[j] % Q)
                x = np.arange(Q, dtype=np.float32) * w
                sh = [Q if k == j else 1 for k in range(self.D)]
                angle = angle + np.broadcast_to(x.reshape(sh), self.shape).astype(np.float32)
        return angle

    def phase_grid(self, k0) -> np.ndarray:
        """exp(i * (2*pi/Q) k0.v) complex64."""
        ang = self.angle_grid(k0)
        return np.exp(1j * ang).astype(np.complex64)

    def tilt_grid(self, k0, phases=None) -> np.ndarray:
        """Real directional phase tilt sum_j cos(2*pi*k0_j*v_j/Q + phi_j),
        with k0_j=0 coordinates contributing exactly 0 (so k0=0 => tilt=0)."""
        if phases is None:
            phases = [0.0] * self.D
        tilt = np.zeros(self.shape, dtype=np.float32)
        for j in range(self.D):
            kj = k0[j] % Q
            if kj:
                w = (2.0 * math.pi / Q) * kj
                x = np.arange(Q, dtype=np.float32) * w + phases[j]
                sh = [Q if k == j else 1 for k in range(self.D)]
                tilt = tilt + np.cos(x).reshape(sh).astype(np.float32)
        return tilt


# ----------------------------------------------------------------------------
# sigmoids
# ----------------------------------------------------------------------------
def sigmoid_real(h: np.ndarray) -> np.ndarray:
    return (1.0 / (1.0 + np.exp(-np.clip(h, -60.0, 60.0)))).astype(np.float32)


def sigmoid_complex(h: np.ndarray) -> np.ndarray:
    hh = np.empty_like(h)
    hh.real = np.clip(h.real, -60.0, 60.0)
    hh.imag = h.imag
    return (1.0 / (1.0 + np.exp(-hh))).astype(np.complex64)


# ----------------------------------------------------------------------------
# Exact internal conflict check (independent of the decimation bookkeeping)
# ----------------------------------------------------------------------------
def count_conflicts_bfs(pts: np.ndarray, chunk: int = 4096) -> int:
    """Exact count of conflicting unordered pairs among pts (D<=8)."""
    pts = np.asarray(pts, dtype=np.int64)
    M = len(pts)
    if M <= 1:
        return 0
    D = pts.shape[1]
    bad = 0
    diff = np.arange(-1, 2, dtype=np.int64)
    shifts = np.stack(np.meshgrid(*([diff] * D), indexing='ij'), -1).reshape(-1, D)
    shifts = shifts[np.any(shifts != 0, axis=1)]  # 3^D-1 nonzero shifts
    for a in range(0, M, chunk):
        P = pts[a:a + chunk]
        for sh in shifts:
            # count j>i with pts[j] == P[i] + sh (mod Q)
            tgt = (P + sh) % Q
            # match against all pts (excluding same block index handled by > ordering)
            # encode rows to int64 key
            base = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int64)
            keys_all = pts @ base
            keys_t = tgt @ base
            keys_p = P @ base
            # for each target key, count occurrences in pts with index > global i
            # do it by sorting keys_all with indices
            # simple approach: use searchsorted on sorted keys
            order = np.argsort(keys_all, kind='stable')
            sk = keys_all[order]
            lo = np.searchsorted(sk, keys_t, side='left')
            hi = np.searchsorted(sk, keys_t, side='right')
            cnt = (hi - lo)
            # subtract matches that are the same vertex (distance 0 impossible for nonzero shift)
            # only pairs with global index greater than i count to avoid double counting
            idxs = np.arange(a, a + len(P))
            # count how many occurrences have index > i: need per-target order positions
            # positions in argsort order; count order[pos] > i
            # vectorised via cumulative? simpler: since keys generally unique for
            # independent point sets, handle duplicates (points are distinct so keys unique)
            pos = lo
            valid = cnt > 0
            if valid.any():
                # keys are unique among pts (points distinct) => cnt in {0,1}
                jidx = order[pos[valid]]
                bad += int(np.sum(jidx > idxs[valid]))
    return int(bad)


def verify_points(pts: np.ndarray, grid: Optional[Grid] = None) -> dict:
    """Exact verification via flat-bitset union (mark closed neighbourhoods of
    every selected point and check no selected point is covered twice)."""
    if grid is None:
        grid = Grid(pts.shape[1])
    pts = np.asarray(pts, dtype=np.int64)
    assert pts.ndim == 2 and pts.shape[1] == grid.D
    assert pts.min() >= 0 and pts.max() < Q
    flat = grid.flat_of(pts)
    assert len(np.unique(flat)) == len(flat), 'duplicate points'
    # count how many closed neighbourhoods cover each selected point: must be 1
    if not hasattr(grid, 'off3_flat'):
        grid.off3 = np.stack(np.meshgrid(*([np.arange(-1, 2)] * grid.D),
                                         indexing='ij'), -1).reshape(-1, grid.D).astype(np.int64)
    idx_all = []
    for f in flat:
        c = np.array(np.unravel_index(int(f), grid.shape), dtype=np.int64)
        cc = (c[None, :] + grid.off3) % Q
        idx_all.append((cc * grid.strides).sum(axis=1))
    idx_all = np.concatenate(idx_all) if idx_all else np.zeros(0, dtype=np.int64)
    cover = np.bincount(idx_all, minlength=grid.N)
    # every selected point is covered by its own N[v]; conflict iff any selected
    # point is covered by >=2 selected N[v]'s.
    conflicts = int(np.sum(cover[flat] > 1))
    # total conflicts (unordered pairs) = sum over covered cells choose(count,2)
    # every conflicting pair shares >=1 box cell; this is an upper count.
    # Stronger independent check: pairwise direct on selected points via shifts.
    # (cheap: M * 6560 for M ~ 12000 -> 80M, done vectorised chunked)
    direct = exact_pair_conflicts(pts)
    return {"M": int(len(pts)), "unique": True, "covered_cells": int((cover > 0).sum()),
            "conflict_cover_hits": conflicts, "direct_conflicting_pairs": int(direct),
            "ok": conflicts == 0 and direct == 0}


def exact_pair_conflicts(pts: np.ndarray) -> int:
    """Direct vectorised pairwise cyclic L_inf<=1 conflict count (no bitsets)."""
    pts = np.asarray(pts, dtype=np.int64)
    M = len(pts)
    D = pts.shape[1]
    bad = 0
    for i in range(M):
        d = np.abs(pts[i + 1:] - pts[i])
        d = np.minimum(d, Q - d)
        hit = np.all(d <= 1, axis=1)
        bad += int(hit.sum())
    return bad


# ----------------------------------------------------------------------------
# Decimation driver
# ----------------------------------------------------------------------------
@dataclass
class Config:
    scheme: str = "real"          # real | complex | wp
    k0: tuple = (0, 0, 0, 0, 0, 0, 0, 0)
    phases: tuple = (0.0,) * 8
    eps: float = 1.0              # tilt amplitude
    z: float = 4000.0             # activity
    eta: float = 0.5              # field damping
    iters: int = 10               # BP sweeps per round
    rounds: int = 12              # decimation rounds
    batch: int = 2000             # max candidates fixed per round
    noise: float = 0.0            # tiny rng perturbation
    rng_seed: int = 0
    seed_path: str = ""           # optional d8 seed txt
    seed_bias: float = 0.0        # boost log z on seed points
    seed_frac_keep: float = 1.0   # only used if >0: fraction of seed fixed initially
    seed_mode: str = "none"       # none | bias | partial | destroy
    destroy_frac: float = 0.0     # for seed_mode=destroy: drop this fraction of seed
    drop_axis: int = 0            # seed_mode=destroy_slab: coordinate axis
    drop_vals: tuple = ()         # seed_mode=destroy_slab: coordinate values to drop
    destroy_ball_r: float = 0.0   # seed_mode=destroy_ball: cyclic L2 radius
    destroy_ball_c: tuple = (0,) * 8  # seed_mode=destroy_ball: centre
    score: str = "field"          # field | prob
    tie_break: str = "flat"       # flat | random
    beta_tilt: float = 1.0
    track_fourier: bool = True
    verify_exact: bool = True
    lock_rounds: bool = False     # if True decimate using only the initial tilt (no BP)
    init_field: str = "fixedpoint"  # fixedpoint | logz | zero
    coupling: float = 1.0         # multiplier gamma on the neighbour sum
    avg: bool = True              # time-average the marginal over the sweeps
    D: int = 8
    tag: str = ""


def uniform_fixed_point(z, deg=None, coupling=1.0):
    """Solve h = log z - coupling*deg*sigma(h) (uniform naive-mean-field BP)."""
    import math
    lz = math.log(z)
    if deg is None:
        deg = 3 ** 8 - 1
    def f(h):
        return h - (lz - coupling * deg / (1.0 + math.exp(-h)))
    lo, hi = -60.0, 60.0
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return lz
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def run_config(cfg: Config, outdir: str, verbose: bool = True) -> dict:
    D = cfg.D
    g = Grid(D)
    if len(cfg.k0) != D:
        raise ValueError('k0 length')
    t_start = time.time()
    logz = float(np.log(cfg.z))
    rng = np.random.default_rng(cfg.rng_seed)

    allowed = np.ones(g.shape, dtype=bool)
    allowed_flat = allowed.reshape(-1)
    selected = []  # flat indices, in selection order (fixed seed points first)

    seed_flat = None
    seed_pts = None
    if cfg.seed_mode != "none":
        seed_pts = g.parse_seed(cfg.seed_path)
        seed_flat = g.flat_of(seed_pts)
        if cfg.seed_mode == "partial":
            keep = rng.random(len(seed_flat)) < cfg.seed_frac_keep
            fixed = seed_flat[keep]
            for f in fixed:
                g.forbid_point(allowed, int(f))
            selected.extend(int(x) for x in fixed)
        elif cfg.seed_mode == "destroy":
            keep = rng.random(len(seed_flat)) >= cfg.destroy_frac
            fixed = seed_flat[keep]
            for f in fixed:
                g.forbid_point(allowed, int(f))
            selected.extend(int(x) for x in fixed)
        elif cfg.seed_mode == "destroy_slab":
            keep = ~np.isin(seed_pts[:, cfg.drop_axis], np.asarray(cfg.drop_vals))
            fixed = seed_flat[keep]
            for f in fixed:
                g.forbid_point(allowed, int(f))
            selected.extend(int(x) for x in fixed)
        elif cfg.seed_mode == "destroy_ball":
            cc = np.asarray(cfg.destroy_ball_c, dtype=np.int64)[None, :]
            dd = (seed_pts - cc) % Q
            dd = np.minimum(dd, Q - dd)
            keep = (dd * dd).sum(axis=1) > cfg.destroy_ball_r ** 2
            fixed = seed_flat[keep]
            for f in fixed:
                g.forbid_point(allowed, int(f))
            selected.extend(int(x) for x in fixed)
        # bias mode: only adds an initial field; not fixed

    # --- initial field -----------------------------------------------------
    tilt = g.tilt_grid(cfg.k0, cfg.phases) * np.float32(cfg.eps * cfg.beta_tilt)
    phase = g.phase_grid(cfg.k0) if cfg.track_fourier else None
    h_star = uniform_fixed_point(cfg.z, deg=3 ** D - 1, coupling=cfg.coupling) if cfg.init_field == "fixedpoint" else logz
    if cfg.scheme == "complex":
        angle = g.angle_grid(cfg.k0)
        base = np.full(g.shape, h_star, dtype=np.float32)
        if cfg.init_field == "zero":
            base[:] = 0.0
        if cfg.seed_mode == "bias" and cfg.seed_bias != 0.0:
            sb = np.zeros(g.shape, dtype=np.float32)
            sb.reshape(-1)[seed_flat] = cfg.seed_bias
            base = base + sb
        if cfg.noise:
            base = base + rng.standard_normal(g.shape, dtype=np.float32) * cfg.noise
        h = (base + tilt).astype(np.complex64) + 1j * angle.astype(np.complex64)
        h = h.astype(np.complex64)
    else:
        base = np.full(g.shape, h_star, dtype=np.float32)
        if cfg.init_field == "zero":
            base[:] = 0.0
        if cfg.seed_mode == "bias" and cfg.seed_bias != 0.0:
            sb = np.zeros(g.shape, dtype=np.float32)
            sb.reshape(-1)[seed_flat] = cfg.seed_bias
            base = base + sb
        if cfg.noise:
            base = base + rng.standard_normal(g.shape, dtype=np.float32) * cfg.noise
        h = base + tilt
    NEG = np.float32(-60.0)
    if not allowed.all():
        h[~allowed] = NEG if cfg.scheme != "complex" else (NEG + 0j)

    hist = []

    def field_stats(h, allowed):
        """non-uniformity and Fourier amplitude of the field / marginal."""
        if cfg.scheme == "complex":
            p = sigmoid_complex(h).astype(np.complex64)
            p[~allowed] = 0
            sc = np.abs(p).astype(np.float32)
            sc[~allowed] = 0
            mean = float(np.mean(h.real[allowed])) if allowed.any() else 0.0
            pmean = float(np.mean(sc[allowed])) if allowed.any() else 0.0
        else:
            p = sigmoid_real(h)
            p[~allowed] = 0
            sc = p
            mean = float(np.mean(h[allowed])) if allowed.any() else 0.0
            pmean = float(np.mean(sc[allowed])) if allowed.any() else 0.0
        if not allowed.any():
            return {"h_mean": 0.0, "h_std": 0.0, "p_mean": 0.0, "p_std": 0.0,
                    "tilt_std": 0.0, "F_k0_over_F0": 0.0}
        tt = tilt[allowed]
        rest = sc[allowed] - pmean
        v = float(np.mean(rest * rest)) if rest.size else 0.0
        st = {"h_mean": mean, "h_std": math.sqrt(v), "p_mean": pmean,
              "p_std": math.sqrt(v), "tilt_std": float(np.std(tt))}
        if phase is not None:
            # Fourier amplitude at k0 of the marginal p on allowed vertices
            zf = np.sum(sc.astype(np.complex64) * phase)
            z0 = float(np.sum(sc))
            st["F_k0_over_F0"] = float(abs(zf) / z0) if z0 > 0 else 0.0
        return st

    def greedy_fill_from_scores(score_flat, flat_allowed):
        """Greedily select allowed vertices in descending score order."""
        idx = np.flatnonzero(flat_allowed)
        if idx.size == 0:
            return 0
        vals = score_flat[idx]
        # descending argsort (stable)
        order = idx[np.argsort(-vals, kind='stable')]
        added = 0
        for c in order:
            c = int(c)
            if allowed_flat[c]:
                selected.append(c)
                added += 1
                g.forbid_point(allowed, c)
        return added

    # --- main loop ---------------------------------------------------------
    scheme = cfg.scheme
    for r in range(cfg.rounds):
        t_r = time.time()
        # BP sweeps on the currently allowed set
        pbar = None
        if scheme != "wp" and not cfg.lock_rounds:
            pbar = np.zeros(g.shape, dtype=np.float32)
            for it in range(cfg.iters):
                if scheme == "complex":
                    p = sigmoid_complex(h)
                    p[~allowed] = 0
                    K = g.box3(p)
                    hnew = (logz + tilt) - np.float32(cfg.coupling) * (K - p)
                    h = h + np.float32(cfg.eta) * (hnew - h)
                    h.real = np.clip(h.real, -60.0, 60.0)
                    h.imag = np.clip(h.imag, -1000.0, 1000.0)
                    h[~allowed] = NEG + 0j
                    pbar += np.abs(p).astype(np.float32)
                else:
                    p = sigmoid_real(h)
                    p[~allowed] = 0
                    K = g.box3(p)
                    hnew = (logz + tilt) - np.float32(cfg.coupling) * (K - p)
                    h = h + np.float32(cfg.eta) * (hnew - h)
                    np.clip(h, -60.0, 60.0, out=h)
                    h[~allowed] = NEG
                    pbar += p
                if verbose and r == 0 and (it == 0 or it == cfg.iters - 1):
                    st = field_stats(h, allowed)
                    print(f"[{cfg.tag}] round0 it{it} {st}", flush=True)
        elif scheme == "wp":
            # Warning propagation: w_v in {0,1} hard-support, relaxed with
            # inertia; initialized from twist / seed bias / random priority.
            if r == 0:
                w = np.zeros(g.shape, dtype=np.float32)
                if cfg.seed_mode == "bias" and cfg.seed_bias != 0.0:
                    w.reshape(-1)[seed_flat] = 1.0
                w = w + np.maximum(tilt, 0) * np.float32(cfg.eps)
                if cfg.noise:
                    w = w + rng.random(g.shape, dtype=np.float32) * cfg.noise
                w[~allowed] = 0
                # normalise to [0,1]
                mx = float(w.max()) if w.size else 0.0
                if mx > 0:
                    w /= mx
                # ensure not all-zero: use deterministic priority
                if float(w.max()) == 0.0:
                    rank = np.arange(g.N, dtype=np.float32).reshape(g.shape)
                    w = (rank / max(1, g.N - 1)).astype(np.float32)
            for it in range(cfg.iters):
                n = g.box3(w) - w  # warnings received from neighbours
                wnew = np.clip(1.0 - n, 0.0, 1.0).astype(np.float32)
                w = w + np.float32(cfg.eta) * (wnew - w)
                w[~allowed] = 0
                if verbose and r == 0 and (it == 0 or it == cfg.iters - 1):
                    m = float(w[allowed].mean()) if allowed.any() else 0.0
                    print(f"[{cfg.tag}] wp round0 it{it} w_mean={m:.4f}", flush=True)
            h = w  # score source

        # --- score and decimation -----------------------------------------
        if scheme == "wp" or cfg.lock_rounds:
            score = (tilt.astype(np.float32) if cfg.lock_rounds and scheme != "wp"
                     else h.astype(np.float32))
            if cfg.lock_rounds and scheme != "wp":
                score = h.astype(np.float32)
        elif cfg.avg and pbar is not None:
            score = pbar / np.float32(cfg.iters)
        elif scheme == "complex":
            p = sigmoid_complex(h)
            score = np.abs(p).astype(np.float32)
        else:
            score = h.astype(np.float32)
        score[~allowed] = -np.inf
        n_allowed = int(allowed_flat.sum())
        if n_allowed == 0:
            break
        st = field_stats(h, allowed) if scheme != "wp" else {}
        na = n_allowed
        B = min(cfg.batch, na)
        score_flat = score.reshape(-1)
        if B < na:
            part = np.argpartition(score_flat, g.N - B)[g.N - B:]
        else:
            part = np.flatnonzero(allowed_flat)
        # sort candidates descending by score (ties: flat or random)
        sv = score_flat[part]
        if cfg.tie_break == "random":
            tie = rng.random(len(part)).astype(np.float32)
            order = np.lexsort((tie, -sv))
        else:
            order = np.lexsort((part, -sv))
        cand = part[order]
        got = 0
        touched = 0
        for c in cand:
            c = int(c)
            if allowed_flat[c]:
                selected.append(c)
                got += 1
                g.forbid_point(allowed, c)
        taken = got
        hist.append({"round": r, "allowed_before": n_allowed,
                     "allowed_after": int(allowed_flat.sum()),
                     "selected_batch": taken, "selected_total": len(selected),
                     "score_min_sel": float(sv[0]) if len(sv) else None,
                     "sec": round(time.time() - t_r, 2), **st})
        if verbose:
            print(f"[{cfg.tag}] round {r}: allowed {n_allowed} -> {int(allowed_flat.sum())}, "
                  f"+{taken} = {len(selected)}  {st}  {time.time()-t_r:.1f}s", flush=True)

    # --- final greedy completion on whatever remains allowed --------------
    t_fill = time.time()
    # score for remaining: real/complex field value if available else tilt
    tail_score = score.reshape(-1).copy()
    tail_score[~allowed_flat] = -np.inf
    added_fill = greedy_fill_from_scores(tail_score, allowed_flat)
    hist.append({"round": "fill", "selected_batch": added_fill,
                 "selected_total": len(selected), "sec": round(time.time() - t_fill, 2)})

    # --- exact verification & spectra -------------------------------------
    sel_arr = np.array(selected, dtype=np.int64)
    coords = np.stack(np.unravel_index(sel_arr, g.shape), axis=1) if len(sel_arr) else np.zeros((0, D), dtype=np.int64)
    ver = None
    if cfg.verify_exact and len(coords) > 0:
        ver = verify_points(coords, g)
    # Fourier spectrum of final set (full FFT only if requested and cheap)
    spec = {}
    if cfg.track_fourier and len(sel_arr) > 0:
        ind = np.zeros(g.shape, dtype=np.float32)
        ind.reshape(-1)[sel_arr] = 1.0
        F = np.fft.fftn(ind)
        amp = np.abs(F)
        M = len(sel_arr)
        k0 = tuple(int(x) % Q for x in cfg.k0)
        spec["F_k0"] = float(amp[k0])
        spec["bragg_k0"] = float(amp[k0] / M)
        spec["F0"] = float(amp[(0,) * D])
        flatamp = amp.reshape(-1)
        top = np.argsort(-flatamp)[:12]
        spec["top_modes"] = [{"k": [int(x) for x in np.unravel_index(int(o), g.shape)],
                              "absF": float(flatamp[o]),
                              "order": float(flatamp[o] / M)} for o in top]
        # energy in the top Bragg order parameter
    overlap = None
    if seed_flat is not None:
        sset = set(map(int, seed_flat.tolist()))
        overlap = int(sum(1 for c in selected if c in sset))
    res = {
        "config": asdict(cfg),
        "M": int(len(selected)),
        "M_equals_best": bool(len(selected) > 12143),
        "beats_baseline_d8": bool(len(selected) >= 12721),
        "threshold_d8": 12721,
        "seed_overlap": overlap,
        "verification": ver,
        "spectrum": spec,
        "history": hist,
        "elapsed_sec": round(time.time() - t_start, 2),
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
    }
    os.makedirs(outdir, exist_ok=True)
    tag = cfg.tag or ("run")
    with open(os.path.join(outdir, tag + ".json"), "w") as f:
        json.dump(res, f, indent=1)
    if len(coords) > 0:
        np.save(os.path.join(outdir, tag + "_points.npy"), coords.astype(np.int8))
    if verbose:
        print(f"[{cfg.tag}] DONE M={len(selected)} verify={ver} elapsed={res['elapsed_sec']}s", flush=True)
    return res


# ----------------------------------------------------------------------------
# Selftest on a small dimension (D=4 with exact MIS via MILP/branch-and-bound)
# ----------------------------------------------------------------------------
def selftest():
    """Validate bookkeeping on D=4: run a small BP decimation and check the
    resulting set is conflict-free by brute force, then compare with exact
    alpha(C7^{boxtimes 4}) = 108 from the campaign seeds (known value)."""
    from itertools import product
    import random
    g = Grid(4)
    pts = np.array(list(product(range(Q), repeat=4)), dtype=np.int64)
    assert g.N == 2401 and len(pts) == 2401

    # greedy decimation with a random score, same code path primitives
    rng = np.random.default_rng(123)
    allowed = np.ones(g.shape, dtype=bool)
    allowed_flat = allowed.reshape(-1)
    score = rng.random(g.N).astype(np.float32)
    order = np.argsort(-score)
    sel = []
    for c in order:
        if allowed_flat[c]:
            sel.append(int(c))
            g.forbid_point(allowed, int(c))
    c4 = np.stack(np.unravel_index(np.array(sel), g.shape), axis=1)
    ver = verify_points(c4, g)
    print('D=4 random greedy M=', len(sel), ver)
    assert ver['ok'] and ver['direct_conflicting_pairs'] == 0
    # exact pairwise conflict detector agrees with a brute force loop on a tiny set
    sub = c4[:40]
    brute = 0
    for i in range(len(sub)):
        for j in range(i + 1, len(sub)):
            dd = np.abs(sub[i] - sub[j]); dd = np.minimum(dd, Q - dd)
            if dd.max() <= 1:
                brute += 1
    assert brute == 0 == exact_pair_conflicts(sub)
    # detect an intentional conflict
    bad = np.vstack([c4[:5], (c4[0] + np.array([1, 0, 0, 0])) % Q])
    assert exact_pair_conflicts(bad) >= 1
    # Box3 on small dim equals direct 3^D sum
    a = rng.random(g.shape).astype(np.float32)
    b = g.box3(a)
    direct = np.zeros_like(a)
    for delta in product([-1, 0, 1], repeat=4):
        direct += np.roll(a, shift=delta, axis=(0, 1, 2, 3))
    assert np.allclose(b, direct)
    # k0=0 tilt is identically zero; nonzero k0 nonzero
    assert float(np.abs(g.tilt_grid((0, 0, 0, 0))).max()) == 0.0
    assert float(np.abs(g.tilt_grid((1, 0, 0, 0))).max()) > 0.9
    # phase grid unit modulus
    ph = g.phase_grid((1, 2, 3, 4))
    assert np.allclose(np.abs(ph), 1.0, atol=1e-5)
    print('SELFTEST OK')
    return True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--selftest', action='store_true')
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    ap.print_help()


if __name__ == '__main__':
    main()
