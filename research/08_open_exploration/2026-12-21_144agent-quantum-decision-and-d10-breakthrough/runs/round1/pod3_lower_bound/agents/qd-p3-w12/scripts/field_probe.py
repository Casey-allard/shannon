#!/usr/bin/env python3
"""Probe the global BP field dynamics on the full Z_7^8 graph (no decimation).

Starts at the uniform naive-mean-field fixed point h* (or with seed bias /
noise), adds the twist, runs T sweeps and reports the marginal-pattern order
parameter at k0 and the dominant Fourier modes at the end.
"""
from __future__ import annotations

import argparse
import json
import math
import time
import numpy as np

from bp_engine import Grid, sigmoid_real, sigmoid_complex, uniform_fixed_point, Q


def parse_k0(s):
    v = [int(x) % Q for x in s.replace(',', ' ').split()]
    assert len(v) == 8
    return tuple(v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tag', default='probe')
    ap.add_argument('--scheme', default='real', choices=['real', 'complex'])
    ap.add_argument('--k0', type=parse_k0, default=(1, 0, 0, 0, 0, 0, 0, 0))
    ap.add_argument('--eps', type=float, default=1.0)
    ap.add_argument('--z', type=float, default=4000.0)
    ap.add_argument('--eta', type=float, default=0.2)
    ap.add_argument('--coupling', type=float, default=1.0)
    ap.add_argument('--iters', type=int, default=25)
    ap.add_argument('--noise', type=float, default=0.0)
    ap.add_argument('--rng-seed', type=int, default=0)
    ap.add_argument('--seed-path', default='')
    ap.add_argument('--seed-bias', type=float, default=0.0)
    ap.add_argument('--out', default='')
    ap.add_argument('--fft-at-end', action='store_true')
    a = ap.parse_args()

    D = 8
    g = Grid(D)
    N = g.N
    rng = np.random.default_rng(a.rng_seed)
    h_star = uniform_fixed_point(a.z, deg=3 ** D - 1, coupling=a.coupling)
    tilt = g.tilt_grid(a.k0) * np.float32(a.eps)
    phase = g.phase_grid(a.k0)
    logz = math.log(a.z)

    if a.scheme == 'complex':
        angle = g.angle_grid(a.k0)
        base = np.full(g.shape, h_star, dtype=np.float32)
        if a.noise:
            base += rng.standard_normal(g.shape, dtype=np.float32) * a.noise
        if a.seed_path and a.seed_bias:
            pts = g.parse_seed(a.seed_path)
            sb = np.zeros(g.shape, dtype=np.float32)
            sb.reshape(-1)[g.flat_of(pts)] = a.seed_bias
            base += sb
        h = (base + tilt).astype(np.complex64) + 1j * angle.astype(np.complex64)
        h = h.astype(np.complex64)
    else:
        h = np.full(g.shape, h_star, dtype=np.float32) + tilt
        if a.noise:
            h = h + rng.standard_normal(g.shape, dtype=np.float32) * a.noise
        if a.seed_path and a.seed_bias:
            pts = g.parse_seed(a.seed_path)
            sb = np.zeros(g.shape, dtype=np.float32)
            sb.reshape(-1)[g.flat_of(pts)] = a.seed_bias
            h = h + sb

    rows = []
    t0 = time.time()
    for it in range(a.iters + 1):
        if a.scheme == 'complex':
            p = sigmoid_complex(h)
            sc = np.abs(p).astype(np.float32)
            zf = np.sum(sc.astype(np.complex64) * phase)
            z0 = float(sc.sum())
            hm = float(h.real.mean())
        else:
            p = sigmoid_real(h)
            sc = p
            zf = np.sum(sc.astype(np.complex64) * phase)
            z0 = float(sc.sum())
            hm = float(h.mean())
        pm = float(sc.mean())
        pstd = float(sc.std())
        mx = float(sc.max())
        mn = float(sc.min())
        F = float(abs(zf) / z0) if z0 > 0 else 0.0
        row = {"it": it, "h_mean": hm, "p_mean": pm, "p_std": pstd,
               "p_max": mx, "p_min": mn, "F_k0_over_F0": F,
               "sec": round(time.time() - t0, 2)}
        rows.append(row)
        print(f"[{a.tag}] it={it:3d} p_mean={pm:.6f} p_std={pstd:.6f} p_max={mx:.5f} "
              f"p_min={mn:.2e} F(k0)/F0={F:.4f} {row['sec']}s", flush=True)
        if it == a.iters:
            break
        if a.scheme == 'complex':
            K = g.box3(p)
            hnew = (logz + tilt) - np.float32(a.coupling) * (K - p)
            h = h + np.float32(a.eta) * (hnew - h)
            h.real = np.clip(h.real, -60.0, 60.0)
            h.imag = np.clip(h.imag, -1000.0, 1000.0)
        else:
            K = g.box3(p)
            hnew = (logz + tilt) - np.float32(a.coupling) * (K - p)
            h = h + np.float32(a.eta) * (hnew - h)
            np.clip(h, -60.0, 60.0, out=h)

    out = {"args": vars(a), "h_star": h_star, "rows": rows}
    if a.fft_at_end:
        p = (sigmoid_complex(h).__abs__().astype(np.float32) if a.scheme == 'complex'
             else sigmoid_real(h))
        F = np.fft.fftn(p)
        amp = np.abs(F)
        flat = amp.reshape(-1)
        top = np.argsort(-flat)[:15]
        modes = [{"k": [int(x) for x in np.unravel_index(int(o), g.shape)],
                  "absF_over_F0": float(flat[o] / float(p.sum())),
                  "absF": float(flat[o])} for o in top]
        out["top_modes"] = modes
        # store a downsampled marginal slice for inspection
        np.save(a.out.replace('.json', '_p.npy') if a.out else '/tmp/_probe_p.npy',
                p.astype(np.float16))
    if a.out:
        with open(a.out, 'w') as f:
            json.dump(out, f, indent=1)
    print(f"[{a.tag}] done {time.time()-t0:.1f}s h_star={h_star:.4f}")


if __name__ == '__main__':
    main()
