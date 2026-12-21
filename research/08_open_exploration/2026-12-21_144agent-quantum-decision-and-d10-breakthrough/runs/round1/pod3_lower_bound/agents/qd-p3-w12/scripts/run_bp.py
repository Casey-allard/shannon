#!/usr/bin/env python3
"""CLI driver for twisted-phase BP/WP decimation runs on Z_7^8."""
from __future__ import annotations

import argparse
import json
import os
import sys

from bp_engine import Config, run_config

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT_DIR = os.path.dirname(HERE)


def parse_k0(s):
    vals = [int(x) for x in s.replace(',', ' ').split()]
    if len(vals) != 8:
        raise argparse.ArgumentTypeError('k0 needs 8 ints')
    return tuple(v % 7 for v in vals)


def default_config(**kw):
    cfg = Config()
    for k, v in kw.items():
        if hasattr(cfg, k):
            setattr(cfg, k, v)
        else:
            raise KeyError(k)
    return cfg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--outdir', default=os.path.join(AGENT_DIR, 'outputs'))
    ap.add_argument('--tag', required=True)
    ap.add_argument('--scheme', default='real', choices=['real', 'complex', 'wp'])
    ap.add_argument('--k0', default='0 0 0 0 0 0 0 0', type=parse_k0)
    ap.add_argument('--phases', default=None,
                    help='8 comma/space separated cos phases (radians)')
    ap.add_argument('--eps', type=float, default=1.0)
    ap.add_argument('--z', type=float, default=4000.0)
    ap.add_argument('--eta', type=float, default=0.5)
    ap.add_argument('--iters', type=int, default=10)
    ap.add_argument('--rounds', type=int, default=12)
    ap.add_argument('--batch', type=int, default=2000)
    ap.add_argument('--noise', type=float, default=0.0)
    ap.add_argument('--rng-seed', type=int, default=0)
    ap.add_argument('--seed-path', default='')
    ap.add_argument('--seed-mode', default='none',
                    choices=['none', 'bias', 'partial', 'destroy', 'destroy_slab', 'destroy_ball'])
    ap.add_argument('--seed-bias', type=float, default=0.0)
    ap.add_argument('--seed-frac-keep', type=float, default=1.0)
    ap.add_argument('--destroy-frac', type=float, default=0.0)
    ap.add_argument('--drop-axis', type=int, default=0)
    ap.add_argument('--drop-vals', default='')
    ap.add_argument('--destroy-ball-r', type=float, default=0.0)
    ap.add_argument('--destroy-ball-c', default='0,0,0,0,0,0,0,0')
    ap.add_argument('--tie-break', default='flat', choices=['flat', 'random'])
    ap.add_argument('--lock-rounds', action='store_true')
    ap.add_argument('--coupling', type=float, default=1.0)
    ap.add_argument('--no-avg', action='store_true')
    ap.add_argument('--init-field', default='fixedpoint', choices=['fixedpoint','logz','zero'])
    ap.add_argument('--no-verify', action='store_true')
    ap.add_argument('--no-fourier', action='store_true')
    a = ap.parse_args()

    phases = None
    if a.phases is not None:
        phases = tuple(float(x) for x in a.phases.replace(',', ' ').split())
        assert len(phases) == 8
    cfg = default_config(
        scheme=a.scheme, k0=a.k0, phases=phases if phases is not None else (0.0,) * 8,
        eps=a.eps, z=a.z, eta=a.eta, iters=a.iters, rounds=a.rounds, batch=a.batch,
        noise=a.noise, rng_seed=a.rng_seed, seed_path=a.seed_path,
        seed_mode=a.seed_mode, seed_bias=a.seed_bias,
        seed_frac_keep=a.seed_frac_keep, destroy_frac=a.destroy_frac,
        drop_axis=a.drop_axis,
        drop_vals=tuple(int(x) for x in a.drop_vals.replace(',', ' ').split() if x != ''),
        destroy_ball_r=a.destroy_ball_r,
        destroy_ball_c=tuple(int(x) for x in a.destroy_ball_c.replace(',', ' ').split()),
        tie_break=a.tie_break, lock_rounds=a.lock_rounds, coupling=a.coupling, init_field=a.init_field, avg=not a.no_avg,
        verify_exact=not a.no_verify, track_fourier=not a.no_fourier, tag=a.tag)
    res = run_config(cfg, a.outdir, verbose=True)
    print(json.dumps({"tag": a.tag, "M": res["M"], "seed_overlap": res["seed_overlap"],
                      "verification": res["verification"],
                      "bragg_k0": res["spectrum"].get("bragg_k0"),
                      "elapsed_sec": res["elapsed_sec"]}))


if __name__ == '__main__':
    main()
