#!/usr/bin/env python3
"""Banded Toeplitz random scan + local search (diag in {2,3,4}, wider integer bands).

Param convention: p length 2d-1, p[d-1 + (j-i)] = B[i][j].
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
from multiprocessing import Pool

HERE = Path(__file__).resolve().parent
from bragg_core import bareiss_det, rmin_exact, rmin_exact_fast
from families import THRESH, MAXM


def build_batch(P, d):
    n = len(P)
    idx = np.arange(d)
    off = idx[None, :] - idx[:, None] + (d - 1)
    return P[:, off]


def build_one(p, d):
    P = np.asarray(p, dtype=np.int64)[None, :]
    return build_batch(P, d)[0].tolist()


def _eval_chunk_params(args):
    plist, d, keep = args
    out = []
    for p in plist:
        B = build_one(p, d)
        r = rmin_exact_fast(B)
        if r is None:
            continue
        out.append({"r_min": float(r["r_min"]), "r_min_exact": str(r["r_min"]),
                    "rho": r["rho"], "M": r["M"], "det": r["det"],
                    "valid": r["valid"], "p": [int(x) for x in p]})
    out.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    return out[:keep]


def merge_top(top, new, keep):
    top.extend(new)
    top.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    # dedup by (d,p)
    out = []
    seen = set()
    for x in top:
        key = tuple(x["p"])
        if key in seen:
            continue
        seen.add(key)
        out.append(x)
        if len(out) >= keep:
            break
    return out


def run_random(d, diag_spec, lo, hi, nsamples, seed, out, nproc=8,
               batch=20000, keep=80, time_limit=None, tag=None, mlo=None, mhi=None):
    """diag_spec: int, or list of allowed values per diagonal position (len d)."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    lo_m = THRESH[d] if mlo is None else mlo
    hi_m = MAXM[d] if mhi is None else mhi
    nparam = 2 * d - 1
    mask = np.arange(nparam) != d - 1
    top = []
    n_screen = 0
    n_window = 0
    n_valid = 0
    done = 0
    # precompute fixed diag choices
    if isinstance(diag_spec, int):
        diag_fixed = np.full(d, diag_spec, dtype=np.int64)
        diag_choices = None
    elif isinstance(diag_spec, (list, tuple)) and len(diag_spec) == d and not isinstance(diag_spec[0], (list, tuple)):
        diag_fixed = None
        diag_choices = [int(x) for x in diag_spec]
    else:
        diag_fixed = None
        diag_choices = [int(x) for x in diag_spec]
    pool = Pool(nproc)
    try:
        while done < nsamples:
            if time_limit is not None and time.time() - t0 > time_limit:
                break
            n = min(batch, nsamples - done)
            P = np.empty((n, nparam), dtype=np.int64)
            if diag_fixed is not None:
                P[:, d - 1] = int(diag_fixed[0])
            elif len(diag_choices) == d and isinstance(diag_spec, (list, tuple)) and len(diag_spec) == d and not isinstance(diag_spec[0], (list, tuple)):
                # per-position choices: caller passes diag_ranges separately (not here)
                P[:, d - 1] = np.asarray(diag_choices, dtype=np.int64)
            else:
                P[:, d - 1] = rng.choice(diag_choices, size=n)
            P[:, mask] = rng.integers(lo, hi + 1, size=(n, int(mask.sum())))
            # allow permuting diagonal positions from choices if diag_spec is list shorter etc
            B = build_batch(P, d)
            dets = np.rint(np.linalg.det(B.astype(np.float64))).astype(np.int64)
            n_screen += n
            win = (np.abs(dets) >= lo_m) & (np.abs(dets) <= hi_m)
            cand = P[win].tolist()
            n_window += len(cand)
            if cand:
                # split among workers
                k = max(1, nproc * 3)
                sz = (len(cand) + k - 1) // k
                chunks = [(cand[i:i + sz], d, keep) for i in range(0, len(cand), sz)]
                res = pool.map(_eval_chunk_params, chunks)
                for r in res:
                    top = merge_top(top, r, keep)
            done += n
            # count valid among top only
            n_valid = sum(1 for x in top if x["valid"])
            if done % (batch * 5) == 0:
                bestv = next((x for x in top if x["valid"]), None)
                best = bestv or (top[0] if top else None)
                print(f"  [{tag or ('d'+str(d))}] done={done} window={n_window} "
                      f"valid={n_valid} best={best['r_min'] if best else None} "
                      f"M={best['M'] if best else None} t={time.time()-t0:.1f}s", flush=True)
    finally:
        pool.close()
        pool.join()
    # exact slow-path verification of top entries
    for x in top:
        B = build_one(x["p"], d)
        rr = rmin_exact(B)
        assert rr is not None and rr["rho"] == x["rho"] and rr["M"] == x["M"]
        det = bareiss_det(B)
        assert abs(det) == x["M"]
    res = {"tag": tag, "family": "toeplitz_random", "d": d, "diag_spec": diag_spec,
           "offdiag_range": [lo, hi], "window_override": [mlo, mhi], "nsamples": done, "screened": n_screen,
           "n_window": n_window, "n_valid_top": n_valid,
           "seconds": round(time.time() - t0, 2), "top": top}
    Path(out).write_text(json.dumps(res, indent=1) + "\n")
    bestv = next((x for x in top if x["valid"]), None)
    best = bestv or (top[0] if top else None)
    print(f"DONE {tag}: d={d} samples={done} window={n_window} valid={n_valid} "
          f"best={best['r_min'] if best else None} M={best['M'] if best else None} "
          f"t={res['seconds']}s", flush=True)
    return res


def _anneal_chain(args):
    """One simulated-annealing / hill-climbing chain over Toeplitz parameters."""
    d, p0_list, n_steps, seed, lo, hi, diag_choices, T0, T1 = args
    rng = np.random.default_rng(seed)
    lo_m, hi_m = THRESH[d], MAXM[d]
    nparam = 2 * d - 1
    diag_choices = list(diag_choices)
    mask = np.arange(nparam) != d - 1

    def score(p):
        B = build_one(p, d)
        r = rmin_exact_fast(B)
        if r is None:
            return None
        return r["r_min"], r["M"], r["valid"], r["rho"], B

    # initial
    best_global = None
    results = []
    for p0 in p0_list:
        p = list(p0)
        r = score(p)
        if r is None or not (lo_m <= r[1] <= hi_m):
            continue
        cur = r
        for step in range(n_steps):
            T = T0 * (T1 / T0) ** (step / max(1, n_steps - 1))
            q = list(p)
            typ = rng.random()
            if typ < 0.72:
                k = int(rng.choice(np.nonzero(mask)[0]))
                q[k] += int(rng.choice([-1, 1]))
            elif typ < 0.86:
                k = int(rng.choice(np.nonzero(mask)[0]))
                q[k] += int(rng.choice([-2, 2]))
            else:
                k = d - 1
                if isinstance(diag_choices, list) and len(diag_choices) > 1:
                    q[k] = int(rng.choice(diag_choices))
                else:
                    q[k] += int(rng.choice([-1, 1]))
            rq = score(q)
            if rq is None or not (lo_m <= rq[1] <= hi_m):
                continue
            delta = rq[0] - cur[0]
            if delta >= 0 or rng.random() < np.exp(delta / max(T, 1e-9)):
                p = q
                cur = rq
                if best_global is None or (cur[2] and not best_global[2]) or \
                   ((cur[2] == best_global[2]) and (cur[0] > best_global[0] or
                    (cur[0] == best_global[0] and cur[1] > best_global[1]))):
                    best_global = {"r_min": float(cur[0]), "r_min_exact": str(cur[0]),
                                   "rho": cur[3], "M": cur[1], "valid": bool(cur[2]),
                                   "p": list(p)}
        results.append(best_global)
    # also local hill climb polish from best candidates in p_list
    results = [x for x in results if x is not None]
    results.sort(key=lambda x: (-(0 if x["valid"] else 1), -x["r_min"], -x["M"]))
    return results[:3]


def run_anneal(d, seed_ps, steps, seed, lo, hi, diag_choices, out,
               nproc=8, T0=0.05, T1=0.0005, tag=None):
    t0 = time.time()
    # distribute seeds across chains
    args = []
    for i in range(nproc):
        ss = seed_ps[i::nproc] if seed_ps else []
        if not ss:
            continue
        # each chain tries 1 seed per call but loops all p0 within; limit to 3 seeds each
        args.append((d, ss[:3], steps, seed + i, lo, hi, diag_choices, T0, T1))
    with Pool(nproc) as pool:
        res = pool.map(_anneal_chain, args)
    top = []
    for r in res:
        top = merge_top(top, r, 60)
    # exact verify
    for x in top:
        B = build_one(x["p"], d)
        rr = rmin_exact(B)
        assert rr is not None and rr["rho"] == x["rho"] and rr["M"] == x["M"]
        det = bareiss_det(B)
        assert abs(det) == x["M"]
        x["B"] = B
    outd = {"tag": tag, "family": "toeplitz_anneal", "d": d, "seed": seed,
            "steps": steps, "offdiag_range": [lo, hi], "diag_choices": list(diag_choices),
            "seconds": round(time.time() - t0, 2), "top": top}
    Path(out).write_text(json.dumps(outd, indent=1) + "\n")
    best = top[0] if top else None
    print(f"DONE anneal {tag}: d={d} best={best['r_min'] if best else None} "
          f"M={best['M'] if best else None} valid={best['valid'] if best else None}", flush=True)
    return outd


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "rand5"
    nproc = int(os.environ.get("NPROC", "8"))
    if stage == "rand5":
        run_random(5, 3, -2, 2, 400000, 101, HERE / "scan_toep5_d3.json", nproc=nproc, tag="toep5_d3_r2")
        run_random(5, [2, 3, 4], -2, 2, 400000, 102, HERE / "scan_toep5_d234.json", nproc=nproc, tag="toep5_d234_r2")
        run_random(5, 4, -3, 2, 400000, 103, HERE / "scan_toep5_d4.json", nproc=nproc, tag="toep5_d4_r3")
    elif stage == "rand6":
        run_random(6, 3, -2, 2, 400000, 201, HERE / "scan_toep6_d3.json", nproc=nproc, tag="toep6_d3_r2")
        run_random(6, [2, 3, 4], -2, 2, 400000, 202, HERE / "scan_toep6_d234.json", nproc=nproc, tag="toep6_d234_r2")
        run_random(6, 4, -3, 2, 400000, 203, HERE / "scan_toep6_d4.json", nproc=nproc, tag="toep6_d4_r3")
    elif stage == "rand7":
        run_random(7, 3, -2, 2, 400000, 301, HERE / "scan_toep7_d3.json", nproc=nproc, tag="toep7_d3_r2")
        run_random(7, [2, 3, 4], -2, 2, 400000, 302, HERE / "scan_toep7_d234.json", nproc=nproc, tag="toep7_d234_r2")
        run_random(7, 4, -3, 2, 400000, 303, HERE / "scan_toep7_d4.json", nproc=nproc, tag="toep7_d4_r3")
    elif stage == "half5":
        run_random(5, 3, -2, 2, 300000, 501, HERE / "half5_d3.json", nproc=nproc, keep=300, tag="half5_d3", mlo=184, mhi=200)
        run_random(5, [2, 3, 4], -2, 2, 300000, 502, HERE / "half5_d234.json", nproc=nproc, keep=300, tag="half5_d234", mlo=184, mhi=200)
        run_random(5, 4, -3, 2, 300000, 503, HERE / "half5_d4.json", nproc=nproc, keep=300, tag="half5_d4", mlo=184, mhi=200)
    elif stage == "half6":
        run_random(6, 3, -2, 2, 300000, 601, HERE / "half6_d3.json", nproc=nproc, keep=300, tag="half6_d3", mlo=599, mhi=666)
        run_random(6, [2, 3, 4], -2, 2, 300000, 602, HERE / "half6_d234.json", nproc=nproc, keep=300, tag="half6_d234", mlo=599, mhi=666)
        run_random(6, 4, -3, 2, 300000, 603, HERE / "half6_d4.json", nproc=nproc, keep=300, tag="half6_d4", mlo=599, mhi=666)
    elif stage == "half7":
        run_random(7, 3, -2, 2, 300000, 701, HERE / "half7_d3.json", nproc=nproc, keep=300, tag="half7_d3", mlo=1952, mhi=2212)
        run_random(7, [2, 3, 4], -2, 2, 300000, 702, HERE / "half7_d234.json", nproc=nproc, keep=300, tag="half7_d234", mlo=1952, mhi=2212)
        run_random(7, 4, -3, 2, 300000, 703, HERE / "half7_d4.json", nproc=nproc, keep=300, tag="half7_d4", mlo=1952, mhi=2212)
    else:  # "local" stage: anneal from top seeds of earlier scans
        import glob
        for d in (5, 6, 7):
            seed_ps = []
            for f in glob.glob(str(HERE / f"scan_toep{d}_*.json")):
                try:
                    o = json.loads(Path(f).read_text())
                    seed_ps += [x["p"] for x in o.get("top", [])[:20]]
                except Exception:
                    pass
            seed_ps = seed_ps[:64]
            run_anneal(d, seed_ps, 2000, 900 + d, -2, 2, [2, 3, 4, 5], HERE / f"anneal_toep{d}.json", nproc=nproc, tag=f"anneal{d}")
