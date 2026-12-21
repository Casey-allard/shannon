"""Direct full-torus Z7^9 twisted-phase mean-field BP decimation (bounded run).

N = 7^9 = 40,353,607 vertices.  Fields are float32 on the (7,)*9 periodic grid.
The hard-core soft-BP/TAP mean-field update is
    h_i <- lam - sum_{j in N(i)} log(1+exp(h_j))
where N(i) is the 3^9-1 open strong-product neighbourhood.  The sum is an
exact separable periodic 3^9 box convolution (9 rolling 3-point sums).
Twisted boundary conditions / phase tilt k0 in F7^9 enter as the character
chi_k0(x) = exp(2 pi i k0.x / 7): the initial field is h0 + amp*Re chi_k0
(and the complex phase theta = Im is recorded).  Decimation fixes selected
vertices to 1, removes their closed conflict neighbourhood from the available
set, and re-runs BP from the current field (batched decimation with re-runs).
Greedy repair/selection is exact: conflicts are removed by the same 3^9 cube.
"""
import sys, os, time, json, math, argparse
import numpy as np

P = 7
D = 9
N = P ** D
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'outputs')
POWERS = (P ** np.arange(D - 1, -1, -1)).astype(np.int64)   # C-order flat encoding

def conv_open(f):
    """sum over 3^9-1 open neighbours via separable periodic box sums."""
    s = f.copy()
    for ax in range(D):
        s = np.roll(s, 1, axis=ax) + s + np.roll(s, -1, axis=ax)
    return s - f

def phase_grid(k0):
    k0 = np.asarray(k0, dtype=np.int64) % P
    ph = np.zeros((P,) * D, dtype=np.uint8)
    for ax in range(D):
        shape = [1] * D
        shape[ax] = P
        contrib = ((np.arange(P, dtype=np.int64) * int(k0[ax])) % P).astype(np.uint8)
        ph = (ph + contrib.reshape(shape)) % P
    ang = (2 * math.pi / P) * ph.astype(np.float32)
    return np.cos(ang).astype(np.float32), np.sin(ang).astype(np.float32)

def run(k0, lam=12.6, amp=1.5, h0=-6.85, alpha=0.08, bp_iters=12,
        rounds=6, batch=4000, seed=0, log_extra=True, top_k=0):
    rng = np.random.default_rng(seed)
    t0 = time.time()
    h = np.full((P,) * D, h0, dtype=np.float32)
    if amp != 0.0:
        re, im = phase_grid(k0)
        h += (amp * re).astype(np.float32)
        del re, im
    if k0 is None or np.all(np.asarray(k0) % P == 0):
        h += rng.normal(0, 0.02, size=(P,) * D).astype(np.float32)
    available = np.ones(N, dtype=bool)
    hflat = h.reshape(-1)
    hist = []
    # precompute cube offsets for blocking
    offs = np.array(np.meshgrid(*([np.array([6, 0, 1], dtype=np.int16)] * D), indexing='ij')).reshape(D, -1).T
    offs = offs.astype(np.int16)   # (19683, 9) values 6,0,1 == -1,0,1 mod 7
    selected = []
    for it in range(bp_iters):
        f = np.logaddexp(np.float32(0.0), h)
        f[~available.reshape((P,) * D)] = 0.0
        s = conv_open(f)
        h[available.reshape((P,) * D)] = ((1 - alpha) * h + alpha * (lam - s)).reshape(-1)[available]
        h[~available.reshape((P,) * D)] = -30.0
        del f, s
        if it % 4 == 0 or it == bp_iters - 1:
            b = 1.0 / (1.0 + np.exp(-np.clip(hflat[available], -30, 30)))
            hist.append({"stage": "bp", "iter": it, "available": int(available.sum()),
                         "sum_belief": float(b.sum()), "max_h": float(hflat[available].max()) if available.any() else None,
                         "elapsed_s": round(time.time() - t0, 1)})
            print("bp iter", it, "avail", int(available.sum()), "sum_b", round(float(b.sum()), 1),
                  "max_h", round(float(hflat[available].max()), 2) if available.any() else None,
                  "t", hist[-1]["elapsed_s"], flush=True)
    # optional single BP-guided greedy decimation pass over the top-k beliefs
    if top_k > 0:
        avail_idx = np.flatnonzero(available)
        k = min(top_k, len(avail_idx))
        score = hflat[avail_idx]
        if k < len(avail_idx):
            top = avail_idx[np.argpartition(-score, k - 1)[:k]]
        else:
            top = avail_idx
        top = top[np.argsort(-hflat[top])]
        added = 0
        for v in top:
            v = int(v)
            if not available[v]:
                continue
            x = np.empty(D, dtype=np.int16)
            vv = v
            for ax in range(D - 1, -1, -1):
                x[ax] = vv % P
                vv //= P
            idx = (((x[None, :] + offs) % P).astype(np.int64) @ POWERS)
            available[idx] = False
            selected.append(v)
            added += 1
        hist.append({"stage": "greedy_top", "top_k": int(k), "added": added,
                     "selected": len(selected), "available": int(available.sum()),
                     "elapsed_s": round(time.time() - t0, 1)})
        print("greedy_top added", added, "selected", len(selected),
              "avail", int(available.sum()), "t", hist[-1]["elapsed_s"], flush=True)
    # decimation rounds with BP re-runs
    for r in range(rounds):
        avail_idx = np.flatnonzero(available)
        if len(avail_idx) == 0:
            break
        k = min(batch * 3, len(avail_idx))
        score = hflat[avail_idx]
        if k < len(avail_idx):
            top = avail_idx[np.argpartition(-score, k - 1)[:k]]
        else:
            top = avail_idx
        top = top[np.argsort(-hflat[top])]
        added = 0
        for v in top[:batch]:
            v = int(v)
            if not available[v]:
                continue
            # decode flat index (C-order base 7)
            x = np.empty(D, dtype=np.int16)
            vv = v
            for ax in range(D - 1, -1, -1):
                x[ax] = vv % P
                vv //= P
            idx = (((x[None, :] + offs) % P).astype(np.int64) @ POWERS)
            available[idx] = False
            selected.append(v)
            added += 1
        hflat[~available] = -30.0
        # BP re-run on remaining available set
        for it in range(3):
            f = np.logaddexp(np.float32(0.0), h)
            f[~available.reshape((P,) * D)] = 0.0
            s = conv_open(f)
            h[available.reshape((P,) * D)] = ((1 - alpha) * h + alpha * (lam - s)).reshape(-1)[available]
            h[~available.reshape((P,) * D)] = -30.0
            del f, s
        hist.append({"stage": "decimate", "round": r + 1, "added": added,
                     "selected": len(selected), "available": int(available.sum()),
                     "elapsed_s": round(time.time() - t0, 1)})
        print("round", r + 1, "added", added, "selected", len(selected),
              "avail", int(available.sum()), "t", hist[-1]["elapsed_s"], flush=True)
    # decode selected
    pts = np.empty((len(selected), D), dtype=np.int64)
    for j, v in enumerate(selected):
        vv = v
        for ax in range(D - 1, -1, -1):
            pts[j, ax] = vv % P
            vv //= P
    return pts, hist

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--k0", type=str, default="0,0,0,0,0,0,0,0,0")
    ap.add_argument("--lam", type=float, default=12.6)
    ap.add_argument("--amp", type=float, default=1.5)
    ap.add_argument("--bp-iters", type=int, default=12)
    ap.add_argument("--rounds", type=int, default=6)
    ap.add_argument("--batch", type=int, default=4000)
    ap.add_argument("--alpha", type=float, default=0.08)
    ap.add_argument("--tag", type=str, default="run")
    ap.add_argument("--top-k", type=int, default=0)
    args = ap.parse_args()
    k0 = [int(x) for x in args.k0.split(",")]
    pts, hist = run(k0, lam=args.lam, amp=args.amp, bp_iters=args.bp_iters,
                    rounds=args.rounds, batch=args.batch, alpha=args.alpha,
                    top_k=args.top_k)
    np.save(os.path.join(OUT, f"full_d9_{args.tag}_pts.npy"), pts)
    with open(os.path.join(OUT, f"full_d9_{args.tag}_hist.json"), "w") as f:
        json.dump({"k0": k0, "lam": args.lam, "amp": args.amp,
                   "bp_iters": args.bp_iters, "rounds": args.rounds,
                   "batch": args.batch, "alpha": args.alpha,
                   "M": int(len(pts)), "hist": hist}, f, indent=1)
    print("DONE", args.tag, "M", len(pts), flush=True)
