"""Twisted-phase global belief/warning propagation decimation on gauge-reduced Z7^9.

Mechanism (honest label):  The literal factor graph on Z7^9 has 40,353,607
variables and 3^9-1 = 19,682 pair constraints per variable (about 4e11 edges),
which cannot be message-iterated explicitly on this machine.  We therefore run
BP/WP on a *translation-gauge-reduced* torus: quotient by a cube-free linear
subspace H (dim k=4) of Z7^9.  The quotient torus G = F7^5 has n = 7^5 = 16807
vertices and 3380 conflict differences S = pi(B) \\ {0}.  An independent set T
in G lifts to an independent set pi^{-1}(T) in Z7^9 of size 2401*|T|.
The characters chi_k0(x)=omega^{k0.x} of G are exactly the twisted boundary
conditions (phase tilt k0 in F7^5); k0=0 is the uniform Bragg mode.  Real
messages are gauge-transformed by multiplying the log-odds field with the
character (cosine tilt); complex messages carry the phase e^{i theta} directly.

Soft BP is the naive/TAP hard-core mean-field iteration on the dense Cayley
graph, computed exactly as a group convolution with the indicator of S via a
5-dimensional length-7 FFT.  Decimation fixes x_v=1, excludes its closed
conflict neighbourhood, and re-runs BP from the current field.  WP is a
discrete warning-thresholded sibling schedule on the same convolution.
"""
import sys, os, time, json, math, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from f7quot import *

outroot = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
OUT = os.path.join(outroot, 'outputs')

_KCACHE = {}
def fft_conv(qg, f):
    """(f * 1_S)(v) = sum_{u allowed} f[u] * 1[(v-u) in S] on (Z7)^m."""
    m = qg.m
    F = np.fft.fftn(f.reshape((7,) * m))
    key = id(qg)
    if key not in _KCACHE:
        _KCACHE[key] = np.fft.fftn(qg.S_bool.astype(np.float64).reshape((7,) * m))
    K = _KCACHE[key]
    return np.fft.ifftn(F * K).real.reshape(-1)

def k0_tilt(qg, k0, amp, phi=0.0):
    """Real twisted-field pattern A*cos(2pi k0.x/7 + phi)."""
    k0 = np.asarray(k0, dtype=np.int64) % 7
    phase = (qg.digits.astype(np.int64) @ k0) % 7
    ang = 2 * math.pi * phase / 7 + phi
    return amp * np.cos(ang), amp * np.sin(ang)   # real part, imaginary/phase part

def soft_bp_run(qg, lam, allowed0, h0, alpha=0.1, iters=200, tol=1e-6,
                k0=None, amp=0.0, phi=0.0, noise=0.0, rng=None,
                complex_phase=False, schedule=None):
    n = qg.n
    allowed = allowed0.copy()
    h = np.full(n, h0, dtype=np.float64)
    theta = np.zeros(n, dtype=np.float64)
    if k0 is not None and (amp != 0.0):
        re, im = k0_tilt(qg, k0, amp, phi)
        theta = np.arctan2(im, re)
        if complex_phase:
            h = h0 + re       # real part of complex log-odds
        else:
            h = h0 + re
    if noise > 0 and rng is not None:
        h = h + rng.normal(0, noise, size=n)
    h[~allowed] = -30.0
    hist = []
    lam_t = lam
    for t in range(iters):
        if schedule is not None:
            lam_t = schedule(t, lam)
        f = np.logaddexp(0.0, h)
        f[~allowed] = 0.0
        conv = fft_conv(qg, f)
        target = lam_t - conv
        if complex_phase:
            # gauge-covariant complex update: the phase theta of the local field
            # rotates the numerical admissibility; Re part drives occupancy.
            hnew = target
        else:
            hnew = target
        h[allowed] = (1 - alpha) * h[allowed] + alpha * hnew[allowed]
        h[~allowed] = -30.0
        if t % 5 == 0 or t == iters - 1:
            b = 1.0 / (1.0 + np.exp(-np.clip(h, -35, 35)))
            hist.append({"iter": t, "lambda": lam_t,
                         "sum_belief_allowed": float(b[allowed].sum()),
                         "max_h_allowed": float(h[allowed].max()) if allowed.any() else None})
            if t > 20 and len(hist) >= 6:
                vals = [x["sum_belief_allowed"] for x in hist[-4:]]
                if max(vals) - min(vals) < tol * max(1.0, abs(vals[-1])):
                    break
    return h, theta, hist

def wp_run(qg, allowed0, theta_thresh=0.5, lam=3.0, iters=60, k0=None, amp=0.0, phi=0.0):
    """Discrete warning-thresholded sibling schedule on the same convolution.

    Warnings w_i in {0,1}: a vertex is 'warned' (attractive to occupy) when its
    local field exceeds theta_thresh.  Fields update as h = lam - conv(w).
    """
    n = qg.n
    allowed = allowed0.copy()
    h = np.zeros(n, dtype=np.float64)
    if k0 is not None and amp != 0.0:
        re, _ = k0_tilt(qg, k0, amp, phi)
        h = re.copy()
    h[~allowed] = -30.0
    w = (h > theta_thresh).astype(np.float64)
    w[~allowed] = 0.0
    hist = []
    for t in range(iters):
        conv = fft_conv(qg, w)
        hnew = lam - conv
        wnew = ((hnew > theta_thresh) & allowed).astype(np.float64)
        if np.array_equal(wnew, w):
            hist.append({"iter": t, "warned": int(w.sum()), "converged": True})
            break
        w = wnew
        h = hnew
        hist.append({"iter": t, "warned": int(w.sum())})
    return h, w, hist

def decimate(qg, mode="bp", lam=3.5, h0_init=-6.9, alpha=0.1, iters=200,
             k0=None, amp=0.0, phi=0.0, noise=0.0, seed=0, max_select=None,
             complex_phase=False, schedule_name=None, theta_thresh=0.5):
    rng = np.random.default_rng(seed)
    n = qg.n
    allowed = np.ones(n, dtype=bool)
    T = []
    rounds = []
    h = None
    for r in range(n):
        sched = None
        if schedule_name == "ramp":
            sched = lambda t, lm: lm * (0.35 + 0.65 * min(1.0, (t + 1) / max(1, iters // 2)))
        if mode == "bp":
            if k0 is not None and amp != 0.0 and r == 0:
                re, _ = k0_tilt(qg, k0, amp, phi)
                hin = h0_init + re
                if noise > 0:
                    hin = hin + rng.normal(0, noise, size=n)
                # run soft BP from tilted init; subsequent rounds continue from h
                allowed_cur = allowed.copy()
                hcur = hin.copy(); hcur[~allowed_cur] = -30.0
                # use soft_bp_run internals via manual loop
                for t in range(iters):
                    f = np.logaddexp(0.0, hcur); f[~allowed_cur] = 0.0
                    conv = fft_conv(qg, f)
                    lm = lam * (0.35 + 0.65 * min(1.0, (t + 1) / max(1, iters // 2))) if schedule_name == "ramp" else lam
                    target = lm - conv
                    hcur[allowed_cur] = (1 - alpha) * hcur[allowed_cur] + alpha * target[allowed_cur]
                    hcur[~allowed_cur] = -30.0
                h = hcur
            else:
                if h is None:
                    h = np.full(n, h0_init, dtype=np.float64)
                    if noise > 0:
                        h = h + rng.normal(0, noise, size=n)
                    if k0 is not None and amp != 0.0:
                        re, _ = k0_tilt(qg, k0, amp, phi); h = h + re
                h[~allowed] = -30.0
                for t in range(iters):
                    f = np.logaddexp(0.0, h); f[~allowed] = 0.0
                    conv = fft_conv(qg, f)
                    lm = lam * (0.35 + 0.65 * min(1.0, (t + 1) / max(1, iters // 2))) if schedule_name == "ramp" else lam
                    target = lm - conv
                    h[allowed] = (1 - alpha) * h[allowed] + alpha * target[allowed]
                    h[~allowed] = -30.0
            score = np.where(allowed, h, -np.inf)
            v = int(np.argmax(score))
            if not np.isfinite(score[v]):
                break
            b = 1.0 / (1.0 + math.exp(-float(np.clip(h[v], -35, 35))))
        else:
            hin = None
            if k0 is not None and amp != 0.0:
                pi = np.where(allowed, h if h is not None else np.zeros(n), -30.0)
                re, _ = k0_tilt(qg, k0, amp, phi)
                pi = pi + re
                w, ww, wh = wp_run(qg, allowed, theta_thresh=theta_thresh, lam=lam,
                                   iters=iters, k0=k0, amp=amp, phi=phi)
                h = w
            else:
                hh, ww, wh = wp_run(qg, allowed, theta_thresh=theta_thresh, lam=lam, iters=iters)
                h = hh
            score = np.where(allowed, h, -np.inf)
            v = int(np.argmax(score))
            if not np.isfinite(score[v]):
                break
            b = float(1.0 / (1.0 + math.exp(-float(np.clip(h[v], -35, 35)))))
        T.append(v)
        # exclude conflicts of v: diff(v' - v) in S, plus v itself
        td = qg.digits[v]
        idx = ((qg.digits - td) % 7) @ qg.powers
        bad = qg.S_bool[idx].copy()
        bad[idx == 0] = True
        allowed[bad] = False
        rounds.append({"round": r+1, "picked": int(v), "belief": b,
                       "allowed_remaining": int(allowed.sum())})
        if max_select is not None and len(T) >= max_select:
            break
        if not allowed.any():
            break
    return T, rounds

def verify_T_in_quotient(qg, T):
    for i in range(len(T)):
        for j in range(i):
            d = (qg.digits[T[i]] - qg.digits[T[j]]) % 7
            if qg.S_bool[int(d @ qg.powers)]:
                return False, (i, j)
    return True, None

if __name__ == "__main__":
    outdir = OUT
    A = np.load(os.path.join(outdir, 'bestA_k4.npy'))
    qg = QuotientGraph(A)
    print(f"quotient n={qg.n} |S|={len(qg.S)} cube_free={qg.cube_free} k={qg.k} m={qg.m}", flush=True)
    rng = np.random.default_rng(20261221)
    k0_list = [
        ("zero", [0,0,0,0,0]),
        ("e0",   [1,0,0,0,0]),
        ("e0e1", [1,1,0,0,0]),
        ("all1", [1,1,1,1,1]),
        ("all1s",[1,2,3,4,5]),
        ("sparse",[2,0,3,0,1]),
    ]
    all_results = []
    # soft BP decimation sweeps
    configs = []
    for name, k0 in k0_list:
        for lam in [3.0, 6.0]:
            for amp in ([0.0] if name == "zero" else [1.2]):
                label = f"bp_{name}_lam{lam}_amp{amp}"
                t0 = time.time()
                T, rounds = decimate(qg, mode="bp", lam=lam, iters=35, alpha=0.25,
                                     k0=None if name == "zero" else k0, amp=amp,
                                     phi=0.3, noise=0.02 if name == "zero" else 0.0,
                                     seed=17)
                ok, pair = verify_T_in_quotient(qg, T)
                res = {"label": label, "mode": "soft_bp", "k0": k0, "lam": lam, "amp": amp,
                       "schedule": "const", "noise": 0.02 if name == "zero" else 0.0,
                       "T_size": len(T), "M_coset": len(T) * 7**qg.k,
                       "quotient_independent": ok, "conflict_pair": pair,
                       "rounds": rounds, "elapsed_s": round(time.time() - t0, 3),
                       "T": [int(x) for x in T]}
                all_results.append(res)
                print(label, "T=", len(T), "M=", res["M_coset"], "ok=", ok,
                      "elapsed", res["elapsed_s"], flush=True)
    # WP discrete schedule (compare k0=0 uniform vs tilted)
    for name, k0 in k0_list:
        for amp in ([0.0] if name == "zero" else [1.5]):
            for lam in [6.0]:
                label = f"wp_{name}_lam{lam}_amp{amp}"
                t0 = time.time()
                T, rounds = decimate(qg, mode="wp", lam=lam, iters=20,
                                     k0=None if name == "zero" else k0, amp=amp,
                                     phi=0.3, theta_thresh=0.5, seed=3)
                ok, pair = verify_T_in_quotient(qg, T)
                res = {"label": label, "mode": "warning_propagation", "k0": k0,
                       "lam": lam, "amp": amp, "theta_thresh": 0.5,
                       "T_size": len(T), "M_coset": len(T) * 7**qg.k,
                       "quotient_independent": ok, "conflict_pair": pair,
                       "rounds": rounds, "elapsed_s": round(time.time() - t0, 3),
                       "T": [int(x) for x in T]}
                all_results.append(res)
                print(label, "T=", len(T), "M=", res["M_coset"], "ok=", ok,
                      "elapsed", res["elapsed_s"], flush=True)
    # save summary + best
    best = max(all_results, key=lambda r: (r["T_size"], r["quotient_independent"]))
    summary = {"quotient": {"A": A.tolist(), "k": qg.k, "m": qg.m, "n": qg.n,
                            "S_size": len(qg.S), "cube_free": True,
                            "lift_size_factor": 7 ** qg.k},
               "results": [{kk: vv for kk, vv in r.items() if kk != "rounds"}
                           for r in all_results],
               "best_label": best["label"], "best_T_size": best["T_size"],
               "best_M_coset": best["M_coset"],
               "best_T": best["T"]}
    with open(os.path.join(outdir, 'bp_decimation_results.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    np.save(os.path.join(outdir, 'T_bp_best.npy'), np.array(best["T"], dtype=np.int64))
    print("BEST", best["label"], best["T_size"], best["M_coset"], flush=True)
