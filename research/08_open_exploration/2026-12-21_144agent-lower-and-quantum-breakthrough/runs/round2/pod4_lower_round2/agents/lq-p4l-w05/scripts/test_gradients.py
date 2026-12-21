#!/usr/bin/env python3
"""test_gradients.py -- finite-difference validation of the analytic gradients
in searchlib.py for the exact-sum general POVM parametrisation and for the
frame-exact rank-one parametrisation.  Deterministic; exits 0 iff all checks
are within tolerance.
"""
import os
import sys
import json
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import searchlib as sl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)


def check_povm(r, real, seed=0, ncheck=16, eps=1e-6):
    rng = np.random.default_rng(seed)
    params = sl.POVMParams(11, r, real=real)
    L = params.random_L(rng, scale=0.4)
    lam = rng.uniform(0.5, 1.5, size=r)
    lam = lam / lam.sum()
    p = params.pack(L, lam)
    fun = lambda q: sl.povm_obj_grad(q, params, need_grad=True)
    t0 = time.time()
    res = sl.batch_grad_check(fun, p, ncheck=ncheck, eps=eps, seed=seed + 1)
    res.update({"param": "povm_exact_sum", "r": r, "real": real, "len_p": int(len(p)),
                "seconds": round(time.time() - t0, 2)})
    return res


def check_frame(r, real, seed=0, ncheck=16, eps=1e-6):
    rng = np.random.default_rng(seed)
    m = 11
    if real:
        Q = [rng.normal(size=(sl.NV, r)) for _ in range(m)]
    else:
        Q = [rng.normal(size=(sl.NV, r)) + 1j * rng.normal(size=(sl.NV, r)) for _ in range(m)]
    Q = [sl.orthonormalize(q) for q in Q]
    lam = rng.uniform(0.5, 1.5, size=r)
    lam = lam / np.linalg.norm(lam)

    def fun(p):
        # p: [Q real/imag all; lam]
        k = 0
        Qs = []
        for i in range(m):
            n = sl.NV * r
            if real:
                q = p[k:k + n].reshape(sl.NV, r)
                k += n
            else:
                qr = p[k:k + n].reshape(sl.NV, r); k += n
                qi = p[k:k + n].reshape(sl.NV, r); k += n
                q = qr + 1j * qi
            Qs.append(q)
        lamv = p[k:k + r]
        Fo, Gw = sl.frame_objective([Qs[i] * lamv[None, :] for i in range(m)], need_grad=True)
        grad = []
        for i in range(m):
            Graw = Gw[i] * lamv[None, :]
            if real:
                grad.append((2.0 * np.real(Graw)).ravel())
            else:
                grad.append((2.0 * np.real(Graw)).ravel())
                grad.append((2.0 * np.imag(Graw)).ravel())
        _, _, gl = sl.frame_obj_grad(Qs, lamv, need_grad=True)
        grad.append(gl)
        return Fo, np.concatenate(grad)

    p = []
    for i in range(m):
        if real:
            p.append(np.real(Q[i]).ravel())
        else:
            p.append(np.real(Q[i]).ravel())
            p.append(np.imag(Q[i]).ravel())
    p.append(lam)
    p = np.concatenate(p)
    t0 = time.time()
    res = sl.batch_grad_check(fun, p, ncheck=ncheck, eps=eps, seed=seed + 2)
    res.update({"param": "frame_rank_one", "r": r, "real": real, "len_p": int(len(p)),
                "seconds": round(time.time() - t0, 2)})
    return res


def main():
    out = {"checks": []}
    ok = True
    for r, real, seed in [(2, False, 11), (2, True, 12), (3, False, 13), (3, True, 14), (4, False, 15)]:
        rec = check_povm(r, real, seed=seed)
        out["checks"].append(rec)
        print("POVM r=%d real=%s max_abs=%.3e max_rel=%.3e (%.1fs)" %
              (r, real, rec["max_abs_err"], rec["max_rel_err"], rec["seconds"]), flush=True)
        if rec["max_rel_err"] > 5e-4 and rec["max_abs_err"] > 5e-4:
            ok = False
    for r, real, seed in [(2, False, 21), (2, True, 22), (3, False, 23), (3, True, 24)]:
        rec = check_frame(r, real, seed=seed)
        out["checks"].append(rec)
        print("FRAME r=%d real=%s max_abs=%.3e max_rel=%.3e (%.1fs)" %
              (r, real, rec["max_abs_err"], rec["max_rel_err"], rec["seconds"]), flush=True)
        if rec["max_rel_err"] > 5e-4 and rec["max_abs_err"] > 5e-4:
            ok = False
    out["all_ok"] = bool(ok)
    with open(os.path.join(OUT, "gradient_checks.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("ALL_OK", ok, flush=True)
    if not ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
