#!/usr/bin/env python3
"""One bounded d=11 (r=11 local dimension) search run on C7^2, m=11.

Block-frame ansatz  beta_i^u = (W_i^u)^* W_i^u,  W_i = Q_i diag(lam),
Q_i in C^{(49 K) x 11}, Q_i^* Q_i = I_11, lam = sqrt(softmax(theta)).
K = factor rank s in 2..11 (K=1 is rank-one-per-site projective frames;
K=11 is complete for general PSD ensembles at Schmidt rank 11).

Minimises either Fo (trace objective) or F2 (squared Frobenius residual)
by analytic-gradient Adam on the product of Stiefel manifolds x R^11
(polar retraction).  Saves arrays + record and authoritative
common.verify_ensemble residuals.  No <1e-12 claim unless verified.
"""
from __future__ import annotations
import argparse, hashlib, json, math, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
ARR = OUT / "arrays"
LOG = OUT / "logs"
REC = LOG / "records"
for d in (ARR, LOG, REC, OUT / "summaries"):
    d.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HERE))
import d11lib as d11

PRIOR2 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_lower_round2")
PRIOR1 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod4_quantum_alpha/lower/agents")
INDEP = np.array([0, 2, 12, 15, 17, 26, 29, 31, 41, 46], dtype=int)


def classical_m10_K(K, lam_eps=0.01):
    """Exact feasible m=10 block-frame point in C^{(49K)x11} frame-exact form
    (rank-10 rho, all K blocks replicas); returns Q10 (10,NV,K,11), theta10."""
    r = 11
    W = np.zeros((10, d11.NV, r), dtype=np.complex128)
    for i in range(10):
        for j in range(r):
            W[i, int(INDEP[(i + j) % 10]), j] = 1.0 / math.sqrt(r)
    rho = W[0].conj().T @ W[0]
    ev, V = np.linalg.eigh(rho)
    ev = np.maximum(ev, 0.0)
    lam = np.sqrt(ev)
    pos = ev > 1e-12
    # use e_47 (not in INDEP) as deterministic completion direction
    u_comp = 47
    Q10 = np.zeros((10, d11.NV, K, r), dtype=np.complex128)
    for i in range(10):
        Qi = np.zeros((d11.NV, r), dtype=np.complex128)
        Qi[:, pos] = (W[i] @ V[:, pos]) / lam[None, pos]
        Qi[u_comp, ~pos] = 1.0
        for k in range(K):
            Q10[i, :, k, :] = Qi / math.sqrt(K)
    # frame operator check
    Qf = Q10.reshape(10, -1, r)
    G = Qf.conj().transpose(0, 2, 1) @ Qf
    assert float(np.max(np.abs(G - np.eye(r)))) < 1e-12
    lam10 = lam.copy()
    z = lam10 <= 1e-12
    lam10[z] = lam_eps
    lam10 = lam10 / np.linalg.norm(lam10)
    # NOTE: after changing zero eigenvalue to eps, W10 = Q10 diag(lam10)
    # has a small nonzero 11th beta; exact m10 calibration uses eps=0.
    return Q10, lam10, lam


def dft_block_49(rng, r=11):
    u = np.arange(d11.NV)
    F = np.exp(2j * np.pi * np.outer(u, np.arange(d11.NV)) / d11.NV) / math.sqrt(d11.NV)
    cols = rng.choice(d11.NV, size=r, replace=False)
    ph = np.exp(2j * np.pi * rng.uniform(size=r))
    return F[:, cols] * ph[None, :]


def make_init(init, K, seed):
    rng = np.random.default_rng(int(seed))
    m, NV, r = 11, d11.NV, 11
    if init == "haar":
        Q = d11.random_Q(m, K, r, seed=seed)
        th = rng.normal(scale=0.3, size=r)
        return Q, th
    if init == "real":
        Q = d11.random_Q(m, K, r, seed=seed, real=True)
        th = rng.normal(scale=0.3, size=r)
        return Q, th
    if init == "basis_orth":
        f = rng.integers(0, r, size=NV)
        Q = np.zeros((m, NV, K, r), dtype=np.complex128)
        for i in range(m):
            dirs = np.array([(f[u] + i) % r for u in range(NV)])
            counts = np.bincount(dirs, minlength=r).astype(float)
            Qi = np.zeros((NV, r), dtype=np.complex128)
            for u in range(NV):
                a = dirs[u]
                if counts[a] > 0:
                    Qi[u, a] = 1.0 / math.sqrt(counts[a])
            for k in range(K):
                Q[i, :, k, :] = Qi / math.sqrt(K)
        return d11.polar_columns(Q), np.zeros(r)
    if init in ("dft", "clock"):
        Q = np.zeros((m, NV, K, r), dtype=np.complex128)
        if init == "dft":
            for i in range(m):
                for k in range(K):
                    Q[i, :, k, :] = dft_block_49(rng)
        else:
            Q0 = np.zeros((m, K, NV, r), dtype=np.complex128)
            for i in range(m):
                for k in range(K):
                    Z = rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r))
                    Uu, sv, Vh = np.linalg.svd(Z, full_matrices=False)
                    Q0[i, k] = Uu @ Vh
            p = rng.integers(0, 7, size=(m, K))
            q = rng.integers(0, 7, size=(m, K))
            for i in range(m):
                for k in range(K):
                    ph = np.array([np.exp(2j * np.pi * ((p[i, k] * a + q[i, k] * b) % 7) / 7.0)
                                   for (a, b) in d11.c7sq.VERT])
                    Q[i, :, k, :] = ph[:, None] * Q0[i, k]
        return d11.polar_columns(Q), rng.normal(scale=0.2, size=r)
    if init == "theta":
        with np.load(ARR / "theta_seed_vectors.npz") as z:
            V11 = np.asarray(z["V11"], dtype=np.complex128)
        p = rng.integers(0, 7, size=(m, K))
        q = rng.integers(0, 7, size=(m, K))
        Q = np.zeros((m, NV, K, r), dtype=np.complex128)
        for i in range(m):
            for k in range(K):
                ph = np.array([np.exp(2j * np.pi * ((p[i, k] * a + q[i, k] * b) % 7) / 7.0)
                               for (a, b) in d11.c7sq.VERT])
                Q[i, :, k, :] = ph[:, None] * V11
        return d11.polar_columns(Q), np.zeros(r)
    if init in ("m10_random", "m10_dft", "m10_dup"):
        Q10, lam10, _ = classical_m10_K(K)
        if init == "m10_random":
            Q11 = d11.random_Q(1, K, r, seed=seed + 777)[0]
        elif init == "m10_dft":
            Z = np.zeros((1, NV, K, r), dtype=np.complex128)
            for k in range(K):
                Z[0, :, k, :] = dft_block_49(rng)
            Q11 = d11.polar_columns(Z)[0]
        else:
            Q11 = Q10[0].copy()
        Q = np.concatenate([Q10, Q11[None]], axis=0)
        th = d11.theta_from_lam(lam10)
        return Q, th
    if init in ("w07frame", "w01frame"):
        if K != 1:
            raise ValueError("frame seed only for K=1")
        if init == "w07frame":
            p = PRIOR1 / "lq-p4l-w07/outputs/frame_best/best_frame_r11.npz"
        else:
            p = PRIOR1 / "lq-p4l-w01/outputs/best_frames/r11_best.npz"
        with np.load(p) as z:
            Qraw = np.asarray(z["Q"], dtype=np.complex128)
            lam = np.asarray(z["lam"], dtype=np.float64)
        Q = Qraw.reshape(11, NV, 1, r)
        # normalise Q columns exactly
        Q = d11.polar_columns(Q)
        lam = lam / np.linalg.norm(lam)
        return Q, d11.theta_from_lam(lam)
    if init in ("w08", "w07psd"):
        if init == "w08":
            p = PRIOR2 / "agents/lq-p4l-w08/outputs/improved/w07_r11_s2.npz"
        else:
            p = PRIOR1 / "lq-p4l-w07/outputs/psd_best/best_psd_r11_s2.npz"
        with np.load(p) as z:
            if init == "w08":
                rho = np.asarray(z["rho"], dtype=np.complex128)
                b = np.asarray(z["betas"], dtype=np.complex128)
            else:
                Y = np.asarray(z["Y"], dtype=np.complex128)
                L = np.asarray(z["L"], dtype=np.complex128)
                A = np.einsum("iuab,iucb->iuac", Y, Y.conj())
                b = np.einsum("ab,iubc,cd->iuad", L, A, L.conj().T)
                rho = z["rho"].astype(np.complex128)
        Q, th, err = d11.embed_factor_betas(rho, b, K, r=r)
        return Q, th
    if init.startswith("lift:"):
        parts = init.split(":")
        tag = parts[1]
        eps = float(parts[2]) if len(parts) > 2 else 0.01
        with np.load(ARR / (tag + ".npz")) as z:
            Qold = np.asarray(z["Q"], dtype=np.complex128)
            th = np.asarray(z["theta"], dtype=np.float64)
        Kold = Qold.shape[2]
        if K < Kold:
            raise ValueError("lift target K must be >= source K")
        Q = np.zeros((11, NV, K, r), dtype=np.complex128)
        Q[:, :, :Kold, :] = Qold
        if K > Kold:
            Z = rng.normal(size=(11, NV, K - Kold, r)) + 1j * rng.normal(size=(11, NV, K - Kold, r))
            Q[:, :, Kold:, :] = eps * Z
        return d11.polar_columns(Q), th
    if init.startswith("warm:"):
        tag = init[len("warm:"):]
        with np.load(ARR / (tag + ".npz")) as z:
            Q = np.asarray(z["Q"], dtype=np.complex128)
            th = np.asarray(z["theta"], dtype=np.float64)
        return Q, th
    if init.startswith("prior_r"):
        r0 = int(init[len("prior_r"):])
        scan = json.loads((OUT / "summaries/prior_scan.json").read_text())["best_per_r"]
        p = scan[str(r0)]["path"] if str(r0) in scan else None
        if p is None:
            raise ValueError("no prior for r")
        with np.load(p) as z:
            rho = np.asarray(z["rho"], dtype=np.complex128)
            b = np.asarray(z["betas"], dtype=np.complex128)
        if r0 < 11:
            pad = 11 - r0
            delta = 0.01
            rho_pad = np.zeros((11, 11), dtype=np.complex128)
            rho_pad[:r0, :r0] = rho
            for a in range(pad):
                rho_pad[r0 + a, r0 + a] = delta / pad
            B = np.zeros((11, d11.NV, 11, 11), dtype=np.complex128)
            B[:, :, :r0, :r0] = b
            for a in range(pad):
                for i in range(11):
                    B[i, :, r0 + a, r0 + a] = (delta / pad) / d11.NV
            rho_pad /= (1.0 + delta)
            B /= (1.0 + delta)
            rho, b = rho_pad, B
        Q, th, err = d11.embed_factor_betas(rho, b, K, r=11)
        return Q, th
    raise ValueError("unknown init " + init)


def run(cfg):
    tag = cfg["tag"]
    K = int(cfg["K"])
    obj = cfg["obj"]
    init = cfg["init"]
    seed = int(cfg["seed"])
    steps = int(cfg["steps"])
    lr = float(cfg.get("lr", 0.02))
    lr_final = float(cfg.get("lr_final_ratio", 0.02))
    t0 = time.time()
    Q0, th0 = make_init(init, K, seed)
    # initial diagnostics
    lam0 = np.sqrt(d11.softmax(th0))
    rho0, T0 = d11.betas_from_Q(Q0, lam0)
    Fo0 = d11.objective_only(Q0, th0, objective="Fo")
    F20 = d11.objective_only(Q0, th0, objective="F2")
    res = d11.adam_optimize(Q0, th0, objective=obj, steps=steps, lr=lr,
                            lr_final_ratio=lr_final)
    Q = res["Q"]
    th = res["theta"]
    lam = np.sqrt(d11.softmax(th))
    rho, T = d11.betas_from_Q(Q, lam)
    Fo = d11.objective_only(Q, th, objective="Fo")
    F2 = d11.objective_only(Q, th, objective="F2")
    v = d11.c7sq.verify_ensemble(rho, T, tol=1e-12)
    # save arrays
    npz = ARR / (tag + ".npz")
    np.savez(npz, Q=Q.astype(np.complex128), theta=th.astype(np.float64),
             lam=lam.astype(np.float64), rho=rho.astype(np.complex128),
             betas=T.astype(np.complex128))
    def h(a):
        c = np.ascontiguousarray(a)
        return {"shape": list(c.shape), "dtype": str(c.dtype),
                "sha256": hashlib.sha256(c.tobytes()).hexdigest()}
    rec = {
        "tag": tag, "K": K, "obj": obj, "init": init, "seed": seed,
        "steps": steps, "lr": lr, "lr_final_ratio": lr_final,
        "time_sec": round(time.time() - t0, 2),
        "Fo_init": float(Fo0), "F2_init": float(F20),
        "init_cross": float(d11.true_frob2_from_T(T0)[1]),
        "Fo": float(Fo), "F2": float(F2),
        "best_obj_value": float(res["best_val"]),
        "residual_metric": v["residual_metric"],
        "cross_product_fro_max": v["cross_product_fro_max"],
        "sum_residual": v["sum_residual"],
        "min_eig_beta": v["min_eig_beta"],
        "min_eig_rho": v["min_eig_rho"],
        "hermiticity_beta_max": v["hermiticity_beta_max"],
        "hermiticity_rho": v["hermiticity_rho"],
        "trace_rho": float(np.trace(rho).real),
        "feasible_numeric_1e-12": bool(v["feasible_numeric_1e-12"]),
        "lam_min": float(lam.min()), "lam_max": float(lam.max()),
        "Q_orth_err": float(np.max(np.abs(
            (Q.reshape(11, -1, 11).conj().transpose(0, 2, 1) @ Q.reshape(11, -1, 11))
            - np.eye(11)[None]))),
        "npz": str(npz.relative_to(AGENT)),
        "arrays": {"Q": h(Q), "theta": h(th), "rho": h(rho), "betas": h(T)},
    }
    recpath = REC / (tag + ".json")
    tmp = recpath.with_suffix(".json.tmp")
    with open(tmp, "w") as f:
        json.dump(rec, f, indent=1)
    tmp.replace(recpath)
    print("DONE", tag, "res=%.4e" % rec["residual_metric"], "Fo=%.4e" % Fo,
          "F2=%.4e" % F2, "t=%.1fs" % rec["time_sec"], flush=True)
    return rec


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--K", type=int, required=True)
    ap.add_argument("--obj", default="Fo", choices=["Fo", "F2"])
    ap.add_argument("--init", required=True)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--lr", type=float, default=0.02)
    ap.add_argument("--lr-final-ratio", type=float, default=0.02)
    a = ap.parse_args()
    cfg = {k: getattr(a, k.replace("-", "_")) for k in (
        "tag", "K", "obj", "init", "seed", "steps", "lr")}
    cfg["lr_final_ratio"] = a.lr_final_ratio
    run(cfg)
