#!/usr/bin/env python3
"""Exploratory random sampling of local clique configurations.

Temporary exploration script (seat lq-p4u-w07). Not the final deliverable.
"""
from __future__ import annotations
import math, json
import numpy as np

SEED = 20261221
rng = np.random.default_rng(SEED)


def crand(shape):
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2.0)


def herm(A):
    return (A + A.conj().T) / 2.0


def psd_sqrt(A):
    w, V = np.linalg.eigh(herm(A))
    w = np.clip(w.real, 0.0, None)
    return (V * np.sqrt(w)[None, :]) @ V.conj().T


def rand_unitary(d):
    Z = crand((d, d))
    Q, R = np.linalg.qr(Z)
    diag = np.diag(R)
    ph = np.ones(d, dtype=complex)
    nz = np.abs(diag) > 0
    ph[nz] = diag[nz] / np.abs(diag[nz])
    return Q * ph.conj()[None, :]


def random_contraction(d, mode="random"):
    U = rand_unitary(d)
    if mode == "proj":
        # random projection: eigenvalues 0 or 1
        ev = (rng.random(d) < rng.random()).astype(float)
        if ev.sum() == 0:
            ev[rng.integers(d)] = 1.0
    elif mode == "nearI":
        ev = rng.uniform(0.85, 1.0, d)
    elif mode == "near0":
        ev = rng.uniform(0.0, 0.15, d)
    elif mode == "binary":
        ev = (rng.random(d) < 0.5).astype(float)
        if ev.sum() == 0:
            ev[rng.integers(d)] = 1.0
    else:
        ev = rng.random(d)
    return (U * ev[None, :]) @ U.conj().T


def sample_local(dim=None, mode=None):
    if dim is None:
        dim = int(rng.integers(2, 6))
    # random H with trace 1; mix full-rank and near-rank1
    X = crand((dim, dim))
    H = X @ X.conj().T
    if rng.random() < 0.25:
        # sharpen spectrum
        w, V = np.linalg.eigh(H)
        w = w ** rng.uniform(1.5, 4.0)
        H = (V * w[None, :]) @ V.conj().T
    H = herm(H / np.trace(H).real)
    U = rand_unitary(dim)
    # choose some orthogonal blocks: random partition using a random permutation
    k = int(rng.integers(1, dim + 1))
    perm = rng.permutation(dim)
    cuts = sorted(rng.choice(np.arange(1, dim), size=k - 1, replace=False)) if k > 1 else []
    groups = [list(map(int, g)) for g in np.split(perm, cuts)]
    As = []
    for g in groups:
        gc = [j for j in range(dim) if j not in g]
        V = U[:, g]
        if gc:
            Vp = U[:, gc]
            Hpp = V.conj().T @ H @ V
            Hcc = Vp.conj().T @ H @ Vp
            Hpc = V.conj().T @ H @ Vp
            Hcp = Vp.conj().T @ H @ V
            S = Hpp - Hpc @ np.linalg.pinv(Hcc, rcond=1e-13) @ Hcp
        else:
            S = V.conj().T @ H @ V
        S = herm(S)
        w, W = np.linalg.eigh(S)
        w = np.clip(w.real, 0.0, None)
        sqS = (W * np.sqrt(w)[None, :]) @ W.conj().T
        m = mode or rng.choice(["random", "proj", "nearI", "near0", "binary"])
        E = random_contraction(len(g), m)
        A = V @ sqS @ E @ sqS @ V.conj().T
        As.append(herm(A))
    return H, As


def quant(H, As):
    B = sum(As) if As else np.zeros_like(H)
    H = herm(H); B = herm(B)
    R = herm(H - B)
    evR = np.linalg.eigvalsh(R)
    p = float(np.sum(evR[evR > 0]))
    q = float(np.sum(-evR[evR < 0]))
    d = float(np.trace(R).real)
    t = float(np.trace(B).real)
    Hh = psd_sqrt(H); Bh = psd_sqrt(B)
    psi = float(np.linalg.norm(Hh - Bh, "fro") ** 2)
    F = float(np.trace(Hh @ Bh).real)
    rho = float(np.trace(H @ H).real)
    s = float(np.trace(H @ B).real)
    u = float(np.trace(B @ B).real)
    normR = float(np.sum(np.abs(evR)))
    return dict(d=d, t=t, p=p, q=q, normR=normR, psi=psi, F=F,
                rho=rho, s=s, u=u, F2=F * F)


if __name__ == "__main__":
    N = 20000
    stats = {}
    keys = ["d", "t", "p", "q", "psi", "F", "rho", "s", "u"]
    mins = {k: 1e30 for k in keys}; maxs = {k: -1e30 for k in keys}
    # candidate inequalities: value = LHS - RHS; violation if > tol
    cand = {
        "psi-d <=0": lambda z: z["psi"] - z["d"],
        "psi-normR <=0": lambda z: z["psi"] - z["normR"],
        "psi - normR^2/(1+sqrt(t))^2 >=0": lambda z: z["normR"]**2 / (1 + math.sqrt(max(z["t"], 0)))**2 - z["psi"],
        "p-1 <=0": lambda z: z["p"] - 1.0,
        "q-t <=0": lambda z: z["q"] - z["t"],
        "normR-(2-d) <=0": lambda z: z["normR"] - (2 - z["d"]),
        "d - psi >=0": lambda z: z["d"] - z["psi"],
        "F - sqrt(t) <=0": lambda z: z["F"] - math.sqrt(max(z["t"], 0)),
        "t - F <=0": lambda z: z["t"] - z["F"],
        "F^2 - s >=0": lambda z: z["s"] - z["F"]**2,
        "rho - s >=0": lambda z: z["s"] - z["rho"],
        "s - u >=0": lambda z: z["u"] - z["s"],
        "u - t^2/dim?": lambda z: 0.0,
        "psi - (1-sqrt(t))^2 >=0": lambda z: (1 - math.sqrt(max(z["t"], 0)))**2 - z["psi"],
        "F^2 - t >=0": lambda z: z["F"]**2 - z["t"],
        "F - t - (d-psi)/2 ~ 0": lambda z: z["F"] - z["t"] - (z["d"] - z["psi"]) / 2,
        "p-q - psi >=0": lambda z: z["port"] if False else z["d"] - z["psi"],
    }
    viol = {k: {"max": -1e30, "count": 0, "worst": None} for k in cand}
    ratio = {k: {"min": 1e30, "max": -1e30} for k in ["p/q", "F/sqrt(t)", "psi/d", "psi/normR", "s/rho", "u/s"]}
    # check valid
    bad = 0
    for it in range(N):
        H, As = sample_local()
        val = {}
        # validity
        evH = np.linalg.eigvalsh(H).min()
        ok = evH >= -1e-10
        for A in As:
            ok = ok and np.linalg.eigvalsh(herm(A)).min() >= -1e-9
            ok = ok and np.linalg.eigvalsh(herm(H - A)).min() >= -1e-8
        for i in range(len(As)):
            for j in range(i):
                ok = ok and np.linalg.norm(As[i] @ As[j]) < 1e-7
        if not ok:
            bad += 1
            continue
        z = quant(H, As)
        for k in keys:
            mins[k] = min(mins[k], z[k]); maxs[k] = max(maxs[k], z[k])
        for name, f in cand.items():
            try:
                v = f(z)
            except Exception:
                continue
            if v > viol[name]["max"]:
                viol[name]["max"] = v
                viol[name]["worst"] = (it, z)
            if v > 1e-7:
                viol[name]["count"] += 1
        if z["q"] > 1e-12:
            r = z["p"] / z["q"]
            ratio["p/q"]["min"] = min(ratio["p/q"]["min"], r)
            ratio["p/q"]["max"] = max(ratio["p/q"]["max"], r)
        if z["t"] > 1e-12:
            r = z["F"] / math.sqrt(z["t"])
            ratio["F/sqrt(t)"]["min"] = min(ratio["F/sqrt(t)"]["min"], r)
            ratio["F/sqrt(t)"]["max"] = max(ratio["F/sqrt(t)"]["max"], r)
        if z["d"] > 1e-10:
            r = z["psi"] / z["d"]
            ratio["psi/d"]["min"] = min(ratio["psi/d"]["min"], r)
            ratio["psi/d"]["max"] = max(ratio["psi/d"]["max"], r)
        if z["normR"] > 1e-12:
            r = z["psi"] / z["normR"]
            ratio["psi/normR"]["min"] = min(ratio["psi/normR"]["min"], r)
            ratio["psi/normR"]["max"] = max(ratio["psi/normR"]["max"], r)
        if z["rho"] > 1e-12:
            r = z["s"] / z["rho"]
            ratio["s/rho"]["min"] = min(ratio["s/rho"]["min"], r)
            ratio["s/rho"]["max"] = max(ratio["s/rho"]["max"], r)
        if z["s"] > 1e-12:
            r = z["u"] / z["s"]
            ratio["u/s"]["min"] = min(ratio["u/s"]["min"], r)
            ratio["u/s"]["max"] = max(ratio["u/s"]["max"], r)
    print("valid", N - bad, "bad", bad)
    print("mins", {k: round(v, 6) for k, v in mins.items()})
    print("maxs", {k: round(v, 6) for k, v in maxs.items()})
    for name in cand:
        print(f"{name:48s} max={viol[name]['max']:.6g} count={viol[name]['count']}")
    for name in ratio:
        print(f"ratio {name:12s} min={ratio[name]['min']:.6g} max={ratio[name]['max']:.6g}")
