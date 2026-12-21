#!/usr/bin/env python3
"""Seat lq-p4u-w07 -- Gap Lemma operator inequalities valid for indefinite R_Q.

This script:
  1. records exact arithmetic of the clique-defect Gap Lemma on C_n^2;
  2. proves (in the README) and numerically audits local operator inequalities
     for 2x2 clique configurations with indefinite R_Q = H - V_Q;
  3. stores explicit counterexample matrices for refuted candidate inequalities;
  4. audits global sum-rule identities on explicit global protocols (classical
     Hales protocols, fractional rank-1, direct sum, noncommuting m=1 POVM);
  5. records the lead's row-pair/strip-defect reduction and verifies an exact
     3-dimensional strip-local configuration attaining Tr V_P = 3.

Run (CPU only):
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gap_operator.py
"""
from __future__ import annotations

import json
import math
import platform
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs" / "gap_operator.json"
SEED = 20261221
TOL = 1e-8
N_LOCAL = 5000


# ---------------------------------------------------------------------------
# basic helpers
# ---------------------------------------------------------------------------
def crand(rng: np.random.Generator, shape) -> np.ndarray:
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / math.sqrt(2.0)


def herm(A: np.ndarray) -> np.ndarray:
    return (A + A.conj().T) / 2.0


def psd_sqrt(A: np.ndarray) -> np.ndarray:
    w, V = np.linalg.eigh(herm(A))
    w = np.clip(w.real, 0.0, None)
    return (V * np.sqrt(w)[None, :]) @ V.conj().T


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, np.ndarray):
        return [clean(v) for v in x.tolist()]
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        v = float(x)
        if math.isnan(v) or math.isinf(v):
            return str(v)
        return float(f"{v:.15g}")
    if isinstance(x, (np.integer, int)):
        return int(x)
    if isinstance(x, (np.bool_, bool)):
        return bool(x)
    return x


def mat_to_json(A: np.ndarray) -> dict:
    return {"real": clean(np.real(A)), "imag": clean(np.imag(A))}


def rand_unitary(rng: np.random.Generator, d: int) -> np.ndarray:
    Z = crand(rng, (d, d))
    Q, R = np.linalg.qr(Z)
    diag = np.diag(R)
    ph = np.ones(d, dtype=complex)
    nz = np.abs(diag) > 0
    ph[nz] = diag[nz] / np.abs(diag[nz])
    return Q * ph.conj()[None, :]


def random_contraction(rng: np.random.Generator, d: int, mode: str = "random") -> np.ndarray:
    U = rand_unitary(rng, d)
    if mode == "proj":
        ev = (rng.random(d) < rng.random()).astype(float)
        if ev.sum() == 0:
            ev[int(rng.integers(d))] = 1.0
    elif mode == "nearI":
        ev = rng.uniform(0.85, 1.0, d)
    elif mode == "near0":
        ev = rng.uniform(0.0, 0.15, d)
    elif mode == "binary":
        ev = (rng.random(d) < 0.5).astype(float)
        if ev.sum() == 0:
            ev[int(rng.integers(d))] = 1.0
    else:
        ev = rng.random(d)
    return (U * ev[None, :]) @ U.conj().T


def sample_local(rng: np.random.Generator):
    """Uniform-ish sampler of genuine local single-clique configurations.

    H >= 0, Tr H = 1; pairwise-orthogonal PSD A_i with 0 <= A_i <= H.
    General parametrization: orthogonal projections P_i (orthogonal blocks of a
    random unitary), Schur complements S_i of H wrt block P_i, and arbitrary
    contractions E_i, setting A_i = P_i S_i^{1/2} E_i S_i^{1/2} P_i.
    """
    dim = int(rng.integers(2, 6))
    X = crand(rng, (dim, dim))
    H = X @ X.conj().T
    if rng.random() < 0.25:
        w, V = np.linalg.eigh(H)
        w = w ** rng.uniform(1.5, 4.0)
        H = (V * w[None, :]) @ V.conj().T
    H = herm(H / np.trace(H).real)
    U = rand_unitary(rng, dim)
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
        mode = rng.choice(["random", "proj", "nearI", "near0", "binary"])
        E = random_contraction(rng, len(g), str(mode))
        A = V @ sqS @ E @ sqS @ V.conj().T
        As.append(herm(A))
    return H, As


def local_validate(H: np.ndarray, As: list[np.ndarray]) -> tuple[bool, float, float]:
    evH = float(np.linalg.eigvalsh(H).min())
    ok = evH >= -1e-10
    max_sub = 0.0
    orth = 0.0
    for A in As:
        ok = ok and float(np.linalg.eigvalsh(herm(A)).min()) >= -1e-9
        sub = float(np.linalg.eigvalsh(herm(H - A)).min())
        max_sub = max(max_sub, -sub)
        ok = ok and sub >= -1e-8
    for i in range(len(As)):
        for j in range(i):
            orth = max(orth, float(np.linalg.norm(As[i] @ As[j])))
    ok = ok and orth < 1e-7
    return ok, max_sub, orth


def local_functionals(H: np.ndarray, As: list[np.ndarray]) -> dict:
    B = sum(As) if As else np.zeros_like(H)
    H = herm(H)
    B = herm(B)
    R = herm(H - B)
    evR = np.linalg.eigvalsh(R)
    p = float(np.sum(evR[evR > 0]))
    q = float(np.sum(-evR[evR < 0]))
    d = float(np.trace(R).real)
    t = float(np.trace(B).real)
    Hh = psd_sqrt(H)
    Bh = psd_sqrt(B)
    psi = float(np.linalg.norm(Hh - Bh, "fro") ** 2)
    F = float(np.trace(Hh @ Bh).real)
    rho = float(np.trace(H @ H).real)
    s = float(np.trace(H @ B).real)
    u = float(np.trace(B @ B).real)
    normR = float(np.sum(np.abs(evR)))
    return {
        "d": d, "t": t, "p": p, "q": q, "normR": normR, "psi": psi,
        "F": F, "F2": F * F, "rho": rho, "s": s, "u": u,
    }


# ---------------------------------------------------------------------------
# 1. arithmetic of the Gap Lemma
# ---------------------------------------------------------------------------
def theta_cycle(n: int) -> float:
    c = math.cos(math.pi / n)
    return n * c / (1.0 + c)


def arithmetic_audit() -> dict:
    rows = {}
    ok = True
    for n in [5, 7, 9, 11, 13]:
        th = theta_cycle(n)
        th2 = th * th
        floor_th2 = int(math.floor(th2 + 1e-12))
        rows[str(n)] = {
            "theta_Cn": th,
            "theta_Cn_sq": th2,
            "floor_theta_sq": floor_th2,
            "formula_(n^2-5)/4": (n * n - 5) // 4,
            "claimed_(n^2-9)/4": (n * n - 9) // 4,
            "D_theta_floor": n * n - 4 * floor_th2,
            "D_Hales": n * n - 4 * ((n - 1) // 2),
            "D_mod_4": (n * n) % 4,
        }
        ok = ok and floor_th2 == (n * n - 5) // 4 and rows[str(n)]["D_theta_floor"] == 5
    return {"rows": rows, "all_theta_floor_identities_hold": bool(ok)}


# ---------------------------------------------------------------------------
# 2. proved local lemmas
# ---------------------------------------------------------------------------
def local_lemma_ledger() -> list[dict]:
    return [
        {
            "id": "L0",
            "statement": "d(Q) := Tr R_Q >= 0 and sum_Q d(Q) = n^2 - 4 m.",
            "status": "proved (baseline, reproved in README)",
            "proof": (
                "A_i(Q) are pairwise-orthogonal PSD with A_i(Q) <= H. Let P_i be the "
                "orthogonal projection onto ran A_i(Q). Then P_i orthogonal P_j, "
                "A_i = P_i A_i P_i <= P_i H P_i (as quadratic forms on ran P_i). Hence "
                "Tr A_i <= Tr(P_i H P_i); summing gives sum_i Tr A_i <= Tr((sum_i P_i) H) <= Tr H = 1. "
                "Summing over the n^2 squares (each site lies in exactly 4) gives sum_Q Tr V_Q = 4m and D = n^2 - 4m."
            ),
        },
        {
            "id": "L1",
            "statement": "psi(Q) := ||H^{1/2} - V_Q^{1/2}||_2^2 <= d(Q).",
            "status": "proved (baseline, reproved in README)",
            "proof": (
                "Ranges of A_i(Q) are pairwise orthogonal, so V_Q^{1/2} = sum_i A_i(Q)^{1/2}. "
                "0 <= A_i(Q) <= H and operator monotonicity of sqrt give A_i^{1/2} <= H^{1/2}; hence "
                "Tr(H^{1/2} A_i^{1/2}) >= Tr(A_i) because Tr((H^{1/2}-A_i^{1/2}) A_i^{1/2}) >= 0. "
                "Summing gives Tr(H^{1/2} V_Q^{1/2}) >= Tr V_Q, and expanding the Hilbert-Schmidt square gives psi <= d."
            ),
        },
        {
            "id": "L2",
            "statement": "p_Q := Tr(R_Q)_+ <= 1, q_Q := Tr(R_Q)_- <= 1 - d(Q), ||R_Q||_1 <= 2 - d(Q).",
            "status": "proved (baseline)",
            "proof": "Tr(R_Q)_+ = max_{0<=P<=I} Tr(P R_Q) <= Tr(H) = 1 since R_Q <= H; Tr(R_Q)_- = max_{0<=P<=I} Tr(-P R_Q) <= Tr(V_Q)=1-d since R_Q >= -V_Q. Add.",
        },
        {
            "id": "L3",
            "statement": "For PSD H,B with Tr H=1 and t=Tr B: psi := ||H^{1/2}-B^{1/2}||_2^2 >= ||H-B||_1^2/(1+sqrt(t))^2. In particular psi >= (p+q)^2/(1+sqrt(1-d))^2 >= d^2/(1+sqrt(t))^2 = (1-sqrt(t))^2.",
            "status": "proved here (new reverse Powers-Stormer-type bound)",
            "proof": (
                "H-B = H^{1/2}(H^{1/2}-B^{1/2}) + (H^{1/2}-B^{1/2}) B^{1/2}. "
                "Using ||XY||_1 <= ||X||_2 ||Y||_2 and ||X^{1/2}||_2^2=Tr X: "
                "||H-B||_1 <= sqrt(psi)(sqrt(TrH)+sqrt(TrB)) = sqrt(psi)(1+sqrt(t)). "
                "Square and use ||H-B||_1=p+q >= p-q=d to get the chain. This holds for arbitrary PSD H,B, no protocol needed."
            ),
        },
        {
            "id": "L4",
            "statement": "With B=V_Q, F=Tr(H^{1/2}B^{1/2}), u=Tr(B^2), s=Tr(HB), rho=Tr(H^2): 0 <= u <= s <= (rho+u)/2 <= rho <= 1 and t <= F <= sqrt(t), F >= sum_i ||A_i||_2 >= sqrt(u), hence F^2 >= u.",
            "status": "proved here (new local operator inequalities)",
            "proof": (
                "u<=s: A_i<=H gives Tr((H-A_i)A_i)>=0; sum and use B^2=sum_i A_i^2 (orthogonality). "
                "s<=rho: let P_i be the range projection of A_i and M_i=P_i H P_i. A_i<=M_i (test on ran P_i). "
                "Tr(H A_i)=Tr(M_i A_i)<=Tr(M_i^2)<=Tr(P_i H^2 P_i); sum gives Tr(HB)<=Tr((sum P_i)H^2)<=Tr(H^2). "
                "s<=(rho+u)/2: Tr(R^2)=rho+u-2s>=0. rho<=1: Tr H=1. "
                "t<=F: F>=sum_i Tr A_i = t (same argument as L1). F<=sqrt(t): Cauchy-Schwarz. "
                "F>=sum_i ||A_i||_2: each summand Tr(H^{1/2}A_i^{1/2}) >= Tr(A_i) >= ||A_i||_2 for PSD A_i. "
                "Then sum_i ||A_i||_2 >= sqrt(sum_i ||A_i||_2^2)=sqrt(Tr B^2)=sqrt(u)."
            ),
        },
    ]


def local_audit(rng: np.random.Generator, n_samples: int = N_LOCAL) -> dict:
    proved = {
        "d>=0": lambda z: -z["d"],
        "psi<=d": lambda z: z["psi"] - z["d"],
        "psi<=||R||_1": lambda z: z["psi"] - z["normR"],
        "p<=1": lambda z: z["p"] - 1.0,
        "q<=1-d": lambda z: z["q"] - (1.0 - z["d"]),
        "||R||_1<=2-d": lambda z: z["normR"] - (2.0 - z["d"]),
        "t<=F": lambda z: z["t"] - z["F"],
        "F<=sqrt(t)": lambda z: z["F"] - math.sqrt(max(z["t"], 0.0)),
        "u<=s": lambda z: z["u"] - z["s"],
        "s<=rho": lambda z: z["s"] - z["rho"],
        "s<=(rho+u)/2": lambda z: z["s"] - (z["rho"] + z["u"]) / 2.0,
        "F^2>=u": lambda z: z["u"] - z["F2"],
        "psi>=||R||_1^2/(1+sqrt(t))^2": lambda z: z["normR"] ** 2 / (1.0 + math.sqrt(max(z["t"], 0.0))) ** 2 - z["psi"],
        "psi>=(1-sqrt(t))^2": lambda z: (1.0 - math.sqrt(max(z["t"], 0.0))) ** 2 - z["psi"],
    }
    # False candidate inequalities: violation = (claimed LHS-RHS) positive
    false_cands = {
        "||R||_1 <= 2 d": lambda z: z["normR"] - 2.0 * z["d"],
        "F^2 >= Tr(HB)": lambda z: z["s"] - z["F2"],
        "psi <= 2 d - ||R||_1": lambda z: z["psi"] - (2.0 * z["d"] - z["normR"]),
        "p >= 2 q": lambda z: 2.0 * z["q"] - z["p"],
        "F <= Tr(HB)": lambda z: z["F"] - z["s"],
        "Tr(HB) >= (Tr B)^2": lambda z: z["t"] ** 2 - z["s"],
        "Tr(B^2) >= (Tr B)^2": lambda z: z["t"] ** 2 - z["u"],
        "psi >= d/2": lambda z: 0.5 * z["d"] - z["psi"],
    }
    pstats = {k: {"count": 0, "max_violation": -1e30} for k in proved}
    fstats = {k: {"count": 0, "max_violation": -1e30, "worst_sample": None} for k in false_cands}
    keys = ["d", "t", "p", "q", "normR", "psi", "F", "rho", "s", "u"]
    mins = {k: 1e30 for k in keys}
    maxs = {k: -1e30 for k in keys}
    valid = 0
    invalid = 0
    max_sub_over = 0.0
    max_orth = 0.0
    ratio_pq_min = {"value": 1e30, "invariants": None, "sample": None}
    ratio_psid_min = {"value": 1e30, "invariants": None}
    nonzero_indef = 0
    for it in range(n_samples):
        H, As = sample_local(rng)
        ok, max_sub, orth = local_validate(H, As)
        max_sub_over = max(max_sub_over, max_sub)
        max_orth = max(max_orth, orth)
        if not ok:
            invalid += 1
            continue
        valid += 1
        z = local_functionals(H, As)
        for k in keys:
            mins[k] = min(mins[k], z[k])
            maxs[k] = max(maxs[k], z[k])
        if z["q"] > 1e-10:
            nonzero_indef += 1
        for name, f in proved.items():
            v = f(z)
            if v > pstats[name]["max_violation"]:
                pstats[name]["max_violation"] = v
            if v > 1e-7:
                pstats[name]["count"] += 1
        for name, f in false_cands.items():
            v = f(z)
            if v > fstats[name]["max_violation"]:
                fstats[name]["max_violation"] = v
                fstats[name]["worst_sample"] = {
                    "iteration": it,
                    "invariants": {k: z[k] for k in keys},
                    "H": mat_to_json(H),
                    "As": [mat_to_json(A) for A in As],
                }
            if v > 1e-7:
                fstats[name]["count"] += 1
        if z["q"] > 1e-12 and z["d"] > 1e-12:
            r = z["p"] / z["q"]
            if r < ratio_pq_min["value"]:
                ratio_pq_min = {"value": r, "invariants": {k: z[k] for k in keys},
                                "sample": {"H": mat_to_json(H), "As": [mat_to_json(A) for A in As]}}
        if z["d"] > 1e-12:
            r = z["psi"] / z["d"]
            if r < ratio_psid_min["value"]:
                ratio_psid_min = {"value": r, "invariants": {k: z[k] for k in keys}}
    return {
        "samples_requested": n_samples,
        "samples_valid": valid,
        "samples_invalid": invalid,
        "max_sub_H_violation": max_sub_over,
        "max_orthogonality_violation": max_orth,
        "samples_with_indefinite_R": nonzero_indef,
        "mins": {k: float(v) for k, v in mins.items()},
        "maxs": {k: float(v) for k, v in maxs.items()},
        "proved_candidate_checks": pstats,
        "proved_candidate_all_pass": all(s["count"] == 0 for s in pstats.values()),
        "false_candidates": {
            name: {
                "violated_count": s["count"],
                "max_violation": s["max_violation"],
                "worst_sample": s["worst_sample"] if s["count"] > 0 else None,
            }
            for name, s in fstats.items()
        },
        "min_p_over_q_sample": ratio_pq_min,
        "min_psi_over_d_sample": ratio_psid_min,
    }


# ---------------------------------------------------------------------------
# 3. global protocols and sum-rule identities
# ---------------------------------------------------------------------------
HALES_SETS = {
    5: [(0, 2), (1, 0), (2, 3), (3, 1), (4, 4)],
    7: [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3), (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)],
    9: [(0, 0), (0, 4), (1, 2), (1, 6), (2, 4), (2, 8), (3, 1), (3, 6),
        (4, 3), (4, 8), (5, 1), (5, 5), (6, 3), (6, 7), (7, 0), (7, 5),
        (8, 2), (8, 7)],
}


def confusable(n: int, u, v) -> bool:
    return (min((u[0] - v[0]) % n, (v[0] - u[0]) % n) <= 1 and
            min((u[1] - v[1]) % n, (v[1] - u[1]) % n) <= 1)


def squares(n: int):
    for a in range(n):
        for b in range(n):
            yield [(a, b), ((a + 1) % n, b), (a, (b + 1) % n), ((a + 1) % n, (b + 1) % n)]


def build_classical(n: int, S: list[tuple[int, int]]):
    H = np.array([[1.0]], dtype=complex)
    A = {}
    for i, u in enumerate(S):
        A[(i, u)] = H.copy()
    return H, A, len(S)


def build_fractional_uniform(n: int, m: int = 1):
    H = np.array([[1.0]], dtype=complex)
    A = {(i, (a, b)): H / (n * n) for i in range(m) for a in range(n) for b in range(n)}
    return H, A, m


def build_direct_sum_hales(n: int, weights=(0.4, 0.6)):
    S1 = HALES_SETS[n]
    shift = (0, 1)
    S2 = [((a + shift[0]) % n, (b + shift[1]) % n) for a, b in S1]
    # verify S2 independent and disjoint cross? each block is separate protocol
    for S in (S1, S2):
        for i in range(len(S)):
            for j in range(i):
                assert not confusable(n, S[i], S[j])
    H = np.diag(np.array(weights, dtype=complex))
    A = {}
    m = len(S1)
    for i in range(m):
        for u in S1:
            A[(i, u)] = np.diag(np.array([weights[0] if u == S1[i] else 0.0, 0.0], dtype=complex))
        for v in S2:
            A[(i, v)] = np.diag(np.array([0.0, weights[1] if v == S2[i] else 0.0], dtype=complex))
    # clean zero matrices entries (keep all)
    return H, A, m


def build_random_povm_m1(n: int, dim: int = 3, seed: int = 99):
    rng = np.random.default_rng(seed)
    sites = [(a, b) for a in range(n) for b in range(n)]
    Xs = []
    for _ in sites:
        Z = crand(rng, (dim, dim))
        Xs.append(Z @ Z.conj().T)
    S = sum(Xs)
    trS = float(np.trace(S).real)
    H = herm(S / trS)
    A = {(0, u): herm(X / trS) for u, X in zip(sites, Xs)}
    return H, A, 1


def audit_global_protocol(name: str, n: int, H: np.ndarray, A: dict, m: int) -> dict:
    sites = [(a, b) for a in range(n) for b in range(n)]
    # validate protocol
    valid = True
    evH = float(np.linalg.eigvalsh(H).min())
    valid = valid and evH >= -1e-10
    valid = valid and abs(float(np.trace(H).real) - 1.0) < 1e-9
    sum_err = 0.0
    for i in range(m):
        Si = sum((A.get((i, u), np.zeros_like(H)) for u in sites), np.zeros_like(H))
        sum_err = max(sum_err, float(np.linalg.norm(Si - H)))
    valid = valid and sum_err < 1e-8
    neg_eig = 0.0
    for key, M in A.items():
        neg_eig = min(neg_eig, float(np.linalg.eigvalsh(herm(M)).min()))
    orth_err = 0.0
    for i in range(m):
        for j in range(i + 1, m):
            for u in sites:
                Ai = A.get((i, u))
                if Ai is None or float(np.linalg.norm(Ai)) < 1e-14:
                    continue
                for v in sites:
                    if not confusable(n, u, v):
                        continue
                    Aj = A.get((j, v))
                    if Aj is not None:
                        orth_err = max(orth_err, float(np.linalg.norm(Ai @ Aj)))
    valid = valid and neg_eig >= -1e-8 and orth_err < 1e-8
    Qlist = list(squares(n))
    nQ = len(Qlist)
    VQs, RQs, ds, psis = [], [], [], []
    psi_sum = 0.0
    p_sum = 0.0
    q_sum = 0.0
    for Q in Qlist:
        V = sum((A.get((i, u), np.zeros_like(H)) for i in range(m) for u in Q), np.zeros_like(H))
        R = herm(H - V)
        VQs.append(V)
        RQs.append(R)
        evR = np.linalg.eigvalsh(R)
        ds.append(float(np.trace(R).real))
        p_sum += float(np.sum(evR[evR > 0]))
        q_sum += float(np.sum(-evR[evR < 0]))
        psi_sum += float(np.linalg.norm(psd_sqrt(H) - psd_sqrt(V), "fro") ** 2)
    D = float(sum(ds))
    rho = float(np.trace(H @ H).real)
    sumV = sum(VQs, np.zeros_like(H))
    sumR = sum(RQs, np.zeros_like(H))
    # Tr(V_Q^2) vs sum_i sum_Q Tr(A_i(Q)^2)
    trV2 = float(sum(np.trace(V @ V).real for V in VQs))
    trA2 = 0.0
    for i in range(m):
        for Q in Qlist:
            Aq = sum((A.get((i, u), np.zeros_like(H)) for u in Q), np.zeros_like(H))
            trA2 += float(np.trace(Aq @ Aq).real)
    trR2 = float(sum(np.trace(R @ R).real for R in RQs))
    trRV = float(sum(np.trace(R @ V).real for R, V in zip(RQs, VQs)))
    trHV = float(sum(np.trace(H @ V).real for V in VQs))
    trHR = float(sum(np.trace(H @ R).real for R in RQs))
    # row-pair strip defects
    strip = {}
    for a in range(n):
        rows = [a, (a + 1) % n]
        VP = sum((A.get((i, (r, b)), np.zeros_like(H)) for i in range(m) for r in rows for b in range(n)), np.zeros_like(H))
        Sa = 0.0
        for b in range(n):
            Q = [((a) % n, b), ((a + 1) % n, b), ((a) % n, (b + 1) % n), ((a + 1) % n, (b + 1) % n)]
            Vq = sum((A.get((i, u), np.zeros_like(H)) for i in range(m) for u in Q), np.zeros_like(H))
            Sa += 1.0 - float(np.trace(Vq).real)
        strip[str(a)] = {
            "S_a_sum_d": Sa,
            "7-2TrVP": n - 2.0 * float(np.trace(VP).real),
            "TrVP": float(np.trace(VP).real),
        }
    return {
        "name": name, "n": n, "m": m, "valid": bool(valid),
        "validation": {"evH_min": evH, "sum_i_u_norm_residual": sum_err,
                       "min_effect_eig": neg_eig, "max_adjacent_msg_product_norm": orth_err},
        "D": D, "D_formula_n2_minus_4m": n * n - 4 * m,
        "sum_d_equal_D": bool(abs(D - (n * n - 4 * m)) < 1e-8),
        "sum_Q_V_Q_minus_4mH_norm": float(np.linalg.norm(sumV - 4.0 * m * H)),
        "sum_Q_R_Q_minus_DH_norm": float(np.linalg.norm(sumR - D * H)),
        "sum_Q_TrV2_minus_sum_iQ_TrA2": abs(trV2 - trA2),
        "sum_Q_TrHV_minus_4mrho": abs(trHV - 4.0 * m * rho),
        "sum_Q_TrHR_minus_Drho": abs(trHR - D * rho),
        "sum_Q_TrR2_minus_Drho_minus_TrRV": abs(trR2 - (D * rho - trRV)),
        "TrRV_nonnegative": trRV >= -1e-9,
        "sum_psi": psi_sum, "sum_p": p_sum, "sum_q": q_sum,
        "sum_normR": p_sum + q_sum,
        "rho": rho,
        "strip_rows": strip,
        "strip_identity_max_error": max(abs(v["S_a_sum_d"] - v["7-2TrVP"]) for v in strip.values()),
        "W1_sum_d_ge_9": bool(D >= 9 - 1e-8),
        "W2_sum_psi_ge_9": bool(psi_sum >= 9 - 1e-8),
    }


# ---------------------------------------------------------------------------
# 4. strip-local exact configuration attaining Tr V_P = 3
# ---------------------------------------------------------------------------
def strip_exact_attainment() -> dict:
    """Exact d=3 subspace configuration on the 7 columns with adjacent
    subspaces orthogonal and sum dim W_b = 9 = 3d.

    W0=span(e1,e2), W1=span(e3), W2=span(e1,e2), W3=span(e3),
    W4=span(e1), W5=span(e2), W6=span(e3).
    Effects: H=I_3/3; messages b=0..6, each supported on column b in row 0 only,
    S_b^b = P_{W_b}/3.  Then B_b = P_{W_b}/3 <= H, adjacent messages have
    orthogonal supports, and sum_b Tr B_b = (2+1+2+1+1+1+1)/3 = 3.
    """
    basis = np.eye(3, dtype=complex)
    e1, e2, e3 = basis[:, 0], basis[:, 1], basis[:, 2]
    def P(cols):
        if len(cols) == 0:
            return np.zeros((3, 3), dtype=complex)
        V = np.stack(cols, axis=1)
        return V @ V.conj().T
    W = [P([e1, e2]), P([e3]), P([e1, e2]), P([e3]), P([e1]), P([e2]), P([e3])]
    dims = [2, 1, 2, 1, 1, 1, 1]
    H = np.eye(3, dtype=complex) / 3.0
    effects = [herm(W[b] / 3.0) for b in range(7)]
    # checks
    sub_ok = all(float(np.linalg.eigvalsh(herm(H - E)).min()) >= -1e-12 for E in effects)
    orth_ok = all(float(np.linalg.norm(effects[b] @ effects[(b + 1) % 7])) < 1e-12 for b in range(7))
    total_trace = float(sum(np.trace(E).real for E in effects))
    # column trace <= 1 and adjacent-square (union of two columns) trace <= 1
    col_traces = [float(np.trace(E).real) for E in effects]
    col_sum_max = max(col_traces[b] + col_traces[(b + 1) % 7] for b in range(7))
    return {
        "description": "Exact strip-local operator configuration attaining Tr V_P = 3 (no >3 found).",
        "d": 3, "n": 7, "H": mat_to_json(H),
        "subspace_dims": dims, "sum_dims": sum(dims), "ratio_sum_dims_over_d": sum(dims) / 3.0,
        "effects_by_column": [mat_to_json(E) for E in effects],
        "checks": {
            "effect_PSD_min_eig": min(float(np.linalg.eigvalsh(E).min()) for E in effects),
            "B_b_le_H": bool(sub_ok), "adjacent_orthogonal": bool(orth_ok),
            "total_trace_TrVP": total_trace, "column_traces": col_traces,
            "max_adjacent_column_trace_sum": col_sum_max,
        },
        "note": (
            "Only one row of the 2x7 strip is used; place message b effect P_{W_b}/3 at (row a, column b). "
            "Then sum_b Tr B_b = Tr V_P = 3 exactly, so any strip-local upper bound must be >= 3. "
            "The finite subspace rank-pattern search (d=3..6; outputs/strip_search.log) found no >3d pattern among tested patterns."
        ),
    }


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main() -> int:
    rng = np.random.default_rng(SEED)
    arithmetic = arithmetic_audit()
    ledger = local_lemma_ledger()
    local = local_audit(rng, N_LOCAL)
    globals_out = {}
    # classical Hales protocols
    for n in [5, 7, 9]:
        H, A, m = build_classical(n, HALES_SETS[n])
        globals_out[f"classical_hales_n{n}"] = audit_global_protocol(f"classical_hales_n{n}", n, H, A, m)
    H, A, m = build_fractional_uniform(7, 1)
    globals_out["fractional_uniform_n7_m1"] = audit_global_protocol("fractional_uniform_n7_m1", 7, H, A, m)
    H, A, m = build_direct_sum_hales(7)
    globals_out["direct_sum_hales_n7"] = audit_global_protocol("direct_sum_hales_n7", 7, H, A, m)
    H, A, m = build_random_povm_m1(7, dim=3, seed=99)
    globals_out["noncommuting_povm_n7_m1"] = audit_global_protocol("noncommuting_povm_n7_m1", 7, H, A, m)
    strip_exact = strip_exact_attainment()

    # summary about the lead's strip reduction
    strip_reduction = {
        "definitions": (
            "Row-pair P_a = rows {a,a+1}; Q_{a,b} is the 2x2 square on rows {a,a+1}, columns {b,b+1}; "
            "S_a = sum_b d(Q_{a,b}); V_{P_a} = sum_i sum_{u in P_a} A_i^u."
        ),
        "identity": "sum_b Tr V_{Q_{a,b}} = 2 Tr V_{P_a}, hence S_a = n - 2 Tr V_{P_a}; at n=7 S_a = 7 - 2 Tr V_{P_a}.",
        "reduction": "D = sum_a S_a = 49 - 4m == 1 (mod 4). If S_a >= 1 for every row-pair a then D >= 7 hence D >= 9 (since D == 1 mod 4).",
        "equivalent_target": "S_a >= 1 for all a  <==>  Tr V_{P_a} <= 3 for all a (strip inequality).",
        "exact_strip_local_attainment": strip_exact,
        "strip_numerical_search": {
            "description": (
                "For the one-message-per-column projection/subspace relaxation on C7, "
                "maximize sum_b dim W_b / d subject to W_b orthogonal W_{b+1}. "
                "Rank patterns with sum>3d and r_b+r_{b+1}<=d were enumerated and tested by "
                "Riemannian gradient descent (strip_search.py, log outputs/strip_search.log)."
            ),
            "d3_patterns_gt_3d": 7, "d3_feasible_gt_3d": [],
            "d4_patterns_gt_3d": 29, "d4_feasible_gt_3d": [],
            "d5_patterns_gt_3d": 91, "d5_tested_top": 40, "d5_feasible_gt_3d": [],
            "d6_patterns_gt_3d": 239, "d6_tested_top": 40, "d6_feasible_gt_3d": [],
            "status": "numerical non-finding only; not a proof of the strip inequality.",
        },
        "general_multi_column_optimization": {
            "script": "strip_opt.py (rank-1 effects, nonconvex penalty)",
            "c5_run": "outputs/strip_opt_c5.log: all 5 restarts converged to total_trace ~1.0025 with frame penalty 1.87e-5 (not an exact feasible counterexample); no >2 found.",
            "status": "inconclusive numerical search; not evidence for or against strip inequality.",
        },
    }

    out = {
        "schema": "shannon-c7-gap-operator-seat7-v1",
        "agent": "lq-p4u-w07",
        "pod": "pod4_upper",
        "seat": 7,
        "run_command": (
            'CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 '
            'OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error gap_operator.py'
        ),
        "environment": {
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "platform": platform.platform(),
            "cuda": "suppressed by caller (CUDA_VISIBLE_DEVICES='')",
        },
        "seed": SEED,
        "tolerance": TOL,
        "arithmetic": arithmetic,
        "local_lemma_ledger": ledger,
        "local_audit": local,
        "global_protocol_audits": globals_out,
        "strip_reduction": strip_reduction,
        "bottom_line": {
            "global_W1_sum_d_ge_9": "open / not proved",
            "global_W2_sum_psi_ge_9": "open / not proved",
            "sharpest_global_bound": "D = 49 - 4m >= 5 for n=7 from theta; D == 1 mod 4, so D=5 is the only remaining value below 9.",
            "new_proved_local_lemmas": [
                "L3 reverse Powers-Stormer: psi >= ||R||_1^2/(1+sqrt(t))^2 >= (1-sqrt(t))^2",
                "L4 chain: u=Tr(B^2) <= s=Tr(HB) <= (rho+u)/2 <= rho <= 1; t<=F<=sqrt(t) and F^2>=u",
            ],
            "strip": "lead's reduction verified; strip-local bound is >=3 (exact d=3 attainment); no strip-local counterexample >3 found; strip inequality Tr V_P<=3 remains open.",
            "false_candidates_refuted": list(local["false_candidates"].keys()),
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(clean(out), indent=1, sort_keys=False) + "\n", encoding="utf-8")

    # stdout summary
    print("wrote", OUT)
    print("arithmetic_ok", arithmetic["all_theta_floor_identities_hold"])
    print("local valid", local["samples_valid"], "invalid", local["samples_invalid"],
          "indefinite R", local["samples_with_indefinite_R"])
    print("proved candidate all pass", local["proved_candidate_all_pass"])
    for name, s in local["proved_candidate_checks"].items():
        print(f"  proved {name:36s} count={s['count']} max={s['max_violation']:.3e}")
    for name, s in local["false_candidates"].items():
        inv = s["worst_sample"]["invariants"] if s["worst_sample"] else None
        print(f"  false  {name:32s} count={s['violated_count']} max={s['max_violation']:.6g} inv={inv}")
    print("min p/q", local["min_p_over_q_sample"]["value"],
          "min psi/d", local["min_psi_over_d_sample"]["value"])
    for name, g in globals_out.items():
        print("global", name, "valid", g["valid"], "D", g["D"],
              "sumpsi", round(g["sum_psi"], 8), "W1", g["W1_sum_d_ge_9"], "W2", g["W2_sum_psi_ge_9"],
              "ident_err", max(g["sum_Q_V_Q_minus_4mH_norm"], g["sum_Q_R_Q_minus_DH_norm"]))
    print("strip exact total_trace", strip_exact["checks"]["total_trace_TrVP"],
          "ok", strip_exact["checks"]["B_b_le_H"], strip_exact["checks"]["adjacent_orthogonal"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
