#!/usr/bin/env python3
"""
Exp U1b (algebra-complexity):
Adversarial optimization & falsification test of the Flatness-Penalized Free Energy:
  F_d^{(2)}(G; lam)   = max_{f in Delta} [ (1 + lam) S_2(rho_f) - lam S_1(rho_f) ]
  F_d^{(inf)}(G; lam) = max_{f in Delta} [ (1 + lam) H_inf(rho_f) - lam S_1(rho_f) ]
at d = 1, 2, 3 on C_5, C_7, C_7^c across lam in [4.4, 8.215] (plus diagnostic lam = 0, 1, 2, 10, 20).
Unbuffered logging to progress.log, zero /tmp usage, deterministic seeds.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_u1b")
LOG_PATH = OUT_DIR / "progress.log"


def log(msg: str) -> None:
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_PATH, "a") as f:
        f.write(line + "\n")
        f.flush()


def build_lovasz_1d(graph: str):
    """Return (n, m, Phi_real (m x n), H (n x n), theta, q_vec (m,)) with Phi.T @ Phi = H."""
    if graph == "C5":
        n = 5
        beta = 1.0 / (2.0 * math.cos(math.pi / 5.0))
        theta = math.sqrt(5.0)
        H = np.zeros((n, n))
        for i in range(n):
            H[i, i] = 1.0
            H[i, (i + 1) % n] = beta
            H[i, (i - 1) % n] = beta
        q0 = 1.0 / theta
        q1 = (1.0 - q0) / 2.0
        Phi = np.zeros((3, n))
        x = np.arange(n, dtype=np.float64)
        Phi[0] = math.sqrt(q0)
        Phi[1] = math.sqrt(2.0 * q1) * np.cos(2.0 * math.pi * x / n)
        Phi[2] = math.sqrt(2.0 * q1) * np.sin(2.0 * math.pi * x / n)
        q_vec = np.array([q0, q1, q1])
    elif graph == "C7":
        n = 7
        c1 = math.cos(2.0 * math.pi / 7.0)
        c2 = math.cos(4.0 * math.pi / 7.0)
        cp = math.cos(math.pi / 7.0)
        beta = 1.0 / (2.0 * cp)
        theta = 7.0 * cp / (1.0 + cp)
        H = np.zeros((n, n))
        for i in range(n):
            H[i, i] = 1.0
            H[i, (i + 1) % n] = beta
            H[i, (i - 1) % n] = beta
        q0 = (1.0 + 1.0 / cp) / 7.0
        q1 = (1.0 + c1 / cp) / 7.0
        q2 = (1.0 + c2 / cp) / 7.0
        Phi = np.zeros((5, n))
        x = np.arange(n, dtype=np.float64)
        Phi[0] = math.sqrt(q0)
        Phi[1] = math.sqrt(2.0 * q1) * np.cos(2.0 * math.pi * x / n)
        Phi[2] = math.sqrt(2.0 * q1) * np.sin(2.0 * math.pi * x / n)
        Phi[3] = math.sqrt(2.0 * q2) * np.cos(4.0 * math.pi * x / n)
        Phi[4] = math.sqrt(2.0 * q2) * np.sin(4.0 * math.pi * x / n)
        q_vec = np.array([q0, q1, q1, q2, q2])
    elif graph == "C7c":
        n = 7
        cp = math.cos(math.pi / 7.0)
        theta_c7 = 7.0 * cp / (1.0 + cp)
        theta = 7.0 / theta_c7  # 1 + sec(pi/7) = 2.109916264
        w2 = 2.0 * cp - 1.0
        w3 = 1.0 / (2.0 * cp + 1.0)
        H = np.zeros((n, n))
        for i in range(n):
            H[i, i] = 1.0
            H[i, (i + 2) % n] = w2
            H[i, (i - 2) % n] = w2
            H[i, (i + 3) % n] = w3
            H[i, (i - 3) % n] = w3
        q0 = theta_c7 / 7.0
        q3 = (1.0 - q0) / 2.0
        Phi = np.zeros((3, n))
        x = np.arange(n, dtype=np.float64)
        Phi[0] = math.sqrt(q0)
        Phi[1] = math.sqrt(2.0 * q3) * np.cos(6.0 * math.pi * x / n)
        Phi[2] = math.sqrt(2.0 * q3) * np.sin(6.0 * math.pi * x / n)
        q_vec = np.array([q0, q3, q3])
    else:
        raise ValueError(graph)
    err = np.max(np.abs(Phi.T @ Phi - H))
    assert err < 1e-13, f"Lovasz factor err {err} on {graph}"
    return n, Phi.shape[0], Phi, H, theta, q_vec


def build_kron_phi(Phi1: np.ndarray, d: int) -> np.ndarray:
    P = Phi1
    for _ in range(d - 1):
        P = np.kron(P, Phi1)
    return P


def eval_rho_metrics(f: np.ndarray, Phi: np.ndarray):
    """Compute exact eigenvalues of rho_f = Phi diag(f) Phi^T and return (S1, S2, Hinf, eigs)."""
    f = np.maximum(f, 0.0)
    f = f / f.sum()
    # rho_f = (Phi * sqrt(f)) @ (Phi * sqrt(f))^T
    # Use smaller dimension for eigh if sparse!
    nz = np.where(f > 1e-16)[0]
    m, N = Phi.shape
    if len(nz) < m:
        A = Phi[:, nz] * np.sqrt(f[nz])[None, :]
        G = A.T @ A
    else:
        A = Phi * np.sqrt(f)[None, :]
        G = A @ A.T
    eigs = np.linalg.eigvalsh(G)
    eigs = np.maximum(eigs, 0.0)
    s = eigs.sum()
    if s > 0:
        eigs = eigs / s
    pos = eigs[eigs > 1e-16]
    S1 = float(-np.sum(pos * np.log(pos)))
    tr2 = float(np.sum(pos * pos))
    S2 = float(-math.log(max(tr2, 1e-300)))
    Hinf = float(-math.log(max(float(pos.max()), 1e-300)))
    return S1, S2, Hinf, eigs


def val_and_grad_softmax_S2S1(z: np.ndarray, Phi: np.ndarray, lam: float, eps_reg: float = 1e-14):
    """Negative objective -J(f) and exact gradient w.r.t. softmax logits z (for minimization)."""
    z_shift = z - np.max(z)
    ez = np.exp(z_shift)
    f = ez / np.sum(ez)
    # rho = Phi @ diag(f) @ Phi.T
    A = Phi * np.sqrt(f)[None, :]
    rho = A @ A.T
    w, V = np.linalg.eigh(rho)
    w_clip = np.maximum(w, 0.0)
    tr2 = float(np.sum(w_clip * w_clip))
    S2 = -math.log(max(tr2, 1e-300))
    pos_mask = w_clip > 1e-16
    S1 = float(-np.sum(w_clip[pos_mask] * np.log(w_clip[pos_mask])))
    J = (1.0 + lam) * S2 - lam * S1

    # Analytic gradient dJ/df_x = <phi_x | (lam * log(rho + eps) - 2*(1+lam)/tr2 * rho) | phi_x>
    # In eigenbasis V: g_eig = lam * log(w_clip + eps_reg) - 2*(1+lam)/tr2 * w_clip
    g_eig = lam * np.log(w_clip + eps_reg) - (2.0 * (1.0 + lam) / max(tr2, 1e-300)) * w_clip
    # Project Phi onto V: C = V.T @ Phi  (shape m x N)
    C = V.T @ Phi
    dJ_df = np.sum((C * C) * g_eig[:, None], axis=0)  # (N,)
    # Softmax Jacobian: dJ/dz_x = f_x * (dJ/df_x - sum_y f_y dJ/df_y)
    mean_g = float(np.dot(f, dJ_df))
    dJ_dz = f * (dJ_df - mean_g)
    return -J, -dJ_dz


def val_and_grad_softmax_HinfS1(z: np.ndarray, Phi: np.ndarray, lam: float, p_smooth: float = 40.0, eps_reg: float = 1e-14):
    """Smooth approximation to -[(1+lam) H_inf(rho_f) - lam S_1(rho_f)] using S_p with large p."""
    z_shift = z - np.max(z)
    ez = np.exp(z_shift)
    f = ez / np.sum(ez)
    A = Phi * np.sqrt(f)[None, :]
    rho = A @ A.T
    w, V = np.linalg.eigh(rho)
    w_clip = np.maximum(w, 0.0)
    wmax = max(float(w_clip.max()), 1e-300)
    # S_p = -1/(p-1) * log(sum w^p) = -p/(p-1)*log(wmax) - 1/(p-1)*log(sum (w/wmax)^p)
    u = w_clip / wmax
    up = u ** p_smooth
    sum_up = float(np.sum(up))
    Sp = -(p_smooth / (p_smooth - 1.0)) * math.log(wmax) - (1.0 / (p_smooth - 1.0)) * math.log(max(sum_up, 1e-300))
    pos_mask = w_clip > 1e-16
    S1 = float(-np.sum(w_clip[pos_mask] * np.log(w_clip[pos_mask])))
    J = (1.0 + lam) * Sp - lam * S1

    # dSp/dw_i = -(p/(p-1)) * w_i^{p-1} / sum(w^p) = -(p/(p-1)) * (u_i^{p-1} / (wmax * sum_up))
    dSp_dw = -(p_smooth / (p_smooth - 1.0)) * (u ** (p_smooth - 1.0)) / (wmax * max(sum_up, 1e-300))
    g_eig = lam * np.log(w_clip + eps_reg) + (1.0 + lam) * dSp_dw
    C = V.T @ Phi
    dJ_df = np.sum((C * C) * g_eig[:, None], axis=0)
    dJ_dz = f * (dJ_df - float(np.dot(f, dJ_df)))
    return -J, -dJ_dz


def make_structured_adversaries(graph: str, d: int, n: int):
    """Build explicit structured adversarial probability distributions (including S_bad, near-IS, mixtures, subgroups)."""
    N = n ** d
    adv = {}
    adv["uniform"] = np.ones(N) / N

    # Build coordinate tuples in Z_n^d
    coords = np.array(np.meshgrid(*([np.arange(n)] * d), indexing="ij")).reshape(d, -1).T  # (N, d)

    # Adjacency test in G^d
    def is_adj_1d(diff):
        if graph in ("C5", "C7"):
            return diff <= 1
        return diff != 1  # C7c: edges at diff 0 (eq), 2, 3; non-edge at diff == 1

    # 1. Exact known optimal independent sets (for calibration!)
    if graph == "C5":
        if d == 1:
            I = [0, 2]
        elif d == 2:
            I = [t * 5 + (2 * t) % 5 for t in range(5)]
        elif d == 3:
            # 10-point IS in C5^3: {0,2} x I5
            I = [a * 25 + t * 5 + (2 * t) % 5 for a in (0, 2) for t in range(5)]
        f = np.zeros(N); f[I] = 1.0 / len(I)
        adv["opt_IS"] = f
    elif graph == "C7":
        if d == 1:
            I = [0, 2, 4]
        elif d == 2:
            pts = [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]
            I = [a * 7 + b for a, b in pts]
        elif d == 3:
            # Known 33-point IS in C7^3 (cyclic-like: {t*(1, 4, 10)?} Let's use exact Lean 33!)
            # Actually construct exact 33 by loading or direct greedy/known cyclic floor(3.5/33 * (1, 6, 15) * t)
            # Better: parse c7Pow3Trie directly from SmallPowers.lean!
            I = load_c7_pow3_exact()
        f = np.zeros(N); f[I] = 1.0 / len(I)
        adv["opt_IS"] = f
    elif graph == "C7c":
        if d == 1:
            I = [0, 1]
        elif d == 2:
            I = [0, 1, 7, 8]  # 2x2 = 4 (actually alpha(C7c^2) = 4!)
        elif d == 3:
            # alpha(C7c^3) = 8 (2^3 = 8)
            I = [a * 49 + b * 7 + c for a in (0, 1) for b in (0, 1) for c in (0, 1)]
        f = np.zeros(N); f[I] = 1.0 / len(I)
        adv["opt_IS"] = f

    # 2. Catch 2's S_bad = {x1 + 2*x2 + 3*x3 = 0 mod 7} (d=3 on C7) and general hyperplanes!
    if graph == "C7" and d == 3:
        mask_sbad = ((coords[:, 0] + 2 * coords[:, 1] + 3 * coords[:, 2]) % 7 == 0)
        f = mask_sbad.astype(np.float64); f /= f.sum()
        adv["S_bad_49"] = f
        # Also test a 2-variable hyperplane {x1 + 2*x2 = 0} (49 pts with Hamming-2 edges)
        mask_h2 = ((coords[:, 0] + 2 * coords[:, 1]) % 7 == 0)
        f2 = mask_h2.astype(np.float64); f2 /= f2.sum()
        adv["hyperplane_120_49"] = f2
        # Also test 1D-padded S_bad mixtures and Hamming-3 over-packed set (34..45 pts)!
        # Take opt_IS (33) + 1..6 vertices having ONLY Hamming-3 edges to opt_IS!
        I_arr = coords[adv["opt_IS"] > 0]
        rem_idx = np.where(adv["opt_IS"] == 0)[0]
        # Score each remaining vertex by max H_7^3 overlap with I_arr
        beta = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        ov_scores = []
        for idx in rem_idx:
            pt = coords[idx]
            diff = np.abs(I_arr - pt[None, :])
            diff = np.minimum(diff, 7 - diff)
            adj = (diff.max(axis=1) <= 1)
            if adj.any():
                dH = (diff[adj] == 1).sum(axis=1)
                tot_ov = float(np.sum(beta ** dH))
                max_ov = float(np.max(beta ** dH))
            else:
                tot_ov, max_ov = 0.0, 0.0
            ov_scores.append((tot_ov, max_ov, idx))
        ov_scores.sort()
        for k_add in (1, 2, 4, 8):
            f_add = adv["opt_IS"].copy()
            for _, _, idx in ov_scores[:k_add]:
                f_add[idx] = 1.0 / (len(I_arr) + k_add)
            f_add /= f_add.sum()
            adv[f"opt_IS_plus_{k_add}_minov"] = f_add

    if graph == "C7" and d == 2:
        # Take opt_IS (10) + 1..4 vertices with ONLY Hamming-2 edge(s) (overlap beta^2 = 0.308)!
        I_arr = coords[adv["opt_IS"] > 0]
        rem_idx = np.where(adv["opt_IS"] == 0)[0]
        beta = 1.0 / (2.0 * math.cos(math.pi / 7.0))
        ov_scores = []
        for idx in rem_idx:
            pt = coords[idx]
            diff = np.abs(I_arr - pt[None, :])
            diff = np.minimum(diff, 7 - diff)
            adj = (diff.max(axis=1) <= 1)
            dH = (diff[adj] == 1).sum(axis=1)
            ov_scores.append((float(np.sum(beta ** dH)), idx))
        ov_scores.sort()
        for k_add in (1, 2, 3, 4):
            f_add = adv["opt_IS"].copy()
            for _, idx in ov_scores[:k_add]:
                f_add[idx] = 1.0 / (10 + k_add)
            f_add /= f_add.sum()
            adv[f"opt_IS_plus_{k_add}_minov"] = f_add
        # Also test subgroups of Z_7^2 of size 7 and coset pairs of size 14 (e.g. {x1 + 3*x2 in {0, 2}})
        for s_set, label in [([0, 2], "coset_pair_14_step2"), ([0, 3], "coset_pair_14_step3"),
                             ([0, 2, 4], "coset_triple_21")]:
            m = np.isin((coords[:, 0] + 2 * coords[:, 1]) % 7, s_set)
            f_c = m.astype(np.float64); f_c /= f_c.sum()
            adv[label] = f_c
        # Also test non-Boolean 1D Lovasz ghost f*(x) = (1 + 2*0.80194...)? Wait: f* is a 2-pt autocorr,
        # test 1-mode cosine wave f(x) propto 1 + a*cos(6pi(x1+2x2)/7)
        for a_amp in (0.5, 0.9):
            w = 1.0 + a_amp * np.cos(6.0 * math.pi * (coords[:, 0] + 2 * coords[:, 1]) / 7.0)
            w = np.maximum(w, 0.0); w /= w.sum()
            adv[f"cos3_wave_{a_amp}"] = w

    # 3. Mixtures (1-t)*opt_IS + t*uniform
    for t in (0.05, 0.2, 0.5, 0.8):
        adv[f"mix_IS_unif_{t}"] = (1.0 - t) * adv["opt_IS"] + t * adv["uniform"]

    return adv


def load_c7_pow3_exact():
    import re
    txt = Path("/home/callard/shannon/ShannonC7/SmallPowers.lean").read_text()
    m = re.search(r"def\s+c7Pow3Trie\s*:\s*Trie7\s+3\s*:=", txt)
    tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", txt[m.end():])
    pos = 0
    def parse(pref):
        nonlocal pos
        tok = tokens[pos]
        if tok == "(":
            pos += 1; res = parse(pref); pos += 1; return res
        if tok == ".empty": pos += 1; return []
        if tok == ".leaf": pos += 1; return [pref]
        if tok == ".node":
            pos += 1; out = []
            for digit in range(7): out.extend(parse(pref + (digit,)))
            return out
        raise ValueError(tok)
    pts = parse(())
    assert len(pts) == 33
    return [a * 49 + b * 7 + c for a, b, c in pts]


def optimize_exp_u1b_for(graph: str, d: int, lambdas: list, n_restarts: int, seed: int):
    n, m1, Phi1, H1, theta, q_vec = build_lovasz_1d(graph)
    Phi = build_kron_phi(Phi1, d)
    N = n ** d
    adv_dict = make_structured_adversaries(graph, d, n)
    rng = np.random.default_rng(seed)

    # First evaluate all structured adversaries (exact S1, S2, Hinf!)
    adv_metrics = {}
    for name, f in adv_dict.items():
        S1, S2, Hinf, _ = eval_rho_metrics(f, Phi)
        adv_metrics[name] = {"S1": S1, "S2": S2, "Hinf": Hinf, "supp": int(np.sum(f > 1e-12))}

    results = []
    for lam in lambdas:
        best_J2 = -1e18
        best_f2 = None
        best_tag2 = ""
        best_S1_2 = best_S2_2 = best_Hinf_2 = 0.0

        # 1. Check all structured adversaries directly + polish from the top ones!
        scored_adv = []
        for name, fm in adv_metrics.items():
            J2 = (1.0 + lam) * fm["S2"] - lam * fm["S1"]
            scored_adv.append((J2, name))
            if J2 > best_J2:
                best_J2 = J2; best_f2 = adv_dict[name].copy(); best_tag2 = f"exact:{name}"
                best_S1_2, best_S2_2, best_Hinf_2 = fm["S1"], fm["S2"], fm["Hinf"]
        scored_adv.sort(reverse=True)

        # 2. Build multi-start logit seeds: top 4 structured adversaries (slightly smoothed) + Dirichlet + sparse!
        starts = []
        for _, aname in scored_adv[:5]:
            f0 = 0.96 * adv_dict[aname] + 0.04 / N
            starts.append((f"from_{aname}", np.log(f0 + 1e-12)))
            # Also polish ONLY on the support of aname (avoiding ker(rho) cusp!)
            f_pure = adv_dict[aname]
            nz = np.where(f_pure > 1e-12)[0]
            if 2 <= len(nz) < N:
                starts.append((f"supp_only_{aname}", (nz, np.log(f_pure[nz]))))

        for r in range(n_restarts):
            if r % 3 == 0:
                alpha = 0.25
            elif r % 3 == 1:
                alpha = 1.0
            else:
                alpha = 5.0
            f0 = rng.dirichlet(np.full(N, alpha))
            starts.append((f"dir_{alpha}_{r}", np.log(f0 + 1e-12)))

        # Sparse random support starts (size near theta^d!)
        k_near = min(N - 1, max(2, int(round(theta ** d)) + 2))
        for r in range(min(6, n_restarts)):
            nz = np.sort(rng.choice(N, size=k_near, replace=False))
            starts.append((f"sparse_{k_near}_{r}", (nz, rng.normal(0.0, 0.3, size=k_near))))

        maxiter = 180 if N <= 125 else 90
        for tag, init in starts:
            if isinstance(init, tuple):
                nz, z0 = init
                Phi_sub = Phi[:, nz]
                res = minimize(
                    val_and_grad_softmax_S2S1, z0, args=(Phi_sub, lam, 1e-14),
                    jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12}
                )
                ez = np.exp(res.x - np.max(res.x))
                f_sub = ez / ez.sum()
                f_full = np.zeros(N)
                f_full[nz] = f_sub
            else:
                res = minimize(
                    val_and_grad_softmax_S2S1, init, args=(Phi, lam, 1e-14),
                    jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12}
                )
                ez = np.exp(res.x - np.max(res.x))
                f_full = ez / ez.sum()
            S1, S2, Hinf, _ = eval_rho_metrics(f_full, Phi)
            J2 = (1.0 + lam) * S2 - lam * S1
            if J2 > best_J2 + 1e-12:
                best_J2 = J2; best_f2 = f_full; best_tag2 = tag
                best_S1_2, best_S2_2, best_Hinf_2 = S1, S2, Hinf

        # 3. Also run H_inf spot-check: F_d^{(inf)}(lam) = max [(1+lam) H_inf - lam S_1]
        best_Jinf = -1e18
        best_tag_inf = ""
        best_S1_inf = best_Hinf_inf = 0.0
        for name, fm in adv_metrics.items():
            Ji = (1.0 + lam) * fm["Hinf"] - lam * fm["S1"]
            if Ji > best_Jinf:
                best_Jinf = Ji; best_tag_inf = f"exact:{name}"
                best_S1_inf, best_Hinf_inf = fm["S1"], fm["Hinf"]
        # Smooth S_40 L-BFGS-B spot-checks from top starts
        for tag, init in starts[:8]:
            if isinstance(init, tuple):
                nz, z0 = init
                Phi_sub = Phi[:, nz]
                res = minimize(
                    val_and_grad_softmax_HinfS1, z0, args=(Phi_sub, lam, 40.0, 1e-14),
                    jac=True, method="L-BFGS-B", options={"maxiter": maxiter // 2, "ftol": 1e-11}
                )
                ez = np.exp(res.x - np.max(res.x))
                f_full = np.zeros(N); f_full[nz] = ez / ez.sum()
            else:
                res = minimize(
                    val_and_grad_softmax_HinfS1, init, args=(Phi, lam, 40.0, 1e-14),
                    jac=True, method="L-BFGS-B", options={"maxiter": maxiter // 2, "ftol": 1e-11}
                )
                ez = np.exp(res.x - np.max(res.x))
                f_full = ez / ez.sum()
            S1, S2, Hinf, _ = eval_rho_metrics(f_full, Phi)
            Ji = (1.0 + lam) * Hinf - lam * S1
            if Ji > best_Jinf + 1e-12:
                best_Jinf = Ji; best_tag_inf = tag
                best_S1_inf, best_Hinf_inf = S1, Hinf

        cap2 = math.exp(best_J2 / d)
        cap_inf = math.exp(best_Jinf / d)
        rec = {
            "graph": graph, "d": d, "lam": lam, "theta": theta,
            "F2_per_d": best_J2 / d, "eff_cap_S2S1": cap2,
            "beats_theta_S2S1": bool(cap2 < theta - 1e-7),
            "S1": best_S1_2, "S2": best_S2_2, "Hinf_at_S2opt": best_Hinf_2,
            "supp_size_S2opt": int(np.sum(best_f2 > 1e-6)),
            "max_f_S2opt": float(best_f2.max()),
            "winner_tag_S2S1": best_tag2,
            "Finf_per_d": best_Jinf / d, "eff_cap_HinfS1": cap_inf,
            "beats_theta_HinfS1": bool(cap_inf < theta - 1e-7),
            "S1_at_Hinfopt": best_S1_inf, "Hinf_at_Hinfopt": best_Hinf_inf,
            "winner_tag_HinfS1": best_tag_inf,
        }
        results.append(rec)
        log(f"  {graph:3s} d={d} lam={lam:5.3f} | theta={theta:.6f} | "
            f"exp(F2/d)={cap2:.6f} (S1-S2={best_S1_2-best_S2_2:.5f}, supp={rec['supp_size_S2opt']:3d}, tag={best_tag2}) | "
            f"exp(Finf/d)={cap_inf:.6f} (tag={best_tag_inf})")

    return {"graph": graph, "d": d, "theta": theta, "adversaries": adv_metrics, "sweep": results}


def main():
    log("=== Exp U1b: Flatness-Penalized Free Energy Sweep (C5, C7, C7c; d=1,2,3) ===")
    lambdas = [4.4, 5.0, 6.2, 7.0, 8.215]
    all_out = {}
    configs = [
        ("C5", 1, 20), ("C5", 2, 24), ("C5", 3, 20),
        ("C7", 1, 20), ("C7", 2, 28), ("C7", 3, 18),
        ("C7c", 1, 20), ("C7c", 2, 24), ("C7c", 3, 20),
    ]
    for graph, d, nr in configs:
        log(f"--- Running {graph} d={d} (restarts={nr}) ---")
        res = optimize_exp_u1b_for(graph, d, lambdas, nr, seed=1000 + d * 100 + len(graph))
        all_out[f"{graph}_d{d}"] = res
        # Save incremental checkpoint after each (graph, d)
        with open(OUT_DIR / "exp_u1b_results.json", "w") as f:
            json.dump(all_out, f, indent=2)

    # Extra high-lambda spot-check on C7 d=3 S_bad & general d=3 to verify exact kill-switch threshold!
    log("--- Extra High-Lambda Kill-Switch Spot-Check on C7 d=2,3 (lam = 10, 15, 25) ---")
    extra = {}
    for d in (2, 3):
        extra[f"C7_d{d}_highlam"] = optimize_exp_u1b_for("C7", d, [10.0, 15.0, 25.0], 14, seed=9000 + d)
    all_out["extra_high_lambda"] = extra
    with open(OUT_DIR / "exp_u1b_results.json", "w") as f:
        json.dump(all_out, f, indent=2)
    log("=== Exp U1b Complete ===")


if __name__ == "__main__":
    main()
