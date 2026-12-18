#!/usr/bin/env python3
"""
Metadata Probe M1: Scaling Anatomy of Binary {0,1} Idempotence Defect (sigma, S = B_d sigma)
Compares C_5 (self-complementary, n=5), C_7 (cubic-Pisot, n=7), and C_7^c / C_7 over d=1..5,
across both p*-initialized L-BFGS-B and exact-witness-warm-started perturbations.
"""
import json
import math
import os
import re
import time
import numpy as np
from scipy.optimize import linprog, minimize

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C5 = math.sqrt(5.0)
R1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
R1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
OUT_DIR = "/home/callard/shannon/research/02_discovery_stages/stage10/metadata"


def parse_trie(expr, depth):
    tokens = re.findall(r"\.node|\.empty|\.leaf", expr)
    it = iter(tokens)
    words = []

    def rec(prefix, d):
        tok = next(it)
        if tok == ".empty":
            return
        elif tok == ".leaf":
            words.append(tuple(prefix))
        elif tok == ".node":
            for i in range(7):
                rec(prefix + [i], d - 1)

    rec([], depth)
    return words


def extract_def_block(text, name):
    m = re.search(rf"(?:private\s+)?def {name}\s*:[^=]+:=\s*(.*?)(?=\n(?:/--|private |def |theorem ))", text, re.S)
    return m.group(1)


def load_c7_witness(d):
    if d == 1:
        return [(0,), (2,), (4,)]
    if d == 2:
        return [(0, 1), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    with open("/home/callard/shannon/ShannonC7/SmallPowers.lean", "r") as f:
        sp = f.read()
    if d == 3:
        return parse_trie(extract_def_block(sp, "c7Pow3Trie"), 3)
    if d == 4:
        return parse_trie(extract_def_block(sp, "c7Pow4Trie"), 4)
    if d == 5:
        pts = []
        for i in range(7):
            pts.extend([(i,) + p for p in parse_trie(extract_def_block(sp, f"ps367Slice{i}"), 4)])
        return pts
    raise ValueError(d)


def load_c5_witness(d):
    # Optimal for even d (I_5^{d/2}), (0,2) x I_5^{(d-1)/2} for odd d
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    pts = [()]
    rem = d
    while rem >= 2:
        pts = [p + q for p in pts for q in I5]
        rem -= 2
    if rem == 1:
        pts = [p + (x,) for p in pts for x in (0, 2)]
    return pts


def gen_compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in gen_compositions(n - i, k - 1):
            yield (i,) + rest


def multinom(tup):
    res = math.factorial(sum(tup))
    for x in tup:
        res //= math.factorial(x)
    return res


def get_c7_pstar_spectrum(d):
    C1D = np.zeros((4, 4))
    for f in range(4):
        for t in range(4):
            C1D[f, t] = 1.0 if t == 0 else 2.0 * math.cos(2.0 * math.pi * f * t / 7.0)
    pair_types = [(0, 1), (1, 2), (2, 3), (3, 3)]
    alphas = {1: 3, 2: 10, 3: 33, 4: 108}
    orbits = list(gen_compositions(d, 4))
    idx = {o: i for i, o in enumerate(orbits)}
    N_orb = len(orbits)
    mult = np.array([multinom(o) * (2 ** (d - o[0])) for o in orbits], dtype=float)
    c_obj = -mult
    A_eq, b_eq = [], []
    row0 = np.zeros(N_orb); row0[idx[(d, 0, 0, 0)]] = 1.0
    A_eq.append(row0); b_eq.append(1.0)
    for c1 in range(1, d + 1):
        row = np.zeros(N_orb); row[idx[(d - c1, c1, 0, 0)]] = 1.0
        A_eq.append(row); b_eq.append(0.0)
    A_ub, b_ub = [], []
    for f in orbits:
        poly = {(0, 0, 0, 0): 1.0}
        for a in range(4):
            for _ in range(f[a]):
                np2 = {}
                for mon, val in poly.items():
                    for b in range(4):
                        nm = list(mon); nm[b] += 1; nm = tuple(nm)
                        np2[nm] = np2.get(nm, 0.0) + val * C1D[a, b]
                poly = np2
        row = np.zeros(N_orb)
        for c, val in poly.items():
            row[idx[c]] = -val
        A_ub.append(row); b_ub.append(0.0)
    for b in orbits:
        poly = {(0, 0, 0, 0): 1.0}
        for a in range(4):
            u, v = pair_types[a]
            for _ in range(b[a]):
                np2 = {}
                for mon, val in poly.items():
                    for chosen in (u, v):
                        nm = list(mon); nm[chosen] += 1; nm = tuple(nm)
                        np2[nm] = np2.get(nm, 0.0) + val
                poly = np2
        row = np.zeros(N_orb)
        for c, val in poly.items():
            row[idx[c]] = val
        A_ub.append(row); b_ub.append(1.0)
    for k in [1, 2]:
        if k > d:
            continue
        base_poly = {(0, 0, 0, 0): 1.0}
        for _ in range(k):
            np2 = {}
            for mon, val in base_poly.items():
                for chosen, w in [(0, 1.0), (1, 2.0), (2, 2.0), (3, 2.0)]:
                    nm = list(mon); nm[chosen] += 1; nm = tuple(nm)
                    np2[nm] = np2.get(nm, 0.0) + val * w
            base_poly = np2
        for b in gen_compositions(d - k, 4):
            poly = dict(base_poly)
            for a in range(4):
                u, v = pair_types[a]
                for _ in range(b[a]):
                    np2 = {}
                    for mon, val in poly.items():
                        for chosen in (u, v):
                            nm = list(mon); nm[chosen] += 1; nm = tuple(nm)
                            np2[nm] = np2.get(nm, 0.0) + val
                    poly = np2
            row = np.zeros(N_orb)
            for c, val in poly.items():
                row[idx[c]] = val
            A_ub.append(row); b_ub.append(float(alphas[k]))
    res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  A_eq=np.array(A_eq), b_eq=np.array(b_eq),
                  bounds=(0, 1), method="highs")
    assert res.success
    p_orb = res.x
    M_star = -res.fun
    p_grid = np.zeros((7,) * d, dtype=np.float64)
    for z in np.ndindex((7,) * d):
        c = [0, 0, 0, 0]
        for zi in z:
            c[min(zi, 7 - zi)] += 1
        p_grid[z] = p_orb[idx[tuple(c)]]
    hat_p = np.maximum(0.0, np.real(np.fft.fftn(p_grid)))
    return M_star, hat_p


def get_c5_lovasz_hat(d):
    phi1 = np.array([(1.0 + 2.0 * R1_C5 * math.cos(2.0 * math.pi * k / 5.0)) / (1.0 + 2.0 * R1_C5) for k in range(5)])
    # Lovasz autocorrelation hat_p_1d for C5 is proportional to (1 + A-eig) filter:
    # Actually 1D optimal Lovasz p^*(0)=1, p^*(+-1)=0, p^*(+-2)=r1/sqrt(5)? Wait:
    # sum_{x in C5} = 1 + 2 p2 = sqrt(5) => p2 = (sqrt(5)-1)/2 = r1!
    p1d = np.array([1.0, 0.0, R1_C5, R1_C5, 0.0], dtype=np.float64)
    p_grid = np.ones((5,) * d, dtype=np.float64)
    for ax in range(d):
        sh = [1] * d; sh[ax] = 5
        p_grid = p_grid * p1d.reshape(sh)
    hat_p = np.maximum(0.0, np.real(np.fft.fftn(p_grid)))
    return THETA_C5 ** d, hat_p


def build_fourier_structures(n, d):
    shape = (n,) * d
    N = n ** d
    r1 = 1.0 / (2.0 * math.cos(math.pi / n))
    phi1 = np.array([(1.0 + 2.0 * r1 * math.cos(2.0 * math.pi * k / n)) / (1.0 + 2.0 * r1) for k in range(n)], dtype=np.float64)
    B1 = np.array([1.0 + np.exp(2j * math.pi * k / n) for k in range(n)], dtype=np.complex128)
    Phi = np.ones(shape, dtype=np.float64)
    B_hat = np.ones(shape, dtype=np.complex128)
    for ax in range(d):
        sh = [1] * d; sh[ax] = n
        Phi = Phi * phi1.reshape(sh)
        B_hat = B_hat * B1.reshape(sh)
    is_A = Phi > 1e-12
    is_A[tuple([0] * d)] = False
    is_Z = Phi <= 1e-12
    half = (n - 1) // 2
    all_xi = np.array(list(np.ndindex(shape)), dtype=np.int32)
    pos_mask = np.zeros(N, dtype=bool)
    neg_idx = np.zeros(N, dtype=np.int32)
    strides = np.array([n ** (d - 1 - ax) for ax in range(d)], dtype=np.int32)
    pos_set = set(range(1, half + 1))
    for idx_flat in range(1, N):
        xi = all_xi[idx_flat]
        neg_idx[idx_flat] = int(np.dot((-xi) % n, strides))
        for j in range(d):
            if xi[j] != 0:
                if int(xi[j]) in pos_set:
                    pos_mask[idx_flat] = True
                break
    pos_flat = np.where(pos_mask)[0]
    phi_flat = Phi.reshape(-1)
    is_Z_flat = is_Z.reshape(-1)
    is_A_flat = is_A.reshape(-1)
    pos_Z = pos_flat[is_Z_flat[pos_flat]]
    neg_Z = neg_idx[pos_Z]
    pos_A = pos_flat[is_A_flat[pos_flat]]
    neg_A = neg_idx[pos_A]
    # Hamming shell per frequency (number of nonzero coords, and k1..k_half counts)
    freq_shells = np.sum(all_xi != 0, axis=1).reshape(shape)
    return {
        "n": n, "d": d, "N": N, "shape": shape,
        "Phi": Phi, "B_hat": B_hat, "is_A": is_A, "is_Z": is_Z,
        "pos_Z": pos_Z, "neg_Z": neg_Z, "pos_A": pos_A, "neg_A": neg_A,
        "phi_A": phi_flat[pos_A], "all_xi": all_xi, "freq_shells": freq_shells,
    }


def optimize_run(st, M_target, u0_hat_Z, init_kind, maxiter=450, pen_act=2000.0, act_cap=1.0, seed=1):
    n, d, N, shape = st["n"], st["d"], st["N"], st["shape"]
    B_hat = st["B_hat"]
    pos_Z, neg_Z, pos_A, neg_A, phi_A = st["pos_Z"], st["neg_Z"], st["pos_A"], st["neg_A"], st["phi_A"]
    nZ, nA = len(pos_Z), len(pos_A)
    rng = np.random.default_rng(seed)

    if init_kind == "pstar_rand":
        th0 = rng.uniform(-math.pi, math.pi, size=nZ)
        valsZ0 = np.abs(u0_hat_Z) * np.exp(1j * th0)
        valsA0 = rng.normal(0.0, 0.01 / math.sqrt(max(1, nA)), size=nA) + 1j * rng.normal(0.0, 0.01 / math.sqrt(max(1, nA)), size=nA)
    elif init_kind == "witness_warm":
        # u0_hat_Z is full flat spectrum of exact witness / M_wit
        valsZ0 = u0_hat_Z[pos_Z] + rng.normal(0.0, 0.005 / math.sqrt(max(1, nZ)), size=nZ) + 1j * rng.normal(0.0, 0.005 / math.sqrt(max(1, nZ)), size=nZ)
        valsA0 = u0_hat_Z[pos_A] + rng.normal(0.0, 0.002 / math.sqrt(max(1, nA)), size=nA) + 1j * rng.normal(0.0, 0.002 / math.sqrt(max(1, nA)), size=nA)
    else:
        raise ValueError(init_kind)

    x0 = np.concatenate([np.real(valsZ0), np.imag(valsZ0), np.real(valsA0), np.imag(valsA0)])

    def eval_fields(u_hat_flat):
        f_hat = (M_target * u_hat_flat).reshape(shape)
        sigma = np.real(np.fft.ifftn(f_hat))
        S = np.real(np.fft.ifftn(B_hat * f_hat))
        L_bin = float(np.sum((sigma ** 2 - sigma) ** 2))
        L_box = float(np.sum((S ** 2 - S) ** 2))
        act_E = float(2.0 * np.sum(phi_A * (np.abs(u_hat_flat[pos_A]) ** 2)))
        return sigma, S, L_bin, L_box, act_E

    def obj_grad(vec):
        reZ = vec[:nZ]; imZ = vec[nZ:2 * nZ]
        reA = vec[2 * nZ:2 * nZ + nA]; imA = vec[2 * nZ + nA:]
        u_hat = np.zeros(N, dtype=np.complex128)
        u_hat[0] = 1.0 + 0j
        u_hat[pos_Z] = reZ + 1j * imZ; u_hat[neg_Z] = reZ - 1j * imZ
        u_hat[pos_A] = reA + 1j * imA; u_hat[neg_A] = reA - 1j * imA
        sigma, S, L_bin, L_box, act_E = eval_fields(u_hat)
        g_sig = 2.0 * (sigma ** 2 - sigma) * (2.0 * sigma - 1.0)
        g_S = 2.0 * (S ** 2 - S) * (2.0 * S - 1.0)
        g_tot_hat = np.fft.fftn(g_sig) + np.conj(B_hat) * np.fft.fftn(g_S)
        g_u = (2.0 * M_target / N) * g_tot_hat.reshape(-1)
        g_reZ = np.real(g_u[pos_Z]); g_imZ = np.imag(g_u[pos_Z])
        g_reA = np.real(g_u[pos_A]); g_imA = np.imag(g_u[pos_A])
        loss = L_bin + L_box
        if act_E > act_cap:
            excess = act_E - act_cap
            loss += pen_act * (excess ** 2)
            coeff = 2.0 * pen_act * excess * 4.0 * phi_A
            g_reA += coeff * reA; g_imA += coeff * imA
        return loss, np.concatenate([g_reZ, g_imZ, g_reA, g_imA])

    res = minimize(obj_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-8})
    vec = res.x
    u_hat = np.zeros(N, dtype=np.complex128); u_hat[0] = 1.0 + 0j
    u_hat[pos_Z] = vec[:nZ] + 1j * vec[nZ:2 * nZ]; u_hat[neg_Z] = np.conj(u_hat[pos_Z])
    u_hat[pos_A] = vec[2 * nZ:2 * nZ + nA] + 1j * vec[2 * nZ + nA:]; u_hat[neg_A] = np.conj(u_hat[pos_A])
    sigma, S, L_bin, L_box, act_E = eval_fields(u_hat)

    # Spectral breakdown of defect vectors d_sig = sigma^2 - sigma, d_S = S^2 - S across shells
    ds_hat = np.abs(np.fft.fftn(sigma ** 2 - sigma)) ** 2
    dS_hat = np.abs(np.fft.fftn(S ** 2 - S)) ** 2
    sig_A_frac = float(np.sum(ds_hat[st["is_A"]]) / max(1e-18, np.sum(ds_hat)))
    S_A_frac = float(np.sum(dS_hat[st["is_A"]]) / max(1e-18, np.sum(dS_hat)))
    # Highest-weight half-shell vs low-weight shells of d_S
    shells = st["freq_shells"]
    S_maxshell_frac = float(np.sum(dS_hat[shells == d]) / max(1e-18, np.sum(dS_hat)))
    # Shell-1 + Shell-2 energy of u_hat itself
    u_g = u_hat.reshape(shape)
    uZ_low = float(np.sum(np.abs(u_g[st["is_Z"] & (shells <= 2)]) ** 2))
    uZ_tot = float(np.sum(np.abs(u_g[st["is_Z"]]) ** 2))

    # Threshold round sigma > 0.5 edge count
    sig_bin = (sigma > 0.5).astype(np.float64)
    box3 = sig_bin.copy()
    for ax in range(d):
        box3 = box3 + np.roll(box3, 1, axis=ax) + np.roll(box3, -1, axis=ax)
    edges = int(round(float(np.sum(sig_bin * (box3 - 1.0)) / 2.0)))

    return {
        "n": n, "d": d, "c": float(M_target ** (1.0 / d)), "M_target": float(M_target),
        "init": init_kind, "L_bin": L_bin, "L_box": L_box, "L_tot": L_bin + L_box,
        "def_per_M": (L_bin + L_box) / M_target, "bin_per_M": L_bin / M_target, "box_per_M": L_box / M_target,
        "box_per_nd": L_box / N, "act_E": act_E,
        "d_sig_A_frac": sig_A_frac, "d_S_A_frac": S_A_frac, "d_S_maxshell_frac": S_maxshell_frac,
        "uZ_low_frac": uZ_low / max(1e-18, uZ_tot),
        "M_round": int(np.sum(sig_bin)), "round_edges": edges, "nit": int(res.nit),
    }


def main():
    t0 = time.time()
    out = []
    print("=== M1: {0,1} (sigma, S = B_d sigma) IDEMPOTENCE SCALING (C_5 vs C_7, d=1..5) ===", flush=True)

    # 1. C_5 d=1..5
    print("\n--- [C_5 at c = sqrt(5)] ---", flush=True)
    for d in [1, 2, 3, 4, 5]:
        st = build_fourier_structures(5, d)
        M_star, hat_p = get_c5_lovasz_hat(d)
        u_pstar_Z = np.sqrt(hat_p.reshape(-1)[st["pos_Z"]] / M_star)
        pts_w = load_c5_witness(d)
        sig_w = np.zeros(st["shape"], dtype=np.float64)
        for p in pts_w:
            sig_w[p] = 1.0
        u_wit = np.fft.fftn(sig_w).reshape(-1) / len(pts_w)

        for init_kind, u0 in [("pstar_rand", u_pstar_Z), ("witness_warm", u_wit)]:
            best = None
            for seed in [1, 2]:
                r = optimize_run(st, M_star, u0, init_kind, maxiter=400, seed=seed)
                if best is None or r["L_tot"] < best["L_tot"]:
                    best = r
            out.append(best)
            print(f"C5 d={d} c=sqrt5 {init_kind:<12} | L_bin={best['L_bin']:8.4f} L_box={best['L_box']:8.4f} "
                  f"def/M={best['def_per_M']:.6f} act_E={best['act_E']:.4f} round={best['M_round']}({best['round_edges']}e)", flush=True)

    # 2. C_7 d=1..5
    print("\n--- [C_7 at c in {3.25884, 3.29, vartheta}] ---", flush=True)
    for d in [1, 2, 3, 4, 5]:
        st = build_fourier_structures(7, d)
        M_star, hat_p = get_c7_pstar_spectrum(d)
        u_pstar_Z = np.sqrt(hat_p.reshape(-1)[st["pos_Z"]] / M_star)
        pts_w = load_c7_witness(d)
        sig_w = np.zeros(st["shape"], dtype=np.float64)
        for p in pts_w:
            sig_w[p] = 1.0
        u_wit = np.fft.fftn(sig_w).reshape(-1) / len(pts_w)

        targets = [("W26", 3.258840066218353 ** d), ("3.29", 3.29 ** d), ("theta", M_star)]
        for t_lbl, M_tgt in targets:
            for init_kind, u0 in [("pstar_rand", u_pstar_Z), ("witness_warm", u_wit)]:
                best = None
                seeds = [1, 2] if d <= 4 else [1]
                for seed in seeds:
                    r = optimize_run(st, M_tgt, u0, init_kind, maxiter=350, seed=seed)
                    if best is None or r["L_tot"] < best["L_tot"]:
                        best = r
                best["target_label"] = t_lbl
                out.append(best)
                print(f"C7 d={d} {t_lbl:<5} {init_kind:<12} | L_bin={best['L_bin']:8.3f} L_box={best['L_box']:8.3f} "
                      f"def/M={best['def_per_M']:.5f} bin/M={best['bin_per_M']:.5f} box/M={best['box_per_M']:.5f} "
                      f"act_E={best['act_E']:.3f} dS_A={best['d_S_A_frac']:.2f} round={best['M_round']}({best['round_edges']}e)", flush=True)

    with open(os.path.join(OUT_DIR, "m1_idempotence_scaling.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[M1 DONE] elapsed={time.time()-t0:.2f}s -> m1_idempotence_scaling.json", flush=True)


if __name__ == "__main__":
    main()
