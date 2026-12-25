#!/usr/bin/env python3
r"""Move 45A (M45-A, wick 8c — STRICTLY ZERO-MATMUL):
  Unconstrained Fekete-Subadditive Legendre Free-Energy Dual psi_n(beta):
    psi_n(beta) := (1/n) min_{p in Delta(Z_q^n)} { H_1(p) + (1+beta) ln <p, W^{ox n} p> } + beta ln vt_q
    gamma_n(beta) := psi_n(beta) / beta   =>   Theta(C_7) <= vt_7 * exp(-liminf_n gamma_n(beta)).
  Sweeps beta in {0.2, 0.5, 1, 2, 3, 5, 8, 12, 20, 40} on:
    - Controls C_5^2 (I_5), C_5^4 (KF_chiral)  [expect psi_n(beta) == 0]
    - C_7^{1..5} (N = 7..16,807) from diverse symmetry-broken multi-seeds!
  Pure zero-matmul C99/OpenMP factor-by-factor W^{ox n} convolution + Armijo mirror descent.
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent.parent
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = math.sqrt(5.0)

BANNED_IDS = {
    "matmul", "dot", "vdot", "inner", "outer", "einsum", "tensordot", "kron",
    "svd", "eig", "eigh", "eigvals", "eigvalsh",
}
BANNED_C_TOKS = ("dgemm", "sgemm", "cblas_", "lapack", "blas")


def ast_check(p: Path) -> None:
    t = ast.parse(p.read_text())
    vs = []
    for n in ast.walk(t):
        if isinstance(n, ast.MatMult): vs.append(f"MatMult@{n.lineno}")
        elif isinstance(n, ast.Name) and n.id in BANNED_IDS: vs.append(f"Name({n.id})@{n.lineno}")
        elif isinstance(n, ast.Attribute) and n.attr in BANNED_IDS: vs.append(f"Attr({n.attr})@{n.lineno}")
        elif isinstance(n, ast.Assign):
            for tg in n.targets:
                if isinstance(tg, ast.Name) and re.match(r"C_.*_SRC$", tg.id) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                    low = n.value.value.lower()
                    for tok in BANNED_C_TOKS:
                        if tok in low: vs.append(f"{tg.id}:{tok}@{n.lineno}")
    assert not vs, f"AST violation: {vs}"


C_M45A_SRC = r"""
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>

static void apply_W_q(int q, int n, int N, double u1, const double *x, double *y, double *tmp) {
    memcpy(tmp, x, (size_t)N * sizeof(double));
    int st = 1;
    for (int ax = n - 1; ax >= 0; ax--) {
        int outer = N / (st * q);
        #pragma omp parallel for schedule(static) if(N >= 2401)
        for (int oi = 0; oi < outer; oi++) {
            int b0 = oi * st * q;
            for (int ii = 0; ii < st; ii++) {
                int base = b0 + ii;
                double v[7];
                for (int r = 0; r < q; r++) v[r] = tmp[base + r * st];
                for (int r = 0; r < q; r++) {
                    int rm = (r == 0) ? (q - 1) : (r - 1);
                    int rp = (r == q - 1) ? 0 : (r + 1);
                    y[base + r * st] = v[r] + u1 * (v[rm] + v[rp]);
                }
            }
        }
        if (ax > 0) memcpy(tmp, y, (size_t)N * sizeof(double));
        st *= q;
    }
}

/* Unconstrained Legendre free energy via Armijo backtracking exponentiated gradient:
   f(p) = (1/n) * [ H_1(p) + (1 + beta) * ln(p^T W^{ox n} p) ] + beta * ln(vt)
   grad_i = (1/n) * [ -(ln p_i + 1) + 2*(1+beta)*(Wp)_i / E ] */
void solve_legendre(int q, int n, int N, double u1, double vt, double beta, int max_iter,
                    double *p_io, double *out_psi, double *out_delta, double *out_eta,
                    double *out_h1_n, double *out_l2) {
    double *Wp = (double *)malloc((size_t)N * sizeof(double));
    double *g = (double *)malloc((size_t)N * sizeof(double));
    double *p_try = (double *)malloc((size_t)N * sizeof(double));
    double *W_try = (double *)malloc((size_t)N * sizeof(double));
    double *tmp = (double *)malloc((size_t)N * sizeof(double));
    double inv_n = 1.0 / (double)n;
    double c_b = beta * log(vt);
    double logvt = log(vt);

    double sp = 0.0;
    for (int i = 0; i < N; i++) {
        if (p_io[i] < 0.0) p_io[i] = 0.0;
        sp += p_io[i];
    }
    if (sp <= 0.0) { for (int i = 0; i < N; i++) p_io[i] = 1.0 / (double)N; }
    else { for (int i = 0; i < N; i++) p_io[i] /= sp; }

    double step = (beta > 5.0) ? (0.4 / (1.0 + 0.08 * beta)) : 0.4;
    for (int it = 0; it < max_iter; it++) {
        apply_W_q(q, n, N, u1, p_io, Wp, tmp);
        double E = 0.0, H = 0.0;
        #pragma omp parallel for reduction(+:E,H) schedule(static) if(N >= 2401)
        for (int i = 0; i < N; i++) {
            double pi = p_io[i];
            E += pi * Wp[i];
            if (pi > 1e-300) H -= pi * log(pi);
        }
        if (E < 1e-300) E = 1e-300;
        double f_cur = (H + (1.0 + beta) * log(E)) * inv_n + c_b;
        double cE = 2.0 * (1.0 + beta) / E;
        double gmin = 1e300;
        double gmax = -1e300;
        for (int i = 0; i < N; i++) {
            double pi = p_io[i];
            double gi = (pi > 1e-300 ? -(log(pi) + 1.0) : 689.0) + cE * Wp[i];
            gi *= inv_n;
            g[i] = gi;
            if (pi > 1e-250) {
                if (gi < gmin) gmin = gi;
                if (gi > gmax) gmax = gi;
            }
        }
        /* Directional derivative on active support (approx via centered g) */
        double s = step;
        double span = gmax - gmin;
        if (span > 1e-12 && s * span > 6.0) s = 6.0 / span;
        int accepted = 0;
        double s_cur = s;
        for (int ls = 0; ls < 12; ls++) {
            double z = 0.0;
            for (int i = 0; i < N; i++) {
                double pi = p_io[i];
                double v = (pi > 1e-250) ? (pi * exp(-s_cur * (g[i] - gmin))) : 0.0;
                p_try[i] = v;
                z += v;
            }
            if (z <= 0.0 || !isfinite(z)) { s_cur *= 0.5; continue; }
            double invz = 1.0 / z;
            for (int i = 0; i < N; i++) p_try[i] *= invz;
            apply_W_q(q, n, N, u1, p_try, W_try, tmp);
            double Et = 0.0, Ht = 0.0;
            #pragma omp parallel for reduction(+:Et,Ht) schedule(static) if(N >= 2401)
            for (int i = 0; i < N; i++) {
                double pi = p_try[i];
                Et += pi * W_try[i];
                if (pi > 1e-300) Ht -= pi * log(pi);
            }
            if (Et < 1e-300) Et = 1e-300;
            double f_try = (Ht + (1.0 + beta) * log(Et)) * inv_n + c_b;
            if (f_try < f_cur - 1e-14) {
                memcpy(p_io, p_try, (size_t)N * sizeof(double));
                if (ls == 0 && step < 1.5) step *= 1.15;
                accepted = 1;
                break;
            }
            s_cur *= 0.5;
        }
        if (!accepted) break;
    }

    apply_W_q(q, n, N, u1, p_io, Wp, tmp);
    double E = 0.0, H = 0.0, l2 = 0.0;
    for (int i = 0; i < N; i++) {
        double pi = p_io[i];
        E += pi * Wp[i];
        l2 += pi * pi;
        if (pi > 1e-300) H -= pi * log(pi);
    }
    if (E < 1e-300) E = 1e-300;
    *out_h1_n = H * inv_n;
    *out_delta = (H + log(E)) * inv_n;
    *out_eta = log(E) * inv_n + logvt;
    *out_psi = (H + (1.0 + beta) * log(E)) * inv_n + c_b;
    *out_l2 = l2;
    free(Wp); free(g); free(p_try); free(W_try); free(tmp);
}
"""


def parse_lean_trie(text: str, def_name: str, depth: int) -> list[tuple[int, ...]]:
    m = re.search(rf"def {re.escape(def_name)}\s*:\s*Trie7\s+{depth}\s*:=\s*(.*?)(?=\n\n|\n/--|\nprivate |\ndef |\ntheorem )", text, re.S)
    assert m, f"Missing {def_name}"
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(1))
    pos = [0]
    def rd():
        t = toks[pos[0]]; pos[0] += 1
        if t == "(": v = rd(); assert toks[pos[0]] == ")"; pos[0] += 1; return v
        if t == ".empty": return None
        if t == ".leaf": return "L"
        if t == ".node": return [rd() for _ in range(7)]
        raise ValueError(t)
    pts = []
    def walk(node, pre):
        if node is None: return
        if node == "L": pts.append(pre); return
        for i, ch in enumerate(node): walk(ch, pre + (i,))
    walk(rd(), ())
    return pts


def find_f(rel: str) -> Path:
    loc = HERE / Path(rel).name
    return loc if loc.exists() else REPO / rel


def build_seeds(q: int, n: int, rng: np.random.Generator, sp_txt: str) -> tuple[list[tuple[str, np.ndarray]], int]:
    N = q ** n
    def pts_to_p(pts):
        v = np.zeros(N, dtype=np.float64)
        for w in pts:
            idx = 0
            for x in w: idx = idx * q + x
            v[idx] += 1.0
        return v / v.sum()

    seeds = []
    alpha_n = 0
    if q == 5 and n == 2:
        pts = [(a, (2 * a) % 5) for a in range(5)]
        alpha_n = 5
        seeds.append(("u_I5", pts_to_p(pts)))
    elif q == 5 and n == 4:
        pts = [(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)]
        alpha_n = 25
        seeds.append(("u_KF_chiral", pts_to_p(pts)))
    else:
        if n == 1:
            pts = [(0,), (2,), (4,)]; alpha_n = 3
            seeds.append(("u_I3", pts_to_p(pts)))
        elif n == 2:
            pts = [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]; alpha_n = 10
            seeds.append(("u_I10", pts_to_p(pts)))
        elif n == 3:
            pts = parse_lean_trie(sp_txt, "c7Pow3Trie", 3); alpha_n = 33
            seeds.append(("u_I33", pts_to_p(pts)))
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3", pts_to_p(H3)))
        elif n == 4:
            pts = parse_lean_trie(sp_txt, "c7Pow4Trie", 4); alpha_n = 108
            seeds.append(("u_I108", pts_to_p(pts)))
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3xZ7", pts_to_p([w + (x,) for w in H3 for x in range(7)])))
        elif n == 5:
            pts = [(i,) + w for i in range(7) for w in parse_lean_trie(sp_txt, f"ps367Slice{i}", 4)]
            alpha_n = 367
            seeds.append(("u_I367", pts_to_p(pts)))
            H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
            seeds.append(("H3xZ7_2", pts_to_p([w + (x, y) for w in H3 for x in range(7) for y in range(7)])))

    base = seeds[0][1]
    seeds.append(("mix_0.7_code", 0.7 * base + 0.3 / N))
    seeds.append(("mix_0.2_code", 0.2 * base + 0.8 / N))
    # Add small symmetry-breaking noise to code seed + uniform
    n1 = rng.uniform(0.0, 1.0, size=N); n1 /= n1.sum()
    seeds.append(("code_noisy", 0.85 * base + 0.15 * n1))
    if len(seeds) >= 2 and seeds[1][0].startswith("H3"):
        n2 = rng.uniform(0.0, 1.0, size=N); n2 /= n2.sum()
        seeds.append(("H3_noisy", 0.85 * seeds[1][1] + 0.15 * n2))
    for si in range(2 if n <= 4 else 1):
        v = rng.exponential(1.0, size=N)
        seeds.append((f"dir_{si}", v / v.sum()))
    return seeds, alpha_n


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m45a_leg.c"; so_path = HERE / "m45a_leg.so"
    c_path.write_text(C_M45A_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_legendre.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    sp_txt = find_f("ShannonC7/SmallPowers.lean").read_text()
    rng = np.random.default_rng(4501)
    betas = (0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0)
    psi_o = ctypes.c_double(0.0); del_o = ctypes.c_double(0.0)
    eta_o = ctypes.c_double(0.0); h1_o = ctypes.c_double(0.0); l2_o = ctypes.c_double(0.0)

    def run_graph(q: int, n: int, max_iter: int) -> dict:
        N = q ** n
        u1 = U1_C7 if q == 7 else U1_C5
        vt = VT_C7 if q == 7 else VT_C5
        seeds, alpha_n = build_seeds(q, n, rng, sp_txt)
        code_eta = math.log(vt / (alpha_n ** (1.0 / n)))
        curve = []
        beta_c = None
        best_gamma = 0.0
        best_gamma_beta = None
        for beta in betas:
            code_psi = beta * code_eta
            best = None
            for snm, sp in seeds:
                p = np.ascontiguousarray(sp.copy(), dtype=np.float64)
                lib.solve_legendre(q, n, N, u1, vt, beta, max_iter,
                                   p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                                   ctypes.byref(psi_o), ctypes.byref(del_o), ctypes.byref(eta_o),
                                   ctypes.byref(h1_o), ctypes.byref(l2_o))
                rec = {
                    "seed": snm, "psi": float(psi_o.value), "gamma": float(psi_o.value) / beta,
                    "delta": float(del_o.value), "eta": float(eta_o.value),
                    "H1_div_n": float(h1_o.value), "l2": float(l2_o.value),
                }
                if best is None or rec["psi"] < best["psi"]:
                    best = rec
            if best["psi"] < code_psi - 1e-6 and beta_c is None:
                beta_c = beta
            if best["gamma"] > best_gamma:
                best_gamma = best["gamma"]; best_gamma_beta = beta
            curve.append({
                "beta": beta, "code_psi": code_psi, "best": best,
                "beats_code": bool(best["psi"] < code_psi - 1e-6),
                "theta_ub": vt * math.exp(-best["gamma"]),
            })
        return {
            "q": q, "n": n, "N": N, "alpha_n": alpha_n, "code_eta": code_eta,
            "beta_c": beta_c, "gamma_star": best_gamma, "gamma_star_beta": best_gamma_beta,
            "theta_ub_star": vt * math.exp(-best_gamma),
            "curve": curve,
        }

    out = {"betas": list(betas), "controls_c5": {}, "c7": {}, "fekete_checks": []}
    for n in (2, 4):
        res = run_graph(5, n, 180)
        out["controls_c5"][f"n_{n}"] = res
        mx = max(abs(c["best"]["psi"]) for c in res["curve"])
        print(f"  [Legendre ctrl C_5^{n}] max|psi|={mx:.2e}", flush=True)

    for n in (1, 2, 3, 4, 5):
        ts = time.perf_counter()
        mi = 280 if n <= 3 else (220 if n == 4 else 160)
        res = run_graph(7, n, mi)
        out["c7"][f"n_{n}"] = res
        print(f"  [Legendre C_7^{n}] alpha={res['alpha_n']} code_eta={res['code_eta']:.5f} beta_c={res['beta_c']} "
              f"gamma*={res['gamma_star']:.5f}@b={res['gamma_star_beta']} th_ub={res['theta_ub_star']:.5f} ({time.perf_counter()-ts:.1f}s)", flush=True)

    # Fekete subadditivity check: (n1+n2) * psi_{n1+n2}(beta) <= n1 * psi_{n1}(beta) + n2 * psi_{n2}(beta)
    max_viol = 0.0
    for n1, n2 in ((1, 1), (1, 2), (2, 2), (2, 3)):
        s1 = out["c7"][f"n_{n1}"]["curve"]
        s2 = out["c7"][f"n_{n2}"]["curve"]
        s12 = out["c7"][f"n_{n1+n2}"]["curve"]
        mv = 0.0
        for c1, c2, c12 in zip(s1, s2, s12):
            v = (n1 + n2) * c12["best"]["psi"] - (n1 * c1["best"]["psi"] + n2 * c2["best"]["psi"])
            if v > mv: mv = v
        max_viol = max(max_viol, mv)
        out["fekete_checks"].append({"pair": [n1, n2], "max_viol": mv})
    out["fekete_max_viol"] = max_viol
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [Fekete subadditivity] max_viol={max_viol:.2e}", flush=True)
    (HERE / "m45a_legendre_free_energy_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 45A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
