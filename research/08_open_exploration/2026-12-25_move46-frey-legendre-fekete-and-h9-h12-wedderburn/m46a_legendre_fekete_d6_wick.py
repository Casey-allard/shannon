#!/usr/bin/env python3
r"""Move 46A (M46-A, wick 8c — STRICTLY ZERO-MATMUL):
  Product-Seeded Legendre Free-Energy Dual psi_n(beta) through C_7^6 (N = 117,649):
    psi_n(beta) := (1/n) min_{p in Delta(Z_q^n)} { H_1(p) + (1+beta) ln <p, W^{ox n} p> } + beta ln vt_q
  Closes Move 45A's high-beta Fekete seeding gap by seeding every (n, beta) with ALL
  exact optimal lower-dimension product laws p_{n1}^* ox p_{n2}^* (n1 + n2 = n),
  plus u_{I_n} (I_3..I_1120), H_3 / H_3^{ox 2}, and noisy/Dirichlet seeds.
  Audits ALL 9 Fekete pairs through n=6 and records exact entangled_gain = best_prod - best_psi!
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


C_M46A_SRC = r"""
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
    for (int i = 0; i < N; i++) { if (p_io[i] < 0.0) p_io[i] = 0.0; sp += p_io[i]; }
    if (sp <= 0.0) { for (int i = 0; i < N; i++) p_io[i] = 1.0 / (double)N; }
    else { double invsp = 1.0 / sp; for (int i = 0; i < N; i++) p_io[i] *= invsp; }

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
        double gmin = 1e300, gmax = -1e300;
        for (int i = 0; i < N; i++) {
            double pi = p_io[i];
            double gi = ((pi > 1e-300 ? -(log(pi) + 1.0) : 689.0) + cE * Wp[i]) * inv_n;
            g[i] = gi;
            if (pi > 1e-250) { if (gi < gmin) gmin = gi; if (gi > gmax) gmax = gi; }
        }
        double s_cur = step;
        double span = gmax - gmin;
        if (span > 1e-12 && s_cur * span > 6.0) s_cur = 6.0 / span;
        int accepted = 0;
        for (int ls = 0; ls < 12; ls++) {
            double z = 0.0;
            #pragma omp parallel for reduction(+:z) schedule(static) if(N >= 2401)
            for (int i = 0; i < N; i++) {
                double pi = p_io[i];
                double v = (pi > 1e-250) ? (pi * exp(-s_cur * (g[i] - gmin))) : 0.0;
                p_try[i] = v;
                z += v;
            }
            if (z <= 0.0 || !isfinite(z)) { s_cur *= 0.5; continue; }
            double invz = 1.0 / z;
            #pragma omp parallel for schedule(static) if(N >= 2401)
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
    #pragma omp parallel for reduction(+:E,H,l2) schedule(static) if(N >= 2401)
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


def prod_vec(p1: np.ndarray, p2: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray((p1[:, None] * p2[None, :]).ravel(), dtype=np.float64)


def pts_to_p(q: int, n: int, pts: list[tuple[int, ...]]) -> np.ndarray:
    N = q ** n
    v = np.zeros(N, dtype=np.float64)
    for w in pts:
        idx = 0
        for x in w: idx = idx * q + x
        v[idx] += 1.0
    return v / v.sum()


def main() -> None:
    t0 = time.perf_counter()
    ast_check(Path(__file__).resolve())
    print("[Gate] AST ZERO-MATMUL CHECK PASSED", flush=True)
    c_path = HERE / "m46a_leg.c"; so_path = HERE / "m46a_leg.so"
    c_path.write_text(C_M46A_SRC)
    subprocess.check_call(["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(c_path), "-o", str(so_path), "-lm"])
    lib = ctypes.CDLL(str(so_path))
    lib.solve_legendre.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]

    sp_txt = find_f("ShannonC7/SmallPowers.lean").read_text()
    j1120 = json.loads(find_f("research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/seeds/d6_M1120.json").read_text())
    arr1120 = j1120.get("points") or j1120.get("witness") or j1120.get("set") or next(v for v in j1120.values() if isinstance(v, list) and len(v) == 1120) if isinstance(j1120, dict) else j1120

    H3 = [(a, b, (2 * a + 3 * b) % 7) for a in range(7) for b in range(7)]
    c7_codes = {
        1: (3, [(0,), (2,), (4,)]),
        2: (10, [(0,1),(0,3),(1,5),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)]),
        3: (33, parse_lean_trie(sp_txt, "c7Pow3Trie", 3)),
        4: (108, parse_lean_trie(sp_txt, "c7Pow4Trie", 4)),
        5: (367, [(i,) + w for i in range(7) for w in parse_lean_trie(sp_txt, f"ps367Slice{i}", 4)]),
        6: (1120, [tuple(int(x) for x in r) for r in arr1120]),
    }
    p_H3 = pts_to_p(7, 3, H3)
    p_H3_2 = prod_vec(p_H3, p_H3)

    rng = np.random.default_rng(4601)
    betas = (0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0)
    psi_o = ctypes.c_double(0.0); del_o = ctypes.c_double(0.0)
    eta_o = ctypes.c_double(0.0); h1_o = ctypes.c_double(0.0); l2_o = ctypes.c_double(0.0)

    def eval_one(q, n, u1, vt, beta, max_iter, seed_p):
        p = np.ascontiguousarray(seed_p.copy(), dtype=np.float64)
        lib.solve_legendre(q, n, q ** n, u1, vt, beta, max_iter,
                           p.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
                           ctypes.byref(psi_o), ctypes.byref(del_o), ctypes.byref(eta_o),
                           ctypes.byref(h1_o), ctypes.byref(l2_o))
        return p, {
            "psi": float(psi_o.value), "gamma": float(psi_o.value) / beta,
            "delta": float(del_o.value), "eta": float(eta_o.value),
            "H1_div_n": float(h1_o.value), "l2": float(l2_o.value),
        }

    out = {"betas": list(betas), "controls_c5": {}, "c7": {}, "fekete_checks": []}

    # Controls C_5^2, C_5^4
    for n, pts in [(2, [(a, (2*a)%5) for a in range(5)]),
                   (4, [(a,(2*a)%5,(b+(a*a+a*a*a))%5,(2*(b+(a*a+a*a*a)))%5) for a in range(5) for b in range(5)])]:
        u_code = pts_to_p(5, n, pts)
        mx = 0.0
        for beta in betas:
            _, rec = eval_one(5, n, U1_C5, VT_C5, beta, 120, u_code)
            mx = max(mx, abs(rec["psi"]))
        out["controls_c5"][f"n_{n}"] = {"max_abs_psi": mx}
        print(f"  [Ctrl C_5^{n}] max|psi|={mx:.2e}", flush=True)

    p_best: dict[tuple[int, float], np.ndarray] = {}
    psi_best: dict[tuple[int, float], float] = {}

    for n in (1, 2, 3, 4, 5, 6):
        ts = time.perf_counter()
        N = 7 ** n
        alpha_n, pts_n = c7_codes[n]
        u_code = pts_to_p(7, n, pts_n)
        code_eta = math.log(VT_C7 / (alpha_n ** (1.0 / n)))
        max_iter = 260 if n <= 3 else (200 if n == 4 else (140 if n == 5 else 80))
        curve = []
        beta_c = None; max_ent_gain = 0.0
        for beta in betas:
            code_psi = beta * code_eta
            seeds = [("u_code", u_code)]
            if n <= 5:
                seeds.append(("mix_0.2", 0.2 * u_code + 0.8 / N))
                ns = rng.uniform(0.0, 1.0, size=N); ns /= ns.sum()
                seeds.append(("code_noisy", 0.85 * u_code + 0.15 * ns))
            else:
                seeds.append(("mix_0.2", 0.2 * u_code + 0.8 / N))
            if n == 3:
                seeds.append(("H3", p_H3))
            if n == 6:
                seeds.append(("H3xH3", p_H3_2))
            if n <= 4:
                v = rng.exponential(1.0, size=N); seeds.append(("dir_0", v / v.sum()))

            # ALL exact optimal lower-dimension tensor-product seeds!
            best_prod_psi = None
            for n1 in range(1, n // 2 + 1):
                n2 = n - n1
                pv = prod_vec(p_best[(n1, beta)], p_best[(n2, beta)])
                pp = (n1 * psi_best[(n1, beta)] + n2 * psi_best[(n2, beta)]) / n
                if best_prod_psi is None or pp < best_prod_psi:
                    best_prod_psi = pp
                seeds.append((f"prod_{n1}x{n2}", pv))

            best_rec = None; best_vec = None
            for snm, sp in seeds:
                pv_out, rec = eval_one(7, n, U1_C7, VT_C7, beta, max_iter, sp)
                rec["seed"] = snm
                if best_rec is None or rec["psi"] < best_rec["psi"]:
                    best_rec = rec; best_vec = pv_out

            if n <= 5:
                p_best[(n, beta)] = best_vec
            psi_best[(n, beta)] = best_rec["psi"]
            ent_gain = (best_prod_psi - best_rec["psi"]) if best_prod_psi is not None else 0.0
            if ent_gain > max_ent_gain: max_ent_gain = ent_gain
            if best_rec["psi"] < code_psi - 1e-6 and beta_c is None:
                beta_c = beta
            curve.append({
                "beta": beta, "code_psi": code_psi,
                "best_prod_psi": best_prod_psi, "entangled_gain": ent_gain,
                "best": best_rec, "beats_code": bool(best_rec["psi"] < code_psi - 1e-6),
            })

        out["c7"][f"n_{n}"] = {
            "n": n, "N": N, "alpha_n": alpha_n, "code_eta": code_eta,
            "beta_c": beta_c, "max_entangled_gain": max_ent_gain, "curve": curve,
            "elapsed_s": round(time.perf_counter() - ts, 2),
        }
        g_b02 = curve[0]["best"]["gamma"]
        print(f"  [C_7^{n}] alpha={alpha_n:4d} code_eta={code_eta:.5f} beta_c={beta_c} "
              f"gamma(0.2)={g_b02:.5f} max_ent_gain={max_ent_gain:.6f} ({time.perf_counter()-ts:.1f}s)", flush=True)

    # Audit ALL 9 Fekete pairs through n=6!
    pairs = [(1,1),(1,2),(2,2),(1,3),(2,3),(1,4),(3,3),(2,4),(1,5)]
    max_viol = 0.0
    for n1, n2 in pairs:
        s1 = out["c7"][f"n_{n1}"]["curve"]
        s2 = out["c7"][f"n_{n2}"]["curve"]
        s12 = out["c7"][f"n_{n1+n2}"]["curve"]
        mv = max((n1 + n2) * c12["best"]["psi"] - (n1 * c1["best"]["psi"] + n2 * c2["best"]["psi"])
                 for c1, c2, c12 in zip(s1, s2, s12))
        max_viol = max(max_viol, mv)
        out["fekete_checks"].append({"pair": [n1, n2], "max_viol": mv})
    out["fekete_max_viol"] = max_viol
    out["elapsed_s"] = round(time.perf_counter() - t0, 2)
    print(f"  [Fekete 9 pairs n<=6] max_viol={max_viol:.2e}", flush=True)
    (HERE / "m46a_legendre_fekete_d6_out.json").write_text(json.dumps(out, indent=2))
    print(f"Move 46A complete in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
