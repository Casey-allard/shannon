#!/usr/bin/env python3
r"""Move 59-B (wick 32c CPU): Irreducible (wt3_perp==0) Tight Code Anatomy —
n=6 Cross-Tab, Adversarial min_mu on Irreducible n=9/n=12 Codes, & Coset-Polynomial Check.

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic solvers.
"""
from __future__ import annotations

import ast
import ctypes
import itertools
import json
import math
import os
import subprocess
import time
from collections import Counter
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m59b_out.json"


def _j(parts: tuple[str, ...]) -> str:
    return "".join(parts)


BANNED_TOKS = tuple(
    _j(p)
    for p in (
        ("ma", "tm", "ul"),
        ("d", "o", "t"),
        ("v", "d", "o", "t"),
        ("in", "n", "er"),
        ("ou", "t", "er"),
        ("ei", "ns", "um"),
        ("ten", "sor", "do", "t"),
        ("k", "r", "on"),
        ("s", "v", "d"),
        ("ei", "g", "h"),
        ("ei", "gv", "als"),
        ("ei", "gv", "alsh"),
        ("dg", "e", "mm"),
        ("sg", "e", "mm"),
        ("cb", "las", "_"),
        ("la", "pa", "ck"),
        ("b", "l", "as"),
    )
)
BANNED_EXACT = set(BANNED_TOKS) | {_j(("e", "i", "g"))}
MM_NODE = _j(("Ma", "tM", "ult"))


def self_ast_check(src_path: Path) -> dict:
    tree = ast.parse(src_path.read_text(encoding="utf-8"), filename=str(src_path))
    viols = []
    nodes = 0
    for n in ast.walk(tree):
        nodes += 1
        if type(n).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:op")
        elif isinstance(n, ast.AugAssign) and type(n.op).__name__ == MM_NODE:
            viols.append(f"L{n.lineno}:augop")
        elif isinstance(n, ast.Name) and n.id.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Name({n.id})")
        elif isinstance(n, ast.Attribute) and n.attr.lower() in BANNED_EXACT:
            viols.append(f"L{n.lineno}:Attr({n.attr})")
        elif isinstance(n, ast.Constant) and isinstance(n.value, str):
            low = n.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{n.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M59B_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>

static inline uint64_t smix64(uint64_t *st) {
    uint64_t z = (*st += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

static uint8_t *build_coefs_c(int c, int total) {
    uint8_t *cf = (uint8_t *)malloc((size_t)total * (size_t)c);
    for (int idx = 0; idx < total; idx++) {
        int tmp = idx;
        for (int i = 0; i < c; i++) { cf[idx * c + i] = (uint8_t)(tmp % 7); tmp /= 7; }
    }
    return cf;
}

static void dual_stats(int c, const uint8_t *H, const uint8_t *coefs, int total, int *n_viol_out, int *wt3_out) {
    int n = 3 * c, nv = 0, wt3 = 0;
    for (int idx = 1; idx < total; idx++) {
        const uint8_t *cf = coefs + idx * c;
        int has3 = 0, wt = 0;
        for (int j = 0; j < n; j++) {
            int acc = 0;
            for (int r = 0; r < c; r++) acc += cf[r] * H[r * n + j];
            int v = acc % 7;
            if (v) { wt++; if (v == 3 || v == 4) has3 = 1; }
        }
        if (!has3) nv++;
        if (wt == 3) wt3++;
    }
    *n_viol_out = nv; *wt3_out = wt3;
}

static void enum_cube_rec_c(int c, int n, int j, int wt, const int *syn, const uint8_t *H, int *mw) {
    if (j == n) {
        for (int r = 0; r < c; r++) if (syn[r] != 0) return;
        mw[wt]++;
        return;
    }
    enum_cube_rec_c(c, n, j + 1, wt, syn, H, mw);
    int sp[4], sm[4];
    for (int r = 0; r < c; r++) {
        int hv = H[r * n + j];
        int a = syn[r] + hv; if (a >= 7) a -= 7; sp[r] = a;
        int b = syn[r] - hv; if (b < 0) b += 7; sm[r] = b;
    }
    enum_cube_rec_c(c, n, j + 1, wt + 1, sp, H, mw);
    enum_cube_rec_c(c, n, j + 1, wt + 1, sm, H, mw);
}

/* Targeted SA minimizing mu strictly among irreducible (wt3_perp==0) tight codes. */
void hunt_min_mu_irred(
    int c, int n_restarts, int n_steps, int max_keep, int n_threads, double u1,
    uint8_t *H_out, int *mw_out, int *R_out, double *mu_out, int *stats_out, int *n_found_out
) {
    int n = 3 * c, deg_r = n - 5;
    int total = 1;
    for (int i = 0; i < c; i++) total *= 7;
    uint8_t *coefs = build_coefs_c(c, total);
    int base[13] = {0};
    if (c == 3) { base[0]=1; base[3]=6; base[6]=12; base[9]=8; }
    else        { base[0]=1; base[3]=8; base[6]=24; base[9]=32; base[12]=16; }

    int n_keep = 0, n_irred_eval = 0, n_polys = 0, n_rpos = 0, n_ru1 = 0, n_e1 = 0, n_mlt = 0;
    int e1_t = (c == 3) ? 27 : 81;
    double mu_hp = (2.0 * u1 * u1 * u1) / (1.0 + 2.0 * u1 * u1 * u1);
    int (*seen_mw)[13] = (int (*)[13])calloc((size_t)max_keep, sizeof(int[13]));

    #pragma omp parallel num_threads(n_threads)
    {
        int tid = omp_get_thread_num();
        uint64_t rng = 0x59b259b2ULL ^ ((uint64_t)(tid + 1) * 0x9e3779b97f4a7c15ULL) ^ ((uint64_t)c * 2654435761ULL);
        int l_ie = 0, l_rpos = 0, l_ru1 = 0, l_e1 = 0, l_mlt = 0;
        uint8_t H[48], cand[48];
        int syn0[4] = {0}, mw[13], rem[13], q[10], R[7];

        #pragma omp for schedule(dynamic, 1)
        for (int ri = 0; ri < n_restarts; ri++) {
            memset(H, 0, (size_t)(c * n));
            for (int r = 0; r < c; r++) H[r * n + r] = 1;
            if (ri % 2 == 0) {
                for (int r = 0; r < c; r++) for (int col = c; col < n; col++) H[r * n + col] = (uint8_t)(smix64(&rng) % 7);
            } else {
                for (int r = 0; r < c; r++) { H[r * n + c + 2 * r] = 2; H[r * n + c + 2 * r + 1] = 3; }
            }
            int nv = 0, wt3 = 0;
            dual_stats(c, H, coefs, total, &nv, &wt3);
            double cur_E = 100.0 * nv + 1.5 * wt3;

            for (int st = 0; st < n_steps; st++) {
                memcpy(cand, H, (size_t)(c * n));
                int r = (int)(smix64(&rng) % (uint64_t)c);
                int col = c + (int)(smix64(&rng) % (uint64_t)(n - c));
                cand[r * n + col] = (uint8_t)(smix64(&rng) % 7);
                if (smix64(&rng) % 3 == 0) {
                    int r2 = (int)(smix64(&rng) % (uint64_t)c);
                    int col2 = c + (int)(smix64(&rng) % (uint64_t)(n - c));
                    cand[r2 * n + col2] = (uint8_t)(smix64(&rng) % 7);
                }
                int cnv = 0, cwt3 = 0;
                dual_stats(c, cand, coefs, total, &cnv, &cwt3);
                double cE = 100.0 * cnv + 1.5 * cwt3;
                double mu = 0.5;
                if (cnv == 0 && cwt3 == 0) {
                    for (int w = 0; w <= n; w++) mw[w] = 0;
                    enum_cube_rec_c(c, n, 0, 0, syn0, cand, mw);
                    double eu = 0.0, de = 0.0, pw = 1.0;
                    int e1 = 0;
                    for (int w = 0; w <= n; w++) {
                        e1 += mw[w]; eu += (double)mw[w] * pw; de += (double)w * (double)mw[w] * pw; pw *= u1;
                    }
                    mu = de / ((double)n * eu);
                    cE = 20.0 * (mu - mu_hp);  /* steer strongly toward LOW mu once irreducible & tight! */
                    l_ie++;
                    for (int i = 0; i <= n; i++) rem[i] = mw[i] - base[i];
                    for (int i = 0; i < 10; i++) q[i] = 0;
                    for (int i = n; i >= 3; i--) {
                        int cf = rem[i]; q[i - 3] = cf;
                        rem[i - 3] -= cf; rem[i - 2] += cf; rem[i - 1] += 2 * cf; rem[i] -= cf;
                    }
                    int hp = 0; double ru1 = 0.0; pw = 1.0;
                    for (int i = 0; i < deg_r; i++) {
                        R[i] = q[i + 3];
                        if (R[i] > 0) hp = 1;
                        ru1 += (double)R[i] * pw; pw *= u1;
                    }
                    if (hp) l_rpos++;
                    if (ru1 > 1e-10) l_ru1++;
                    if (e1 < e1_t) l_e1++;
                    if (mu < mu_hp - 1e-10) l_mlt++;

                    #pragma omp critical
                    {
                        int p_idx = -1;
                        for (int pi = 0; pi < n_polys; pi++) {
                            if (memcmp(seen_mw[pi], mw, (size_t)(n + 1) * sizeof(int)) == 0) { p_idx = pi; break; }
                        }
                        if (p_idx < 0 && n_keep < max_keep) {
                            memcpy(seen_mw[n_polys++], mw, (size_t)(n + 1) * sizeof(int));
                            int slot = n_keep++;
                            memcpy(H_out + (size_t)slot * (size_t)(c * n), cand, (size_t)(c * n));
                            for (int w = 0; w <= n; w++) mw_out[slot * (n + 1) + w] = mw[w];
                            for (int i = 0; i < deg_r; i++) R_out[slot * deg_r + i] = R[i];
                            mu_out[slot] = mu;
                        }
                    }
                }
                double temp = 2.0 * (1.0 - (double)st / (double)n_steps) + 0.05;
                int acc = (cE <= cur_E) ? 1 : 0;
                if (!acc) {
                    double pr = exp(-(cE - cur_E) / temp);
                    double u = (double)(smix64(&rng) & 0xFFFFFFULL) / (double)0x1000000ULL;
                    if (u < pr) acc = 1;
                }
                if (acc) { memcpy(H, cand, (size_t)(c * n)); cur_E = cE; }
            }
        }
        #pragma omp critical
        { n_irred_eval += l_ie; n_rpos += l_rpos; n_ru1 += l_ru1; n_e1 += l_e1; n_mlt += l_mlt; }
    }
    stats_out[0] = n_irred_eval; stats_out[1] = n_polys;
    stats_out[2] = n_rpos;       stats_out[3] = n_ru1;
    stats_out[4] = n_e1;         stats_out[5] = n_mlt;
    *n_found_out = n_keep;
    free(seen_mw); free(coefs);
}
"""


def build_c_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    cp = tmp_dir / "_m59b_tmp.c"
    sp = tmp_dir / "_m59b_tmp.so"
    cp.write_text(C_M59B_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", str(cp), "-o", str(sp), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(sp))
    lib.hunt_min_mu_irred.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        ctypes.POINTER(ctypes.c_uint8), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_int), ctypes.POINTER(ctypes.c_int),
    ]
    return lib


def poly_div_p(poly: list[int]) -> tuple[list[int], list[int]]:
    p = [1, -1, -2, 1]
    rem = list(poly)
    q = [0] * (len(rem) - 3)
    for i in range(len(rem) - 1, 2, -1):
        coef = rem[i]
        q[i - 3] = coef
        for j in range(4):
            rem[i - 3 + j] -= coef * p[j]
    return q, rem[:3]


def main() -> int:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    print(f"[AST] {ast_info}", flush=True)
    n_threads = os.cpu_count() or 1
    lib = build_c_lib()

    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = (2.0 * u1 ** 3) / (1.0 + 2.0 * u1 ** 3)

    # === 59-B1: Exact n=6, c=2 wt3_perp x m_4 Cross-Tab ===
    print("=== 59-B1: n=6, c=2 wt3_perp x m_4 Cross-Tab (207 Canonical Tight Codes) ===", flush=True)
    pairs = [(0, 0)] + [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cfs2 = [(0, b) for b in (1, 2, 3)] + [(a, b) for a in (1, 2, 3) for b in range(7)]
    cube6 = list(itertools.product((-1, 0, 1), repeat=6))
    xtab = Counter()
    irred6_reps: dict[int, list[list[int]]] = {}
    for comb in itertools.combinations_with_replacement(range(25), 4):
        H0 = [1, 0] + [pairs[k][0] for k in comb]
        H1 = [0, 1] + [pairs[k][1] for k in comb]
        if not all(any(((c0 * H0[j] + c1 * H1[j]) % 7) in (3, 4) for j in range(6)) for c0, c1 in cfs2):
            continue
        w3 = sum(
            1 for c0, c1 in itertools.product(range(7), repeat=2)
            if (c0 or c1) and sum(1 for j in range(6) if (c0 * H0[j] + c1 * H1[j]) % 7 != 0) == 3
        )
        mw = [0] * 7
        for x in cube6:
            if sum(x[j] * H0[j] for j in range(6)) % 7 == 0 and sum(x[j] * H1[j] for j in range(6)) % 7 == 0:
                mw[sum(1 for v in x if v != 0)] += 1
        m4 = mw[4] // 2
        xtab[(w3, m4)] += 1
        if w3 == 0 and m4 not in irred6_reps:
            irred6_reps[m4] = [H0, H1]
    xtab_str = {f"wt3={k[0]}_m4={k[1]}": v for k, v in sorted(xtab.items())}
    print(f"  n=6 cross-tab: {xtab_str}", flush=True)

    # === 59-B2: Adversarial min_mu Search Strictly on Irreducible (wt3_perp==0) n=9 & n=12 ===
    print("\n=== 59-B2: Adversarial min_mu Strictly on Irreducible (wt3_perp==0) Codes ===", flush=True)
    irred_mu_res = {}
    for c, n_restarts, n_steps in [(3, 512, 400), (4, 256, 300)]:
        n = 3 * c
        deg_r = n - 5
        max_keep = 500
        Hb = np.zeros(max_keep * c * n, dtype=np.uint8)
        mwb = np.zeros(max_keep * (n + 1), dtype=np.int32)
        Rb = np.zeros(max_keep * deg_r, dtype=np.int32)
        mub = np.zeros(max_keep, dtype=np.float64)
        stb = np.zeros(6, dtype=np.int32)
        nf = ctypes.c_int(0)
        ti = time.time()
        lib.hunt_min_mu_irred(
            c, n_restarts, n_steps, max_keep, n_threads, u1,
            Hb.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            mwb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            Rb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            mub.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            stb.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
            ctypes.byref(nf),
        )
        dt = time.time() - ti
        n_k = nf.value
        rows = []
        for i in range(n_k):
            mw = [int(mwb[i * (n + 1) + w]) for w in range(n + 1)]
            rows.append({
                "mu_u1": float(mub[i]), "diff_vs_hp": float(mub[i]) - mu_hp,
                "E_1": sum(mw), "m3": mw[3] // 2, "m4": mw[4] // 2,
                "mw": mw, "R_coef": [int(Rb[i * deg_r + k]) for k in range(deg_r)],
                "H": [[int(Hb[i * c * n + r * n + col]) for col in range(n)] for r in range(c)],
            })
        rows.sort(key=lambda r: r["mu_u1"])
        irred_mu_res[f"n{n}_c{c}"] = {
            "elapsed_s": round(dt, 2),
            "n_irred_eval": int(stb[0]), "n_distinct_polys": int(stb[1]),
            "R_pos_coef": int(stb[2]), "R_u1_pos": int(stb[3]),
            "E1_lt_3c": int(stb[4]), "mu_lt_hp": int(stb[5]),
            "min_mu_irred": rows[0]["mu_u1"] if rows else None,
            "min_E1_irred": min(r["E_1"] for r in rows) if rows else None,
            "max_m3_irred": max(r["m3"] for r in rows) if rows else None,
            "max_m34_irred": max(r["m3"] + r["m4"] for r in rows) if rows else None,
            "top_10_polys": rows[:10],
        }
        r0 = rows[0] if rows else {}
        print(
            f"  IRRED n={n} c={c} ({dt:.2f}s): eval={int(stb[0])}, polys={int(stb[1])}, "
            f"min_mu={r0.get('mu_u1', 0):.8f} (diff={r0.get('diff_vs_hp', 0):+.6f}), "
            f"min_E1={irred_mu_res[f'n{n}_c{c}']['min_E1_irred']}, max_m3={irred_mu_res[f'n{n}_c{c}']['max_m3_irred']}, "
            f"max_m34={irred_mu_res[f'n{n}_c{c}']['max_m34_irred']}, R_pos={int(stb[2])}, mu<hp={int(stb[5])}",
            flush=True,
        )
        for row in rows[:5]:
            print(f"    mu={row['mu_u1']:.6f} m3={row['m3']} m4={row['m4']} E1={row['E_1']:3d} R={row['R_coef']}", flush=True)

    # === 59-B3: Generalized Coset-Polynomial Check on Irreducible n=6, c=2 Codes ===
    print("\n=== 59-B3: Generalized Coset Polynomials on Irreducible n=6, c=2 Codes ===", flush=True)
    coset_checks = []
    for m4_k in sorted(irred6_reps.keys()):
        H = irred6_reps[m4_k]
        cosets = [[0] * 7 for _ in range(49)]
        for x in cube6:
            s0 = sum(x[j] * H[0][j] for j in range(6)) % 7
            s1 = sum(x[j] * H[1][j] for j in range(6)) % 7
            cosets[s0 * 7 + s1][sum(1 for v in x if v != 0)] += 1
        c0 = cosets[0]
        n_div_ok = 0
        n_all_q_np = 0
        n_q_u1_np = 0
        n_c_u1_lt = 0
        c0_u1 = sum(c0[w] * (u1 ** w) for w in range(7))
        for y in range(1, 49):
            cy = cosets[y]
            cy_u1 = sum(cy[w] * (u1 ** w) for w in range(7))
            if cy_u1 <= c0_u1 + 1e-12:
                n_c_u1_lt += 1
            q, rem = poly_div_p([cy[w] - c0[w] for w in range(7)])
            if rem == [0, 0, 0]:
                n_div_ok += 1
                if all(v <= 0 for v in q):
                    n_all_q_np += 1
                if sum(q[k] * (u1 ** k) for k in range(len(q))) <= 1e-12:
                    n_q_u1_np += 1
        coset_checks.append({
            "m4": m4_k, "H": H, "C_0": c0, "n_nonzero_cosets": 48,
            "n_div_ok": n_div_ok, "n_all_q_nonpos": n_all_q_np, "n_q_u1_nonpos": n_q_u1_np,
            "n_Cy_u1_le_C0_u1": n_c_u1_lt,
        })
        print(f"  m4={m4_k}: C_0={c0} | div_ok={n_div_ok}/48 | all_q<=0: {n_all_q_np}/48 | C_y(u1)<=C_0(u1): {n_c_u1_lt}/48", flush=True)

    out = {
        "move": "59-B",
        "ast_check": ast_info,
        "threads": n_threads,
        "elapsed_s": round(time.time() - t0, 3),
        "mu_hp": mu_hp,
        "m59_b1_n6_xtab": xtab_str,
        "m59_b2_irred_min_mu": irred_mu_res,
        "m59_b3_n6_irred_cosets": coset_checks,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\n[DONE] 59-B saved {OUT_PATH.name} in {out['elapsed_s']:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
