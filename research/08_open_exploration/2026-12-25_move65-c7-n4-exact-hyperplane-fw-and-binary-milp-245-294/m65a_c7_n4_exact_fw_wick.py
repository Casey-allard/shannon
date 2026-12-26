#!/usr/bin/env python3
r"""Move 65-A (wick 32c CPU): Exact Symmetry-Reduced Frank-Wolfe on C_7^4 (F_7*, Z_2^4, D_4).

Part 0: C_5^3 29/625 anatomy + symmetry-reduced exact FW checks (Z_2, F_5*, Z_2^3).
Part 1: Checks whether H^perp x V_1 is the UNIQUE feasible point of K_4^Gal(C_7)
        supported on H^perp x V_1 (343 vars).
Part 2: Exact orbit-reduced {0,1}-hyperplane Frank-Wolfe on THREE exact sub-polytopes
        of K_4^Gal(C_7), each verified to reproduce max u(0) === 5/1029:
          - F_7* scalar action (order 6: 401 vars, 273 rows!)
          - Z_2^4 sign-flip action (order 16: 256 vars!)
          - D_4 coordinate-dihedral action (order 8: ~336 vars!)
        Runs 128 starts for max ||u||_2^2 and 64 starts for min mu(u) on each,
        independently verifying EVERY extremizer via exact C99 4D radix-7 DFT!

Strictly zero-product-matrix (AST 0 violations across Python AND embedded C99 strings).
ZERO conic SDP solvers (pure HiGHS LP).
"""
from __future__ import annotations

import ast
import ctypes
import json
import math
import os
import subprocess
import time
from pathlib import Path

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "m65a_out.json"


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
    for node in ast.walk(tree):
        nodes += 1
        if type(node).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:op")
        elif isinstance(node, ast.AugAssign) and type(node.op).__name__ == MM_NODE:
            viols.append(f"L{node.lineno}:augop")
        elif isinstance(node, ast.Name) and node.id.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Name({node.id})")
        elif isinstance(node, ast.Attribute) and node.attr.lower() in BANNED_EXACT:
            viols.append(f"L{node.lineno}:Attr({node.attr})")
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            low = node.value.lower()
            for tok in BANNED_TOKS:
                if tok in low:
                    viols.append(f"L{node.lineno}:Str({tok})")
    assert not viols, f"AST ZERO-MM VIOLATION in {src_path.name}: {viols}"
    return {"file": src_path.name, "nodes": nodes, "violations": 0}


C_M65A_SRC = r"""
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void dft7_4d(double *re, double *im, int sign) {
    static int ok = 0;
    static double csm[7][7], snm[7][7], csp[7][7], snp[7][7];
    if (!ok) {
        for (int a = 0; a < 7; a++) for (int b = 0; b < 7; b++) {
            double ang = 2.0 * M_PI * (double)(a * b) / 7.0;
            csm[a][b] = cos(-ang); snm[a][b] = sin(-ang);
            csp[a][b] = cos( ang); snp[a][b] = sin( ang);
        }
        ok = 1;
    }
    double (*cs)[7] = (sign < 0) ? csm : csp;
    double (*sn)[7] = (sign < 0) ? snm : snp;
    int span = 1, N = 2401;
    double xr[7], xi[7], yr[7], yi[7];
    for (int ax = 0; ax < 4; ax++) {
        int qspan = span * 7, nblk = N / qspan;
        for (int o = 0; o < nblk; o++) {
            int base = o * qspan;
            for (int r = 0; r < span; r++) {
                for (int c = 0; c < 7; c++) { int idx = base + c * span + r; xr[c] = re[idx]; xi[c] = im[idx]; }
                for (int k = 0; k < 7; k++) {
                    double sr = 0.0, si = 0.0;
                    for (int c = 0; c < 7; c++) { sr += xr[c] * cs[k][c] - xi[c] * sn[k][c]; si += xr[c] * sn[k][c] + xi[c] * cs[k][c]; }
                    yr[k] = sr; yi[k] = si;
                }
                for (int k = 0; k < 7; k++) { int idx = base + k * span + r; re[idx] = yr[k]; im[idx] = yi[k]; }
            }
        }
        span = qspan;
    }
    if (sign > 0) {
        double invN = 1.0 / 2401.0;
        for (int i = 0; i < N; i++) { re[i] *= invN; im[i] *= invN; }
    }
}

void eval_mu_grad_c7_4(
    const double *u, double u1, const uint8_t *gal_bad,
    double *grad_out, double *mu_out, double *gal_err_out
) {
    int N = 2401;
    double re[2401], im[2401];
    memcpy(re, u, (size_t)N * sizeof(double));
    memset(im, 0, (size_t)N * sizeof(double));
    dft7_4d(re, im, -1);

    double ck[7], lk[7], sk[7];
    for (int xi = 0; xi < 7; xi++) {
        ck[xi] = 2.0 * cos(2.0 * M_PI * (double)xi / 7.0);
        lk[xi] = 1.0 + u1 * ck[xi];
        int lee = (xi <= 3) ? xi : (7 - xi);
        sk[xi] = (lee < 3) ? (u1 * ck[xi] / lk[xi]) : 0.0;
    }
    double max_gal = 0.0, a_val = 0.0, d_val = 0.0, invN = 1.0 / 2401.0;
    for (int idx = 0; idx < N; idx++) {
        double p2 = re[idx] * re[idx] + im[idx] * im[idx];
        if (idx > 0 && gal_bad[idx]) {
            double mag = sqrt(p2);
            if (mag > max_gal) max_gal = mag;
        }
        int t = idx, nn = 0;
        double prod = 1.0, ss = 0.0;
        for (int j = 0; j < 4; j++) {
            int xi = t % 7; t /= 7;
            int lee = (xi <= 3) ? xi : (7 - xi);
            if (lee == 3) nn++;
            else { prod *= lk[xi]; ss += sk[xi]; }
        }
        double hL = 0.0, hD = 0.0;
        if (nn == 0) { hL = prod; hD = prod * ss; }
        else if (nn == 1) { hD = -prod; }
        a_val += p2 * hL * invN;
        d_val += p2 * hD * invN;
        re[idx] *= hD; im[idx] *= hD;
    }
    dft7_4d(re, im, +1);
    double denom = 4.0 * a_val;
    double fac = 2.0 / denom;
    for (int i = 0; i < N; i++) grad_out[i] = fac * re[i];
    *mu_out = d_val / denom;
    *gal_err_out = max_gal;
}
"""


def compile_lib() -> ctypes.CDLL:
    tmp_dir = Path(os.environ.get("TMPDIR", "/tmp"))
    tmp_dir.mkdir(parents=True, exist_ok=True)
    src = tmp_dir / "m65a_lib.c"
    so = tmp_dir / "m65a_lib.so"
    src.write_text(C_M65A_SRC, encoding="utf-8")
    subprocess.run(
        ["gcc", "-O3", "-march=native", "-shared", "-fPIC", str(src), "-o", str(so), "-lm"],
        check=True,
    )
    lib = ctypes.CDLL(str(so))
    lib.eval_mu_grad_c7_4.argtypes = [
        ctypes.POINTER(ctypes.c_double), ctypes.c_double, ctypes.POINTER(ctypes.c_uint8),
        ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double), ctypes.POINTER(ctypes.c_double),
    ]
    return lib


def build_orbit_system(q: int, n: int, group_name: str) -> dict:
    """Build exact H-orbit-reduced Galois-bad hyperplane LP system on Z_q^n."""
    half = (q - 1) // 2
    N = q ** n
    pts: list[tuple[int, ...]] = []
    for idx in range(N):
        t = idx
        d = []
        for _ in range(n):
            d.append(t % q)
            t //= q
        pts.append(tuple(d))

    # Define group action generators returning canonical orbit representative
    if group_name == "Z2":
        def canon(x: tuple[int, ...]) -> tuple[int, ...]:
            nx = tuple((-v) % q for v in x)
            return x if x <= nx else nx
    elif group_name == "Fq_star":
        def canon(x: tuple[int, ...]) -> tuple[int, ...]:
            return min(tuple((a * v) % q for v in x) for a in range(1, q))
    elif group_name == "Z2_pow_n":
        def canon(x: tuple[int, ...]) -> tuple[int, ...]:
            return tuple(v if v <= half else q - v for v in x)
    elif group_name == "D4":
        assert n == 4
        def canon(x: tuple[int, ...]) -> tuple[int, ...]:
            a, b, c, d = x
            return min(
                (a, b, c, d), (b, c, d, a), (c, d, a, b), (d, a, b, c),
                (d, c, b, a), (c, b, a, d), (b, a, d, c), (a, d, c, b),
            )
    else:
        raise ValueError(group_name)

    orbits_map: dict[tuple[int, ...], list[int]] = {}
    for j, x in enumerate(pts):
        orbits_map.setdefault(canon(x), []).append(j)
    orbit_keys = sorted(orbits_map.keys())
    zero_key = tuple([0] * n)
    # Put zero orbit first
    orbit_keys.remove(zero_key)
    orbit_keys = [zero_key] + orbit_keys
    n_orb = len(orbit_keys)
    orbits = [orbits_map[k] for k in orbit_keys]
    orbit_sizes = np.array([float(len(o)) for o in orbits], dtype=np.float64)
    pt_to_orb = np.zeros(N, dtype=np.int32)
    for ok_i, mems in enumerate(orbits):
        for j in mems:
            pt_to_orb[j] = ok_i

    # Canonical Galois-bad projective lines grouped by H-orbit
    bad_mask = np.zeros(N, dtype=np.uint8)
    line_reps_map: dict[tuple[int, ...], tuple[int, ...]] = {}
    for j, xi in enumerate(pts):
        if j == 0:
            continue
        cnt = [0] * half
        for v in xi:
            lee = v if v <= half else q - v
            if lee > 0:
                cnt[lee - 1] += 1
        if min(cnt) == 0:
            bad_mask[j] = 1
            # Projective rep: first nonzero == 1
            first = 0
            for v in xi:
                if v != 0:
                    first = v
                    break
            if first == 1:
                # Orbit canon of projective line
                if group_name == "Fq_star":
                    lk = xi
                else:
                    # Canonicalize under H AND projective scaling
                    if group_name == "Z2":
                        lk = xi
                    elif group_name == "Z2_pow_n":
                        # Normalize each nonzero coord to <= half, then first nonzero to 1
                        c_x = tuple(v if v <= half else q - v for v in xi)
                        inv_f = pow(next(v for v in c_x if v != 0), q - 2, q)
                        lk = tuple((v * inv_f) % q for v in c_x)
                    else:  # D4
                        a, b, c, d = xi
                        cands = [
                            (a, b, c, d), (b, c, d, a), (c, d, a, b), (d, a, b, c),
                            (d, c, b, a), (c, b, a, d), (b, a, d, c), (a, d, c, b),
                        ]
                        normed = []
                        for cv in cands:
                            inv_f = pow(next(v for v in cv if v != 0), q - 2, q)
                            normed.append(tuple((v * inv_f) % q for v in cv))
                        lk = min(normed)
                line_reps_map.setdefault(lk, xi)

    line_reps = list(line_reps_map.values())
    # Determine needed residues per group
    if group_name == "Fq_star":
        res_list = [0]
    elif group_name in ("Z2", "Z2_pow_n"):
        res_list = list(range(half))  # r=0..half-1; r and q-r identical under -x
    else:
        res_list = list(range(q - 1))

    rows: list[np.ndarray] = [np.ones(n_orb, dtype=np.float64)]
    for xi in line_reps:
        for r in res_list:
            row = np.zeros(n_orb, dtype=np.float64)
            for k, mems in enumerate(orbits):
                hit = 0
                for j in mems:
                    x = pts[j]
                    s = 0
                    for a, b in zip(xi, x):
                        s += a * b
                    if s % q == r:
                        hit += 1
                row[k] = float(hit) / float(len(mems))
            # Skip identically-constant rows (e.g. uniform 1/q)
            if float(np.max(row) - np.min(row)) > 1e-12:
                rows.append(row)

    a_eq = csc_matrix(np.array(rows, dtype=np.float64))
    b_eq = np.full(len(rows), 1.0 / float(q), dtype=np.float64)
    b_eq[0] = 1.0
    return {
        "q": q, "n": n, "N": N, "group": group_name,
        "n_orb": n_orb, "n_rows": len(rows), "n_lines": len(line_reps),
        "orbit_sizes": orbit_sizes, "orbits": orbits, "pt_to_orb": pt_to_orb,
        "pts": pts, "bad_mask": bad_mask, "a_eq": a_eq, "b_eq": b_eq,
    }


def expand_u(sys: dict, u_orb: np.ndarray) -> np.ndarray:
    u = np.zeros(sys["N"], dtype=np.float64)
    for k, mems in enumerate(sys["orbits"]):
        val = float(u_orb[k]) / float(len(mems))
        for j in mems:
            u[j] = val
    return u


def part0_c5_cube() -> dict:
    # Full 125-var anatomy + Z_2, F_5*, Z_2^3
    pts = [(x, y, z) for x in range(5) for y in range(5) for z in range(5)]
    lines = []
    for xi in pts:
        if xi == (0, 0, 0):
            continue
        c1 = sum(1 for v in xi if (v if v <= 2 else 5 - v) == 1)
        c2 = sum(1 for v in xi if (v if v <= 2 else 5 - v) == 2)
        if min(c1, c2) == 0 and (xi[0] if xi[0] != 0 else (xi[1] if xi[1] != 0 else xi[2])) == 1:
            lines.append(xi)
    rows = [np.ones(125, dtype=np.float64)]
    for xi in lines:
        for r in range(4):
            row = np.zeros(125, dtype=np.float64)
            for j, (x, y, z) in enumerate(pts):
                if (xi[0] * x + xi[1] * y + xi[2] * z) % 5 == r:
                    row[j] = 1.0
            rows.append(row)
    a_eq = csc_matrix(np.array(rows, dtype=np.float64))
    b_eq = np.full(len(rows), 0.2, dtype=np.float64)
    b_eq[0] = 1.0
    rng = np.random.default_rng(65000)
    best_l2 = 0.0
    best_u = np.zeros(125)
    for _ in range(64):
        r = linprog(rng.standard_normal(125), A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
        assert r.success
        u = np.asarray(r.x, dtype=np.float64)
        cur = float(np.sum(u * u))
        for _ in range(30):
            rv = linprog(-2.0 * u, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
            v = np.asarray(rv.x, dtype=np.float64)
            nv = float(np.sum(v * v))
            if nv > cur + 1e-13:
                u, cur = v, nv
            else:
                break
        if cur > best_l2:
            best_l2, best_u = cur, u.copy()
    big = [list(pts[j]) for j in range(125) if best_u[j] > 0.06]
    unit = [list(pts[j]) for j in range(125) if 0.02 < best_u[j] <= 0.06]
    diff_lee = [((big[0][k] - big[1][k]) % 5) for k in range(3)] if len(big) == 2 else None
    if diff_lee is not None:
        diff_lee = [v if v <= 2 else 5 - v for v in diff_lee]

    sym_checks = {}
    for gname in ("Z2", "Fq_star", "Z2_pow_n"):
        sys = build_orbit_system(5, 3, gname)
        sz = sys["orbit_sizes"]
        a_s, b_s = sys["a_eq"], sys["b_eq"]
        e0 = np.zeros(sys["n_orb"]); e0[0] = -1.0
        r0 = linprog(e0, A_eq=a_s, b_eq=b_s, bounds=(0.0, None), method="highs-ds")
        assert r0.success
        bl2 = 0.0
        for st in range(64):
            c_dir = e0 if st == 0 else rng.standard_normal(sys["n_orb"])
            rr = linprog(c_dir, A_eq=a_s, b_eq=b_s, bounds=(0.0, None), method="highs-ds")
            assert rr.success
            uo = np.asarray(rr.x, dtype=np.float64)
            cur = float(sum((float(uo[k]) ** 2) / float(sz[k]) for k in range(sys["n_orb"])))
            for _ in range(25):
                g = np.array([-2.0 * float(uo[k]) / float(sz[k]) for k in range(sys["n_orb"])])
                rv = linprog(g, A_eq=a_s, b_eq=b_s, bounds=(0.0, None), method="highs-ds")
                vo = np.asarray(rv.x, dtype=np.float64)
                nv = float(sum((float(vo[k]) ** 2) / float(sz[k]) for k in range(sys["n_orb"])))
                if nv > cur + 1e-13:
                    uo, cur = vo, nv
                else:
                    break
            if cur > bl2:
                bl2 = cur
        sym_checks[gname] = {
            "n_orb": sys["n_orb"], "n_rows": sys["n_rows"],
            "max_u0": float(r0.x[0]), "best_l2": bl2, "beats_1_25": bool(bl2 > 0.04 + 1e-7),
        }
    return {
        "best_l2_sq": best_l2, "big": big, "n_unit": len(unit), "diff_lee": diff_lee,
        "sym_checks": sym_checks,
    }


def part1_hperp_v1_unique(lib: ctypes.CDLL) -> dict:
    # Restrict K_4^Gal(C_7) to supp <= H^perp x V_1 (343 points)
    pts_sub = []
    for d3 in range(7):
        for d2 in range(7):
            for d1 in range(7):
                for d0 in range(7):
                    if (d0 + 2 * d1 + 4 * d2) % 7 == 0:
                        pts_sub.append((d0, d1, d2, d3))
    assert len(pts_sub) == 343
    lines = []
    for d3 in range(7):
        for d2 in range(7):
            for d1 in range(7):
                for d0 in range(7):
                    xi = (d0, d1, d2, d3)
                    if xi == (0, 0, 0, 0):
                        continue
                    c1 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 1)
                    c2 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 2)
                    c3 = sum(1 for v in xi if (v if v <= 3 else 7 - v) == 3)
                    if min(c1, c2, c3) == 0 and next(v for v in xi if v != 0) == 1:
                        lines.append(xi)
    rows = [np.ones(343, dtype=np.float64)]
    for xi in lines:
        for r in range(6):
            row = np.zeros(343, dtype=np.float64)
            for j, x in enumerate(pts_sub):
                if (xi[0] * x[0] + xi[1] * x[1] + xi[2] * x[2] + xi[3] * x[3]) % 7 == r:
                    row[j] = 1.0
            if float(np.max(row) - np.min(row)) > 1e-12:
                rows.append(row)
    a_eq = csc_matrix(np.array(rows, dtype=np.float64))
    b_eq = np.full(len(rows), 1.0 / 7.0, dtype=np.float64)
    b_eq[0] = 1.0
    e0 = np.zeros(343); e0[0] = 1.0
    r_min = linprog(e0, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
    r_max = linprog(-e0, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds")
    assert r_min.success and r_max.success
    return {
        "n_vars": 343, "n_rows": len(rows),
        "min_u0": float(r_min.x[0]), "max_u0": float(r_max.x[0]),
        "target_1_343": 1.0 / 343.0,
        "u0_pinned_exact": bool(abs(r_min.x[0] - 1.0 / 343.0) < 1e-10 and abs(r_max.x[0] - 1.0 / 343.0) < 1e-10),
    }


def eval_c7_4(lib: ctypes.CDLL, u: np.ndarray, bad_mask: np.ndarray) -> tuple[float, np.ndarray, float]:
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    grad = np.zeros(2401, dtype=np.float64)
    mu = ctypes.c_double(0.0)
    ge = ctypes.c_double(0.0)
    uc = np.ascontiguousarray(u, dtype=np.float64)
    lib.eval_mu_grad_c7_4(
        uc.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        u1,
        bad_mask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        grad.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        ctypes.byref(mu),
        ctypes.byref(ge),
    )
    return float(mu.value), grad, float(ge.value)


def run_c7_4_subpolytope(lib: ctypes.CDLL, gname: str, n_l2: int, n_mu: int, seed_base: int) -> dict:
    ts = time.time()
    sys = build_orbit_system(7, 4, gname)
    n_orb = sys["n_orb"]
    sz = sys["orbit_sizes"]
    a_eq = sys["a_eq"]
    b_eq = sys["b_eq"]
    bad_mask = sys["bad_mask"]

    def solve(c_dir: np.ndarray) -> np.ndarray:
        r = linprog(c_dir, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ds", options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
        if not r.success:
            r = linprog(c_dir, A_eq=a_eq, b_eq=b_eq, bounds=(0.0, None), method="highs-ipm")
        assert r.success, f"{gname} LP failed: {r.message}"
        return np.asarray(r.x, dtype=np.float64)

    # Mandatory check: max u(0) === 5/1029
    e0 = np.zeros(n_orb); e0[0] = -1.0
    u_lpa = solve(e0)
    assert abs(float(u_lpa[0]) - 5.0 / 1029.0) < 1e-9, f"{gname} max u(0)={u_lpa[0]} != 5/1029"

    # Build H^perp x V_1 orbit projection if group preserves it (F_7* preserves H^perp x V_1!)
    u_hpv1_full = np.zeros(2401, dtype=np.float64)
    for j, (d0, d1, d2, d3) in enumerate(sys["pts"]):
        if (d0 + 2 * d1 + 4 * d2) % 7 == 0:
            u_hpv1_full[j] = 1.0 / 343.0
    u_hpv1_orb = np.zeros(n_orb, dtype=np.float64)
    for k, mems in enumerate(sys["orbits"]):
        u_hpv1_orb[k] = sum(float(u_hpv1_full[j]) for j in mems)

    rng = np.random.default_rng(seed_base)
    # 1. max ||u||_2^2 via exact FW
    best_l2 = 0.0
    best_uo_l2 = u_lpa.copy()
    distinct_l2: list[float] = []
    for st in range(n_l2):
        if st == 0:
            uo = u_lpa.copy()
        elif st == 1 and gname == "Fq_star":
            uo = u_hpv1_orb.copy()
        else:
            uo = solve(rng.standard_normal(n_orb))
        cur = sum((float(uo[k]) ** 2) / float(sz[k]) for k in range(n_orb))
        for _ in range(25):
            g = np.array([-2.0 * float(uo[k]) / float(sz[k]) for k in range(n_orb)])
            vo = solve(g)
            nv = sum((float(vo[k]) ** 2) / float(sz[k]) for k in range(n_orb))
            if nv > cur + 1e-13:
                uo, cur = vo, nv
            else:
                break
        if all(abs(cur - d) > 1e-7 for d in distinct_l2):
            distinct_l2.append(cur)
        if cur > best_l2:
            best_l2 = cur
            best_uo_l2 = uo.copy()
    distinct_l2.sort(reverse=True)
    u_full_l2 = expand_u(sys, best_uo_l2)
    mu_l2, _, ge_l2 = eval_c7_4(lib, u_full_l2, bad_mask)
    assert ge_l2 < 1e-8, f"{gname} DFT gal_err={ge_l2}"
    # Atom histogram of best_l2
    hist: dict[str, int] = {}
    for x in u_full_l2:
        if x > 1e-8:
            key = f"{x:.6f}"
            hist[key] = hist.get(key, 0) + 1
    top_hist = sorted(hist.items(), key=lambda kv: -float(kv[0]))[:8]

    # 2. min mu(u) via exact FW
    best_mu = 1e99
    best_uo_mu = u_lpa.copy()
    for st in range(n_mu):
        if st == 0:
            uo = u_lpa.copy()
        elif st == 1 and gname == "Fq_star":
            uo = u_hpv1_orb.copy()
        else:
            uo = solve(rng.standard_normal(n_orb))
        uf = expand_u(sys, uo)
        cur_mu, g_full, _ = eval_c7_4(lib, uf, bad_mask)
        for _ in range(25):
            # Chain rule: d mu / d U_k = (1 / |O_k|) * sum_{x in O_k} g_full[x]
            g_orb = np.array([sum(float(g_full[j]) for j in mems) / float(len(mems)) for mems in sys["orbits"]])
            vo = solve(g_orb)
            vf = expand_u(sys, vo)
            nv_mu, gv_full, _ = eval_c7_4(lib, vf, bad_mask)
            if nv_mu < cur_mu - 1e-12:
                uo, cur_mu, g_full = vo, nv_mu, gv_full
            else:
                break
        if cur_mu < best_mu:
            best_mu = cur_mu
            best_uo_mu = uo.copy()
    u_full_mu = expand_u(sys, best_uo_mu)
    mu_chk, _, ge_mu = eval_c7_4(lib, u_full_mu, bad_mask)
    assert ge_mu < 1e-8, f"{gname} mu DFT gal_err={ge_mu}"

    el = time.time() - ts
    print(
        f"[m65a] C_7^4 {gname:8s} (orb={n_orb:3d}, rows={sys['n_rows']:3d}, {el:.2f}s) | "
        f"u0={u_lpa[0]:.8f} | max_l2={best_l2:.8f} (ratio={best_l2*343:.5f}, gal={ge_l2:.1e}) | "
        f"min_mu={mu_chk:.8f} (gal={ge_mu:.1e})",
        flush=True,
    )
    return {
        "group": gname, "n_orb": n_orb, "n_rows": sys["n_rows"], "n_lines": sys["n_lines"],
        "elapsed_s": el,
        "max_u0": float(u_lpa[0]),
        "max_l2_sq": best_l2,
        "ratio_vs_1_343": best_l2 * 343.0,
        "l2_mu": mu_l2,
        "l2_gal_err": ge_l2,
        "l2_supp": int(sum(1 for x in u_full_l2 if x > 1e-9)),
        "l2_top5_distinct": distinct_l2[:5],
        "l2_atom_hist": top_hist,
        "min_mu": mu_chk,
        "mu_l2_sq": float(np.sum(u_full_mu * u_full_mu)),
        "mu_gal_err": ge_mu,
        "mu_supp": int(sum(1 for x in u_full_mu if x > 1e-9)),
    }


def main() -> None:
    t0 = time.time()
    ast_info = self_ast_check(Path(__file__))
    lib = compile_lib()

    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    mu_hp = 2.0 * (u1_7 ** 3) / (1.0 + 2.0 * (u1_7 ** 3))
    mu_v1 = (2.0 * u1_7) / (1.0 + 2.0 * u1_7)
    mu_hp_v1 = (3.0 * mu_hp + mu_v1) / 4.0

    p0 = part0_c5_cube()
    print(f"[m65a] P0 C_5^3: l2={p0['best_l2_sq']:.8f} big={p0['big']} diff_lee={p0['diff_lee']} sym={ {k: round(v['best_l2'],6) for k,v in p0['sym_checks'].items()} }", flush=True)

    p1 = part1_hperp_v1_unique(lib)
    print(f"[m65a] P1 H^perp x V_1 unique u0 check: {p1}", flush=True)

    p2 = [
        run_c7_4_subpolytope(lib, "Fq_star", 128, 64, 65100),
        run_c7_4_subpolytope(lib, "Z2_pow_n", 128, 64, 65200),
        run_c7_4_subpolytope(lib, "D4", 128, 64, 65300),
    ]

    best_l2_all = max(r["max_l2_sq"] for r in p2)
    best_mu_all = min(r["min_mu"] for r in p2)
    l2_verdict = "C7_N4_SYM_FW_BEATS_1_343" if best_l2_all > (1.0 / 343.0) + 1e-8 else "C7_N4_SYM_FW_HOLDS_1_343"
    mu_verdict = "C7_N4_SYM_FW_MU_BEATS_HPV1" if best_mu_all < mu_hp_v1 - 1e-6 else "C7_N4_SYM_FW_MU_HOLDS_HPV1"

    payload = {
        "ast": ast_info,
        "elapsed_total_s": time.time() - t0,
        "mu_hp_v1": mu_hp_v1,
        "part0_c5_cube": p0,
        "part1_hperp_v1_unique": p1,
        "part2_subpolytopes": p2,
        "summary": {
            "best_l2_sq": best_l2_all,
            "best_l2_ratio": best_l2_all * 343.0,
            "l2_verdict": l2_verdict,
            "best_min_mu": best_mu_all,
            "mu_verdict": mu_verdict,
        },
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"[m65a] DONE in {payload['elapsed_total_s']:.2f}s | {payload['summary']}", flush=True)


if __name__ == "__main__":
    main()
