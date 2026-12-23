#!/usr/bin/env python3
"""Chunk 27 Gamma: Independent Zero-Shared-Code Verifier for Alpha & Beta.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Zero imports from alpha/ or beta/ scripts.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import pathlib
import py_compile
import tempfile
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import lil_matrix

HERE = pathlib.Path(__file__).resolve().parent
CHUNK_DIR = HERE.parent
REPO = HERE.parents[4]

ALPHA_DIR = CHUNK_DIR / "alpha_galois_unit_am_gm_and_d5_Q5_zero"
BETA_DIR = CHUNK_DIR / "beta_vrana_plambda_corridor_perturbation"
VER_JSON = HERE / "verification.json"
VER_MD = HERE / "VERIFICATION.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
F0_H8 = [0, 3, 1, 4, 6, 2, 2, 5]


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 constant: {tok}")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.replace(",", " ").split()
        pts.append(tuple(int(t) for t in toks))
    return pts


def check_hygiene() -> dict[str, Any]:
    banned_imports = {"multiprocessing", "concurrent", "subprocess"}
    banned_names = {"ProcessPoolExecutor", "ThreadPoolExecutor"}
    scripts = [ALPHA_DIR / "script.py", BETA_DIR / "script.py", pathlib.Path(__file__).resolve()]
    with tempfile.TemporaryDirectory() as td:
        for sp in scripts:
            py_compile.compile(str(sp), cfile=str(pathlib.Path(td) / (sp.stem + ".pyc")), doraise=True)
            tree = ast.parse(sp.read_text(encoding="utf-8"), filename=str(sp))
            for node in ast.walk(tree):
                if isinstance(node, ast.Import):
                    for al in node.names:
                        top = al.name.split(".")[0]
                        assert top not in banned_imports, f"Banned import {al.name} in {sp}"
                elif isinstance(node, ast.ImportFrom) and node.module:
                    top = node.module.split(".")[0]
                    assert top not in banned_imports, f"Banned from-import {node.module} in {sp}"
                elif isinstance(node, ast.Name):
                    assert node.id not in banned_names, f"Banned symbol {node.id} in {sp}"
    return {"py_compile": "OK", "ast_audit": "OK", "n_scripts": len(scripts)}


def verify_alpha() -> dict[str, Any]:
    ares = load_strict_json(ALPHA_DIR / "results.json")
    mu_1d = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0) for k in range(7)], dtype=np.float64)

    seed_paths = {
        "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
        "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    }
    code_map = {c["name"]: c for c in ares["part_a_galois_amgm"]["codes"]}
    part_a_checks = {}

    for name, spath in seed_paths.items():
        pts = load_seed(spath)
        d = len(pts[0])
        m = len(pts)
        n = 7 ** d
        ind = np.zeros((7,) * d, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        ps = np.abs(np.fft.fftn(ind)) ** 2

        # Direct Lovasz defect via coordinate outer product
        K = np.ones((7,) * d, dtype=np.float64)
        b0 = np.ones((7,) * d, dtype=bool)
        for ax in range(d):
            sh = [1] * d
            sh[ax] = 7
            K *= mu_1d.reshape(sh)
            b0 &= np.array([min(v, 7 - v) <= 2 for v in range(7)], dtype=bool).reshape(sh)
        b0[(0,) * d] = False
        lhs = float(np.sum(K[b0] * ps[b0]))
        rhs = float(n * m) * (1.0 - float(m) / (VARTHETA_C7 ** d))
        def_rel = abs(lhs - rhs) / max(1.0, abs(rhs))
        assert def_rel < 1e-8, f"{name} Lovasz defect mismatch: {def_rel}"

        # Direct N(O) integrality across all Type-1 and Type-2 orbits
        ps_flat = ps.ravel()
        max_rel_int = 0.0
        t1_zero = 0
        t1_one = 0
        t1_tot = 0
        t2_zero = 0
        t2_tot = 0
        for idx in itertools.product(range(7), repeat=d):
            if not any(idx):
                continue
            c_idx = sum(7 ** (d - 1 - ax) * idx[ax] for ax in range(d))
            orb = [tuple((s * idx[ax]) % 7 for ax in range(d)) for s in (1, 2, 3, 4, 5, 6)]
            o_codes = [sum(7 ** (d - 1 - ax) * v[ax] for ax in range(d)) for v in orb]
            if c_idx != min(o_codes):
                continue
            classes = {min(v, 7 - v) for v in idx if v != 0}
            nval = float(ps_flat[o_codes[0]] * ps_flat[o_codes[1]] * ps_flat[o_codes[2]])
            nr = round(nval)
            rel = abs(nval - nr) / max(1.0, nval)
            max_rel_int = max(max_rel_int, rel)
            if len(classes) == 2:
                t1_tot += 1
                if nr == 0:
                    t1_zero += 1
                elif nr == 1:
                    t1_one += 1
            elif len(classes) == 1:
                t2_tot += 1
                if nr == 0:
                    t2_zero += 1

        assert max_rel_int < 1e-7, f"{name} int err={max_rel_int}"
        rep = code_map[name]
        assert t1_tot == rep["n_orbits"]["Type1_1B0"]
        assert t2_tot == rep["n_orbits"]["Type2_2B0"]
        assert t1_zero == rep["hist_Type1"]["N_eq_0"]
        assert t1_one == rep["hist_Type1"]["N_eq_1"]
        assert t2_zero == rep["hist_Type2"]["N_eq_0"]
        part_a_checks[name] = {
            "max_rel_int_err": max_rel_int,
            "lovasz_defect_rel_err": def_rel,
            "Type1_total": t1_tot,
            "Type1_N0": t1_zero,
            "Type1_N1": t1_one,
            "Type2_total": t2_tot,
            "Type2_N0": t2_zero,
        }

    # Verify stored d=5 best_z witness for Phi_box(Q_5=0)
    pb = ares["part_b_d5_Q5_zero"]
    d = 5
    n = 7 ** 5
    vt5 = VARTHETA_C7 ** 5
    c5 = vt5 / float(n)
    best_z = np.array(pb["max_Phi_box_on_Q5_0"]["best_z"], dtype=np.float64)
    expected_m = pb["max_Phi_box_on_Q5_0"]["best_metrics"]

    b0_f = np.array([min(k, 7 - k) <= 2 for k in range(7)], dtype=bool)
    b0_l = np.array([k <= 2 for k in range(4)], dtype=bool)
    b0_r = b0_f[:, None, None, None, None] & b0_f[None, :, None, None, None] & b0_f[None, None, :, None, None] & b0_f[None, None, None, :, None] & b0_l[None, None, None, None, :]
    b0_nz_r = b0_r.copy()
    b0_nz_r[0, 0, 0, 0, 0] = False
    bge1_r = ~b0_r
    mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1, 1, 1, 1, 4))

    pos_list = []
    neg_list = []
    seen0 = set()
    for idx in zip(*np.nonzero(bge1_r)):
        i0, i1, i2, i3, i4 = (int(idx[k]) for k in range(5))
        if i4 > 0:
            pos_list.append((i0, i1, i2, i3, i4))
            neg_list.append(None)
        else:
            t = (i0, i1, i2, i3)
            nt = tuple((-v) % 7 for v in t)
            if t in seen0 or nt in seen0:
                continue
            seen0.add(t)
            seen0.add(nt)
            pos_list.append((i0, i1, i2, i3, 0))
            neg_list.append((nt[0], nt[1], nt[2], nt[3], 0))

    npairs = len(pos_list)
    assert len(best_z) == 2 * npairs
    Gr = np.zeros((7, 7, 7, 7, 4), dtype=np.complex128)
    for j, p in enumerate(pos_list):
        val = complex(best_z[j], best_z[npairs + j])
        Gr[p] = val
        if neg_list[j] is not None:
            Gr[neg_list[j]] = val.conjugate()
    g = np.fft.irfftn(Gr, s=(7, 7, 7, 7, 7), axes=(0, 1, 2, 3, 4))
    # Verify B_0 support is strictly zero
    Fg_r = np.fft.rfftn(g)
    max_b0_leak = float(np.max(np.abs(Fg_r[b0_r])))
    assert max_b0_leak < 1e-11, f"B_0 leak={max_b0_leak}"

    g2 = g * g
    fhr = np.fft.rfftn(g2)
    ps_w = mult * (np.abs(fhr) ** 2)
    q5_val = float(np.sum(ps_w[b0_nz_r]) / (np.sum(ps_w) - ps_w[0, 0, 0, 0, 0]))
    mn, mx = float(np.min(g)), float(np.max(g))
    t_box = min(c5 / (-mn), (1.0 - c5) / mx)
    phi_box = float(c5 + t_box * t_box * float(np.sum(g2)) / vt5)
    assert q5_val < 1e-9, f"d=5 Q_5 too large: {q5_val}"
    assert abs(q5_val - expected_m["Q_5"]) < 1e-10
    assert abs(phi_box - expected_m["Phi_box"]) < 1e-9

    return {
        "status": "PASS",
        "part_a": part_a_checks,
        "d5_witness": {
            "max_B0_leak": max_b0_leak,
            "Q_5": q5_val,
            "Phi_box": phi_box,
        },
    }


def _build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def _comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int64)).astype(np.int64)


def _sprod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = A + np.eye(A.shape[0], dtype=np.int64)
    IB = B + np.eye(B.shape[0], dtype=np.int64)
    return (np.kron(IA, IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)).astype(np.int64)


def _build_h8() -> np.ndarray:
    qr = {(x * x) % 17 for x in range(1, 17)}
    p17 = np.zeros((17, 17), dtype=np.int64)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17) in qr:
                p17[i, j] = 1
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return _comp(p17[np.ix_(s8, s8)])


def _milp_max_is(A: np.ndarray, w: np.ndarray) -> float:
    n = A.shape[0]
    ei, ej = np.nonzero(np.triu(A, k=1))
    M = lil_matrix((len(ei), n), dtype=np.float64)
    for r in range(len(ei)):
        M[r, int(ei[r])] = 1.0
        M[r, int(ej[r])] = 1.0
    res = milp(
        c=-w,
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M.tocsc(), -np.inf, 1.0),
    )
    assert res.success and res.fun is not None
    return float(-res.fun)


def _all_is_up_to_max(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    out: list[tuple[int, ...]] = []
    for mask in range(1, 1 << n):
        vs = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(vs)):
            for b in range(a + 1, len(vs)):
                if A[vs[a], vs[b]] == 1:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            out.append(tuple(vs))
    return out


def verify_beta() -> dict[str, Any]:
    bres = load_strict_json(BETA_DIR / "results.json")
    c7 = _build_cycle(7)
    cb7 = _comp(c7)
    h8 = _build_h8()
    c7_cb7 = _sprod(c7, cb7)
    c7_c7 = _sprod(c7, c7)
    h8_is = _all_is_up_to_max(h8)

    anc_by_lam = {round(a["lambda"], 8): a for a in bres["anchors_11_lambdas"]}
    sweep_by_eps = {r["eps"]: r for r in bres["perturbation_sweep"]}

    k_u = round(1.0 / 7.0, 8)
    k_02 = round(0.02, 8)

    def get_vecs(eps: float, delta: float, lam_key: float) -> tuple[np.ndarray, np.ndarray]:
        a = anc_by_lam[lam_key]
        b7 = (1.0 - eps) * np.array(a["b_TH_C7"]) + eps * np.array(a["b_STAB_C7"])
        bc = (1.0 - delta) * np.array(a["b_TH_Cbar7"]) + delta * np.array(a["b_QSTAB_Cbar7"])
        return b7, bc

    checks = {}
    for eps in (0.10, 0.20):
        row = sweep_by_eps[eps]
        delta = row["delta_duality_min"]
        b7_u, bc_u = get_vecs(eps, delta, k_u)
        # 14 cyclic diagonals of C_7 x Cbar_7: (i, (i+s)%7) and (i, (-i+s)%7)
        d14 = max(
            max(sum(b7_u[i] * bc_u[(i + s) % 7] for i in range(7)) for s in range(7)),
            max(sum(b7_u[i] * bc_u[(-i + s) % 7] for i in range(7)) for s in range(7)),
        )
        m_u = _milp_max_is(c7_cb7, np.kron(b7_u, bc_u))
        assert d14 <= m_u + 1e-9
        assert abs(m_u - row["max_IS_C7_x_Cbar7_at_1_7"]) < 1e-6

        b7_02, bc_02 = get_vecs(eps, delta, k_02)
        m_02_cc = _milp_max_is(c7_cb7, np.kron(b7_02, bc_02))
        m_02_77 = _milp_max_is(c7_c7, np.kron(b7_02, b7_02))
        assert abs(m_02_cc - row["max_IS_C7_x_Cbar7_11x11_worst"]) < 1e-6
        assert m_02_cc > 1.0 + 1e-5
        if eps == 0.20:
            assert abs(m_02_77 - row["max_IS_C7_x_C7_diag_worst"]) < 1e-6
            assert m_02_77 > 1.0 + 1e-4

        # H_8 pullback validity across all IS of H_8
        max_h8 = 0.0
        for a in bres["anchors_11_lambdas"]:
            b7_a = (1.0 - eps) * np.array(a["b_TH_C7"]) + eps * np.array(a["b_STAB_C7"])
            bh8 = [float(b7_a[F0_H8[u]]) for u in range(8)]
            for iset in h8_is:
                max_h8 = max(max_h8, sum(bh8[u] for u in iset))
        assert max_h8 <= 1.0 + 1e-6

        checks[f"eps_{eps:.2f}"] = {
            "delta_min": delta,
            "C7_x_Cbar7_diag14_1_7": d14,
            "C7_x_Cbar7_milp_1_7": m_u,
            "C7_x_Cbar7_milp_002": m_02_cc,
            "C7_x_C7_milp_002": m_02_77,
            "H8_pullback_max_IS": max_h8,
        }

    # Verify P_lambda duality slack at eps=0.10 across all 11 lambdas
    delta_01 = sweep_by_eps[0.10]["delta_duality_min"]
    min_slack = float("inf")
    for a in bres["anchors_11_lambdas"]:
        lam = a["lambda"]
        P = np.full(7, (1.0 - lam) / 6.0, dtype=np.float64)
        P[6] = lam
        mask = P > 1e-15
        H = float(-np.sum(P[mask] * np.log2(P[mask])))
        b7 = 0.90 * np.array(a["b_TH_C7"]) + 0.10 * np.array(a["b_STAB_C7"])
        bc = (1.0 - delta_01) * np.array(a["b_TH_Cbar7"]) + delta_01 * np.array(a["b_QSTAB_Cbar7"])
        f7 = float(-np.sum(P[mask] * np.log2(np.maximum(b7[mask], 1e-15))))
        fc = float(-np.sum(P[mask] * np.log2(np.maximum(bc[mask], 1e-15))))
        min_slack = min(min_slack, f7 + fc - H)
    assert min_slack >= -1e-7 and abs(min_slack - sweep_by_eps[0.10]["min_duality_slack"]) < 1e-6

    return {"status": "PASS", "checks": checks, "eps_010_min_duality_slack": min_slack}


def main() -> None:
    t0 = time.perf_counter()
    failed: list[str] = []
    out: dict[str, Any] = {"chunk": 27, "date": "2026-12-23"}
    for name, fn in (("hygiene", check_hygiene), ("alpha", verify_alpha), ("beta", verify_beta)):
        try:
            out[name] = fn()
        except Exception as exc:
            failed.append(f"{name}: {type(exc).__name__}: {exc}")
            out[name] = {"status": "FAIL", "error": f"{type(exc).__name__}: {exc}"}

    out["alpha_results_sha256"] = sha256_file(ALPHA_DIR / "results.json")
    out["beta_results_sha256"] = sha256_file(BETA_DIR / "results.json")
    out["runtime_seconds"] = round(time.perf_counter() - t0, 3)
    out["overall"] = "PASS" if not failed else "FAIL"
    out["failed"] = failed

    write_strict_json(VER_JSON, out)
    md = [
        "# Chunk 27 — Independent Gamma Verification Report",
        "",
        f"- **OVERALL:** `{out['overall']}` | `failed={failed}`",
        f"- **Runtime:** `{out['runtime_seconds']:.3f} s` (single-threaded, zero shared code)",
        f"- Alpha `results.json` SHA-256: `{out['alpha_results_sha256']}`",
        f"- Beta `results.json` SHA-256: `{out['beta_results_sha256']}`",
        "",
        "## Checks",
        "```json",
        json.dumps(out, indent=2),
        "```",
    ]
    VER_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {out['overall']} | failed={failed} | runtime={out['runtime_seconds']:.3f}s")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
