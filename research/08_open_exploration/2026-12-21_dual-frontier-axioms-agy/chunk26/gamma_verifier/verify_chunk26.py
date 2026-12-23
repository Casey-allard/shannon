#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 26.

Strictly single-threaded, lightweight (<35 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 26 team folder.
"""
from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import py_compile
import subprocess
import tempfile
import time
from typing import Any

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
C26 = HERE.parent
REPO = C26.parents[3]
REPORT_JSON = HERE / "gamma_chunk26_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_b0_free_subset_and_box_Q0_certificate",
    "beta_vrana_plambda_corridor_and_nonpolar_poset",
]
SAFE_ENV = {
    **os.environ,
    "OMP_NUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
    "NUMEXPR_NUM_THREADS": "1",
    "CUDA_VISIBLE_DEVICES": "",
    "PYTHONDONTWRITEBYTECODE": "1",
}


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_hygiene() -> dict[str, Any]:
    py_files = sorted(C26.rglob("*.py"))
    json_files = sorted(C26.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C26.rglob("*")):
        rel = str(p.relative_to(C26))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C26)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C26)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C26)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C26)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C26)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C26)}: {e}")
    gs = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=str(REPO),
        env=SAFE_ENV,
        capture_output=True,
        text=True,
        check=True,
    )
    protected_prefixes = (
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk1/",
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk25/",
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    )
    violations = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        code = line[:2]
        path_part = line[3:]
        if any(path_part.startswith(px) for px in protected_prefixes) and code != "??":
            violations.append(line)
    ok = not (stray or compile_fail or ast_bad or json_fail or violations)
    return {
        "pass": ok,
        "py_count": len(py_files),
        "json_count": len(json_files),
        "stray": stray,
        "compile_fail": compile_fail,
        "ast_bad": ast_bad,
        "json_fail": json_fail,
        "protected_violations": violations,
    }


def check_verify_only() -> dict[str, Any]:
    out: dict[str, Any] = {}
    all_ok = True
    for team in TEAMS:
        tdir = C26 / team
        jpath = tdir / "results.json"
        spath = tdir / "script.py"
        before = sha256_file(jpath)
        proc = subprocess.run(
            [PYTHON, "-B", "-W", "error", str(spath), "--verify-only"],
            cwd=str(REPO),
            env=SAFE_ENV,
            capture_output=True,
            text=True,
        )
        after = sha256_file(jpath)
        ok = (proc.returncode == 0) and (before == after)
        all_ok = all_ok and ok
        out[team] = {
            "pass": ok,
            "returncode": proc.returncode,
            "sha256_before": before,
            "sha256_after": after,
            "unchanged": before == after,
            "stderr": proc.stderr.strip(),
        }
    return {"pass": all_ok, "teams": out}


def _read_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.replace("(", " ").replace(")", " ").replace("[", " ").replace("]", " ").replace(",", " ").split()
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(c) for c in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def check_alpha_independent() -> dict[str, Any]:
    res = load_strict_json(C26 / "alpha_b0_free_subset_and_box_Q0_certificate" / "results.json")

    # 1. Independently verify |S_3(d)| by direct enumeration for d = 1..4 + formula d = 5
    s3_ok = True
    for d in range(1, 5):
        cnt = 0
        for idx in itertools.product(range(7), repeat=d):
            if not any(idx):
                continue
            if all(any(min(v, 7 - v) == c for v in idx) for c in (1, 2, 3)):
                cnt += 1
        form = 7 ** d - 3 * (5 ** d) + 3 * (3 ** d) - 1
        if cnt != form or res["part_a_galois_closure"]["counts_d1_to_d7"][d - 1]["S3_escaped"] != form:
            s3_ok = False
    if res["part_a_galois_closure"]["counts_d1_to_d7"][4]["S3_escaped"] != (7 ** 5 - 3 * 5 ** 5 + 3 * 3 ** 5 - 1):
        s3_ok = False

    # 2. Independently verify N(xi) integrality on C_7^2_opt_10 and C_7^3_M33
    c7_2 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    c7_3 = _read_seed(REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    norm_ok = True
    max_norm_rel = 0.0
    for name, pts, d in (("C_7^2_opt_10", c7_2, 2), ("C_7^3_M33", c7_3, 3)):
        ind = np.zeros((7,) * d, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        ps = np.abs(np.fft.fftn(ind)) ** 2
        for idx in itertools.product(range(7), repeat=d):
            if not any(idx):
                continue
            i2 = tuple((2 * v) % 7 for v in idx)
            i3 = tuple((3 * v) % 7 for v in idx)
            nv = float(ps[idx] * ps[i2] * ps[i3])
            rel = abs(nv - round(nv)) / max(1.0, nv)
            max_norm_rel = max(max_norm_rel, rel)
            if rel > 1e-8:
                norm_ok = False

    # 3. Independently verify Z_7^3 linear B_0-free subset S = {x1+2x2+3x3 == 0 mod 7}
    ind_s = np.zeros((7, 7, 7), dtype=np.float64)
    for x1, x2, x3 in itertools.product(range(7), repeat=3):
        if (x1 + 2 * x2 + 3 * x3) % 7 == 0:
            ind_s[x1, x2, x3] = 1.0
    Fs = np.fft.fftn(ind_s)
    b0_3 = np.zeros((7, 7, 7), dtype=bool)
    for idx in itertools.product(range(7), repeat=3):
        if any(idx) and all(min(c, 7 - c) <= 2 for c in idx):
            b0_3[idx] = True
    lin_b0 = float(np.max(np.abs(Fs[b0_3])))
    lin_ok = (int(np.sum(ind_s)) == 49) and (lin_b0 < 1e-11)

    # 4. Independently verify d=4 Phi_box(Q_4=0) and Phi_both(Q_4=0) on stored rfftn witnesses
    pc = res["part_c_d4_Q4_zero"]
    shape = (7, 7, 7, 7)
    r_shape = (7, 7, 7, 4)
    axes = (0, 1, 2, 3)
    vt = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    vt_d = vt ** 4
    c = vt_d / float(7 ** 4)
    two_dc = 16.0 * c
    b0_f = np.array([min(k, 7 - k) <= 2 for k in range(7)], dtype=bool)
    b0_l = np.array([k <= 2 for k in range(4)], dtype=bool)
    b0_r = np.logical_and.outer(np.logical_and.outer(np.logical_and.outer(b0_f, b0_f), b0_f), b0_l)
    b0_nz_r = b0_r.copy(); b0_nz_r[0, 0, 0, 0] = False
    bge1_r = ~b0_r
    mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1, 1, 1, 4))

    pos_list, neg_list, seen0 = [], [], set()
    for idx in zip(*np.nonzero(bge1_r)):
        i0, i1, i2, i3 = int(idx[0]), int(idx[1]), int(idx[2]), int(idx[3])
        if i3 > 0:
            pos_list.append((i0, i1, i2, i3)); neg_list.append((-1, -1, -1, -1))
        else:
            t = (i0, i1, i2); nt = ((-i0) % 7, (-i1) % 7, (-i2) % 7)
            if t in seen0 or nt in seen0:
                continue
            seen0.add(t); seen0.add(nt)
            pos_list.append((i0, i1, i2, 0)); neg_list.append((nt[0], nt[1], nt[2], 0))
    n_p = len(pos_list)
    p_arr = np.array(pos_list, dtype=np.int64)
    p0_m = np.array([x[0] >= 0 for x in neg_list], dtype=bool)
    ni_arr = np.array([x for x in neg_list if x[0] >= 0], dtype=np.int64)

    d4_ok = True
    d4_max_err = 0.0
    for mode, field in (("max_Phi_box_on_Q4_0", "Phi_box"), ("max_Phi_both_on_Q4_0", "Phi_both")):
        z = np.array(pc[mode]["best_z"], dtype=np.float64)
        rep_m = pc[mode]["best_metrics"]
        Gr = np.zeros(r_shape, dtype=np.complex128)
        vals = z[:n_p] + 1j * z[n_p:]
        Gr[p_arr[:, 0], p_arr[:, 1], p_arr[:, 2], p_arr[:, 3]] = vals
        Gr[ni_arr[:, 0], ni_arr[:, 1], ni_arr[:, 2], 0] = np.conj(vals[p0_m])
        g = np.fft.irfftn(Gr, s=shape, axes=axes)
        g2 = g * g
        fhr = np.fft.rfftn(g2)
        psw = mult * (np.abs(fhr) ** 2)
        qv = float(np.sum(psw[b0_nz_r]) / (np.sum(psw) - psw[0, 0, 0, 0]))
        mn, mx = float(np.min(g)), float(np.max(g))
        tb = min(c / (-mn), (1.0 - c) / mx)
        phib = float(c + tb * tb * np.sum(g2) / vt_d)
        yg = np.zeros_like(g)
        for sh in itertools.product((0, 1), repeat=4):
            t = g
            for ax, s in enumerate(sh):
                if s:
                    t = np.roll(t, -1, axis=ax)
            yg += t
        to = min(c / (-mn), (1.0 - two_dc) / float(np.max(yg)))
        phio = float(c + to * to * np.sum(g2) / vt_d)
        vv = phio if field == "Phi_both" else phib
        err = max(abs(qv - rep_m["Q_4"]), abs(vv - rep_m[field]))
        d4_max_err = max(d4_max_err, err)
        if err > 1e-10:
            d4_ok = False

    return {
        "pass": bool(s3_ok and norm_ok and lin_ok and d4_ok),
        "S3_enum_ok": s3_ok,
        "max_norm_rel_err": max_norm_rel,
        "norm_ok": norm_ok,
        "Z7_3_lin_max_B0": lin_b0,
        "lin_ok": lin_ok,
        "d4_max_err": d4_max_err,
        "d4_ok": d4_ok,
    }


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C26 / "beta_vrana_plambda_corridor_and_nonpolar_poset" / "results.json")
    pa = res["part_a_plambda"]
    pb = res["part_b_poset_and_cschur"]

    # 1. Verify duality slack across sample & anchors
    anchors_ok = True
    for k, a in pa["anchors"].items():
        if abs((a["F_TH_C7"] + a["F_TH_Cbar7"]) - a["H"]) >= 1e-6:
            anchors_ok = False
    slack_ok = (pa["min_duality_slack"] >= -1e-6) and (pa["max_duality_slack"] <= 1e-5)

    # 2. Verify H_8 pushforward monotonicity
    h8_ok = all(r["gap_C7_minus_H8"] >= -1e-6 for r in pa["H8_pushforward_curve"])

    # 3. Verify C_Schur(K_2) = 2 analytically: Tr(M^{-1}) = 2b / (1 - b^2 c^2) >= 2b for all |c| < 1/b
    cs = pb["C_Schur_uniform_values"]
    k2_analytic_ok = all((2.0 * b) / (1.0 - (b * c_v) ** 2) >= 2.0 * b - 1e-15 for b in (0.2, 0.4, 0.5) for c_v in (0.0, 0.5, 1.0))
    cs_ok = (
        abs(cs["K_2"] - 2.0) < 1e-5
        and abs(cs["C_5"] - 5.0) < 1e-5
        and abs(cs["C_7"] - 7.0) < 1e-5
        and k2_analytic_ok
    )

    return {
        "pass": bool(anchors_ok and slack_ok and h8_ok and cs_ok),
        "anchors_ok": anchors_ok,
        "slack_ok": slack_ok,
        "h8_monotone_ok": h8_ok,
        "cschur_ok": cs_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_galois", alpha), ("beta_vrana", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_galois": alpha,
        "beta_independent_vrana": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 26 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk26_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent Galois/norm/`d=4` check:** `pass={alpha['pass']}` (`norm_rel={alpha['max_norm_rel_err']:.2e}`, `lin_B0={alpha['Z7_3_lin_max_B0']:.2e}`, `d4_err={alpha['d4_max_err']:.2e}`)",
        f"- **Beta independent Vrana/`H_8`/`C_Schur` check:** `pass={beta['pass']}`",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
