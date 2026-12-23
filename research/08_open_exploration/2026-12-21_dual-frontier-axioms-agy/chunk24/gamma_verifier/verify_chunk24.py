#!/usr/bin/env python3
"""Independent zero-shared-code Gamma-Verifier audit for Chunk 24.

Strictly single-threaded, lightweight (<40 MB RAM), zero multiprocessing,
zero dense N>500 matrices, zero imports from any Chunk 24 team folder.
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
C24 = HERE.parent
REPO = C24.parents[3]
REPORT_JSON = HERE / "gamma_chunk24_report.json"
REPORT_MD = HERE / "REPORT.md"

PYTHON = "/opt/homebrew/opt/python@3.15/bin/python3"
TEAMS = [
    "alpha_optimal_face_idempotence_and_negativity",
    "beta_clique_space_asymmetric_signed_corner",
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
    py_files = sorted(C24.rglob("*.py"))
    json_files = sorted(C24.rglob("*.json"))
    bad_suffixes = {".pyc", ".dylib", ".so", ".o", ".a", ".c", ".npz", ".npy", ".log", ".stdout"}
    stray = []
    for p in sorted(C24.rglob("*")):
        rel = str(p.relative_to(C24))
        if p.name == "__pycache__" or p.suffix in bad_suffixes or " 2." in p.name or " 3." in p.name:
            stray.append(rel)
    compile_fail = []
    ast_bad = []
    with tempfile.TemporaryDirectory() as td:
        for idx, p in enumerate(py_files):
            try:
                py_compile.compile(str(p), cfile=os.path.join(td, f"mod_{idx}.pyc"), doraise=True)
            except Exception as e:
                compile_fail.append(f"{p.relative_to(C24)}: {e}")
            tree = ast.parse(p.read_text(encoding="utf-8"))
            for node in ast.walk(tree):
                if isinstance(node, ast.keyword) and node.arg == "allow_nan":
                    if isinstance(node.value, ast.Constant) and node.value.value is True:
                        ast_bad.append(f"{p.relative_to(C24)}: allow_nan=True")
                if isinstance(node, ast.keyword) and node.arg == "time_limit":
                    ast_bad.append(f"{p.relative_to(C24)}: time_limit")
                if isinstance(node, ast.Import):
                    for al in node.names:
                        if al.name == "multiprocessing" or al.name.startswith("multiprocessing."):
                            ast_bad.append(f"{p.relative_to(C24)}: import {al.name}")
                if isinstance(node, ast.ImportFrom):
                    if node.module and (node.module == "multiprocessing" or "ProcessPool" in node.module):
                        ast_bad.append(f"{p.relative_to(C24)}: from {node.module}")
    json_fail = []
    for p in json_files:
        try:
            load_strict_json(p)
        except Exception as e:
            json_fail.append(f"{p.relative_to(C24)}: {e}")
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
        "research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk23/",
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
        tdir = C24 / team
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
    res = load_strict_json(C24 / "alpha_optimal_face_idempotence_and_negativity" / "results.json")

    # 1. Independently verify C_7^7_M3686 via rfftn
    pts = _read_seed(REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt")
    q, d = 7, 7
    shape = (q,) * d
    axes = tuple(range(d))
    m = float(len(pts))
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[p] = 1.0
    Fr = np.fft.rfftn(ind)
    b0_f = np.array([min(k, q - k) <= 2 for k in range(q)], dtype=bool)
    b0_l = np.array([k <= 2 for k in range(4)], dtype=bool)
    b0_r = b0_f.copy()
    for _ in range(d - 2):
        b0_r = np.logical_and.outer(b0_r, b0_f)
    b0_r = np.logical_and.outer(b0_r, b0_l)
    b0_nz_r = b0_r.copy()
    b0_nz_r[(0,) * d] = False
    u = np.fft.irfftn(Fr * b0_nz_r, s=shape, axes=axes)
    p_I = ind - u
    norm_u = float(np.linalg.norm(u) / math.sqrt(m))
    neg_l1 = float(np.sum(np.abs(p_I[p_I < 0.0])) / m)
    mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1,) * 6 + (4,))
    P2r = np.fft.rfftn(p_I ** 2) * b0_nz_r
    norm_p2 = float(math.sqrt(float(np.sum(mult * (np.abs(P2r) ** 2))) / (float(q ** d) * m)))
    del P2r

    h1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    hf = np.conj(np.fft.fft(h1))
    hr = np.conj(np.fft.rfft(h1))
    Hr = hf.copy()
    for _ in range(d - 2):
        Hr = np.multiply.outer(Hr, hf)
    Hr = np.multiply.outer(Hr, hr)
    yp = np.fft.irfftn(Fr * (~b0_nz_r) * Hr, s=shape, axes=axes)
    cl_max = float(np.max(yp))

    rep_d7 = [r for r in res["part_a_c7_d2_to_d7"] if r["name"] == "C_7^7_M3686"][0]
    d7_err = max(
        abs(norm_u - rep_d7["norm_u"]),
        abs(norm_p2 - rep_d7["norm_p2_B0"]),
        abs(neg_l1 - rep_d7["neg_L1"]),
        abs(cl_max - rep_d7["clique_max_p"]),
    )
    d7_ok = d7_err < 1e-11

    # 2. Independently verify P_d(vartheta) feasibility of FW best_x_flat
    fw_ok = True
    fw_max_viol = 0.0
    for row in res["part_b_opt_face_fw"]:
        qr, dr = row["q"], row["d"]
        vt = math.sqrt(5.0) if qr == 5 else 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
        xg = np.array(row["best_x_flat"], dtype=np.float64).reshape((qr,) * dr)
        sum_err = abs(float(np.sum(xg)) - vt ** dr)
        min_x_v = max(0.0, -float(np.min(xg)))
        Fx = np.fft.fftn(xg)
        rr = (qr - 1) // 2
        b0 = np.zeros((qr,) * dr, dtype=bool)
        for idx in itertools.product(range(qr), repeat=dr):
            if any(idx) and all(min(c, qr - c) <= rr - 1 for c in idx):
                b0[idx] = True
        b0_v = float(np.max(np.abs(Fx[b0])))
        yp_fw = np.zeros_like(xg)
        for sh in itertools.product((0, 1), repeat=dr):
            t = xg
            for ax, s in enumerate(sh):
                if s:
                    t = np.roll(t, -1, axis=ax)
            yp_fw += t
        cl_v = max(0.0, float(np.max(yp_fw)) - 1.0)
        mv = max(sum_err, min_x_v, b0_v, cl_v)
        fw_max_viol = max(fw_max_viol, mv)
        if mv > 1e-7:
            fw_ok = False

    # 3. Independently evaluate Q_d(g) on stored best_z_Q
    q_ok = True
    q_max_err = 0.0
    for row in res["part_c_min_Q_B_ge1"]:
        qr, dr = row["q"], row["d"]
        reps = row["reps"]
        z = np.array(row["best_z_Q"], dtype=np.float64)
        coords = np.array(list(itertools.product(range(qr), repeat=dr)), dtype=np.float64)
        M = np.zeros((qr ** dr, 2 * len(reps)), dtype=np.float64)
        for j, xi in enumerate(reps):
            ang = (2.0 * math.pi / float(qr)) * (coords @ np.array(xi, dtype=np.float64))
            M[:, 2 * j] = np.cos(ang)
            M[:, 2 * j + 1] = np.sin(ang)
        g = (M @ z).reshape((qr,) * dr)
        g2 = g * g
        fh = np.fft.fftn(g2)
        ps = np.abs(fh) ** 2
        rr = (qr - 1) // 2
        b0 = np.zeros((qr,) * dr, dtype=bool)
        for idx in itertools.product(range(qr), repeat=dr):
            if any(idx) and all(min(c, qr - c) <= rr - 1 for c in idx):
                b0[idx] = True
        num = float(np.sum(ps[b0]))
        den = float(np.sum(ps) - ps.flat[0])
        qv = num / den
        err = abs(qv - row["best_Q_d"])
        q_max_err = max(q_max_err, err)
        if err > 1e-10:
            q_ok = False

    return {
        "pass": bool(d7_ok and fw_ok and q_ok),
        "d7_rfftn_max_err": d7_err,
        "fw_max_viol": fw_max_viol,
        "Q_eval_max_err": q_max_err,
        "d7_ok": d7_ok,
        "fw_ok": fw_ok,
        "Q_ok": q_ok,
    }


def _cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def _comp(A: np.ndarray) -> np.ndarray:
    return (1 - A - np.eye(A.shape[0], dtype=np.int64)).astype(np.int64)


def _g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def inter(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        if u[0] == v[0] and u[0] in ("a", "b"):
            return False
        if {u[0], v[0]} == {"a", "b"}:
            return u[1] != v[1]
        if u[0] in ("a", "b") and v[0] == "c":
            return u[1] in (v[1], v[2])
        if u[0] == "c" and v[0] in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int64)
    for i in range(27):
        for j in range(27):
            if inter(verts[i], verts[j]):
                A[i, j] = 1
    return A


def _sprod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    P = np.kron(A + np.eye(A.shape[0], dtype=np.int64), B + np.eye(B.shape[0], dtype=np.int64))
    P -= np.eye(P.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def _max_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return sorted(out)


def _btilde(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, list[tuple[int, ...]]]:
    cls = _max_cliques(A)
    B = np.zeros((A.shape[0], len(cls)), dtype=np.float64)
    for j, cl in enumerate(cls):
        for i in cl:
            B[i, j] = 1.0
    dk = np.sum(B, axis=1)
    return B, (1.0 / np.sqrt(dk))[:, None] * B, cls


def check_beta_independent() -> dict[str, Any]:
    res = load_strict_json(C24 / "beta_clique_space_asymmetric_signed_corner" / "results.json")
    pa = res["part_a_vartheta_K"]
    pb = res["part_b_signed_W_nuclear"]

    c7 = _cycle(7)
    cb7 = _comp(c7)
    g27 = _g27()

    # 1. Verify G_27 max IS is zero-conflict and check ||B B^+ 1_I - 1_I||_2
    is_g27 = pa["G27_max_IS"]
    sub_g = g27[np.ix_(is_g27, is_g27)]
    is_ok = (len(is_g27) == 6) and (len(set(is_g27)) == 6) and (int(np.sum(np.triu(sub_g, k=1))) == 0)
    B_g27, Bt_g27, _ = _btilde(g27)
    ind = np.zeros(27, dtype=np.float64)
    ind[is_g27] = 1.0
    proj_err = float(np.linalg.norm(B_g27 @ (np.linalg.pinv(B_g27) @ ind) - ind))
    proj_ok = abs(proj_err - pa["G27_1I_proj_error"]) < 1e-10

    # 2. Verify P_I^2 = P_I and Tr(P_I) = |I| for B_tilde on C_7, Cbar_7, G_27
    p_ok = True
    for gn, A, iv in [("C_7", c7, [0, 2, 4]), ("Cbar_7", cb7, [0, 1]), ("G_27", g27, is_g27)]:
        _, Bt, _ = _btilde(A)
        P_I = Bt[iv, :].T @ Bt[iv, :]
        if np.linalg.norm(P_I @ P_I - P_I, ord="fro") >= 1e-11 or abs(np.trace(P_I) - len(iv)) >= 1e-11:
            p_ok = False

    # 3. Verify B_tilde Kronecker identity on C_7 x Cbar_7
    _, Bt_c7, cl_c7 = _btilde(c7)
    _, Bt_cb7, cl_cb7 = _btilde(cb7)
    _, Bt_p, cl_p = _btilde(_sprod(c7, cb7))
    cmap = {
        tuple(sorted(a * 7 + b for a in ca for b in cb)): i * len(cl_cb7) + j
        for i, ca in enumerate(cl_c7)
        for j, cb in enumerate(cl_cb7)
    }
    perm = [cmap[cl] for cl in cl_p]
    kron_err = float(np.max(np.abs(Bt_p - np.kron(Bt_c7, Bt_cb7)[:, perm])))
    kron_ok = kron_err < 1e-12

    # 4. Verify CLARABEL vs SCS agreement < 1e-4 on C_5, C_7, Cbar_7 for F1 and F2
    scs_ok = True
    max_scs_d = 0.0
    for gn in ("C_5", "C_7", "Cbar_7"):
        for sec in ("F1_unconstrained_offdiag", "F2_fitting_nonedges"):
            dval = pb[sec][gn]["clarabel_scs_diff"]
            if dval is None or dval > 1e-4:
                scs_ok = False
            if dval is not None:
                max_scs_d = max(max_scs_d, dval)

    return {
        "pass": bool(is_ok and proj_ok and p_ok and kron_ok and scs_ok),
        "G27_is_ok": is_ok,
        "G27_proj_err": proj_err,
        "P_I_idem_ok": p_ok,
        "kron_Btilde_err": kron_err,
        "max_clarabel_scs_diff": max_scs_d,
        "scs_ok": scs_ok,
    }


def main() -> None:
    t0 = time.perf_counter()
    hyg = check_hygiene()
    vo = check_verify_only()
    alpha = check_alpha_independent()
    beta = check_beta_independent()
    dt = round(time.perf_counter() - t0, 3)

    failed = [k for k, v in (("hygiene", hyg), ("verify_only", vo), ("alpha_rfftn", alpha), ("beta_clique", beta)) if not v["pass"]]
    overall = "PASS" if not failed else "FAIL"
    report = {
        "overall": overall,
        "failed": failed,
        "runtime_seconds": dt,
        "hygiene": hyg,
        "verify_only": vo,
        "alpha_independent_rfftn": alpha,
        "beta_independent_clique": beta,
    }
    write_strict_json(REPORT_JSON, report)
    jsha = sha256_file(REPORT_JSON)
    md = [
        "# Chunk 24 — Independent `Gamma-Verifier` Audit",
        "",
        f"- **Verdict:** `{overall}` (`failed={failed}`)",
        f"- **Runtime:** `{dt:.3f} s` (single-threaded, zero shared code)",
        f"- **`gamma_chunk24_report.json` SHA-256:** `{jsha}`",
        "",
        f"- **Hygiene:** `pass={hyg['pass']}` (`py={hyg['py_count']}`, `json={hyg['json_count']}`, `stray={hyg['stray']}`, `violations={hyg['protected_violations']}`)",
        f"- **Verify-only SHA invariance:** `pass={vo['pass']}`",
        f"- **Alpha independent `rfftn`/FW/`Q_d` check:** `pass={alpha['pass']}` (`d7_err={alpha['d7_rfftn_max_err']:.3e}`, `fw_viol={alpha['fw_max_viol']:.3e}`, `Q_err={alpha['Q_eval_max_err']:.3e}`)",
        f"- **Beta independent clique/SDP check:** `pass={beta['pass']}` (`G27_proj={beta['G27_proj_err']:.6f}`, `kron_err={beta['kron_Btilde_err']:.3e}`, `scs_diff={beta['max_clarabel_scs_diff']:.3e}`)",
    ]
    REPORT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print(f"OVERALL: {overall} | failed={failed} | runtime={dt:.3f}s | sha256={jsha}")
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
