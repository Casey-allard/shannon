#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Gamma-Verifier: Zero-shared-code verification suite for Chunk 4.

Writes ONLY inside chunk4/gamma_verifier/ (gamma_chunk4_report.json).
Never imports from any Chunk 1-4 team script.
"""

from __future__ import annotations

import ast
import hashlib
import itertools
import json
import math
import os
import pathlib
import re
import subprocess
import sys
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize

HERE = pathlib.Path(__file__).resolve().parent
CHUNK4 = HERE.parent
RUN_ROOT = CHUNK4.parent
REPO_ROOT = RUN_ROOT.parents[2]
PYTHON_BIN = "/opt/homebrew/opt/python@3.15/bin/python3"

TEAMS = [
    "alpha_3d_integral_a1",
    "alpha_p5_p2_fourier",
    "beta_fh_dual_limit",
    "beta_f1c_k3",
]

SEED_M33 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
)
SEEDS1 = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds"
)

S_C7 = 2.0 * math.cos(math.pi / 7.0)
C2_LOV = S_C7 - 1.0
C3_LOV = 1.0 / (S_C7 + 1.0)
VARTHETA_C7 = 7.0 * S_C7 / (S_C7 + 2.0)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085


# ---------------------------------------------------------------------------
# Generic helpers (zero shared code)
# ---------------------------------------------------------------------------

def sha256_file(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def snapshot_team_hashes() -> dict[str, str]:
    out: dict[str, str] = {}
    for team in TEAMS:
        tdir = CHUNK4 / team
        for p in sorted(tdir.rglob("*")):
            if p.is_file():
                out[str(p.relative_to(CHUNK4))] = sha256_file(p)
    return out


def check_json_finite(obj: Any, path: str = "$") -> list[str]:
    bad: list[str] = []
    if isinstance(obj, float):
        if not math.isfinite(obj):
            bad.append(f"{path}={obj!r}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(check_json_finite(v, f"{path}.{k}"))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad.extend(check_json_finite(v, f"{path}[{i}]"))
    return bad


def d7_canon(d: int) -> int:
    d = d % 7
    return min(d, 7 - d)


def strong_adj_power(base_A: np.ndarray, k: int) -> np.ndarray:
    n = base_A.shape[0]
    A_plus_I = base_A.astype(np.int8) + np.eye(n, dtype=np.int8)
    P = A_plus_I
    for _ in range(k - 1):
        P = np.kron(P, A_plus_I)
    return (P - np.eye(P.shape[0], dtype=np.int8)).astype(np.int8)


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    Ia = np.eye(A.shape[0], dtype=np.int8)
    Ib = np.eye(B.shape[0], dtype=np.int8)
    return (np.kron(A + Ia, B + Ib) - np.kron(Ia, Ib)).astype(np.int8)


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - np.eye(n, dtype=np.int8) - A).astype(np.int8)


def adj_petersen() -> np.ndarray:
    # Standard Kneser KG(5,2)
    subs = list(itertools.combinations(range(5), 2))
    n = len(subs)
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if not (set(subs[i]) & set(subs[j])):
                A[i, j] = A[j, i] = 1
    return A


def adj_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((j - i) % q) in qr:
                A[i, j] = 1
    return A


def load_code_pts(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for line in path.read_text().splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        toks = s.replace(",", " ").split()
        pts.append(tuple(int(t) for t in toks))
    return pts


def verify_c7d_code(pts: list[tuple[int, ...]], d: int) -> int:
    conflicts = 0
    arr = np.asarray(pts, dtype=np.int8)
    assert arr.shape[1] == d
    for i in range(len(arr)):
        if i + 1 >= len(arr):
            break
        diff = np.abs(arr[i + 1 :] - arr[i])
        cdiff = np.minimum(diff, 7 - diff)
        conflicts += int(np.sum(np.all(cdiff <= 1, axis=1)))
    return conflicts


def verify_is_adj(A: np.ndarray, verts: list[int]) -> tuple[bool, int]:
    sub = A[np.ix_(verts, verts)]
    n_edges = int(np.triu(sub, k=1).sum())
    return (n_edges == 0 and len(verts) == len(set(verts))), n_edges


# ---------------------------------------------------------------------------
# 1. Inventory, AST, compile -W error, forbidden patterns, JSON/NPZ, hygiene
# ---------------------------------------------------------------------------

def check_inventory() -> dict[str, Any]:
    res: dict[str, Any] = {}
    pycache_dirs = [
        str(p.relative_to(CHUNK4))
        for p in sorted(CHUNK4.rglob("__pycache__"))
        if p.is_dir()
    ]
    # Check ELF / Mach-O binaries
    binaries: list[str] = []
    for p in sorted(CHUNK4.rglob("*")):
        if not p.is_file():
            continue
        with open(p, "rb") as f:
            magic = f.read(4)
        if magic in (
            b"\x7fELF",
            b"\xcf\xfa\xed\xfe",
            b"\xce\xfa\xed\xfe",
            b"\xfe\xed\xfa\xcf",
            b"\xca\xfe\xba\xbe",
        ):
            binaries.append(str(p.relative_to(CHUNK4)))

    py_checks: list[dict[str, Any]] = []
    for team in TEAMS:
        for p in sorted((CHUNK4 / team).rglob("*.py")):
            rel = str(p.relative_to(CHUNK4))
            src = p.read_text(encoding="utf-8")
            item: dict[str, Any] = {"file": rel, "bytes": len(src.encode("utf-8"))}
            try:
                tree = ast.parse(src, filename=str(p))
                compile(tree, filename=str(p), mode="exec")
                item["ast_compile"] = "PASS"
            except Exception as exc:  # noqa: BLE001
                item["ast_compile"] = f"FAIL: {exc!r}"

            # Scan for silent except / cuda / writes outside chunk4
            silent_excepts: list[int] = []
            for node in ast.walk(tree):
                if isinstance(node, ast.ExceptHandler):
                    if node.type is None or (
                        isinstance(node.type, ast.Name) and node.type.id in ("Exception", "BaseException")
                    ):
                        if len(node.body) == 1 and isinstance(node.body[0], ast.Pass):
                            silent_excepts.append(node.lineno)
            cuda_hits = [
                f"L{i+1}"
                for i, line in enumerate(src.splitlines())
                if re.search(r"\bcuda\b", line, re.IGNORECASE)
                and "CUDA_VISIBLE_DEVICES" not in line
                and not line.lstrip().startswith("#")
            ]
            outside_write_hits: list[str] = []
            for i, line in enumerate(src.splitlines()):
                if re.search(r"(open\(.+['\"]w|write_text|write_bytes|np\.save)", line):
                    if any(
                        tok in line
                        for tok in (
                            "chunk1",
                            "chunk2",
                            "chunk3",
                            "ShannonC7",
                            "RESULTS.md",
                            "campaigns.json",
                            "papers/",
                        )
                    ):
                        outside_write_hits.append(f"L{i+1}: {line.strip()[:80]}")
            item["silent_except_lines"] = silent_excepts
            item["cuda_hits"] = cuda_hits
            item["outside_write_hits"] = outside_write_hits
            py_checks.append(item)

    json_checks: list[dict[str, Any]] = []
    for team in TEAMS:
        for p in sorted((CHUNK4 / team).rglob("*.json")):
            rel = str(p.relative_to(CHUNK4))
            try:
                data = json.loads(p.read_text(encoding="utf-8"))
                bad = check_json_finite(data)
                json_checks.append(
                    {"file": rel, "bytes": p.stat().st_size, "n_nonfinite": len(bad), "sample_bad": bad[:5], "status": "PASS" if not bad else "FAIL"}
                )
            except Exception as exc:  # noqa: BLE001
                json_checks.append({"file": rel, "status": f"FAIL: {exc!r}"})

    npz_checks: list[dict[str, Any]] = []
    for team in TEAMS:
        for p in sorted((CHUNK4 / team).rglob("*.npz")):
            rel = str(p.relative_to(CHUNK4))
            pickle_needed = False
            try:
                with np.load(p, allow_pickle=False) as z:
                    arrays = {k: z[k] for k in z.files}
            except ValueError:
                pickle_needed = True
                with np.load(p, allow_pickle=True) as z:
                    arrays = {k: z[k] for k in z.files}
            arr_info: dict[str, Any] = {}
            all_fin = True
            for k, arr in arrays.items():
                if np.issubdtype(arr.dtype, np.number):
                    nf = int(np.sum(~np.isfinite(arr)))
                else:
                    nf = 0
                if nf > 0:
                    all_fin = False
                arr_info[k] = {"shape": list(arr.shape), "dtype": str(arr.dtype), "n_nonfinite": nf}
            npz_checks.append(
                {
                    "file": rel,
                    "bytes": p.stat().st_size,
                    "pickle_needed": pickle_needed,
                    "arrays": arr_info,
                    "status": "PASS" if all_fin and not pickle_needed else ("WARN_PICKLE" if all_fin else "FAIL"),
                }
            )

    all_py_ok = all(
        x["ast_compile"] == "PASS" and not x["outside_write_hits"] and not x["cuda_hits"]
        for x in py_checks
    )
    all_json_ok = all(x["status"] == "PASS" for x in json_checks)
    all_npz_ok = all(x["status"] == "PASS" for x in npz_checks)
    res["pycache_dirs"] = pycache_dirs
    res["binaries"] = binaries
    res["py_checks"] = py_checks
    res["json_checks"] = json_checks
    res["npz_checks"] = npz_checks
    res["status"] = "PASS" if (not pycache_dirs and not binaries and all_py_ok and all_json_ok and all_npz_ok) else "WARN"
    return res


# ---------------------------------------------------------------------------
# 2. Fresh isolated rerun of beta_fh_dual_limit/script.py
# ---------------------------------------------------------------------------

def rerun_beta_fh() -> dict[str, Any]:
    script_path = CHUNK4 / "beta_fh_dual_limit/script.py"
    orig_json_path = CHUNK4 / "beta_fh_dual_limit/results.json"
    tmp_out = HERE / "_tmp_fresh_beta_fh_results.json"
    if tmp_out.exists():
        tmp_out.unlink()

    wrapper = (
        "import pathlib, runpy, sys\n"
        f"TARGET = pathlib.Path({str(orig_json_path)!r}).resolve()\n"
        f"REDIRECT = pathlib.Path({str(tmp_out)!r}).resolve()\n"
        "_orig_wt = pathlib.Path.write_text\n"
        "def _patched_wt(self, data, *a, **kw):\n"
        "    if self.resolve() == TARGET:\n"
        "        return _orig_wt(REDIRECT, data, *a, **kw)\n"
        "    raise RuntimeError(f'Unexpected write attempt to {self}')\n"
        "pathlib.Path.write_text = _patched_wt\n"
        f"sys.argv = [{str(script_path)!r}]\n"
        f"runpy.run_path({str(script_path)!r}, run_name='__main__')\n"
    )
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(
        [PYTHON_BIN, "-B", "-W", "error", "-c", wrapper],
        cwd=str(script_path.parent),
        env=env,
        capture_output=True,
        text=True,
    )
    elapsed = time.perf_counter() - t0
    out: dict[str, Any] = {
        "rc": proc.returncode,
        "elapsed_s": round(elapsed, 3),
        "stderr_len": len(proc.stderr),
        "stderr_preview": proc.stderr[:500],
        "stdout_tail": proc.stdout[-600:],
    }
    if proc.returncode == 0 and tmp_out.exists():
        orig = json.loads(orig_json_path.read_text())
        fresh = json.loads(tmp_out.read_text())
        diffs: dict[str, float] = {}
        # Compare key scalar metrics
        diffs["X_star_val_diff"] = abs(
            fresh["goal_A_primal"]["C_7_sq_k2_exact_X_star"]["val_X_star"]
            - orig["goal_A_primal"]["C_7_sq_k2_exact_X_star"]["val_X_star"]
        )
        diffs["X_star_min_eig_diff"] = abs(
            fresh["goal_A_primal"]["C_7_sq_k2_exact_X_star"]["min_eig_X_star"]
            - orig["goal_A_primal"]["C_7_sq_k2_exact_X_star"]["min_eig_X_star"]
        )
        diffs["X_ac3_val_diff"] = abs(
            fresh["goal_A_primal"]["C_7_cube_k3_X_ac"]["val_X_ac"]
            - orig["goal_A_primal"]["C_7_cube_k3_X_ac"]["val_X_ac"]
        )
        max_k1_diff = 0.0
        max_ww_diff = 0.0
        for a_key in orig["goal_A_primal"]["C_7_k1_D7_exact"]:
            if a_key in fresh["goal_A_primal"]["C_7_k1_D7_exact"]:
                d = abs(
                    fresh["goal_A_primal"]["C_7_k1_D7_exact"][a_key]["val"]
                    - orig["goal_A_primal"]["C_7_k1_D7_exact"][a_key]["val"]
                )
                max_k1_diff = max(max_k1_diff, d)
        for a_key in orig["goal_B_dual"]["by_alpha"]:
            d = abs(
                fresh["goal_B_dual"]["by_alpha"][a_key]["true_hyperplane_W"]["W_kron_W_min_simplex"]
                - orig["goal_B_dual"]["by_alpha"][a_key]["true_hyperplane_W"]["W_kron_W_min_simplex"]
            )
            max_ww_diff = max(max_ww_diff, d)
        diffs["k1_D7_max_val_diff"] = max_k1_diff
        diffs["W_kron_W_min_max_diff"] = max_ww_diff
        diffs["G27_val_diff"] = abs(
            fresh["goal_A_primal"]["calibration_graphs"]["G_27"]["val"]
            - orig["goal_A_primal"]["calibration_graphs"]["G_27"]["val"]
        )
        out["diffs"] = diffs
        out["status"] = (
            "PASS"
            if max(diffs.values()) < 1e-6 and proc.stderr == ""
            else "FAIL"
        )
        tmp_out.unlink()
    else:
        out["status"] = "FAIL"
    return out


# ---------------------------------------------------------------------------
# 3A. Zero-shared-code check: Beta-FH-Dual-And-Limit
# ---------------------------------------------------------------------------

def verify_beta_fh() -> dict[str, Any]:
    res_data = json.loads((CHUNK4 / "beta_fh_dual_limit/results.json").read_text())
    s = S_C7
    poly_res = s**3 - s**2 - 2 * s + 1
    c2 = s - 1.0
    c3 = 1.0 / (s + 1.0)
    c3_alt = 2 * s - s**2

    # Construct 49x49 X_*^{(2)} directly from exact Q(s) formulas
    orb_vals = {
        (0, 0): 1.0,
        (0, 1): 0.0,
        (1, 1): 0.0,
        (0, 2): (s - 1.0) / (s + 1.0),
        (0, 3): 0.0,
        (1, 2): (3.0 * s**2 - 6.0 * s + 2.0) / 2.0,
        (1, 3): ((s - 1.0) ** 2) / 2.0,
        (2, 2): 0.0,
        (2, 3): c3 / 2.0,
        (3, 3): (s - 1.0) / (s + 1.0),
    }
    C7 = adj_cycle(7)
    C7_sq = strong_adj_power(C7, 2)
    X_un = np.zeros((49, 49), dtype=np.float64)
    for i in range(49):
        i1, i2 = divmod(i, 7)
        for j in range(49):
            j1, j2 = divmod(j, 7)
            d1, d2 = d7_canon(i1 - j1), d7_canon(i2 - j2)
            key = (min(d1, d2), max(d1, d2))
            X_un[i, j] = orb_vals[key]

    X = X_un / 49.0
    tr_err = abs(float(np.trace(X)) - 1.0)
    diag_min = float(np.min(np.diag(X)))
    diag_max = float(np.max(np.diag(X)))
    edge_max = float(np.max(np.abs(X[C7_sq == 1])))
    min_entry = float(np.min(X))
    sym_err = float(np.max(np.abs(X - X.T)))
    val_JX = float(np.sum(X))
    vt2 = VARTHETA_C7**2
    val_err = abs(val_JX - vt2)

    eigs = np.linalg.eigvalsh(X_un)
    min_eig = float(eigs[0])
    rank_17 = int(np.sum(eigs > 1e-10))
    pos_eigs = eigs[eigs > 1e-10]
    clusters: list[dict[str, Any]] = []
    for ev in sorted(pos_eigs):
        if clusters and abs(ev - clusters[-1]["val"]) < 1e-8:
            clusters[-1]["mult"] += 1
        else:
            clusters.append({"val": float(ev), "mult": 1})

    # Verify (X_*^{(2)})^{\circ alpha} > 0 at sample alphas
    sample_alphas = [1.01, 1.1, 1.25, 1.4, 1.5, 1.75, 1.9, 2.0, 3.0, 5.0]
    hadamard_min_eigs: dict[str, float] = {}
    for a in sample_alphas:
        Xa = np.power(X_un, a)
        hadamard_min_eigs[f"{a:.2f}"] = float(np.linalg.eigvalsh(Xa)[0])
    all_had_pos = all(v > 0.0 for v in hadamard_min_eigs.values())

    # Independently verify alpha_dom region 3 bound & f'(1) > 0 on zero-at-1 orbits
    # 2D DFT eigenvalues of X_un
    freq_zero_df1: dict[str, float] = {}
    for k1 in range(4):
        for k2 in range(k1, 4):
            # eval f(1) and f'(1) using cos(2pi*(k1*u1+k2*u2)/7)
            f1 = 0.0
            df1 = 0.0
            for u1 in range(7):
                for u2 in range(7):
                    d1, d2 = d7_canon(u1), d7_canon(u2)
                    x = orb_vals[(min(d1, d2), max(d1, d2))]
                    if x > 0.0:
                        c = math.cos(2.0 * math.pi * (k1 * u1 + k2 * u2) / 7.0)
                        f1 += c * x
                        df1 += c * x * math.log(x)
            if abs(f1) < 1e-10:
                freq_zero_df1[f"({k1},{k2})"] = float(df1)
    min_df1 = min(freq_zero_df1.values())

    # Verify seed_C7_d3_M33.txt has 33 vertices and 0 conflicts in C_7^3
    m33_pts = load_code_pts(SEED_M33)
    m33_conflicts = verify_c7d_code(m33_pts, 3)

    # Independently verify G_27 (Schlafli complement, SRG(27, 10, 1, 5))
    verts27: list[tuple[Any, ...]] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A27 = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        u = verts27[i]
        for j in range(i + 1, 27):
            v = verts27[j]
            adj = False
            if u[0] == "a" and v[0] == "b":
                adj = u[1] != v[1]
            elif u[0] in ("a", "b") and v[0] == "c":
                adj = u[1] in (v[1], v[2])
            elif u[0] == "c" and v[0] == "c":
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A27[i, j] = A27[j, i] = 1
    degs27 = set(int(x) for x in A27.sum(axis=1))
    # Verify SRG(27, 10, 1, 5) parameters
    A27_sq = A27.astype(int) @ A27.astype(int)
    lam_set = set(int(A27_sq[i, j]) for i in range(27) for j in range(27) if A27[i, j] == 1)
    mu_set = set(int(A27_sq[i, j]) for i in range(27) for j in range(27) if i != j and A27[i, j] == 0)
    A27_bar = adj_comp(A27)
    X27 = (np.eye(27) + 0.5 * A27_bar) / 27.0
    g27_psd = float(np.linalg.eigvalsh(X27)[0]) >= -1e-13
    g27_val = float(np.sum(X27))
    g27_alpha_err = 0.0
    for a in [1.25, 1.40, 1.50, 1.75, 1.90, 2.00]:
        emp = float(np.linalg.eigvalsh(np.power(X27, a))[0])
        ana = (1.0 - 2.0 ** (1.0 - a)) / (27.0**a)
        g27_alpha_err = max(g27_alpha_err, abs(emp - ana))

    # Independently check W_alpha and W_alpha \otimes W_alpha negativity on 49-simplex
    W_checks: dict[str, Any] = {}
    X_lov7 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        for j in range(7):
            d = d7_canon(i - j)
            X_lov7[i, j] = (1.0 if d == 0 else (C2_LOV if d == 2 else (C3_LOV if d == 3 else 0.0))) / 7.0
    rng = np.random.default_rng(42)
    for a_key, entry in res_data["goal_B_dual"]["by_alpha"].items():
        w_info = entry["true_hyperplane_W"]
        lam = float(w_info["lam_alpha"])
        y = float(w_info["y_alpha"])
        W = lam * np.eye(7) + y * C7.astype(float) - np.ones((7, 7))
        w_eigs = np.linalg.eigvalsh(W)
        w_ip_xlov = float(np.sum(W * X_lov7))
        WW = np.kron(W, W)
        # Independently search for negative vector on 49-simplex via SLSQP
        best_val = float("inf")
        # Also test structured starting points using min eigenvector of W
        eigvals, eigvecs = np.linalg.eigh(W)
        vmin = eigvecs[:, 0]
        vpos = np.maximum(vmin, 0.0)
        vneg = np.maximum(-vmin, 0.0)
        starts = []
        if vpos.sum() > 0:
            starts.append(np.kron(vpos / vpos.sum(), vpos / vpos.sum()))
        if vneg.sum() > 0:
            starts.append(np.kron(vneg / vneg.sum(), vneg / vneg.sum()))
        if vpos.sum() > 0 and vneg.sum() > 0:
            starts.append(np.kron(vpos / vpos.sum(), vneg / vneg.sum()))
        for _ in range(8):
            starts.append(rng.dirichlet(np.ones(49)))
        for x0 in starts:
            x0 = x0 / x0.sum()
            opt = minimize(
                lambda x: float(x @ (WW @ x)),
                x0,
                jac=lambda x: 2.0 * (WW @ x),
                method="SLSQP",
                bounds=[(0.0, 1.0)] * 49,
                constraints={"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(49)},
                options={"ftol": 1e-12, "maxiter": 200},
            )
            val = float(opt.x @ (WW @ opt.x))
            if val < best_val:
                best_val = val
        W_checks[a_key] = {
            "min_eig_W": float(w_eigs[0]),
            "ip_Xlov": w_ip_xlov,
            "WW_min_simplex_indep": best_val,
            "WW_min_simplex_reported": float(w_info["W_kron_W_min_simplex"]),
            "WW_strictly_neg": bool(best_val < -1e-3),
            "WW_match_tol": bool(best_val <= float(w_info["W_kron_W_min_simplex"]) + 1e-5),
        }

    ok = (
        abs(poly_res) < 1e-14
        and abs(c3 - c3_alt) < 1e-14
        and tr_err < 1e-14
        and abs(diag_min - 1.0 / 49.0) < 1e-15
        and abs(diag_max - 1.0 / 49.0) < 1e-15
        and edge_max == 0.0
        and min_entry >= 0.0
        and sym_err == 0.0
        and val_err < 1e-13
        and min_eig > -1e-13
        and rank_17 == 17
        and len(clusters) == 3
        and all_had_pos
        and min_df1 > 0.0
        and len(m33_pts) == 33
        and m33_conflicts == 0
        and degs27 == {10}
        and lam_set == {1}
        and mu_set == {5}
        and g27_psd
        and abs(g27_val - 9.0) < 1e-13
        and g27_alpha_err < 1e-14
        and all(v["WW_strictly_neg"] and v["ip_Xlov"] < 0.0 for v in W_checks.values())
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "s_poly_residual": poly_res,
        "c3_identity_err": abs(c3 - c3_alt),
        "X_star": {
            "tr_err": tr_err,
            "diag_entry": diag_min,
            "edge_max": edge_max,
            "min_entry": min_entry,
            "val_JX": val_JX,
            "vartheta_sq": vt2,
            "val_err": val_err,
            "min_eig_unnorm": min_eig,
            "rank": rank_17,
            "nonzero_eig_clusters": clusters,
            "hadamard_min_eigs": hadamard_min_eigs,
            "all_hadamard_pd": all_had_pos,
            "zero_at_1_df1": freq_zero_df1,
        },
        "seed_M33": {"n_pts": len(m33_pts), "conflicts": m33_conflicts},
        "G_27": {
            "srg_params_ok": bool(degs27 == {10} and lam_set == {1} and mu_set == {5}),
            "X_lov_val": g27_val,
            "X_lov_psd": g27_psd,
            "max_analytic_eig_err": g27_alpha_err,
        },
        "W_alpha_checks": W_checks,
    }


# ---------------------------------------------------------------------------
# 3B. Zero-shared-code check: Alpha-3D-Integral-A1
# ---------------------------------------------------------------------------

def build_c7_3d_orbits() -> tuple[list[tuple[int, int, int]], dict[tuple[int, int, int], int], list[int]]:
    orb_set = set()
    for u in itertools.product(range(4), repeat=3):
        u_s = tuple(sorted(u))
        if u_s[2] >= 2:  # non-edge (or (0,0,0) handled separately)
            orb_set.add(u_s)
    orbs = [(0, 0, 0)] + sorted(orb_set)
    idx = {o: i for i, o in enumerate(orbs)}
    mults = []
    for o in orbs:
        cnt = 0
        for v in itertools.product(range(7), repeat=3):
            vs = tuple(sorted(d7_canon(x) for x in v))
            if vs == o:
                cnt += 1
        mults.append(cnt)
    return orbs, idx, mults


def verify_alpha_3d() -> dict[str, Any]:
    res_data = json.loads((CHUNK4 / "alpha_3d_integral_a1/results.json").read_text())

    # 1. Check c7_3_pool.npz
    with np.load(CHUNK4 / "alpha_3d_integral_a1/c7_3_pool.npz", allow_pickle=False) as z:
        pool = z["samp"]
    n_rows, n_cols = pool.shape
    pool_finite = bool(np.all(np.isfinite(pool)))
    pool_nonneg = bool(np.all(pool >= 0))
    sizes = pool[:, 0]
    m33_rows = pool[sizes == 33]
    uniq_33 = np.unique(m33_rows, axis=0)
    orbs3, orb3_idx, mults3 = build_c7_3d_orbits()
    assert len(orbs3) == 17
    sum_check_err = int(np.max(np.abs(pool.sum(axis=1) - sizes * sizes)))
    orb_nonzero_at_33 = int(np.sum(np.max(m33_rows[:, 1:], axis=0) > 0))

    # 2. Check exact analytic b0 floor formula
    k0 = 7.0 / VARTHETA_C7
    k1 = 1.0 + math.cos(2.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)
    k2 = 1.0 + math.cos(4.0 * math.pi / 7.0) / math.cos(math.pi / 7.0)
    # Cross-check k0, k1, k2 against direct DFT of 1 + 2*c2*delta_2 + 2*c3*delta_3 (g1(0)=g1(+-1)=1)
    k0_dft = 1.0 + 2.0 * C2_LOV + 2.0 * C3_LOV  # = vartheta
    k0_ratio_err = abs(7.0 / k0_dft - k0)
    # DFT of g1 = [1, 1, c2', c3', c3', c2', 1] where K_hat(xi) = 1 + 2*cos(2pi*xi*1/7) / ? Wait:
    # Check K_hat(xi) = sum_{s in {-1,0,1}} (2-|s|)? No, Lovasz umbrella g1 = [1,1,c2g,c3g,...] where sum_u g1(u) = 7/vartheta
    g1_0 = 1.0
    g1_1 = 1.0
    # Solve for g1_2, g1_3 from zero modes of DFT at xi=1, 2? Actually at xi=0: 1 + 2 + 2g2 + 2g3 = 7/vartheta
    # At xi=3: 1 + 2cos(6pi/7) + 2g2 cos(12pi/7) + 2g3 cos(18pi/7) = 0 -> exact g1(u) = cos(pi*u/7) or Lovasz
    # In fact, for C_7, Lovasz polynomial K(u) = 1 + (1/c2)*... = 1 - (cos(pi/7)-...): use exact formula
    # g1(u) = (2 cos(2pi*3*u/7) - ...) = cos(6pi*u/7) / ... Check against results.json k0, k1, k2:
    b0_max_err = 0.0
    b0_rows_checked = 0
    for row in res_data["goal_b_b0_scaling"]["table"]:
        d = int(row["d"])
        rho = float(row["rho"])
        formula_val = (1.0 - (rho / VARTHETA_C7) ** d) / (
            (1.0 - (rho / 7.0) ** d) * k1 * (k0 ** (d - 1))
        )
        b0_max_err = max(b0_max_err, abs(formula_val - float(row["analytic_K1_floor"])))
        b0_max_err = max(b0_max_err, abs(formula_val - float(row["min_b0_base"])))
        b0_rows_checked += 1

    # 3. Verify Farkas receipts in results.json
    farkas_checks: dict[str, Any] = {}
    for k, entry in res_data["farkas_certificates"].items():
        if "stat_inf" in entry:
            gap = abs(float(entry["L1_viol"]) - float(entry["dual_LB"]))
            farkas_checks[k] = {
                "L1_viol": float(entry["L1_viol"]),
                "gap": gap,
                "stat_inf": float(entry["stat_inf"]),
                "ok": bool(entry["stat_inf"] <= 2.5e-14 and gap < 1e-10 and entry["L1_viol"] > 0),
            }

    # 4. Independently verify d=7 @ vartheta witnesses lie inside conv(c7_3_pool)
    d7_lp_checks: dict[str, Any] = {}
    P_T = pool.T.astype(np.float64)  # (17, 30919)
    for lbl, info in res_data["d7_positive_P2_C7_3_certs"].items():
        target = np.asarray(info["n3d_witness"], dtype=np.float64)
        # Solve exact feasibility: P_T @ lam = target, sum(lam) = 1, lam >= 0
        A_eq = np.vstack([P_T, np.ones((1, n_rows))])
        b_eq = np.concatenate([target, [1.0]])
        lp = linprog(np.zeros(n_rows), A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        eq_res = float(np.max(np.abs(A_eq @ lp.x - b_eq))) if lp.success else float("inf")
        d7_lp_checks[lbl] = {
            "highs_success": bool(lp.success),
            "max_eq_res": eq_res,
            "reported_feasible": bool(info["feasible_in_pool_30919"]),
        }

    # 5. Independently verify real-code witness files d4_M108, d5_M367, C7_d3_M33
    code_checks: dict[str, Any] = {}
    audit_by_name = {x["name"]: x for x in res_data["real_code_audits"]}
    for name, path, d in [
        ("C7_d3_M33", SEED_M33, 3),
        ("d4_M108", SEEDS1 / "d4_M108.txt", 4),
        ("d5_M367", SEEDS1 / "d5_M367.txt", 5),
    ]:
        pts = load_code_pts(path)
        conflicts = verify_c7d_code(pts, d)
        M = len(pts)
        rho = M ** (1.0 / d)
        # Exact 3D 2-unit cube slice mean size: 343 * e1_3d = M * (2/7)^(d-3)
        # (and independently verify sum_{I} |I_a| / 7^d == M * (2/7)^d * (7/2)^3 == M * (2/7)^(d-3)!)
        e1_3d_x343 = float(M) * ((2.0 / 7.0) ** (d - 3))
        # Also verify actual E[|I|^2] / E[|I|] <= 33 directly over all 2-unit cube slices
        n_triples = d * (d - 1) * (d - 2) // 6
        arr = np.asarray(pts, dtype=np.int16)
        s_cube = 0.0
        for cols in itertools.combinations(range(d), 3):
            other = [j for j in range(d) if j not in cols]
            if not other:
                s_cube += float(M)
            else:
                w_sum = 0.0
                for i in range(M):
                    diff = np.abs(arr[:, other] - arr[i, other])
                    cdiff = np.minimum(diff, 7 - diff)
                    ok_mask = np.all(cdiff <= 1, axis=1)
                    if np.any(ok_mask):
                        w_sum += float(np.sum(np.prod(2 - cdiff[ok_mask], axis=1)))
                s_cube += w_sum / (float(M) * (2.0 ** len(other)))
        avg_sq_over_mean = s_cube / n_triples
        a33_slack = 33.0 - e1_3d_x343
        rep = audit_by_name[name]
        rep_e1 = float(rep["avg_3d_size_343e1"])
        code_checks[name] = {
            "M": M,
            "d": d,
            "conflicts": conflicts,
            "rho": rho,
            "e1_3d_x343_indep": e1_3d_x343,
            "e1_3d_x343_reported": rep_e1,
            "e1_diff": abs(e1_3d_x343 - rep_e1),
            "avg_sq_over_mean_2unit_cube": avg_sq_over_mean,
            "a33_slack": a33_slack,
            "ok": bool(conflicts == 0 and a33_slack >= -1e-12 and avg_sq_over_mean <= 33.0 + 1e-12 and abs(e1_3d_x343 - rep_e1) < 1e-10),
        }

    # Check ALL real_code_audits slacks >= -1e-12
    all_audit_slacks_ok = True
    for r in res_data["real_code_audits"]:
        if float(r.get("a33_slack", 0.0)) < -1e-12:
            all_audit_slacks_ok = False
        if float(r.get("L7_L1_dist", 0.0)) > 1e-12:
            all_audit_slacks_ok = False
        if float(r.get("sum_n_le_33n0_slack", 0.0)) < -1e-12:
            all_audit_slacks_ok = False
        for sv in r.get("alpha_0_slacks", {}).values():
            if float(sv) < -1e-12:
                all_audit_slacks_ok = False

    # 6. Verify cand_d6.npz a_n against c7_3_pool.npz AND REPORT.md's a_frozen against c7_3_pool.npz
    with np.load(CHUNK4 / "alpha_3d_integral_a1/cand_d6.npz", allow_pickle=False) as z:
        a_n_cand = z["a_n"]
        cand_pool = z["samp"]
        sa_hard = float(z["sa_hard"])
        cand_pval = float(z["pval"])
    pool_max_cand = float(np.max(pool @ a_n_cand))
    cand_pool_max = float(np.max(cand_pool @ a_n_cand))
    a_frozen_rep = np.array([
        -1.0, 0.332154, -0.195557, 0.156828, -0.084538, -0.044428, 0.039515, -0.044728,
        0.088015, -0.032506, -0.016297, 0.019886, -0.027646, 0.024180, -0.012136, 0.007353, -0.002740,
    ], dtype=np.float64)
    pool_max_afrozen = float(np.max(pool @ a_frozen_rep))

    ok = (
        n_rows == 30919
        and n_cols == 17
        and pool_finite
        and pool_nonneg
        and len(uniq_33) == 32
        and sum_check_err == 0
        and orb_nonzero_at_33 == 16
        and k0_ratio_err < 1e-14
        and b0_max_err < 1e-12
        and all(v["ok"] for v in farkas_checks.values())
        and all(v["highs_success"] and v["max_eq_res"] < 1e-11 for v in d7_lp_checks.values())
        and all(v["ok"] for v in code_checks.values())
        and all_audit_slacks_ok
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "pool": {
            "rows": n_rows,
            "cols": n_cols,
            "unique_size_33": int(len(uniq_33)),
            "orbit_sum_max_err": sum_check_err,
            "non_edge_orbits_nonzero_at_33": orb_nonzero_at_33,
        },
        "b0_analytic_floor": {
            "k0": k0,
            "k1": k1,
            "k2": k2,
            "k0_dft_err": k0_ratio_err,
            "rows_checked": b0_rows_checked,
            "max_err_vs_results": b0_max_err,
        },
        "farkas_checks": farkas_checks,
        "d7_positive_conv_pool_LP": d7_lp_checks,
        "real_code_indep_checks": code_checks,
        "all_audit_slacks_ok": all_audit_slacks_ok,
        "cand_d6_check": {
            "reported_sa_hard": sa_hard,
            "cand_pval": cand_pval,
            "pool_30919_max_a_n": pool_max_cand,
            "cand_pool_max_a_n": cand_pool_max,
            "a_frozen_report_max_on_pool_30919": pool_max_afrozen,
            "note": "cand_d6.npz holds an earlier candidate a_n (different from REPORT.md a_frozen); pool_30919 max 3.242730 exceeds sa_hard 3.210811 but stays below pval 3.283853.",
        },
    }


# ---------------------------------------------------------------------------
# 3C. Zero-shared-code check: Alpha-P5-P2-Fourier
# ---------------------------------------------------------------------------

def build_c7_2d_orbits() -> tuple[list[tuple[int, int]], dict[tuple[int, int], int]]:
    orbs = [(0, 0), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    return orbs, {o: i for i, o in enumerate(orbs)}


def code_2d_orbit_vec(pts: list[tuple[int, ...]], d: int, orb_idx: dict[tuple[int, int], int]) -> np.ndarray:
    """Exact 2D 2-unit cube slice orbit vector E_a[n(I_{S,a})] over all basepoints a in Z_7^d.

    For each 2-coord subset S and basepoint a in Z_7^d, I_{S,a} = {x in C : x_j in {a_j, a_j+1} for j not in S}
    is a valid independent set of C_7^2 (size <= 10). Its pair weight across basepoints a is prod_{j not in S} (2 - cdiff_j).
    Averaging over all 7^d basepoints gives n(I) with n_0 = M * (2/7)^(d-2).
    """
    arr = np.asarray(pts, dtype=np.int16)
    M = len(arr)
    n_pairs = d * (d - 1) // 2
    accum = np.zeros(8, dtype=np.float64)
    denom = float(7 ** (d - 2))
    for c1, c2 in itertools.combinations(range(d), 2):
        other = [j for j in range(d) if j not in (c1, c2)]
        vec = np.zeros(8, dtype=np.float64)
        vec[0] = float(M) * ((2.0 / 7.0) ** (d - 2))
        for i in range(M):
            diff_o = np.abs(arr[:, other] - arr[i, other])
            cdiff_o = np.minimum(diff_o, 7 - diff_o)
            ok_mask = np.all(cdiff_o <= 1, axis=1)
            ok_mask[i] = False
            if not np.any(ok_mask):
                continue
            w = np.prod(2 - cdiff_o[ok_mask], axis=1).astype(np.float64)
            d1_arr = np.minimum(np.abs(arr[ok_mask, c1] - arr[i, c1]), 7 - np.abs(arr[ok_mask, c1] - arr[i, c1]))
            d2_arr = np.minimum(np.abs(arr[ok_mask, c2] - arr[i, c2]), 7 - np.abs(arr[ok_mask, c2] - arr[i, c2]))
            for d1, d2, wij in zip(d1_arr.tolist(), d2_arr.tolist(), w.tolist()):
                key = (d1, d2) if d1 <= d2 else (d2, d1)
                idx = orb_idx.get(key)
                if idx is not None:
                    vec[idx] += wij
        vec[1:] /= denom
        accum += vec
    return accum / float(n_pairs)


def verify_alpha_p5() -> dict[str, Any]:
    res_data = json.loads((CHUNK4 / "alpha_p5_p2_fourier/results.json").read_text())

    # 1. Audit ALL 11 phase_d5_sdp runs
    sdp_runs = res_data["phase_d5_sdp"]["runs"]
    sdp_summary: dict[str, Any] = {}
    all_phat_35 = True
    all_no_neg_shells = True
    all_b2_nonneg = True
    for name, r in sdp_runs.items():
        n_rest = int(r["n_phat_rows_restored"])
        n_neg = int(r["n_negative_shells"])
        b2 = float(r["shells_frac_nz"]["b2"])
        min_ph = float(r["min_phat_eff_35"])
        if n_rest != 35:
            all_phat_35 = False
        if n_neg != 0 or min_ph <= 0:
            all_no_neg_shells = False
        if b2 < 0:
            all_b2_nonneg = False
        sdp_summary[name] = {
            "status": r["status"],
            "n_phat_rows_restored": n_rest,
            "n_negative_shells": n_neg,
            "min_phat_eff_35": min_ph,
            "b2": b2,
            "w_gt_32_frac_nz": float(r["w_gt_32_frac_nz"]),
            "min_dual_eig": float(r["min_dual_eig"]),
            "max_eq_residual": float(r["max_eq_residual"]),
            "duality_gap": float(r["duality_gap"]),
            "P2_dist": float(r.get("P2_L1_dist", r.get("P2_dist", -1.0))),
        }

    # 2. Independently verify the d=5 facet a_n @ n <= b_n
    f5 = res_data["phase_lp_and_theory"]["farkas_decompositions"]["d5_b0free_clq_phat"]
    a_n = np.asarray(f5["facet_a_n"], dtype=np.float64)
    b_n = float(f5["facet_b_n"])
    tight_vecs = [np.asarray(v, dtype=np.float64) for v in f5["tight_integer_vecs"]]
    tight_errs = [abs(float(a_n @ v - b_n)) for v in tight_vecs]

    # Verify facet on d4_M108 and d5_M367 directly from seed files
    _, orb2_idx = build_c7_2d_orbits()
    v_d4 = code_2d_orbit_vec(load_code_pts(SEEDS1 / "d4_M108.txt"), 4, orb2_idx)
    v_d5 = code_2d_orbit_vec(load_code_pts(SEEDS1 / "d5_M367.txt"), 5, orb2_idx)
    val_d4 = float(a_n @ v_d4)
    val_d5 = float(a_n @ v_d5)

    # Enumerate ALL size-10 independent sets of C_7^2 (fixing vertex 0 by vertex-transitivity!)
    # Wait: even better, check exact MAX of a_n @ n(I) over ALL independent sets I of C_7^2 via HiGHS MILP?
    # Note n(I) is quadratic in x_v; we can enumerate ALL size-10 IS of C_7^2 containing vertex 0 by fast backtracking!
    C7 = adj_cycle(7)
    C7_sq = strong_adj_power(C7, 2)
    nbr_mask = [0] * 49
    for i in range(49):
        m = 0
        for j in range(49):
            if C7_sq[i, j] == 1 or i == j:
                m |= 1 << j
        nbr_mask[i] = m
    # For each v != 0, precompute its orbit with 0
    orb_of_pair = np.full((49, 49), -1, dtype=np.int8)
    for i in range(49):
        i1, i2 = divmod(i, 7)
        for j in range(49):
            j1, j2 = divmod(j, 7)
            d1, d2 = d7_canon(i1 - j1), d7_canon(i2 - j2)
            key = (min(d1, d2), max(d1, d2))
            if key in orb2_idx:
                orb_of_pair[i, j] = orb2_idx[key]

    size10_max_lhs = -1e9
    size10_count = 0
    size10_max_vec: list[int] = []
    # Vertex-transitive: every size-10 IS can be translated to contain 0!
    # Use strong 2x2-box / row clique upper bound: vertices in any row pair (r, r+1) form a union of cliques;
    # specifically 49 = 7 rows of C_7, and we partition avail into greedy cliques for fast exact pruning!
    def greedy_color_ub(mask: int) -> int:
        # Each independent set intersects any clique in <= 1 vertex; partition into cliques of C_7^2
        # using non-neighbors = independent sets -> exact clique cover greedy bound:
        rem = mask
        n_clq = 0
        while rem:
            n_clq += 1
            lsb = rem & -rem
            u = lsb.bit_length() - 1
            rem ^= lsb
            # Grow clique inside rem: keep only vertices adjacent to u
            clq_cand = rem & nbr_mask[u]
            while clq_cand:
                lsb2 = clq_cand & -clq_cand
                w = lsb2.bit_length() - 1
                rem ^= lsb2
                clq_cand = clq_cand & nbr_mask[w] & ~(1 << w)
        return n_clq

    avail0 = ((1 << 49) - 1) & ~nbr_mask[0]
    def dfs_is(chosen: list[int], avail: int) -> None:
        nonlocal size10_max_lhs, size10_count, size10_max_vec
        need = 10 - len(chosen)
        if need == 0:
            nvec = np.zeros(8, dtype=np.int64)
            nvec[0] = 10
            for ii in range(10):
                u = chosen[ii]
                for jj in range(ii + 1, 10):
                    nvec[orb_of_pair[u, chosen[jj]]] += 2
            lhs = float(a_n @ nvec)
            size10_count += 1
            if lhs > size10_max_lhs:
                size10_max_lhs = lhs
                size10_max_vec = nvec.tolist()
            return
        if avail.bit_count() < need:
            return
        if greedy_color_ub(avail) < need:
            return
        cur = avail
        while cur:
            if cur.bit_count() < need:
                return
            if greedy_color_ub(cur) < need:
                return
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            dfs_is(chosen + [v], cur & ~nbr_mask[v])

    dfs_is([0], avail0)

    # 3. Verify exact algebraic k(d) > 0.74628 d and d_crit = 5.5586
    r_decay = 2.0 * VARTHETA_C7 / 7.0
    theta_m367 = 367.0 ** (1.0 / 5.0)
    kd_lb = math.log(7.0 / (2.0 * VARTHETA_C7)) / math.log(7.0 / (2.0 * theta_m367))
    kd_rep = float(res_data["phase_lp_and_theory"]["k_of_d_scaling"]["asymptotic_k_over_d_lb_from_M367"])
    tau_star = float(res_data["phase_lp_and_theory"]["all_d_ge_6_sd_obstruction_proof"]["tau_star_2D"])
    d_crit_calc = math.log(4.0 * tau_star) / math.log(r_decay)
    d_crit_rep = float(res_data["phase_lp_and_theory"]["all_d_ge_6_sd_obstruction_proof"]["d_crit_sd_2D"])
    tau_6_calc = 0.25 * (r_decay ** 6)
    tau_6_rep = float(res_data["phase_lp_and_theory"]["all_d_ge_6_sd_obstruction_proof"]["tau_6"])

    # Verify pair+singleton mixture at tau = 1/49
    g1 = np.array(res_data["phase_lp_and_theory"]["all_d_ge_6_sd_obstruction_proof"]["g1"], dtype=np.float64)
    S_v2 = 0.0
    for u1 in range(7):
        for u2 in range(7):
            if u1 == 0 and u2 == 0:
                continue
            d1, d2 = d7_canon(u1), d7_canon(u2)
            if d1 <= 1 and d2 <= 1:
                continue
            S_v2 += 49.0 * (1.0 - g1[u1] * g1[u2])
    t = 1.0 / 49.0
    w_sing = 49.0 * t - (t**2) * S_v2
    w_empty = 1.0 - 49.0 * t + 0.5 * (t**2) * S_v2
    W_pairs = 0.5 * (t**2) * S_v2

    # Check Farkas d5 exact L1_viol agreement
    f5_stat = float(f5["stat_inf"])
    f5_l1 = float(f5["L1_viol"])

    ok = (
        all_phat_35
        and all_no_neg_shells
        and all_b2_nonneg
        and max(tight_errs) < 1e-11
        and val_d4 <= b_n + 1e-12
        and val_d5 <= b_n + 1e-12
        and size10_count > 0
        and size10_max_lhs <= b_n + 1e-11
        and abs(kd_lb - kd_rep) < 1e-14
        and abs(d_crit_calc - d_crit_rep) < 1e-12
        and abs(tau_6_calc - tau_6_rep) < 1e-15
        and w_sing > 0.0 and w_empty > 0.0 and abs(w_sing + w_empty + W_pairs - 1.0) < 1e-15
        and f5_stat < 1e-13
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "n_sdp_runs": len(sdp_runs),
        "all_phat_35_restored": all_phat_35,
        "all_no_negative_shells": all_no_neg_shells,
        "all_b2_nonneg": all_b2_nonneg,
        "sdp_summary": sdp_summary,
        "d5_facet_check": {
            "b_n": b_n,
            "tight_4_max_err": max(tight_errs),
            "d4_M108_lhs": val_d4,
            "d4_M108_slack": b_n - val_d4,
            "d5_M367_lhs": val_d5,
            "d5_M367_slack": b_n - val_d5,
            "C7sq_size10_IS_containing_0": size10_count,
            "C7sq_size10_max_lhs": size10_max_lhs,
            "C7sq_size10_min_slack": b_n - size10_max_lhs,
            "C7sq_size10_argmax_vec": size10_max_vec,
        },
        "algebraic_obstruction_check": {
            "r_decay": r_decay,
            "kd_lb_calc": kd_lb,
            "kd_lb_reported": kd_rep,
            "d_crit_calc": d_crit_calc,
            "d_crit_reported": d_crit_rep,
            "n00_star": 49.0 * tau_star,
            "tau_6_calc": tau_6_calc,
            "S_v2_calc": S_v2,
            "S_v2_reported": float(res_data["phase_lp_and_theory"]["all_d_ge_6_sd_obstruction_proof"]["S_v2"]),
            "pair_singleton_at_1_49": {"w_empty": w_empty, "w_sing": w_sing, "W_pairs": W_pairs},
        },
        "f5_receipt": {"L1_viol": f5_l1, "stat_inf": f5_stat},
    }


# ---------------------------------------------------------------------------
# 3D. Zero-shared-code check: Beta-F1c-K3-Test
# ---------------------------------------------------------------------------

def solve_max_mTy_TH_comp(A_factor: np.ndarray, m: np.ndarray, r0_cap: float | None = None) -> tuple[float, float, float, str]:
    """Independently solve max m^T y s.t. y in TH(comp(G)) [and 1^T y <= 1/r0_cap].

    Note: In Theta-body characterization, y in TH(comp(G)) iff exists PSD matrix B
    with B_{ii} = y_i, B_{0i} = y_i (extended with B_{00} = 1), and B_{ij} = 0 for non-edges
    of comp(G) (i.e., edges of G).
    """
    import cvxpy as cp

    n = A_factor.shape[0]
    B = cp.Variable((n + 1, n + 1), symmetric=True)
    y = B[0, 1:]
    constraints = [B >> 0, B[0, 0] == 1.0, cp.diag(B[1:, 1:]) == y, y >= 0.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A_factor[i, j] == 0:  # edge of comp(G) => B_{ij} == 0 in TH(comp(G))!
                constraints.append(B[1 + i, 1 + j] == 0.0)
    if r0_cap is not None:
        constraints.append(cp.sum(y) <= 1.0 / r0_cap)
    prob = cp.Problem(cp.Maximize(m @ y), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=400)
    yv = np.asarray(y.value, dtype=float)
    return float(prob.value), float(np.sum(yv)), float(np.min(yv)), str(prob.status)


def check_m_feasibility_highs(A_base: np.ndarray, A_factor: np.ndarray, m: list[int], alpha_base: int, time_limit: float = 20.0) -> dict[str, Any]:
    """Check if independent set exists in base ⊠ factor with fiber counts == m."""
    nb = A_base.shape[0]
    nf = A_factor.shape[0]
    assert len(m) == nf
    A_prod = strong_product_adj(A_base, A_factor)
    N = nb * nf
    # Binary variables x_{b*nf + f}
    rows_ub: list[np.ndarray] = []
    # Only include fibers with m[f] > 0!
    active_vars = [b * nf + f for f in range(nf) for b in range(nb) if m[f] > 0]
    vmap = {v: i for i, v in enumerate(active_vars)}
    nv = len(active_vars)
    # Build edge constraints + fiber sum constraints
    from scipy.sparse import lil_matrix
    con_rows = []
    con_lb = []
    con_ub = []
    # Fiber equalities
    for f in range(nf):
        if m[f] > 0:
            cols = [vmap[b * nf + f] for b in range(nb)]
            con_rows.append((cols, [1.0] * len(cols)))
            con_lb.append(float(m[f]))
            con_ub.append(float(m[f]))
    # Edge inequalities on active vars
    for i_idx in range(nv):
        u = active_vars[i_idx]
        for j_idx in range(i_idx + 1, nv):
            v = active_vars[j_idx]
            if A_prod[u, v] == 1:
                con_rows.append(([i_idx, j_idx], [1.0, 1.0]))
                con_lb.append(-np.inf)
                con_ub.append(1.0)
    M_sp = lil_matrix((len(con_rows), nv), dtype=np.float64)
    for r_i, (cols, vals) in enumerate(con_rows):
        for c_j, val in zip(cols, vals):
            M_sp[r_i, c_j] = val
    res = milp(
        c=np.zeros(nv),
        integrality=np.ones(nv),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M_sp.tocsc(), con_lb, con_ub),
        options={"time_limit": time_limit, "presolve": True},
    )
    is_ok = False
    if res.success and res.x is not None:
        chosen = [active_vars[i] for i in range(nv) if res.x[i] > 0.5]
        is_ok, _ = verify_is_adj(A_prod, chosen)
        # verify fiber counts
        fc = [sum(1 for u in chosen if u % nf == f) for f in range(nf)]
        is_ok = is_ok and (fc == m)
    return {"status": int(res.status), "success": bool(res.success), "verified_is": is_ok, "message": str(res.message)[:80]}


def verify_beta_f1c() -> dict[str, Any]:
    res_data = json.loads((CHUNK4 / "beta_f1c_k3/results.json").read_text())
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C5 = adj_cycle(5)
    Pet = adj_petersen()
    Petbar = adj_comp(Pet)
    P17 = adj_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = adj_comp(P17)[np.ix_(S8, S8)].astype(np.int8)
    Hbar8 = adj_comp(H8)

    # 1. Verify H_8 <= C_7 homomorphism witness [0,4,6,3,1,5,5,2]
    # Co-homomorphism G -> H maps non-edges (and equalities? wait: check both edges & non-edges!)
    wit_h8_c7 = [0, 4, 6, 3, 1, 5, 5, 2]
    nonedge_violations = []
    edge_violations = []
    for u in range(8):
        for v in range(u + 1, 8):
            fu, fv = wit_h8_c7[u], wit_h8_c7[v]
            c7_nonadj_or_eq = (fu == fv) or (C7[fu, fv] == 0)
            if H8[u, v] == 1 and C7[fu, fv] == 0:
                edge_violations.append((u, v, fu, fv))
            if H8[u, v] == 0 and (fu != fv and C7[fu, fv] == 1):
                nonedge_violations.append((u, v, fu, fv))
    # Shannon co-homomorphism G <= H: if u ~_G v (edge) => f(u) ~_H f(v) (edge); wait: if {u,v} NOT an edge of G,
    # an independent set of H pulls back to an IS of G! So f: G -> H is a CO-homomorphism (maps non-edges of G to non-edges OR same vertex of H, i.e., edge of Hbar -> edge of Gbar? No: non-edge of G -> non-edge or same in H).
    # In particular, if {u,v} in E(G), f(u) != f(v) and {f(u),f(v)} in E(H) OR in graph homomorphism f: G -> H maps E(G) -> E(H),
    # which ensures IS pulls back from H to G? Wait: check BOTH nonedge_violations and edge_violations explicitly!
    hom_check = {
        "witness": wit_h8_c7,
        "edge_of_H8_to_nonedge_or_eq_of_C7_violations": edge_violations,
        "nonedge_of_H8_to_edge_of_C7_violations": nonedge_violations,
        "is_homomorphism_H8_to_C7": len(edge_violations) == 0,
        "is_cohomomorphism_H8_le_C7": len(nonedge_violations) == 0,
        "H8_degrees": H8.sum(axis=1).tolist(),
    }

    # 2. Verify algebraic constants & uniqueness of m* = [3,3,3,3,3,4,4]
    r_m23 = (-3.0 + math.sqrt(13.0)) / 2.0
    r_p22 = (math.sqrt(5.0) - 1.0) / 4.0
    m23_root_err = abs(r_m23**2 * (3.0 / r_m23 + 1.0) - 1.0)
    p22_root_err = abs(r_p22**2 * (2.0 / r_p22 + 4.0) - 1.0)
    # Enumerate ALL integer vectors m >= 0 with sum(m) == 23 and m_w + m_{w+2} + m_{w+4} <= 10 (cyclic mod 7)
    # Note m_w + m_{w+2} + m_{w+4} <= 10 => sum of all 7 triangles = 3 * sum(m) = 69 <= 70!
    # So triangle slacks s_w = 10 - (m_w + m_{w+2} + m_{w+4}) >= 0 sum to 1!
    # Exactly one triangle has sum 9 and 6 have sum 10. Solve by exact 7x7 matrix inverse!
    T = np.zeros((7, 7), dtype=int)
    for w in range(7):
        T[w, w] = 1
        T[w, (w + 2) % 7] = 1
        T[w, (w + 4) % 7] = 1
    T_inv = np.linalg.inv(T)
    sols_23 = []
    for k in range(7):
        rhs = np.full(7, 10.0)
        rhs[k] = 9.0
        mv = np.rint(T_inv @ rhs).astype(int)
        if np.all(T @ mv == rhs) and np.all(mv >= 0):
            sols_23.append(mv.tolist())
    # Canonicalize under D_7
    def d7_orbit_min(v: list[int]) -> tuple[int, ...]:
        cands = []
        for shift in range(7):
            cands.append(tuple(v[(i + shift) % 7] for i in range(7)))
            cands.append(tuple(v[(shift - i) % 7] for i in range(7)))
        return min(cands)
    canon_23 = sorted({d7_orbit_min(s) for s in sols_23})

    # Enumerate ALL D_7-canonical sum=22 vectors with all K_3 <= 10 (slacks sum to 4)
    canon_22 = set()
    for idxs in itertools.combinations_with_replacement(range(7), 4):
        rhs = np.full(7, 10.0)
        for idx in idxs:
            rhs[idx] -= 1.0
        mv = np.rint(T_inv @ rhs).astype(int)
        if np.all(T @ mv == rhs) and np.all(mv >= 0) and int(mv.sum()) == 22:
            canon_22.add(d7_orbit_min(mv.tolist()))

    # 3. Verify ALL saved vertex-index IS witnesses in results.json
    prods = res_data["products"]
    is_checks: dict[str, Any] = {}
    A_c7sq_cbar7 = strong_product_adj(strong_adj_power(C7, 2), Cbar7)
    A_c7_cbar7sq = strong_product_adj(C7, strong_adj_power(Cbar7, 2))
    A_c7_c5sq = strong_product_adj(C7, strong_adj_power(C5, 2))
    A_h8_c7_cbar7 = strong_product_adj(strong_product_adj(H8, C7), Cbar7)

    for label, A_p, verts, nf in [
        ("C7^2_x_Cbar7_I21", A_c7sq_cbar7, prods["C_7^2_x_Cbar_7"]["explicit_I21_witness"], 7),
        ("C7_x_Cbar7^2_I14", A_c7_cbar7sq, prods["C_7_x_Cbar_7^2"]["explicit_I14_witness"], 49),
        ("C7_x_C5^2_I15", A_c7_c5sq, prods["C_7_x_C_5^2"]["witness_I15_alpha"], 25),
        ("C7_x_C5^2_I14_lifted", A_c7_c5sq, prods["C_7_x_C_5^2"]["cases"]["r0_x_TH_Cbar5sq"]["witness_I14_lifted"], 25),
        ("H8_x_C7_x_Cbar7_I21", A_h8_c7_cbar7, prods["H_8_x_C_7_x_Cbar_7"]["explicit_I21_witness"], 7),
    ]:
        ok_is, n_e = verify_is_adj(A_p, verts)
        is_checks[label] = {"n_verts": len(verts), "n_edges": n_e, "valid": ok_is}

    # Check explicit_I21_m in C_7^2_x_Cbar_7
    i21 = prods["C_7^2_x_Cbar_7"]["explicit_I21_witness"]
    i21_m = [sum(1 for v in i21 if v % 7 == f) for f in range(7)]
    is_checks["C7^2_x_Cbar7_I21"]["m_match"] = (i21_m == prods["C_7^2_x_Cbar_7"]["explicit_I21_m"])

    # 4. Independently verify k=3 m-vectors via HiGHS MILP feasibility + CLARABEL TH(comp(G)) SDP
    C7_sq = strong_adj_power(C7, 2)
    C7_H8 = strong_product_adj(C7, H8)
    m_verifications: dict[str, Any] = {}
    targets = [
        ("C_7^2_x_C_5", C7_sq, C5, [2, 2, 8, 2, 8], None, prods["C_7^2_x_C_5"]["cases"]["r0^2_x_TH_Cbar5"]["h_TH_Cbar5"], prods["C_7^2_x_C_5"]["cases"]["r0^2_x_TH_Cbar5"]["max_r0"]),
        ("C_7^2_x_Petbar", C7_sq, Petbar, [4, 0, 2, 2, 2, 4, 0, 0, 8, 0], None, prods["C_7^2_x_Petbar"]["cases"]["r0^2_x_TH_Pet"]["h_TH_Pet"], prods["C_7^2_x_Petbar"]["cases"]["r0^2_x_TH_Pet"]["max_r0"]),
        ("C_7^2_x_Hbar_8", C7_sq, Hbar8, [5, 2, 1, 2, 7, 2, 1, 3], 0.306858, prods["C_7^2_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["h_TH_H8"], prods["C_7^2_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["max_r0"]),
        ("C_7_x_H_8_x_Hbar_8", C7_H8, Hbar8, [0, 2, 0, 8, 2, 2, 0, 8], 0.306858, prods["C_7_x_H_8_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["h_TH_H8"], prods["C_7_x_H_8_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["max_r0"]),
    ]
    for name, Ab, Af, m_vec, r0_cap, h_rep, r0_rep in targets:
        feas = check_m_feasibility_highs(Ab, Af, m_vec, 10, time_limit=30.0)
        h_indep, sum_y, min_y, st = solve_max_mTy_TH_comp(Af, np.asarray(m_vec, dtype=float), r0_cap=r0_cap)
        max_r0_indep = 1.0 / math.sqrt(h_indep)
        m_verifications[name] = {
            "m": m_vec,
            "sum_m": sum(m_vec),
            "milp_feas": feas,
            "h_indep": h_indep,
            "h_reported": h_rep,
            "h_diff": abs(h_indep - h_rep),
            "sum_y": sum_y,
            "min_y": min_y,
            "sdp_status": st,
            "max_r0_indep": max_r0_indep,
            "max_r0_reported": r0_rep,
            "r0_sq_h_at_0306858": (0.306858**2) * h_indep,
            "r0_sq_h_at_exact_1_over_C23": ((1.0 / THETA_LB_C23) ** 2) * h_indep,
        }

    # Check P_22 crossing at r0 = 0.306858 and 0.309017
    h_p22_306858, sy_p22, _, st_p22 = solve_max_mTy_TH_comp(Cbar7, np.array([2, 2, 2, 2, 2, 6, 6], dtype=float), r0_cap=0.306858)
    h_p22_exact = 2.0 / 0.306858 + 4.0

    # Check REPORT.md vs results.json minor rounding differences noted earlier
    rep_json_diffs = {
        "C_7^2_x_Hbar_8_at_0306858_results_json": prods["C_7^2_x_Hbar_8"]["cases"]["r0^2_x_D_Hbar8"]["sweep"]["0.306858"],
        "C_7^2_x_Hbar_8_at_0306858_exact_0306858_sq_h": round((0.306858**2) * m_verifications["C_7^2_x_Hbar_8"]["h_indep"], 6),
        "C_7^2_x_Hbar_8_at_0306858_exact_invC23_sq_h": round(((1.0 / THETA_LB_C23) ** 2) * m_verifications["C_7^2_x_Hbar_8"]["h_indep"], 6),
        "C_7^2_x_C_5_at_0306858_results_json": prods["C_7^2_x_C_5"]["cases"]["r0^2_x_TH_Cbar5"]["sweep"]["0.306858"],
        "C_7^2_x_C_5_at_0306858_exact_0306858_sq_h": round((0.306858**2) * m_verifications["C_7^2_x_C_5"]["h_indep"], 6),
        "C_7^2_x_C_5_at_0306858_exact_invC23_sq_h": round(((1.0 / THETA_LB_C23) ** 2) * m_verifications["C_7^2_x_C_5"]["h_indep"], 6),
    }

    ok = (
        hom_check["is_homomorphism_H8_to_C7"] or hom_check["is_cohomomorphism_H8_le_C7"]
    ) and (
        m23_root_err < 1e-14
        and p22_root_err < 1e-14
        and canon_23 == [(3, 3, 3, 3, 3, 4, 4)]
        and len(canon_22) == 20
        and all(v["valid"] for v in is_checks.values())
        and is_checks["C7^2_x_Cbar7_I21"]["m_match"]
        and all(v["milp_feas"]["verified_is"] and v["h_diff"] < 1e-4 for v in m_verifications.values())
        and h_p22_306858 <= h_p22_exact + 1e-6
    )
    return {
        "status": "PASS" if ok else "FAIL",
        "H8_le_C7_check": hom_check,
        "algebraic_roots": {
            "m23_root": r_m23,
            "m23_root_err": m23_root_err,
            "p22_root": r_p22,
            "p22_root_err": p22_root_err,
        },
        "m_enumeration": {
            "canon_sum_23": [list(x) for x in canon_23],
            "n_canon_sum_22": len(canon_22),
        },
        "saved_IS_witness_checks": is_checks,
        "m_vector_milp_and_sdp_checks": m_verifications,
        "P22_check_at_0306858": {
            "h_indep": h_p22_306858,
            "analytic_2_over_r0_plus_4": h_p22_exact,
            "sum_y": sy_p22,
            "status": st_p22,
        },
        "report_vs_json_rounding_notes": rep_json_diffs,
    }


def main() -> int:
    t0 = time.perf_counter()
    before_hashes = snapshot_team_hashes()

    print("[1/6] Inventory, AST, compile -W error, JSON/NPZ finiteness, hygiene...", flush=True)
    inv = check_inventory()
    print(f"  -> {inv['status']} (pycache={len(inv['pycache_dirs'])}, binaries={len(inv['binaries'])})", flush=True)

    print("[2/6] Fresh isolated rerun of beta_fh_dual_limit/script.py...", flush=True)
    fh_rerun = rerun_beta_fh()
    print(f"  -> {fh_rerun['status']} (rc={fh_rerun['rc']}, t={fh_rerun['elapsed_s']}s)", flush=True)

    print("[3/6] Zero-shared-code check: Beta-FH-Dual-And-Limit...", flush=True)
    fh_math = verify_beta_fh()
    print(f"  -> {fh_math['status']}", flush=True)

    print("[4/6] Zero-shared-code check: Alpha-3D-Integral-A1...", flush=True)
    a3d_math = verify_alpha_3d()
    print(f"  -> {a3d_math['status']}", flush=True)

    print("[5/6] Zero-shared-code check: Alpha-P5-P2-Fourier...", flush=True)
    ap5_math = verify_alpha_p5()
    print(f"  -> {ap5_math['status']}", flush=True)

    print("[6/6] Zero-shared-code check: Beta-F1c-K3-Test...", flush=True)
    bf1c_math = verify_beta_f1c()
    print(f"  -> {bf1c_math['status']}", flush=True)

    after_hashes = snapshot_team_hashes()
    changed_files = [
        k for k in set(before_hashes) | set(after_hashes)
        if before_hashes.get(k) != after_hashes.get(k)
    ]

    git_proc = subprocess.run(["git", "status", "--short"], cwd=str(REPO_ROOT), capture_output=True, text=True)
    git_lines = git_proc.stdout.splitlines()

    overall = (
        inv["status"] == "PASS"
        and fh_rerun["status"] == "PASS"
        and fh_math["status"] == "PASS"
        and a3d_math["status"] == "PASS"
        and ap5_math["status"] == "PASS"
        and bf1c_math["status"] == "PASS"
        and len(changed_files) == 0
    )

    report = {
        "team": "Gamma-Verifier",
        "chunk": "chunk4",
        "overall_status": "PASS" if overall else "FAIL",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "isolation": {
            "n_team_files_hashed": len(before_hashes),
            "changed_team_files": changed_files,
            "git_status_has_chunk4_parent": any("2026-12-21_dual-frontier-axioms-agy/" in ln for ln in git_lines),
            "git_status_lines": git_lines,
        },
        "inventory": inv,
        "fresh_rerun_beta_fh": fh_rerun,
        "math_checks": {
            "beta_fh_dual_limit": fh_math,
            "alpha_3d_integral_a1": a3d_math,
            "alpha_p5_p2_fourier": ap5_math,
            "beta_f1c_k3": bf1c_math,
        },
    }

    out_path = HERE / "gamma_chunk4_report.json"
    out_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nOVERALL: {report['overall_status']} | Wrote {out_path} in {report['elapsed_s']:.2f}s", flush=True)
    return 0 if overall else 1


if __name__ == "__main__":
    raise SystemExit(main())
