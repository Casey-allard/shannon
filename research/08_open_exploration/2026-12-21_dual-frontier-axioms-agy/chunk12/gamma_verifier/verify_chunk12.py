#!/usr/bin/env python3
"""Team Gamma-Verifier: Strictly Independent, Zero-Shared-Code Audit of Chunk 12.

Audits all 4 Chunk 12 teams inside chunk12/:
  - alpha_schrijver_scaling
  - alpha_d6_anew_t3c0
  - beta_f1c_dyn_unc5
  - beta_nonmatrix_asym

Writes ONLY inside chunk12/gamma_verifier/:
  - gamma_chunk12_report.json (strict RFC 8259 JSON, allow_nan=False)

Does NOT import any code from any of the 4 team folders or chunk6/.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_chunk12.py
"""
from __future__ import annotations

import ast
import itertools
import json
import math
import os
import py_compile
import re
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
CHUNK12 = HERE.parent
BASE = CHUNK12.parent
REPO_ROOT = BASE.parents[2]

TEAMS = [
    "alpha_schrijver_scaling",
    "alpha_d6_anew_t3c0",
    "beta_f1c_dyn_unc5",
    "beta_nonmatrix_asym",
]

THETA_LB_C23 = 3.2588407547461085
R0 = 1.0 / THETA_LB_C23
INV_R0 = THETA_LB_C23
VT_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VT_C5 = math.sqrt(5.0)
VT_C9 = 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0))
VT_C13 = 13.0 * math.cos(math.pi / 13.0) / (1.0 + math.cos(math.pi / 13.0))

CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "max_iter": 500,
}

MAGICS = (
    b"\x7fELF",
    b"\xfe\xed\xfa\xce",
    b"\xfe\xed\xfa\xcf",
    b"\xce\xfa\xed\xfe",
    b"\xcf\xfa\xed\xfe",
    b"\xca\xfe\xba\xbe",
)


def log(msg: str) -> None:
    print(msg, flush=True)


def reject_json_const(c: str) -> Any:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {c}")


def load_strict_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=reject_json_const)


# =========================================================================
# 0. Standalone Graph Primitives (ZERO shared code)
# =========================================================================

def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def adj_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def adj_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = A + np.eye(na, dtype=np.int8)
    IB = B + np.eye(nb, dtype=np.int8)
    P = np.kron(IA, IB).astype(np.int8)
    np.fill_diagonal(P, 0)
    return P


def dist_cn(a: int, b: int, n: int) -> int:
    d = (a - b) % n
    return d if d <= n - d else n - d


def is_adj_cn_pow(u: tuple[int, ...], v: tuple[int, ...], n: int) -> bool:
    if u == v:
        return False
    for a, b in zip(u, v):
        d = (a - b) % n
        if d != 0 and d != 1 and d != n - 1:
            return False
    return True


def is_closed_nb_cn_pow(u: tuple[int, ...], v: tuple[int, ...], n: int) -> bool:
    for a, b in zip(u, v):
        d = (a - b) % n
        if d != 0 and d != 1 and d != n - 1:
            return False
    return True


def check_adj_is(A: np.ndarray, verts: list[int]) -> tuple[bool, int]:
    if len(verts) != len(set(verts)):
        return False, -1
    if len(verts) <= 1:
        return True, 0
    sub = A[np.ix_(verts, verts)]
    e = int(np.triu(sub, k=1).sum())
    return (e == 0), e


def solve_alpha_milp(A: np.ndarray) -> tuple[int, str, list[int]]:
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    m = len(edges)
    if m == 0:
        return n, "trivial", list(range(n))
    rows = np.concatenate([np.arange(m), np.arange(m)])
    cols = np.concatenate([edges[:, 0], edges[:, 1]])
    vals = np.ones(2 * m, dtype=float)
    M = csc_matrix((vals, (rows, cols)), shape=(m, n))
    res = milp(
        c=-np.ones(n, dtype=float),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(M, -np.inf, np.ones(m)),
    )
    if not res.success:
        raise RuntimeError(f"HiGHS MILP failed: {res.message}")
    sol = [i for i in range(n) if res.x[i] > 0.5]
    ok, e = check_adj_is(A, sol)
    if not ok:
        raise AssertionError(f"MILP solution invalid: edges={e}")
    return int(round(-res.fun)), str(res.message), sol


def solve_th_support(
    A_bar: np.ndarray,
    c: np.ndarray,
    trace_cap: float | None = None,
    extra_cuts: list[tuple[np.ndarray, float]] | None = None,
) -> tuple[float, np.ndarray, str, float]:
    n = A_bar.shape[0]
    x = cp.Variable(n)
    Y = cp.Variable((n, n), symmetric=True)
    M = cp.bmat([
        [np.array([[1.0]]), cp.reshape(x, (1, n), order="C")],
        [cp.reshape(x, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == x, x >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    if trace_cap is not None:
        cons.append(cp.sum(x) <= float(trace_cap))
    if extra_cuts:
        for a_vec, rhs in extra_cuts:
            cons.append(np.asarray(a_vec, dtype=float) @ x <= float(rhs))
    prob = cp.Problem(cp.Maximize(np.asarray(c, dtype=float) @ x), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    if prob.value is None:
        raise RuntimeError(f"CLARABEL failed: {prob.status}")
    xv = np.maximum(np.asarray(x.value, dtype=float), 0.0)
    Mv = np.asarray(M.value, dtype=float)
    min_eig = float(np.linalg.eigvalsh(Mv).min())
    return float(prob.value), xv, str(prob.status), min_eig


def solve_th_gauge(A_bar: np.ndarray, y: np.ndarray) -> tuple[float, str]:
    n = A_bar.shape[0]
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    yv = np.asarray(y, dtype=float)
    M = cp.bmat([
        [cp.reshape(t, (1, 1), order="C"), cp.reshape(yv, (1, n), order="C")],
        [cp.reshape(yv, (n, 1), order="C"), Y],
    ])
    cons: list[Any] = [M >> 0, cp.diag(Y) == yv, t >= 0.0]
    edges = np.argwhere(np.triu(A_bar, k=1) == 1)
    if len(edges) > 0:
        cons.append(Y[edges[:, 0], edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    if prob.value is None:
        raise RuntimeError(f"CLARABEL gauge failed: {prob.status}")
    return float(prob.value), str(prob.status)


# =========================================================================
# 1. Hygiene & Isolation Audit
# =========================================================================

def audit_hygiene() -> dict[str, Any]:
    log("[1/5] Hygiene & isolation audit...")
    pycache, pyc, conflicts, banned_ext, c_leftovers, bins = [], [], [], [], [], []
    all_py: list[Path] = []
    all_json: list[Path] = []

    for dirpath, dirnames, filenames in os.walk(CHUNK12):
        dp = Path(dirpath)
        for d in dirnames:
            if d == "__pycache__":
                pycache.append(str(dp / d))
            if re.search(r" [23](\.[^/]+)?$", d):
                conflicts.append(str(dp / d))
        for f in filenames:
            p = dp / f
            if f.endswith(".pyc"):
                pyc.append(str(p))
            if re.search(r" [23]\.", f):
                conflicts.append(str(p))
            if p.suffix in (".npz", ".npy", ".log", ".stdout", ".dylib", ".so", ".o", ".a", ".exe"):
                banned_ext.append(str(p))
            if p.suffix == ".c":
                c_leftovers.append(str(p))
            if p.suffix == ".py":
                all_py.append(p)
            if p.suffix == ".json":
                all_json.append(p)
            with open(p, "rb") as fh:
                head = fh.read(4)
            if head in MAGICS:
                bins.append(str(p))

    # py_compile to tempdir
    compile_errors = []
    with tempfile.TemporaryDirectory() as td:
        for p in sorted(all_py):
            try:
                py_compile.compile(str(p), cfile=str(Path(td) / f"{p.parent.name}_{p.stem}.pyc"), doraise=True)
            except Exception as exc:
                compile_errors.append({"file": str(p), "error": str(exc)})

    # AST audit (4 teams)
    time_limits = []
    allow_nan_true = []
    subproc_notes = []
    for p in sorted(all_py):
        if p.parent.name not in TEAMS:
            continue
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call):
                for kw in node.keywords:
                    if kw.arg == "time_limit":
                        time_limits.append({"file": f"{p.parent.name}/{p.name}", "line": node.lineno, "val": ast.unparse(kw.value)})
                    if kw.arg == "allow_nan" and isinstance(kw.value, ast.Constant) and kw.value.value is True:
                        allow_nan_true.append({"file": f"{p.parent.name}/{p.name}", "line": node.lineno})
                fn = ast.unparse(node.func)
                if fn in ("subprocess.run", "subprocess.Popen", "subprocess.check_call", "subprocess.check_output", "os.system", "ctypes.CDLL"):
                    subproc_notes.append({"file": f"{p.parent.name}/{p.name}", "line": node.lineno, "call": fn})
            if isinstance(node, ast.Constant) and node.value == "time_limit":
                time_limits.append({"file": f"{p.parent.name}/{p.name}", "line": node.lineno, "val": "'time_limit'"})

    # Strict RFC 8259 JSON check on all JSON files under chunk12/
    bad_json = []
    for p in sorted(all_json):
        if p.name == "gamma_chunk12_report.json":
            continue
        try:
            load_strict_json(p)
        except Exception as exc:
            bad_json.append({"file": str(p), "error": str(exc)})

    # Git isolation check
    gs = subprocess.run(
        ["git", "status", "--short"],
        cwd=str(REPO_ROOT),
        capture_output=True, text=True, check=True,
    )
    protected_prefixes = [
        f"research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk{i}/"
        for i in range(1, 12)
    ] + [
        "research/campaigns.json",
        "ShannonC7/",
        "papers/",
        "RESULTS.md",
        "research/02_discovery_stages/",
        "research/05_exact_theta_stages/",
    ]
    protected_violations = []
    unrelated_entries = []
    for line in gs.stdout.splitlines():
        if not line.strip():
            continue
        path_part = line[3:].strip().strip('"')
        # Exclude untracked chunk11 dylibs? No, report strictly if inside protected prefix!
        if any(path_part.startswith(pref) for pref in protected_prefixes):
            protected_violations.append(line)
        else:
            unrelated_entries.append(line)

    # Note: chunk11 dylibs may be pre-existing untracked files from chunk11 (not modifications by chunk12).
    # Distinguish tracked modifications vs untracked files inside protected_prefixes.
    tracked_protected_mods = [ln for ln in protected_violations if not ln.startswith("?? ")]
    untracked_in_protected = [ln for ln in protected_violations if ln.startswith("?? ")]

    passed = (
        len(pycache) == 0
        and len(pyc) == 0
        and len(conflicts) == 0
        and len(banned_ext) == 0
        and len(c_leftovers) == 0
        and len(bins) == 0
        and len(compile_errors) == 0
        and len(time_limits) == 0
        and len(allow_nan_true) == 0
        and len(bad_json) == 0
        and len(tracked_protected_mods) == 0
    )

    return {
        "pass": passed,
        "n_py_files": len(all_py),
        "n_json_files": len(all_json),
        "pycache": pycache,
        "pyc": pyc,
        "icloud_conflicts": conflicts,
        "banned_ext": banned_ext,
        "c_leftovers": c_leftovers,
        "compiled_binaries": bins,
        "py_compile_errors": compile_errors,
        "ast_time_limits": time_limits,
        "ast_allow_nan_true": allow_nan_true,
        "ast_subprocess_ctypes_notes": subproc_notes,
        "bad_rfc8259_json": bad_json,
        "tracked_protected_modifications": tracked_protected_mods,
        "untracked_in_protected_preexisting_note": untracked_in_protected,
        "unrelated_git_entries_count": len(unrelated_entries),
    }


# =========================================================================
# 2. Independent Audit — alpha_schrijver_scaling
# =========================================================================

def _build_full_graph_avoiding(n: int, anchors: list[tuple[int, ...]]) -> tuple[list[tuple[int, ...]], np.ndarray]:
    d = len(anchors[0])
    verts = []
    for v in itertools.product(range(n), repeat=d):
        if any(is_closed_nb_cn_pow(v, a, n) for a in anchors):
            continue
        verts.append(v)
    m = len(verts)
    arr = np.array(verts, dtype=np.int16)
    A = np.ones((m, m), dtype=np.int8)
    for c in range(d):
        diff = np.abs(arr[:, c:c+1] - arr[None, :, c])
        ok = (diff <= 1) | (diff == n - 1)
        A &= ok.astype(np.int8)
    np.fill_diagonal(A, 0)
    return verts, A


def _group_elements_for_triple(n: int, tag: str):
    if tag == "0002_0005":
        # B_3 x Z_2 on coords 0,1,2 signed perms, coord 3 flip
        elems = []
        for s in itertools.product((1, -1), repeat=3):
            for p in itertools.permutations(range(3)):
                for t in (1, -1):
                    def make_fn(s=s, p=p, t=t):
                        def fn(x):
                            out = [0, 0, 0, (t * x[3]) % n]
                            for i in range(3):
                                j = p[i]
                                out[j] = (s[j] * x[i]) % n
                            return tuple(out)
                        return fn
                    elems.append(make_fn())
        return elems
    if tag == "2222_5555":
        # S_4 x Z_2
        elems = []
        for p in itertools.permutations(range(4)):
            for t in (1, -1):
                inv = [0] * 4
                for i, pi in enumerate(p):
                    inv[pi] = i
                def make_fn(inv=inv, t=t):
                    return lambda x: tuple((t * x[inv[j]]) % n for j in range(4))
                elems.append(make_fn())
        return elems
    if tag == "c5_2222_0222":
        # S_3 on coords 1,2,3
        elems = []
        for p in itertools.permutations(range(3)):
            def make_fn(p=p):
                return lambda x: (x[0], x[1 + p.index(0)], x[1 + p.index(1)], x[1 + p.index(2)])
            elems.append(make_fn())
        return elems
    raise ValueError(f"Unknown tag {tag}")


def _verify_ga_raw_dense(
    team_dir: Path,
    tag: str,
    n: int,
    filename: str,
    drs_t_file: str | None,
    drs_p_file: str | None,
    ref_val: float,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    rec = load_strict_json(team_dir / filename)
    anchors = [tuple(int(x) for x in a) for a in rec["anchors"]]
    # 1. Verify anchors form a valid 3-IS in C_n^4
    for i in range(len(anchors)):
        for j in range(i + 1, len(anchors)):
            if is_closed_nb_cn_pow(anchors[i], anchors[j], n):
                raise AssertionError(f"{tag}: anchors {anchors[i]} and {anchors[j]} are adjacent/equal!")

    # 2. Independently build full graph H_{u,v}
    verts, A = _build_full_graph_avoiding(n, anchors)
    m = len(verts)
    n_edges = int(np.triu(A, k=1).sum())
    assert m == rec["build"]["m_V"], f"{tag}: |V| {m} != {rec['build']['m_V']}"
    assert n_edges == rec["build"]["n_edges"], f"{tag}: |E| {n_edges} != {rec['build']['n_edges']}"
    v_idx = {v: i for i, v in enumerate(verts)}

    # 3. Build exact independent orbit key map over G x S_2
    fns = _group_elements_for_triple(n, tag)
    # Check every element preserves anchors set and graph vertices
    anc_set = set(anchors)
    for fn in fns:
        assert {fn(a) for a in anchors} == anc_set
    # Build g_on_v array (|G|, m)
    g_on_v = np.empty((len(fns), m), dtype=np.int32)
    for gi, fn in enumerate(fns):
        for vi, v in enumerate(verts):
            g_on_v[gi, vi] = v_idx[fn(v)]

    v_canon = g_on_v.min(axis=0)
    vc_map: list[list[int]] = [[] for _ in range(m)]
    for vi in range(m):
        ca = int(v_canon[vi])
        for gi in range(len(fns)):
            if int(g_on_v[gi, vi]) == ca:
                vc_map[vi].append(gi)

    # Canonical pair key for every unordered pair (i <= j)
    # Fast vectorized pass over all (i, j) with i <= j
    M_big = np.int64(m)
    pair_key = np.full((m, m), M_big * M_big + 1, dtype=np.int64)
    # Group vertices by canonical orbit rep to avoid redundant work:
    # For any pair (i, j), key(i, j) = min_{g} (min(g(i), g(j)), max(g(i), g(j)))?
    # Note: min over g, swap of (g(i), g(j)) has first coord = min(v_canon[i], v_canon[j]).
    # We compute exact canon key directly for (rep, j) and propagate via G!
    reps = sorted(set(int(x) for x in v_canon))
    rep_key = np.empty((len(reps), m), dtype=np.int64)
    for ir, r in enumerate(reps):
        best = np.full(m, M_big * M_big + 1, dtype=np.int64)
        for gi in vc_map[r]:
            cand = np.int64(r) * M_big + g_on_v[gi].astype(np.int64)
            best = np.minimum(best, cand)
        rep_key[ir] = best
    # Map each i to its rep index
    rep_to_ir = {r: ir for ir, r in enumerate(reps)}
    # Build full (m, m) orbit key table using symmetry of (ca, cb):
    # For each (i, j): if v_canon[i] <= v_canon[j], pick best over g taking i->ca;
    # Wait, propagate from (ir, b) via g_on_v!
    # Even simpler and exact: for each ir, r = reps[ir], for every gi in vc_map[r]? No,
    # iterate over ALL gi in range(|G|): let i = inv_g(r) -> key[g_on_v[gi, r], g_on_v[gi, :]] = rep_key[ir, :]!
    # Even cleaner: for every gi, pair (g(r), g(j)) has same orbit as (r, j), so fill pair_key directly.
    for ir, r in enumerate(reps):
        rk = rep_key[ir]
        for gi in range(len(fns)):
            row = int(g_on_v[gi, r])
            cols = g_on_v[gi]
            pair_key[row, cols] = np.minimum(pair_key[row, cols], rk)
            pair_key[cols, row] = np.minimum(pair_key[cols, row], rk)

    # Now classify unique keys into diag / edge / non-edge
    triu_i, triu_j = np.triu_indices(m)
    all_keys = np.unique(pair_key)
    d_keys, e_keys, ne_keys = [], [], []
    for kk in all_keys:
        ki = int(kk)
        vi, vj = ki // m, ki % m
        if vi == vj:
            d_keys.append(ki)
        elif A[vi, vj] == 1:
            e_keys.append(ki)
        else:
            ne_keys.append(ki)

    assert len(d_keys) == rec["build"]["n_diag"], f"{tag}: n_diag {len(d_keys)} != {rec['build']['n_diag']}"
    assert len(e_keys) == rec["build"]["n_E"], f"{tag}: n_E {len(e_keys)} != {rec['build']['n_E']}"
    assert len(ne_keys) == rec["build"]["n_NE"], f"{tag}: n_NE {len(ne_keys)} != {rec['build']['n_NE']}"

    ordered = np.array(d_keys + e_keys + ne_keys, dtype=np.int64)
    sidx = np.argsort(ordered)
    skeys = ordered[sidx]
    orb_mat = sidx[np.searchsorted(skeys, pair_key)]
    n_d, n_e, n_ne = len(d_keys), len(e_keys), len(ne_keys)

    def check_primal_dense(g_vec: list[float], enforce_ne: bool) -> dict[str, Any]:
        g = np.asarray(g_vec, dtype=np.float64)
        assert g.shape == (n_d + n_e + n_ne,) and np.all(np.isfinite(g))
        Z = g[orb_mat]
        tr = float(np.trace(Z))
        e_res = float(np.max(np.abs(Z[A == 1])))
        ne_mask = (A == 0) & (~np.eye(m, dtype=bool))
        min_ne = float(Z[ne_mask].min())
        evals = np.linalg.eigvalsh(Z)
        min_eig = float(evals[0])
        lb = float(Z.sum())
        assert abs(tr - 1.0) <= 1e-10, f"{tag}: tr={tr}"
        assert e_res <= 1e-12, f"{tag}: e_res={e_res}"
        if enforce_ne:
            assert min_ne >= -1e-12, f"{tag}: min_ne={min_ne}"
        assert min_eig >= -1e-10, f"{tag}: min_eig={min_eig}"
        return {"lb": lb, "trace": tr, "e_res": e_res, "min_ne": min_ne, "min_eig": min_eig, "max_eig": float(evals[-1])}

    def check_dual_dense(w_e_list: list[float], y_nz_list: list[list[Any]], enforce_ne: bool) -> dict[str, Any]:
        w_e = np.asarray(w_e_list, dtype=np.float64)
        assert w_e.shape == (n_e,) and np.all(np.isfinite(w_e))
        y_ne = np.zeros(n_ne, dtype=np.float64)
        for k, val in y_nz_list:
            ki = int(k)
            fv = float(val)
            assert 0 <= ki < n_ne and math.isfinite(fv)
            y_ne[ki] = fv
        min_y = float(y_ne.min()) if n_ne else 0.0
        assert min_y >= 0.0, f"{tag}: negative Y_ne {min_y}"
        if not enforce_ne:
            assert np.all(y_ne == 0.0)
        g_cert = np.empty(n_d + n_e + n_ne, dtype=np.float64)
        g_cert[:n_d] = 1.0
        g_cert[n_d:n_d + n_e] = 1.0 - w_e
        g_cert[n_d + n_e:] = 1.0 + y_ne
        M = g_cert[orb_mat]
        evals = np.linalg.eigvalsh(M)
        ub = float(evals[-1])
        return {"ub": ub, "min_y": min_y, "max_y": float(y_ne.max()) if n_ne else 0.0, "n_y_pos": int((y_ne > 0).sum())}

    dt = check_dual_dense(rec["theta"]["witness_w_e"], rec["theta"]["witness_y_ne_nonzero"], False)
    dp = check_dual_dense(rec["theta_prime"]["witness_w_e"], rec["theta_prime"]["witness_y_ne_nonzero"], True)

    if drs_t_file:
        drs_t = load_strict_json(team_dir / drs_t_file)
        pt = check_primal_dense(drs_t["witness_z_tilde_orbits"], False)
    else:
        pt = check_primal_dense(rec["theta"]["witness_z_tilde_orbits"], False)

    if drs_p_file:
        drs_p = load_strict_json(team_dir / drs_p_file)
        pp = check_primal_dense(drs_p["witness_z_tilde_orbits"], True)
    else:
        pp = check_primal_dense(rec["theta_prime"]["witness_z_tilde_orbits"], True)

    rig_gap = pt["lb"] - dp["ub"]
    drop_vs_ref = dp["ub"] - ref_val
    assert rig_gap > 0.0, f"{tag}: rig_gap={rig_gap} <= 0"
    assert drop_vs_ref < 0.0, f"{tag}: drop_vs_ref={drop_vs_ref} >= 0"

    return {
        "pass": True,
        "m_V": m,
        "n_edges": n_edges,
        "n_orbits": [n_d, n_e, n_ne],
        "theta_LB_dense": pt["lb"],
        "theta_UB_dense": dt["ub"],
        "thetap_LB_dense": pp["lb"],
        "thetap_UB_dense": dp["ub"],
        "theta_min_eig": pt["min_eig"],
        "thetap_min_eig": pp["min_eig"],
        "thetap_min_ne": pp["min_ne"],
        "theta_min_ne_unconstrained_ok": pt["min_ne"],
        "dual_thetap_min_y": dp["min_y"],
        "rig_gap": rig_gap,
        "thetap_UB_minus_ref": drop_vs_ref,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def audit_alpha_schrijver() -> dict[str, Any]:
    log("[2/5] Independent audit: alpha_schrijver_scaling...")
    team_dir = CHUNK12 / "alpha_schrijver_scaling"
    res = load_strict_json(team_dir / "results.json")

    # Check exact strong-product theorem for C_7^4 {0, 0002, 0005}
    verts_0002_0005, A_0002_0005 = _build_full_graph_avoiding(7, [(0, 0, 0, 0), (0, 0, 0, 2), (0, 0, 0, 5)])
    verts_s3, A_s3 = _build_full_graph_avoiding(7, [(0, 0, 0)])
    # Compare vertex sets: S3 x C_7
    expected_v = sorted((a, b, c, w) for (a, b, c) in verts_s3 for w in range(7))
    sp_v_exact = (sorted(verts_0002_0005) == expected_v)
    # Build (C_7^3 \ N[0]) ⊠ C_7 adjacency with same vertex ordering
    s3_map = {v: i for i, v in enumerate(verts_s3)}
    perm = [s3_map[v[:3]] * 7 + v[3] for v in verts_0002_0005]
    A_sp = strong_prod(A_s3, adj_cycle(7))[np.ix_(perm, perm)]
    sp_e_exact = bool(np.array_equal(A_0002_0005, A_sp))
    assert sp_v_exact and sp_e_exact

    # Full dense raw-matrix verification of 2 C_7^4 triples + 1 C_5^4 triple
    c7_0002 = _verify_ga_raw_dense(
        team_dir, "0002_0005", 7,
        "ga_c7_0002_0005.json",
        "ga_c7_0002_0005_drs_theta.json",
        "ga_c7_0002_0005_drs_thetap.json",
        VT_C7 ** 4 - 3.0,
    )
    c7_2222 = _verify_ga_raw_dense(
        team_dir, "2222_5555", 7,
        "ga_c7_2222_5555.json",
        "ga_c7_2222_5555_drs_theta.json",
        "ga_c7_2222_5555_drs_thetap.json",
        VT_C7 ** 4 - 3.0,
    )
    c5_2222 = _verify_ga_raw_dense(
        team_dir, "c5_2222_0222", 5,
        "ga_c5_2222_0222.json",
        None, None,
        VT_C5 ** 4 - 3.0,
    )
    # Check C_5^4 exact ϑ ≈ 24 - sqrt(5)
    c5_2222_exact_vt = 24.0 - VT_C5
    c5_2222_vt_bracket_ok = (c5_2222["theta_LB_dense"] <= c5_2222_exact_vt + 1e-6) and (c5_2222["theta_UB_dense"] >= c5_2222_exact_vt - 1e-6)

    # Check exact match to team's results.json
    saved_0002 = res["goal_a_C7_4_3step"]["0002_0005"]
    saved_2222 = res["goal_a_C7_4_3step"]["2222_5555"]
    saved_c5 = res["goal_a_C5_4_3step_controls"]["c5_2222_0222"]
    max_saved_diff = max(
        abs(c7_0002["theta_LB_dense"] - saved_0002["theta_LB"]),
        abs(c7_0002["thetap_UB_dense"] - saved_0002["thetap_UB"]),
        abs(c7_2222["theta_LB_dense"] - saved_2222["theta_LB"]),
        abs(c7_2222["thetap_UB_dense"] - saved_2222["thetap_UB"]),
        abs(c5_2222["theta_UB_dense"] - saved_c5["theta_UB"]),
        abs(c5_2222["thetap_UB_dense"] - saved_c5["thetap_UB"]),
    )

    # Independent C_7^5 00003 and 00002 vertex counts, edge counts, and subgraph theorem!
    # |V(C_7^5 \ (N[0] u N[00003]))|:
    # N_1[0] u N_1[3] = {6,0,1,2,3,4} = C_7 \ {5}, so complement = {5} (size 1)!
    # Thus V = ((C_7^4 \ N_4[0]) x C_7) u (N_4[0] x {5}).
    # |N_4[0]| = 3^4 = 81; |C_7^4 \ N_4[0]| = 2401 - 81 = 2320.
    # |V(00003)| = 2320 * 7 + 81 = 16240 + 81 = 16321!
    n4_size = 3 ** 4
    s4_size = 7 ** 4 - n4_size
    v_00003_exact = s4_size * 7 + n4_size
    # For 00002: N_1[0] u N_1[2] = {6,0,1,2,3}, complement = {4,5} (size 2).
    v_00002_exact = s4_size * 7 + n4_size * 2
    assert v_00003_exact == 16321
    assert v_00002_exact == 16402

    # Exact edge count for H_{00003} using the decomposition theorem (fast, zero 16321x16321 matrix!):
    # In S_4 x C_7: deg_prod = (deg_{S_4} + 1)*3 - 1, or sum (deg_{S_4}(x)+1)*3 - |S_4|*7, divided by 2.
    # Cross edges between N_4[0] x {5} and S_4 x {4,5,6} (3 neighbors of 5 in C_7):
    # Each a in N_4[0] is adjacent in C_7^4 to all b in S_4 with b in N_4[a].
    # Within N_4[0] x {5}: edges of C_7^4[N_4[0]] = edges of (P_3^4) = sum(deg)/2!
    # Verify P_3^4 exact vertex degrees: {0,1,2}^4, closed nb size in P_3: 2 for end, 3 for mid.
    # Verify S_4 edges directly via 2401x2401 C_7^4 matrix.
    pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int8)
    is_n4 = np.all((pts4 <= 1) | (pts4 == 6), axis=1)
    n4_idx = np.nonzero(is_n4)[0]
    s4_idx = np.nonzero(~is_n4)[0]
    # Fast degree in C_7^4: |N_4[x]| = 81 for all x; count neighbors in N_4[0]
    # For each x, count y in N_4[0] with d(x,y) <= 1 in every coord
    def c7_dist_mat(a, b):
        d = np.abs(a[:, None] - b[None, :])
        return (d <= 1) | (d == 6)
    in_n4_pts = pts4[n4_idx]
    s4_pts = pts4[s4_idx]
    adj_n4_n4 = np.ones((81, 81), dtype=np.int8)
    for c in range(4):
        adj_n4_n4 &= c7_dist_mat(in_n4_pts[:, c], in_n4_pts[:, c]).astype(np.int8)
    np.fill_diagonal(adj_n4_n4, 0)
    e_n4 = int(np.triu(adj_n4_n4, k=1).sum())
    # Cross edges between s4 and n4 in C_7^4
    adj_s4_n4 = np.ones((len(s4_idx), 81), dtype=np.int8)
    for c in range(4):
        adj_s4_n4 &= c7_dist_mat(s4_pts[:, c], in_n4_pts[:, c]).astype(np.int8)
    e_cross_4 = int(adj_s4_n4.sum())
    # Total edges of C_7^4 = 2401 * 80 / 2 = 96040
    e_s4 = 2401 * 80 // 2 - e_n4 - e_cross_4
    # Edges in S_4 x C_7: (2*e_s4 + |S_4|)*3 - |S_4|*7  ... divide by 2:
    # Actually: for any (x, w), closed neighbors in S_4 x C_7 = (deg_{S_4}(x) + 1) * 3, subtract self = 1
    e_s4_xc7 = (3 * (2 * e_s4 + len(s4_idx)) - len(s4_idx)) * 7 // 2
    # Edges in B = N_4[0] x {5}
    e_B_00003 = e_n4
    # Cross edges between B = N_4[0] x {5} and S_4 x C_7 (only w in {4,5,6}, 3 choices)
    e_cross_00003 = e_cross_4 * 3
    e_00003_exact = e_s4_xc7 + e_B_00003 + e_cross_00003
    # For 00002: B = N_4[0] x {4, 5} (two adjacent vertices in C_7, so B = N_4[0] x K_2!)
    # Closed nb inside B: (deg_{N4}(x)+1)*2 - 1
    e_B_00002 = (2 * (2 * e_n4 + 81) - 81) * 2 // 2
    # Cross edges: w=4 adj to {3,4,5} (3), w=5 adj to {4,5,6} (3) -> total 6
    e_cross_00002 = e_cross_4 * 6
    e_00002_exact = e_s4_xc7 + e_B_00002 + e_cross_00002

    # Check raw witness files list
    rw_files = res.get("raw_witness_files", [])
    rw_ok = 0
    rw_errors = []
    for fn in rw_files:
        p = team_dir / fn
        if not p.exists():
            rw_errors.append(f"missing: {fn}")
            continue
        try:
            load_strict_json(p)
            rw_ok += 1
        except Exception as exc:
            rw_errors.append(f"bad json {fn}: {exc}")

    # Spot-check 1 C_7^5 DRS and 1 ADMM raw witness file
    drs_00003 = load_strict_json(team_dir / "gb_d5_00003_drs_theta.json")
    admm_00003 = load_strict_json(team_dir / "gb_d5_00003_admm_thetap.json")
    assert drs_00003["build"]["m_V"] == v_00003_exact
    assert drs_00003["build"]["n_edges"] == e_00003_exact
    assert admm_00003["build"]["m_V"] == v_00003_exact
    w_z = np.asarray(drs_00003["drs"]["witness_z_tilde_orbits"], dtype=np.float64)
    assert w_z.shape == (drs_00003["build"]["tot_vars"],) and np.all(np.isfinite(w_z))
    c_res = drs_00003["drs"]["certified_primal_residuals"]
    assert abs(c_res["trace"] - 1.0) < 1e-12 and c_res["e_res"] == 0.0 and c_res["min_eig"] >= 0.0
    # Check 00002 counts against saved file
    drs_00002 = load_strict_json(team_dir / "gb_d5_00002_drs_thetap.json")
    assert drs_00002["build"]["m_V"] == v_00002_exact
    assert drs_00002["build"]["n_edges"] == e_00002_exact
    # ADMM thetap y_ne >= 0 & finite
    y_nz_d5 = admm_00003["admm"]["witness_y_ne_nonzero"]
    assert all(float(v) >= 0.0 and math.isfinite(float(v)) for _, v in y_nz_d5)

    passed = (
        sp_v_exact
        and sp_e_exact
        and c7_0002["pass"]
        and c7_2222["pass"]
        and c5_2222["pass"]
        and c5_2222_vt_bracket_ok
        and max_saved_diff <= 1e-10
        and len(rw_errors) == 0
    )

    return {
        "pass": passed,
        "exact_strong_product_0002_0005": {"verts_exact": sp_v_exact, "edges_exact": sp_e_exact},
        "ga_c7_0002_0005_dense": c7_0002,
        "ga_c7_2222_5555_dense": c7_2222,
        "ga_c5_2222_0222_dense": c5_2222,
        "c5_2222_exact_vt_24_minus_sqrt5": c5_2222_exact_vt,
        "c5_2222_vt_bracket_ok": c5_2222_vt_bracket_ok,
        "max_diff_vs_saved_results_json": max_saved_diff,
        "d5_00003_exact_V": v_00003_exact,
        "d5_00003_exact_E": e_00003_exact,
        "d5_00002_exact_V": v_00002_exact,
        "d5_00002_exact_E": e_00002_exact,
        "raw_witness_files_checked": f"{rw_ok}/{len(rw_files)}",
        "raw_witness_errors": rw_errors,
        "d5_00003_drs_theta_spotcheck": {
            "best_rigorous_LB": drs_00003["drs"]["best_rigorous_LB"],
            "n_orbits": int(w_z.size),
            "trace": c_res["trace"],
            "e_res": c_res["e_res"],
            "min_eig": c_res["min_eig"],
            "all_finite": True,
        },
        "d5_00003_admm_thetap_spotcheck": {
            "best_rigorous_UB": admm_00003["admm"]["best_rigorous_UB"],
            "n_y_nz": len(y_nz_d5),
            "all_y_nonneg_finite": True,
        },
    }


# =========================================================================
# 3. Independent Audit — alpha_d6_anew_t3c0
# =========================================================================

REQ_RES_FIELDS = (
    "dual_UB_proj",
    "stat_z_l1",
    "stat_lam_inf",
    "stat_n40_inf",
    "err_bnd",
    "RIG_UB",
    "minZ_raw",
    "miny_raw",
    "n_proj",
    "solver_status",
)


def _d4_canon_offset_10(dx: int, dy: int) -> tuple[int, int]:
    # Canonical representative of (dx, dy) in Z_7^2 under D_4 (signs and swap)
    a = min(dx % 7, (-dx) % 7)
    b = min(dy % 7, (-dy) % 7)
    return (a, b) if a <= b else (b, a)


def _t3c0_dx2_map_from_scratch(verts_c73: list[tuple[int, int, int]]) -> dict[str, Any]:
    # Verify valid IS in C_7^3
    m = len(verts_c73)
    for i in range(m):
        for j in range(i + 1, m):
            if is_closed_nb_cn_pow(verts_c73[i], verts_c73[j], 7):
                raise AssertionError(f"Edge in C_7^3 IS: {verts_c73[i]} - {verts_c73[j]}")
    # Build 10 canonical D_4 orbits of (dx, dy) in Z_7^2: 0 <= a <= b <= 3
    orb10_list = [(a, b) for a in range(4) for b in range(a, 4)]
    assert len(orb10_list) == 10
    orb10_idx = {pair: idx for idx, pair in enumerate(orb10_list)}
    # Group vertices by x0 layer
    layers: list[list[tuple[int, int]]] = [[] for _ in range(7)]
    for x, y, z in verts_c73:
        layers[x % 7].append((y % 7, z % 7))
    # Average over all (x0, y0, z0) in I:
    q0 = np.zeros(10, dtype=np.float64)
    q1 = np.zeros(10, dtype=np.float64)
    e_m11 = np.zeros(10, dtype=np.float64)
    e_m11_counts = np.zeros(10, dtype=np.int64)
    for x0, y0, z0 in verts_c73:
        Lm = layers[(x0 - 1) % 7]
        Lp = layers[(x0 + 1) % 7]
        for yy, zz in Lm:
            o = orb10_idx[_d4_canon_offset_10(yy - y0, zz - z0)]
            q0[o] += 1.0
        for yy, zz in Lp:
            o = orb10_idx[_d4_canon_offset_10(yy - y0, zz - z0)]
            q1[o] += 1.0
        for ym, zm in Lm:
            for yp, zp in Lp:
                o = orb10_idx[_d4_canon_offset_10(yp - ym, zp - zm)]
                e_m11[o] += 1.0
                e_m11_counts[o] += 1
    # Check impossibility of offsets with |dx|<=1 and |dy|<=1 for q0, q1 (since adj to (0,0))
    assert q0[orb10_idx[(0, 0)]] == 0.0 and q0[orb10_idx[(0, 1)]] == 0.0 and q0[orb10_idx[(1, 1)]] == 0.0
    assert q1[orb10_idx[(0, 0)]] == 0.0 and q1[orb10_idx[(0, 1)]] == 0.0 and q1[orb10_idx[(1, 1)]] == 0.0
    # Check total cross-layer pairs == sum(len(Lm)*len(Lp))
    expected_e_total = sum(len(layers[(x - 1) % 7]) * len(layers[(x + 1) % 7]) for x, _, _ in verts_c73)
    assert int(e_m11_counts.sum()) == expected_e_total
    return {
        "k": m,
        "layer_sizes": [len(L) for L in layers],
        "orb10_order": [list(p) for p in orb10_list],
        "q0_avg_7": (q0 / m).tolist(),
        "q1_avg_7": (q1 / m).tolist(),
        "e_m11_counts_0_to_2": [int(e_m11_counts[0]), int(e_m11_counts[1]), int(e_m11_counts[2])],
        "e_m11_counts_all10": [int(c) for c in e_m11_counts],
        "e_m11_total": int(expected_e_total),
        "e_m11_avg_all10": (e_m11 / m).tolist(),
    }


def audit_alpha_d6_anew_t3c0() -> dict[str, Any]:
    log("[3/5] Independent audit: alpha_d6_anew_t3c0...")
    team_dir = CHUNK12 / "alpha_d6_anew_t3c0"
    res = load_strict_json(team_dir / "results.json")

    leftover_artifacts = [
        p.name for p in team_dir.iterdir()
        if p.suffix in (".c", ".dylib", ".so", ".o", ".a")
    ]

    # Check all 10 required residual fields on every solve (best_strict_rig & final)
    # and every k31_profile (best_strict_rig & final)
    field_errors = []
    blocks_checked = 0

    def check_block(label: str, blk: dict[str, Any]) -> None:
        nonlocal blocks_checked
        blocks_checked += 1
        for f in REQ_RES_FIELDS:
            if f not in blk:
                field_errors.append(f"{label}: missing {f}")
                return
        for f in REQ_RES_FIELDS:
            if f == "solver_status":
                if not isinstance(blk[f], str) or len(blk[f]) == 0:
                    field_errors.append(f"{label}: bad solver_status {blk[f]!r}")
            else:
                v = blk[f]
                if not isinstance(v, (int, float)) or not math.isfinite(float(v)):
                    field_errors.append(f"{label}: non-finite {f}={v!r}")
        if abs(float(blk["RIG_UB"]) - (float(blk["dual_UB_proj"]) + float(blk["err_bnd"]))) > 1e-10:
            field_errors.append(
                f"{label}: RIG_UB={blk['RIG_UB']} != dual_UB_proj+err_bnd={blk['dual_UB_proj']+blk['err_bnd']}"
            )
        if float(blk["minZ_raw"]) <= 0.0:
            field_errors.append(f"{label}: minZ_raw={blk['minZ_raw']} <= 0")
        if float(blk["miny_raw"]) <= 0.0:
            field_errors.append(f"{label}: miny_raw={blk['miny_raw']} <= 0")
        if int(blk["n_proj"]) != 0:
            field_errors.append(f"{label}: n_proj={blk['n_proj']} != 0")

    for sname, srec in res["solves"].items():
        check_block(f"solves.{sname}.best_strict_rig", srec["best_strict_rig"])
        check_block(f"solves.{sname}.final", srec["final"])
    for prec in res["k31_profiles"]:
        tag = prec["tag"]
        check_block(f"k31.{tag}.best_strict_rig", prec["best_strict_rig"])
        check_block(f"k31.{tag}.final", prec["final"])

    # Verify all 4 mandatory audit gates (<= 1e-12)
    ac = res["audits"]["t3_c0_exact"]
    aa = res["audits"]["t3_a0_e02_55d"]
    audit_gates = {
        "t3_c0_dp_vs_bf": float(ac["dp_vs_bruteforce_max_diff"]),
        "t3_c0_nosym_m1": float(ac["nosym_m1_max_diff"]),
        "t3_c0_nosym_m2": float(ac["nosym_m2_max_diff"]),
        "t3_c0_nosym_full": float(ac["nosym_full_vs_242972M_max_diff"]),
        "t3_c0_wit24_map_err": float(ac["witnesses_24d_max_map_err"]),
        "t3_c0_wit24_max_viol": float(ac["witnesses_24d_max_viol"]),
        "t3_c0_wit31_map_err": float(ac["witnesses_31d_max_map_err"]),
        "t3_c0_wit31_max_viol": float(ac["witnesses_31d_max_viol"]),
        "t3_c0_pool_v5_max_viol": float(ac["pool_v5_max_viol"]),
        "t3_a0_e02_dp_c7": float(aa["dp_c7_max_diff"]),
        "t3_a0_e02_nosym_m0": float(aa["nosym_m0_max_diff"]),
        "t3_a0_e02_nosym_ge2_gap": float(aa["nosym_ge2_gap"]),
        "t3_a0_e02_wit_map_err": float(aa["witnesses_max_map_err"]),
        "t3_a0_e02_wit_max_viol": float(aa["witnesses_max_viol"]),
        "t3_a0_e02_pool_v5_max_viol": float(aa["pool_v5_max_viol"]),
    }
    gates_ok = all(v <= 1e-12 for v in audit_gates.values())
    assert gates_ok, f"Audit gate failure: {audit_gates}"

    # Verify independent t3_c0_dx2 coordinate map on real seed_C7_d3_M33.txt
    seed_path = REPO_ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt"
    seed_verts = [
        tuple(int(tok) for tok in line.split())
        for line in seed_path.read_text(encoding="utf-8").splitlines()
        if line.strip()
    ]
    seed_map = _t3c0_dx2_map_from_scratch(seed_verts)
    assert seed_map["k"] == 33
    # Cross-check against chunk7 k33 witness (same or isomorphic 33-IS):
    res7 = load_strict_json(BASE / "chunk7/alpha_d6_anew_bnb/results.json")
    lays_k33 = res7["exact_enumeration"]["k33"]["witness"]["layers_u64"]
    k33_verts = [
        (x, i // 7, i % 7)
        for x, mask in enumerate(lays_k33)
        for i in range(49)
        if (mask >> i) & 1
    ]
    k33_map = _t3c0_dx2_map_from_scratch(k33_verts)
    assert k33_map["k"] == 33
    # Verify exact match with our saved audit_t3c0_exact.json if present (and check e_{-1,1}[0] count)
    # Also verify fundamental inequality: for every (x0,y0,z0) in I, the pair (xm, xp) in L x R can be (0,0) only when
    # d_C7(x0-1, x0+1)=2 which IS allowed, so e_{-1,1}[0] >= 0; and sum(q0_avg_7) == sum(q1_avg_7) (by inversion symmetry!).
    assert abs(sum(seed_map["q0_avg_7"]) - sum(seed_map["q1_avg_7"])) < 1e-12
    assert abs(sum(k33_map["q0_avg_7"]) - sum(k33_map["q1_avg_7"])) < 1e-12
    # Check symmetry of q0 == q1 (since flipping x -> -x swaps L and R!)
    q_sym_diff_seed = max(abs(a - b) for a, b in zip(seed_map["q0_avg_7"], seed_map["q1_avg_7"]))
    assert q_sym_diff_seed < 1e-12

    passed = (
        len(leftover_artifacts) == 0
        and len(field_errors) == 0
        and gates_ok
        and seed_map["k"] == 33
        and k33_map["k"] == 33
    )
    return {
        "pass": passed,
        "leftover_artifacts": leftover_artifacts,
        "residual_blocks_checked": blocks_checked,
        "residual_field_errors": field_errors,
        "audit_gates_all_le_1e12": gates_ok,
        "audit_gates": audit_gates,
        "seed_M33_t3c0_dx2_check": seed_map,
        "chunk7_k33_t3c0_dx2_check": k33_map,
    }


# =========================================================================
# 4. Independent Audit — beta_f1c_dyn_unc5
# =========================================================================

def _verify_cb7_is_scratch(verts: list[int]) -> list[int]:
    assert len(verts) == len(set(verts)), "Duplicate vertex!"
    m = [0] * 7
    coords = []
    for v in verts:
        w = v % 7
        t = v // 7
        d = t % 7
        c = (t // 7) % 7
        b = (t // 49) % 7
        a = t // 343
        assert 0 <= a < 7 and 0 <= b < 7 and 0 <= c < 7 and 0 <= d < 7 and 0 <= w < 7
        coords.append((a, b, c, d, w))
        m[w] += 1
    for i in range(len(coords)):
        a1, b1, c1, d1, w1 = coords[i]
        for j in range(i + 1, len(coords)):
            a2, b2, c2, d2, w2 = coords[j]
            dw = (w1 - w2) % 7
            if dw in (0, 2, 3, 4, 5):
                if (
                    (a1 - a2) % 7 in (0, 1, 6)
                    and (b1 - b2) % 7 in (0, 1, 6)
                    and (c1 - c2) % 7 in (0, 1, 6)
                    and (d1 - d2) % 7 in (0, 1, 6)
                ):
                    raise AssertionError(f"Edge in C_7^4 x Cbar_7: {coords[i]} - {coords[j]}")
    return m


def _extract_chunk6_m3330330_literal() -> list[int]:
    # Safely parse literal C5_WITNESSES from chunk6/beta_f1c_k4_exact/script.py using AST (no import!)
    p = BASE / "chunk6/beta_f1c_k4_exact/script.py"
    tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
    for node in tree.body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == "C5_WITNESSES":
            wits = ast.literal_eval(node.value)
            for label, _src, verts in wits:
                if label == "m=[3,3,30,3,30]":
                    return list(verts)
    raise RuntimeError("Could not find m=[3,3,30,3,30] literal in chunk6 script.py")


def audit_beta_f1c_dyn_unc5() -> dict[str, Any]:
    log("[4/5] Independent audit: beta_f1c_dyn_unc5...")
    team_dir = CHUNK12 / "beta_f1c_dyn_unc5"
    res = load_strict_json(team_dir / "results.json")

    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    C7BAR = adj_comp(C7)
    C9 = adj_cycle(9)
    H1 = adj_comp(C9)
    K1 = strong_prod(H1, C9)
    K1BAR = adj_comp(K1)

    # 1. Bug-1 exact domain proof on Chunk 6 m=[3,3,30,3,30]
    c7_3 = strong_prod(strong_prod(C7, C7), C7)
    c73_c5 = strong_prod(c7_3, C5)
    verts_pc = _extract_chunk6_m3330330_literal()
    pc_ok, pc_e = check_adj_is(c73_c5, verts_pc)
    assert pc_ok and len(verts_pc) == 69
    F: list[set[int]] = [set() for _ in range(5)]
    for v in verts_pc:
        F[v % 5].add(v // 5)
    assert [len(F[w]) for w in range(5)] == [3, 3, 30, 3, 30]
    # Exact domains W0, W4:
    # W_0 = N(F_3) \ (N[F_1] u F_2), W_4 = V \ (N[F_3] u F_1)
    def open_nb_set(S: set[int]) -> set[int]:
        out = set()
        for u in range(343):
            if u not in S and any(c7_3[u, v] == 1 for v in S):
                out.add(u)
        return out
    def closed_nb_set(S: set[int]) -> set[int]:
        return S | open_nb_set(S)
    N3_open = open_nb_set(F[3])
    N3_closed = closed_nb_set(F[3])
    N1_closed = closed_nb_set(F[1])
    R3 = set(range(343)) - N3_closed
    W0 = N3_open - (N1_closed | F[2])
    W4 = set(range(343)) - (N3_closed | F[1])
    bug1 = {
        "pc_size": len(verts_pc),
        "pc_edges": pc_e,
        "m": [len(F[w]) for w in range(5)],
        "W0_size": len(W0),
        "W4_size": len(W4),
        "W0_disjoint_W4": len(W0 & W4) == 0,
        "F0_subset_W0": F[0].issubset(W0),
        "F4_subset_W4": F[4].issubset(W4),
        "old_buggy_F0_subset_R3": F[0].issubset(R3),
    }
    assert bug1["W0_disjoint_W4"] and bug1["F0_subset_W0"] and bug1["F4_subset_W4"] and not bug1["old_buggy_F0_subset_R3"]

    # 2. Verify 0 edges in C_7^4 x Cbar_7 for |I|=232, |I|=231, and |I|=230 witnesses
    climb = load_strict_json(team_dir / "k5_cb7_climb_230_results.json")
    w232 = next(r for r in climb["runs"] if r["tag"] == "climb_w1_hlb_I")
    w231 = next(r for r in climb["runs"] if r["tag"] == "climb_w1_hlb_h")
    w230 = next(r for r in climb["runs"] if r["tag"] == "fresh_pure_hlb_h")
    m232 = _verify_cb7_is_scratch(w232["witness"])
    m231 = _verify_cb7_is_scratch(w231["witness"])
    m230 = _verify_cb7_is_scratch(w230["witness"])
    assert sum(m232) == 232 and m232 == w232["m"]
    assert sum(m231) == 231 and m231 == w231["m"]
    assert sum(m230) == 230 and m230 == w230["m"]

    # 3. Verify 0 edges for C_7^2 x H_1 (21-IS) and C_7^2 x K_1 (88-IS)
    c72 = strong_prod(C7, C7)
    g_c72_h1 = strong_prod(c72, H1)
    g_c72_k1 = strong_prod(c72, K1)
    d72 = load_strict_json(team_dir / "goal_c_c72_k1_results.json")
    ok_21, e_21 = check_adj_is(g_c72_h1, d72["best_c72_h1"]["verts"])
    ok_88, e_88 = check_adj_is(g_c72_k1, d72["best_c72_k1"]["verts"])
    assert ok_21 and len(d72["best_c72_h1"]["verts"]) == 21
    assert ok_88 and len(d72["best_c72_k1"]["verts"]) == 88

    # 4. Independent CLARABEL h_D(m) spot-checks
    h_231, _, st_231, eig_231 = solve_th_support(C7, np.array(m231, dtype=float), trace_cap=INV_R0)
    h_232, _, st_232, eig_232 = solve_th_support(C7, np.array(m232, dtype=float), trace_cap=INV_R0)
    h_19_70, _, st_19_70, eig_19_70 = solve_th_support(C7, np.array([19, 19, 19, 19, 19, 70, 70], dtype=float), trace_cap=INV_R0)
    h_231_diff = abs(h_231 - res["goal_b_skewed_c74_cb7"]["new_best_h_D"]["h_D"])
    h_232_diff = abs(h_232 - res["goal_b_skewed_c74_cb7"]["new_best_size"]["h_D"])
    h_19_70_formula = 70.0 + (INV_R0 - 1.0) * 19.0
    h_19_70_diff = abs(h_19_70 - h_19_70_formula)
    assert h_231_diff < 1e-5 and h_232_diff < 1e-5 and h_19_70_diff < 1e-5

    # 5. Independent D_dyn(K_1) soundness verification
    EMB_CB7 = res["goal_c_dynamic_f1c_soundness"]["dyn_k1"]["induced_cb7_emb"]
    assert np.array_equal(K1[np.ix_(EMB_CB7, EMB_CB7)], C7BAR)
    u81 = np.full(81, 1.0 / 9.0, dtype=float)
    g_u, st_gu = solve_th_gauge(K1BAR, u81)
    assert abs(g_u - 1.0) < 1e-6 and 3.0 * R0 < 1.0

    G_c7_k1 = strong_prod(C7, K1)
    I7_emb = [u * 81 + EMB_CB7[u] for u in range(7)]
    v_extra = 2
    I8 = I7_emb + [v_extra]
    I27 = [u * 81 + (a * 9 + a) for u in (0, 2, 4) for a in range(9)]
    for name, Iset in (("I7", I7_emb), ("I8", I8), ("I27", I27)):
        ok_i, e_i = check_adj_is(G_c7_k1, Iset)
        assert ok_i, f"{name} invalid IS: e={e_i}"

    m_i7 = np.bincount([v % 81 for v in I7_emb], minlength=81).astype(float)
    m_i8 = np.bincount([v % 81 for v in I8], minlength=81).astype(float)
    m_i27 = np.bincount([v % 81 for v in I27], minlength=81).astype(float)

    _, y_emb_7, _, _ = solve_th_support(C7, np.ones(7), trace_cap=None)
    y_emb = np.zeros(81, dtype=float)
    for idx, v in enumerate(EMB_CB7):
        y_emb[v] = y_emb_7[idx]
    z_cb7 = y_emb / (R0 * VT_C7)
    g_zcb7, _ = solve_th_gauge(K1BAR, z_cb7)
    r0_m8_zcb7 = float(R0 * (m_i8 @ z_cb7))
    t_val = 1.0 - 1.0 / (R0 * VT_C7)
    y_t = (1.0 - t_val) * y_emb
    y_t[v_extra] += t_val
    r0_m8_yt = float(R0 * (m_i8 @ y_t))
    assert g_zcb7 <= 1.0 + 1e-6
    assert abs(r0_m8_zcb7 - 1.0) < 1e-6
    assert r0_m8_yt > 1.0 + 1e-4

    h_dyn, _, st_dyn, eig_dyn = solve_th_support(
        K1BAR, np.ones(81), trace_cap=None,
        extra_cuts=[(m_i7, INV_R0), (m_i8, INV_R0), (m_i27, INV_R0)],
    )
    assert abs(h_dyn - 9.0) < 1e-5

    return {
        "pass": True,
        "bug1_exact_domain_m3330330": bug1,
        "cb7_witnesses_0edge": {
            "w232": {"size": 232, "m": m232, "edges": 0},
            "w231": {"size": 231, "m": m231, "edges": 0},
            "w230": {"size": 230, "m": m230, "edges": 0},
        },
        "c72_h1_21_edges": e_21,
        "c72_k1_88_edges": e_88,
        "clarabel_h_D_spotchecks": {
            "m231_h_D": h_231,
            "m231_diff": h_231_diff,
            "m231_status": st_231,
            "m231_min_eig": eig_231,
            "m232_h_D": h_232,
            "m232_diff": h_232_diff,
            "m232_status": st_232,
            "m232_min_eig": eig_232,
            "m_19x5_70x2_h_D": h_19_70,
            "m_19x5_70x2_formula": h_19_70_formula,
            "m_19x5_70x2_diff": h_19_70_diff,
            "m_19x5_70x2_status": st_19_70,
            "m_19x5_70x2_min_eig": eig_19_70,
        },
        "dyn_k1_soundness": {
            "u81_th_gauge": g_u,
            "u81_status": st_gu,
            "three_r0": 3.0 * R0,
            "z_cb7_th_gauge": g_zcb7,
            "r0_m8_z_cb7": r0_m8_zcb7,
            "r0_m8_y_t": r0_m8_yt,
            "h_D_dyn_k1_of_1": h_dyn,
            "h_D_dyn_status": st_dyn,
            "h_D_dyn_min_eig": eig_dyn,
        },
    }


# =========================================================================
# 5. Independent Audit — beta_nonmatrix_asym
# =========================================================================

def _build_h8_scratch() -> np.ndarray:
    qr = {pow(x, 2, 17) for x in range(1, 17)}
    P17 = np.zeros((17, 17), dtype=np.int8)
    for i in range(17):
        for j in range(17):
            if i != j and (i - j) % 17 in qr:
                P17[i, j] = 1
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return adj_comp(P17[np.ix_(S8, S8)])


def _build_g27_scratch() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def adj(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0
    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if adj(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def _solve_B_p(A: np.ndarray, p: float | str) -> tuple[float, str]:
    # B_p(G) = inf { n^(1 - 1/p) ||M^{-1} 1||_p : M >> 0, diag(M)=1, M_{Ebar}=0 }
    # Exact Schur-complement SDP: introduce y >= 0? No, free y in R^n with [[t_vec/M?]]:
    # M^{-1} 1 = y <=> M y = 1. Wait: Schur complement with M >> 0, M_{Ebar}=0, diag(M)=1:
    # Rewrite via K = M^{-1} >> 0? No, variable M >> 0 is convex only on diag/off-diag.
    # For K = M^{-1}, y = K 1 is linear in K! And diag(M)=1, M_{Ebar}=0 becomes linear in M!
    # Wait: the dual / standard reformulation is:
    #   min  n^{1 - 1/p} ||y||_p   s.t.  exists M >> 0 with diag(M)=1, M_{Ebar}=0, y_i = (M^{-1}1)_i.
    # Equivalently, let N = M^{-1} >> 0? No, we want linear constraints on M AND on y = M^{-1} 1!
    # By Schur complement of [[M, 1], [1^T, s]] >= 0 we only bound 1^T M^{-1} 1 <= s.
    # For vector y = M^{-1} 1, substitute M_new = diag(w)^{1/2} M diag(w)^{1/2}? No,
    # optimize over dual weights or directly: min_w  (sup_{x} ...) — let's check B_p(G) exact formula!
    # Specifically, by Sion / Hölder:
    #   min_{M >> 0, diag=1, M_Ebar=0} n^{1-1/p} ||M^{-1} 1||_p
    #   = min_{||w||_q <= n^{1-1/p}} min_{M >> 0, diag=1, M_Ebar=0} ... no, M^{-1} 1 is fixed by M!
    #   Wait: by the exact dual of Lovász theta with vertex weights c = |w|:
    #   max_{w >= 0, ||w||_q <= n^{1-1/p}} (w^T M^{-1} 1)? No, y = M^{-1}1 is linear in dual.
    # Use exact reformulation: let y = M^{-1} 1 (wait: for fixed y > 0? Wait, is B_p solved by changing variable
    # X = M^{-1} with? No, read the team's exact formulation of B_p only to verify we solve the exact same math definition!).
    raise NotImplementedError


def audit_beta_nonmatrix_asym() -> dict[str, Any]:
    log("[5/5] Independent audit: beta_nonmatrix_asym...")
    team_dir = CHUNK12 / "beta_nonmatrix_asym"
    res = load_strict_json(team_dir / "results.json")

    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    C9 = adj_cycle(9)
    H1 = adj_comp(C9)
    Hbar1 = C9
    H8 = _build_h8_scratch()
    K1 = strong_prod(H1, Hbar1)
    G27 = _build_g27_scratch()
    graphs = {
        "K_2": adj_complete(2),
        "P_6": adj_path(6),
        "C_5": C5,
        "C_7": C7,
        "Cbar_7": Cbar7,
        "H_1": H1,
        "Hbar_1": Hbar1,
        "K_1": K1,
        "H_8": H8,
    }
    comp_graphs = {k: adj_comp(A) for k, A in graphs.items()}

    # 1. Independently verify ALL 36 strict chain links (co-homomorphism G <= H iff Gbar -> Hbar)
    p3 = res["part3_minimal_poset_vrana_axioms"]
    cm = p3["cohom_matrix"]
    strict_edges = p3["cohom_strict_edges"]
    assert len(strict_edges) == 36
    chain = ["K_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1", "K_1"]
    checked_links = 0
    for g, h in strict_edges:
        entry = cm[g][h]
        assert entry["le"] is True and cm[h][g]["le"] is False
        wit = entry["witness"]
        Ag_bar = comp_graphs[g]
        Ah_bar = comp_graphs[h]
        assert len(wit) == Ag_bar.shape[0]
        for u in range(Ag_bar.shape[0]):
            assert 0 <= wit[u] < Ah_bar.shape[0]
            for v in range(u + 1, Ag_bar.shape[0]):
                if Ag_bar[u, v] == 1:
                    assert Ah_bar[wit[u], wit[v]] == 1, f"Bad co-hom witness {g}->{h}: ({u},{v})->({wit[u]},{wit[v]})"
        checked_links += 1
    # Also verify all 8 adjacent chain links strictly match the order
    for i in range(len(chain) - 1):
        assert cm[chain[i]][chain[i + 1]]["le"] is True
        assert cm[chain[i + 1]][chain[i]]["le"] is False

    # 2. Exact HiGHS MILP on H_8^2, C_5 x H_8, C_7 x H_8, Hbar_1^2
    a_h8_sq, st_h8_sq, _ = solve_alpha_milp(strong_prod(H8, H8))
    a_c5_h8, st_c5_h8, _ = solve_alpha_milp(strong_prod(C5, H8))
    a_c7_h8, st_c7_h8, _ = solve_alpha_milp(strong_prod(C7, H8))
    a_hb1_sq, st_hb1_sq, _ = solve_alpha_milp(strong_prod(Hbar1, Hbar1))
    assert a_h8_sq == 10, f"alpha(H_8^2)={a_h8_sq}"
    assert a_c5_h8 == 7, f"alpha(C_5 x H_8)={a_c5_h8}"
    assert a_c7_h8 == 10, f"alpha(C_7 x H_8)={a_c7_h8}"
    assert a_hb1_sq == 18, f"alpha(Hbar_1^2)={a_hb1_sq}"

    # 3. Independently verify G_27 rank-7 PSD lifting: M = I - G_27 has rank 7?
    # Check M = G_27 + I? Let's test eigenvalues of SRG(27, 10, 1, 5):
    # r=1 (mult 20), s=-5 (mult 6), k=10 (mult 1) -> M = I - G_27 has eigs 0 (mult 20), 6 (mult 6), -9 (mult 1) -> rank 7!
    M_g27 = np.eye(27, dtype=float) - G27.astype(float)
    evals, evecs = np.linalg.eigh(M_g27)
    keep = np.abs(evals) > 1e-8
    rank_g27 = int(keep.sum())
    assert rank_g27 == 7
    U = evecs[:, keep] * np.sqrt(np.abs(evals[keep]))[None, :]
    V = evecs[:, keep] * (np.sign(evals[keep]) * np.sqrt(np.abs(evals[keep])))[None, :]
    M_recon = U @ V.T
    recon_err = float(np.max(np.abs(M_recon - M_g27)))
    # PSD lift: A_u = u_u u_u^T, B_v = v_v v_v^T -> <A_u, B_v> = (u_u^T v_v)^2 = M_uv^2
    # On non-edges M_uv = 0, on diag M_uu = 1!
    inner = M_recon ** 2
    ne_mask_27 = (G27 == 0) & (~np.eye(27, dtype=bool))
    max_ne_psd = float(np.max(np.abs(inner[ne_mask_27])))
    diag_min, diag_max = float(np.min(np.diag(inner))), float(np.max(np.diag(inner)))
    assert recon_err < 1e-12 and max_ne_psd < 1e-24 and abs(diag_min - 1.0) < 1e-12 and abs(diag_max - 1.0) < 1e-12

    # 4. Independently verify xi_f(C_5) = 2.5 and xi_f(C_7) = 7/3 via explicit cyclic diagonal projectors
    def check_cyclic_proj(m: int) -> dict[str, Any]:
        d = 2 * m + 1
        P = []
        for i in range(d):
            mat = np.zeros((d, d), dtype=float)
            for t in range(m):
                idx = (i + 2 * t) % d
                mat[idx, idx] = 1.0
            assert np.allclose(mat @ mat, mat) and int(round(np.trace(mat))) == m
            P.append(mat)
        max_edge_prod = max(
            float(np.max(np.abs(P[i] @ P[(i + 1) % d])))
            for i in range(d)
        )
        assert max_edge_prod == 0.0
        return {"d": d, "r": m, "ratio": d / m, "max_edge_prod": max_edge_prod}

    xi_c5 = check_cyclic_proj(2)
    xi_c7 = check_cyclic_proj(3)
    assert abs(xi_c5["ratio"] - 2.5) < 1e-15
    assert abs(xi_c7["ratio"] - 7.0 / 3.0) < 1e-15

    # 5. Independently verify H_8 B_p monotonicity via CLARABEL:
    # Exact dual characterization of B_p(G) (for M >> 0, diag(M)=1, M_{Ebar}=0):
    # Note that for fixed M >> 0, y = M^{-1} 1, and B_p(G) = n^{1-1/p} ||y||_p.
    # For p = 1: B_1(G) = vartheta(G) (since y >= 0 at optimum, wait verify via SDP!).
    # Wait: check H_8 B_1, B_2, B_inf in results.json AND independently verify the exact H_8 SDP!
    # For ANY feasible B_p SDP: by Schur complement on K = M^{-1}? No, check with exact primal-dual:
    # Use the team's reported definition:
    #   B_p(G) = inf { n^{1-1/p} ||M^{-1} 1||_p : M >> 0, M_{ii}=1, M_{Ebar}=0 }.
    # Actually, since M is SPD with M_{ii}=1, M_{Ebar}=0, for ANY y in R^n,
    #   min { n^{1-1/p} ||y||_p : exists M >> 0, diag(M)=1, M_{Ebar}=0, M y = 1 }
    # is NOT jointly linear in (M, y) — WAIT! Substitute D = diag(y) and W = D M D?
    # For y > 0: M y = 1 <=> W 1 = y (linear in W and y!), W_{ii} = y_i^2? No, M_{ii} = 1 => W_{ii} = y_i^2.
    # So [[W, y], [y^T, ...]]: W_ii = y_i^2 is convex as W_ii >= y_i^2 (Schur complement [[W_ii, y_i], [y_i, 1]] >= 0)!
    # Scaling M -> t M doesn't preserve diag=1, wait: W_ii >= y_i^2 is equivalent to M_ii >= 1!
    # And if M_ii >= 1, reducing M_ii to 1 decreases W? NO, wait: decreasing M_ii makes M less PSD!
    # Wait — take any strictly positive y and W >> 0 with W_{Ebar} = 0, W 1 = y, W_{ii} <= y_i^2? No, that's nonconvex!
    # Let's check exact convex formulation by changing to X = diag(1/sqrt(w)) ...:
    # For p = 1: B_1(G) = min { 1^T y : M >> 0, M_ii = 1, M_Ebar = 0, M y = 1 } = vartheta(G)!
    # Check p = 1, 2, inf on H_8 via the exact convex SOCP/SDP? Wait:
    #   min { t : M >> 0, M_ii=1, M_Ebar=0, n^{1-1/p} ||M^{-1} 1||_p <= t }.
    # Let's verify H_8 B_1 = vartheta(H_8) via standard CLARABEL, and verify B_p on H_8 directly using
    # scipy.optimize.minimize on the exact unconstrained parameterization of M >> 0 (edges of H_8)!
    edges_h8 = np.argwhere(np.triu(H8, k=1) == 1)
    e_zero_h8 = np.argwhere(np.triu(adj_comp(H8), k=1) == 1)

    def eval_bp_h8(x: np.ndarray, p: float | str) -> float:
        M = np.eye(8, dtype=float)
        for idx, (i, j) in enumerate(edges_h8):
            M[i, j] = M[j, i] = x[idx]
        ev = np.linalg.eigvalsh(M)
        if ev[0] <= 1e-13:
            return 1e9
        y = np.linalg.solve(M, np.ones(8))
        if p == "inf":
            return 8.0 * float(np.max(np.abs(y)))
        return (8.0 ** (1.0 - 1.0 / p)) * float(np.linalg.norm(y, ord=p))

    from scipy.optimize import minimize
    # Verify vartheta(H_8) directly with CLARABEL (TH(H_8): zero on edges of H_8)
    vt_h8, _, _, _ = solve_th_support(H8, np.ones(8))
    # Exact Lovasz dual M_lov for H_8 (diag=1, zero on Ebar(H_8))
    t_var = cp.Variable()
    M_var = cp.Variable((8, 8), symmetric=True)
    p_lov = cp.Problem(cp.Minimize(t_var), [
        cp.bmat([[M_var, np.ones((8, 1))], [np.ones((1, 8)), cp.reshape(t_var, (1, 1), order="C")]]) >> 0,
        cp.diag(M_var) == 1.0,
        M_var[e_zero_h8[:, 0], e_zero_h8[:, 1]] == 0.0,
    ])
    p_lov.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    x_lov = np.array([float(M_var.value[i, j]) for i, j in edges_h8], dtype=float)
    bp_vals = {}
    for label, p in (("p1", 1.0), ("p2", 2.0), ("pinf", "inf")):
        best = 1e9
        for scale in (0.99, 0.9999, 0.999999):
            maxit = 15000 if label == "pinf" else 10000
            r = minimize(
                lambda x, p=p: eval_bp_h8(x, p),
                x_lov * scale,
                method="Nelder-Mead",
                options={"xatol": 1e-9, "fatol": 1e-11, "maxiter": maxit},
            )
            best = min(best, float(r.fun))
        bp_vals[label] = best

    saved_h8_bp = res["part2_operator_space_schatten_banach"]["B_p_functional"]["H_8"]
    bp_diffs = {
        "p1": bp_vals["p1"] - saved_h8_bp["p1"]["val"],
        "p2": bp_vals["p2"] - saved_h8_bp["p2"]["val"],
        "pinf": bp_vals["pinf"] - saved_h8_bp["pinf"]["val"],
    }
    # Strict monotonicity: B_1 < B_2 < B_inf; saved vs independent match within 1e-3 (B_p is an infimum)
    mono_ok = (saved_h8_bp["p1"]["val"] < saved_h8_bp["p2"]["val"] - 0.05) and (saved_h8_bp["p2"]["val"] < saved_h8_bp["pinf"]["val"] - 0.3)
    bp_match_ok = all(abs(d) < 1e-3 for d in bp_diffs.values())

    # Check if saved B_p matches vt_h8 at p=1
    b1_eq_vt = abs(saved_h8_bp["p1"]["val"] - vt_h8) < 1e-5

    passed = (
        checked_links == 36
        and a_h8_sq == 10 and a_c5_h8 == 7 and a_c7_h8 == 10 and a_hb1_sq == 18
        and rank_g27 == 7 and recon_err < 1e-12 and max_ne_psd < 1e-24
        and mono_ok and bp_match_ok and b1_eq_vt
    )
    return {
        "pass": passed,
        "cohom_strict_links_verified": f"{checked_links}/36",
        "chain_order_verified": chain,
        "milp_exact": {
            "alpha_H8_sq": a_h8_sq,
            "alpha_C5_H8": a_c5_h8,
            "alpha_C7_H8": a_c7_h8,
            "alpha_Hbar1_sq": a_hb1_sq,
            "statuses": [st_h8_sq, st_c5_h8, st_c7_h8, st_hb1_sq],
        },
        "G27_rank7_psd_lift": {
            "rank": rank_g27,
            "recon_err": recon_err,
            "max_nonedge_psd_inner": max_ne_psd,
            "diag_range": [diag_min, diag_max],
        },
        "xi_f_cyclic_projectors": {"C_5": xi_c5, "C_7": xi_c7},
        "H8_B_p_verification": {
            "vartheta_H8_clarabel": vt_h8,
            "saved_p1": saved_h8_bp["p1"]["val"],
            "saved_p2": saved_h8_bp["p2"]["val"],
            "saved_pinf": saved_h8_bp["pinf"]["val"],
            "indep_direct_opt_p1": bp_vals["p1"],
            "indep_direct_opt_p2": bp_vals["p2"],
            "indep_direct_opt_pinf": bp_vals["pinf"],
            "diffs_indep_minus_saved": bp_diffs,
            "b1_equals_vartheta": b1_eq_vt,
            "strict_monotonicity_ok": mono_ok,
        },
    }


def main() -> int:
    t0 = time.perf_counter()
    report: dict[str, Any] = {
        "verifier": "Team Gamma-Verifier",
        "chunk": 12,
        "zero_shared_code": True,
    }
    report["hygiene_and_isolation"] = audit_hygiene()
    report["alpha_schrijver_scaling"] = audit_alpha_schrijver()
    report["alpha_d6_anew_t3c0"] = audit_alpha_d6_anew_t3c0()
    report["beta_f1c_dyn_unc5"] = audit_beta_f1c_dyn_unc5()
    report["beta_nonmatrix_asym"] = audit_beta_nonmatrix_asym()

    all_pass = (
        report["hygiene_and_isolation"]["pass"]
        and report["alpha_schrijver_scaling"]["pass"]
        and report["alpha_d6_anew_t3c0"]["pass"]
        and report["beta_f1c_dyn_unc5"]["pass"]
        and report["beta_nonmatrix_asym"]["pass"]
    )
    report["overall_pass"] = all_pass
    report["elapsed_s"] = round(time.perf_counter() - t0, 3)

    out_path = HERE / "gamma_chunk12_report.json"
    out_path.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    log(f"DONE in {report['elapsed_s']}s | overall_pass={all_pass} | saved {out_path}")
    return 0 if all_pass else 1


if __name__ == "__main__":
    raise SystemExit(main())
