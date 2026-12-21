#!/usr/bin/env python3
"""Independent lead synthesis & audit script for Pod 3 (pod3_globald).

Audits:
1. All 23 official workers (workers_lead/p3-w01..p3-w23) and 17 official candidates
   (candidates_lead/*), plus the 5 unquarantined top-level backup dirs
   (p3_w18, p3_w20, p3_w21, p3_w22, p3_w23) and quarantine_backup/ counts.
2. Fresh reruns of checks/verify_candidate.py (current version 2026-12-20-v7)
   on all 17 official candidates and 3 top-level candidate/kill manifests,
   writing gate JSONs strictly inside p3_lead/gate_reruns/.
3. Exact integer zero-conflict checks (chunked uint8 arithmetic) on both
   stage12/stage25 canonical codes and stage22 witness codes listed in the brief.
4. Zero-shared-code recomputation of all 17 official Species-1 metrics on:
   - stage12/stage25 canonical codes (comparing against candidates_lead/*/output.json)
   - stage22 record codes (checking representation sensitivity)
   - C5 calibration controls (C5^1, C5^2, nonlinear keyed-flat C5^4)
   - an explicit [5,3] linear code in C7^5 (M=343, dual dim 2)
5. Independent all-7^d-coordinate dual verification of unrostered top-level
   p3_w23 (P3-W23-EDGE-SHELL-GIBBS-KL), plus its (5/7)^{2d} mean-shift origin
   and C5 calibration, and p3_w22's certified Booleanity envelope.
6. Explicit classification of every metric: certified all-7^d bound vs empirical
   record-code diagnostic vs tautological/trivial vs counterexample-refuted.

Read-only outside p3_lead/. Never imports from pod3_globald/lib/ or worker code.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import pathlib
import subprocess
import sys
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from typing import Any

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[7]
POD_ROOT = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald"
LEAD_DIR = pathlib.Path(__file__).resolve().parent
RERUN_DIR = LEAD_DIR / "gate_reruns"
VERIFIER = REPO_ROOT / "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py"

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "proved (written proof, independently reviewed)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)

STAGE12_CODES = [
    ("d4_108", 4, 108, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"),
    ("d5_367", 5, 367, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"),
    ("d6_1109", 6, 1109, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"),
    ("d7_3670", 7, 3670, "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"),
    ("d7_3686", 7, 3686, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"),
]

STAGE22_CODES = [
    ("d4_108", 4, 108, "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"),
    ("d5_367", 5, 367, "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"),
    ("d6_1109", 6, 1109, "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"),
    ("d7_3670", 7, 3670, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"),
    ("d7_3686", 7, 3686, "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"),
]


def load_points(rel_or_abs: pathlib.Path | str) -> np.ndarray:
    p = pathlib.Path(rel_or_abs)
    if not p.is_absolute():
        p = REPO_ROOT / p
    if p.suffix == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(data, list):
            pts = data
        elif isinstance(data, dict):
            for k in ("points", "vertices", "code", "witness", "independent_set", "set", "coords", "solution"):
                if k in data and isinstance(data[k], list):
                    pts = data[k]
                    break
            else:
                raise KeyError(f"{p}: unexpected JSON keys {list(data.keys())}")
        else:
            raise ValueError(f"{p}: unexpected JSON type {type(data)}")
        arr = np.array([[int(x) for x in pt] for pt in pts], dtype=np.int64)
    else:
        rows = []
        for line in p.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            toks = s.replace(",", " ").split()
            if len(toks) >= 1 and all(t.lstrip("-").isdigit() for t in toks):
                rows.append([int(t) for t in toks])
        arr = np.array(rows, dtype=np.int64)
    return arr


def exact_independence_check(pts: np.ndarray, q: int) -> dict[str, Any]:
    """Exact integer check: range, uniqueness, and 0 adjacent pairs in C_q^{boxtimes d}."""
    m, d = pts.shape
    in_range = bool(np.all((pts >= 0) & (pts < q)))
    uniq = len({tuple(int(x) for x in row) for row in pts})
    duplicates = m - uniq
    arr = pts.astype(np.int16)
    conflicts = 0
    chunk = 256
    for i in range(0, m, chunk):
        block = arr[i : i + chunk]  # (b, d)
        # Compare against all rows j > i (upper triangle)
        other = arr[i:]  # (n_rem, d)
        diff = np.abs(block[:, None, :] - other[None, :, :])
        lee = np.minimum(diff, q - diff)
        adj = np.all(lee <= 1, axis=2)
        # Zero out lower triangle and diagonal within the leading (b, b) square
        b = block.shape[0]
        tri = np.tril_indices(b)
        adj[tri] = False
        conflicts += int(adj.sum())
    return {
        "m": int(m),
        "d": int(d),
        "q": int(q),
        "in_range_0_to_q_minus_1": in_range,
        "duplicates": int(duplicates),
        "conflicts": int(conflicts),
        "independent": bool(in_range and duplicates == 0 and conflicts == 0),
    }


def f7_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Exact Gaussian elimination rank over F_7."""
    mat = [[x % 7 for x in r] for r in rows]
    rank = 0
    nrows = len(mat)
    for col in range(d):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] % 7 != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col] % 7, 5, 7)  # Fermat inverse mod 7
        mat[rank] = [(x * inv) % 7 for x in mat[rank]]
        for r in range(nrows):
            if r != rank and mat[r][col] != 0:
                f = mat[r][col]
                mat[r] = [(mat[r][c] - f * mat[rank][c]) % 7 for c in range(d)]
        rank += 1
    return rank


def compute_all_metrics(pts: np.ndarray, q: int) -> dict[str, Any]:
    """Compute all Pod-3 Species-1 candidate metrics independently on Z_q^d."""
    m, d = pts.shape
    x = np.zeros((q,) * d, dtype=np.float64)
    idx = tuple(pts[:, j] for j in range(d))
    x[idx] = 1.0
    xhat = np.fft.fftn(x)
    abs_xh = np.abs(xhat)
    pow_xh = abs_xh ** 2

    flat_abs = abs_xh.ravel()
    flat_pow = pow_xh.ravel()
    non_dc = np.ones(flat_pow.shape[0], dtype=bool)
    non_dc[0] = False

    pow_total = float(flat_pow.sum())
    pow_np = float(flat_pow[non_dc].sum())
    parseval_ratio = pow_total / ((q ** d) * m)

    # Bohr weight: bad coords are {3, 4} for q=7, {2, 3} for q=5
    if q == 7:
        bad_set = (3, 4)
        good_base = 5
    elif q == 5:
        bad_set = (2, 3)
        good_base = 3
    else:
        raise ValueError(f"Unsupported q={q}")

    grids = np.indices((q,) * d, dtype=np.int8)  # (d, q, ..., q)
    is_bad = np.zeros(grids.shape, dtype=bool)
    for bval in bad_set:
        is_bad |= (grids == bval)
    b_weight = is_bad.sum(axis=0).ravel()  # (q^d,)

    b0_np_mask = (b_weight == 0) & non_dc
    b1_mask = (b_weight == 1)
    b1_np_frac = float(flat_pow[b1_mask].sum() / pow_np)
    b0_np_frac = float(flat_pow[b0_np_mask].sum() / pow_np)
    p_flat_b1 = (d * 2 * (good_base ** (d - 1))) / (q ** d - 1)
    b1_surplus = b1_np_frac - p_flat_b1

    # Bohr L-infinity
    abs_np = flat_abs[non_dc]
    bohr_linf = float(abs_np.max() / m)

    # Heavy b=1 modes (|xhat|/M >= 0.25)
    heavy_b1_mask = b1_mask & (flat_abs / m >= 0.25)
    heavy_b1_mass_frac = float(flat_pow[heavy_b1_mask].sum() / pow_np)
    heavy_b1_indices = np.argwhere(heavy_b1_mask.reshape((q,) * d))
    heavy_b1_count = int(heavy_b1_indices.shape[0])
    if q == 7:
        heavy_b1_rank = f7_rank([tuple(int(v) for v in row) for row in heavy_b1_indices], d)
    else:
        heavy_b1_rank = None
    bohr_rank_frac = (heavy_b1_rank / d) if heavy_b1_rank is not None else None

    # L4 and L6 non-principal moments
    l4_np = float(np.sum(abs_np ** 4) / (m ** 4))
    l4_all = float(np.sum(flat_abs ** 4) / (m ** 4))
    sixth_moment = float(np.sum(abs_np ** 6) / (m ** 6))
    collision = float(np.sum(flat_abs ** 4) / ((q ** d) * (m ** 3)))

    # Spectral entropy deficit & IPR per coord
    p_spec = flat_pow[non_dc] / pow_np
    pos = p_spec > 0
    h_spec = float(-np.sum(p_spec[pos] * np.log(p_spec[pos])))
    spec_entropy = float((math.log(q ** d - 1) - h_spec) / d)
    ipr = float(np.sum(p_spec ** 2))
    ipr_per_coord = float(ipr ** (1.0 / d))

    # Fourier L1/L2 concentration per coord
    l1l2 = float((np.sum(abs_np) / math.sqrt(pow_np)) ** (1.0 / d))

    # Size entropy deficit per coord
    size_entropy = float(math.log(q) - math.log(m) / d)

    # 3-consecutive-coset slab max fraction
    slab3_max = 0.0
    pow_nd = pow_xh.copy()
    pow_nd[(0,) * d] = 0.0
    for j in range(d):
        # Sum over all axes except j
        axes = tuple(ax for ax in range(d) if ax != j)
        marg = pow_nd.sum(axis=axes) / pow_np
        for a in range(q):
            win = float(marg[a] + marg[(a + 1) % q] + marg[(a + 2) % q])
            if win > slab3_max:
                slab3_max = win

    # Clique balance: (3^d M^2 - q^d M) / (q^d M^2) = (3/q)^d - 1/M
    clique_balance = float((3.0 / q) ** d - 1.0 / m)

    # Mean pairwise coordinate mutual information (nats)
    if d >= 2:
        pair_mis = []
        for i in range(d):
            vals_i, cnts_i = np.unique(pts[:, i], return_counts=True)
            pi = {int(v): c / m for v, c in zip(vals_i, cnts_i)}
            for j in range(i + 1, d):
                vals_j, cnts_j = np.unique(pts[:, j], return_counts=True)
                pj = {int(v): c / m for v, c in zip(vals_j, cnts_j)}
                pairs, cnts_ij = np.unique(pts[:, [i, j]], axis=0, return_counts=True)
                mi = 0.0
                for (vi, vj), cij in zip(pairs, cnts_ij):
                    pij = cij / m
                    mi += pij * math.log(pij / (pi[int(vi)] * pj[int(vj)]))
                pair_mis.append(mi)
        mean_pair_mi = float(sum(pair_mis) / len(pair_mis))
    else:
        mean_pair_mi = 0.0

    # S3 / S3_abs phase coherence (all modes, S3 = q^{2d} M)
    # By FFT: sum_{a+b+c=0} |xhat(a)| |xhat(b)| |xhat(c)| = (1/q^d) sum_v (ifftn(|xhat|)*q^d)^3
    f_abs = np.fft.ifftn(abs_xh) * (q ** d)
    s3_abs = float(np.sum(np.real(f_abs) ** 3) / (q ** d))
    s3_true = float((q ** (2 * d)) * m)
    # Verify exact S3 identity via FFT of xhat itself
    f_raw = np.fft.ifftn(xhat) * (q ** d)
    s3_check = float(np.sum(np.real(f_raw) ** 3) / (q ** d))
    s3_rel_err = abs(s3_check - s3_true) / s3_true
    phase_eff = float(s3_true / s3_abs)

    # KL divergence of normalized non-DC spectrum vs uniform on Z_q^d \ {0}
    dkl_obs_np = float(math.log(q ** d - 1) - h_spec)

    # Elementary symmetric cosine moments E_q[e_r] check (r=1..d)
    cos1d = np.array([2.0 * math.cos(2.0 * math.pi * k / q) for k in range(q)], dtype=np.float64)
    c_grid = np.stack([cos1d[grids[j]] for j in range(d)], axis=0)  # (d, q, ..., q)
    # Compute e_r via DP across axes
    dp = np.zeros((d + 1,) + (q,) * d, dtype=np.float64)
    dp[0] = 1.0
    for j in range(d):
        cj = c_grid[j]
        for r in range(j + 1, 0, -1):
            dp[r] += cj * dp[r - 1]
    denom = (q ** d) / m - 1.0
    e_max_err = 0.0
    for r in range(1, d + 1):
        obs_er = float(np.sum(p_spec * dp[r].ravel()[non_dc]))
        theo_er = -(math.comb(d, r) * (2.0 ** r)) / denom
        e_max_err = max(e_max_err, abs(obs_er - theo_er))

    return {
        "m": int(m),
        "d": int(d),
        "q": int(q),
        "parseval_ratio": parseval_ratio,
        "s3_identity_rel_err": s3_rel_err,
        "er_identity_max_abs_err": e_max_err,
        "heavy_b1_count": heavy_b1_count,
        "heavy_b1_rank": heavy_b1_rank,
        "l4_all_over_M4": l4_all,
        "dkl_obs_non_dc_nats": dkl_obs_np,
        "b1_mass_nonprincipal": b1_np_frac,
        "metrics": {
            "P3-B0-LEAK": b0_np_frac,
            "P3-B1-SURPLUS": b1_surplus,
            "P3-BOHR-LINF": bohr_linf,
            "P3-BOHR-RANK": bohr_rank_frac,
            "P3-CLIQUE-BALANCE": clique_balance,
            "P3-COLLISION": collision,
            "P3-FOURIER-L1L2": l1l2,
            "P3-HEAVY-MASS": heavy_b1_mass_frac,
            "P3-IPR": ipr_per_coord,
            "P3-L4-ENERGY": l4_np,
            "P3-LOCAL-DECAY-KILL": (3.0 / q) ** d,
            "P3-PAIRMI-KILL": mean_pair_mi,
            "P3-PHASE-KILL": phase_eff,
            "P3-SIXTH-MOMENT": sixth_moment,
            "P3-SIZE-ENTROPY": size_entropy,
            "P3-SLAB3": slab3_max,
            "P3-SPEC-ENTROPY": spec_entropy,
        },
    }


def make_c5_nonlinear_4d() -> np.ndarray:
    pts = []
    for u in range(5):
        shift = (u * u) % 5
        for v in range(5):
            pts.append((u, (2 * u) % 5, (v + shift) % 5, (2 * v) % 5))
    return np.array(pts, dtype=np.int64)


def make_linear_c7_d5_343() -> np.ndarray:
    """Explicit [5,3] linear code over F_7 (M=343) with dual dim 2."""
    G = np.array([[1, 0, 0, 2, 1], [0, 1, 0, 1, 5], [0, 0, 1, 3, 3]], dtype=np.int64)
    pts = []
    for a, b, c in itertools.product(range(7), repeat=3):
        v = (a * G[0] + b * G[1] + c * G[2]) % 7
        pts.append(v)
    return np.array(pts, dtype=np.int64)


def audit_workers_and_inventory() -> dict[str, Any]:
    wl = POD_ROOT / "workers_lead"
    official_workers = []
    errors = []
    for i in range(1, 24):
        name = f"p3-w{i:02d}"
        wdir = wl / name
        if not wdir.is_dir():
            errors.append(f"missing official worker dir: {name}")
            official_workers.append({"name": name, "present": False})
            continue
        files = sorted(f.name for f in wdir.iterdir() if f.is_file())
        has_sub = (wdir / "submission.json").is_file()
        has_out = (wdir / "output.json").is_file()
        has_readme = (wdir / "README.md").is_file() and (wdir / "README.md").stat().st_size > 0
        py_files = [f for f in files if f.endswith(".py")]
        sub = None
        sub_issues = []
        if has_sub:
            sub = json.loads((wdir / "submission.json").read_text(encoding="utf-8"))
            if sub.get("agent") != name:
                sub_issues.append(f"agent={sub.get('agent')} != {name}")
            if sub.get("pod") != "pod3_globald":
                sub_issues.append(f"pod={sub.get('pod')}")
            if sub.get("status") not in VALID_STATUSES:
                sub_issues.append(f"invalid status={sub.get('status')}")
            cbc = sub.get("closed_bucket_check") or {}
            cb = cbc.get("closest_buckets")
            if not (isinstance(cb, list) and len(cb) > 0 and all(isinstance(x, int) and 1 <= x <= 28 for x in cb)):
                sub_issues.append(f"bad closest_buckets={cb}")
            if not (isinstance(cbc.get("why_not_closed"), str) and len(cbc["why_not_closed"].strip()) >= 40):
                sub_issues.append("short why_not_closed")
        else:
            sub_issues.append("missing submission.json")
        out_ok = False
        if has_out:
            try:
                json.loads((wdir / "output.json").read_text(encoding="utf-8"))
                out_ok = True
            except Exception as exc:
                sub_issues.append(f"bad output.json: {exc}")
        if not has_readme:
            sub_issues.append("missing/empty README.md")
        if not py_files:
            sub_issues.append("no .py script")
        if sub_issues:
            errors.append(f"{name}: {sub_issues}")
        official_workers.append({
            "name": name,
            "present": True,
            "status": sub.get("status") if sub else None,
            "subteam": sub.get("subteam") if sub else None,
            "is_candidate": sub.get("is_candidate") if sub else None,
            "gate_passed": sub.get("gate_passed") if sub else None,
            "closest_buckets": (sub.get("closed_bucket_check") or {}).get("closest_buckets") if sub else None,
            "py_scripts": py_files,
            "has_output_json": out_ok,
            "has_readme": has_readme,
            "schema_issues": sub_issues,
        })

    # Unquarantined top-level p3_w* backup dirs
    top_level = []
    for p in sorted(POD_ROOT.glob("p3_w*")):
        if not p.is_dir():
            continue
        sub = json.loads((p / "submission.json").read_text(encoding="utf-8")) if (p / "submission.json").is_file() else {}
        gr = json.loads((p / "gate_result.json").read_text(encoding="utf-8")) if (p / "gate_result.json").is_file() else None
        top_level.append({
            "name": p.name,
            "status": sub.get("status"),
            "is_candidate": sub.get("is_candidate"),
            "gate_passed_submission": sub.get("gate_passed"),
            "has_manifest": (p / "manifest.json").is_file(),
            "stored_gate_version": gr.get("gate_version") if gr else None,
            "stored_gate_passed": gr.get("passed") if gr else None,
            "stored_gate_failed": gr.get("failed_checks") if gr else None,
        })

    qb = POD_ROOT / "quarantine_backup"
    qb_entries = sorted(p.name for p in qb.iterdir()) if qb.is_dir() else []

    return {
        "official_worker_count": sum(1 for w in official_workers if w.get("present")),
        "official_workers_schema_clean": sum(1 for w in official_workers if w.get("present") and not w.get("schema_issues")),
        "official_errors": errors,
        "official_workers": official_workers,
        "unquarantined_top_level_backup_dirs": top_level,
        "quarantine_backup_entries": qb_entries,
        "quarantine_backup_count": len(qb_entries),
    }


def rerun_verifier_all() -> dict[str, Any]:
    RERUN_DIR.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"

    def run_one(tag: str, manifest_path: pathlib.Path, stored_gr_path: pathlib.Path) -> dict[str, Any]:
        out_path = RERUN_DIR / f"{tag}.json"
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, "-B", "-W", "error", str(VERIFIER), "--manifest", str(manifest_path), "--json-out", str(out_path)],
            env=env,
            capture_output=True,
            text=True,
            timeout=90,
            check=False,
        )
        dt = time.monotonic() - t0
        rerun = json.loads(out_path.read_text(encoding="utf-8"))
        stored = json.loads(stored_gr_path.read_text(encoding="utf-8")) if stored_gr_path.is_file() else {}
        return {
            "tag": tag,
            "candidate_id": rerun.get("candidate_id"),
            "exit_code": proc.returncode,
            "wall_seconds": round(dt, 3),
            "stored_gate_version": stored.get("gate_version"),
            "stored_passed": stored.get("passed"),
            "stored_failed": stored.get("failed_checks"),
            "rerun_gate_version": rerun.get("gate_version"),
            "rerun_passed": rerun.get("passed"),
            "rerun_failed": rerun.get("failed_checks"),
            "rerun_runtime_seconds": (rerun.get("run") or {}).get("runtime_seconds"),
            "passed_agrees": stored.get("passed") == rerun.get("passed"),
            "failed_agrees": stored.get("failed_checks") == rerun.get("failed_checks"),
            "values": (rerun.get("raw_output") or {}).get("values"),
            "metric_name": (rerun.get("raw_output") or {}).get("metric_name"),
        }

    official = []
    for cdir in sorted((POD_ROOT / "candidates_lead").iterdir()):
        if not cdir.is_dir():
            continue
        official.append(run_one(f"official_{cdir.name}", cdir / "manifest.json", cdir / "gate_result.json"))

    unrostered = []
    for name in ("p3_w21", "p3_w22", "p3_w23"):
        udir = POD_ROOT / name
        if (udir / "manifest.json").is_file():
            unrostered.append(run_one(f"unrostered_{name}", udir / "manifest.json", udir / "gate_result.json"))

    return {
        "official_count": len(official),
        "official_passed_count": sum(1 for r in official if r["rerun_passed"]),
        "official_failed_count": sum(1 for r in official if not r["rerun_passed"]),
        "official_all_agree_with_stored": all(r["passed_agrees"] and r["failed_agrees"] for r in official),
        "official_results": official,
        "unrostered_results": unrostered,
    }


def verify_p3_w23_all_coords() -> dict[str, Any]:
    """Independently verify unrostered p3_w23's lambda_raw dual bound over ALL 7^d coords."""
    w23_out = json.loads((POD_ROOT / "p3_w23/output.json").read_text(encoding="utf-8"))
    c7_diag = w23_out["diagnostics"]["c7_at_vartheta"]
    c5_diag = w23_out["diagnostics"]["c5_at_sqrt5_calibration"]
    results = {}
    mu_b0 = 4.0 * math.cos(math.pi / 7.0) / 5.0
    for d in (4, 5, 6, 7):
        info = c7_diag[f"d{d}"]
        lam = np.array(info["lambda_raw"], dtype=np.float64)
        # Enumerate ALL 7^d coordinates directly (no orbit compression!)
        grids = np.indices((7,) * d, dtype=np.int8)
        b_mask = np.any((grids == 3) | (grids == 4), axis=0)  # B>=1
        n_b1 = int(b_mask.sum())
        assert n_b1 == 7 ** d - 5 ** d
        cos1d = np.array([2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
        # Extract coordinate values only on B>=1 to save memory
        coords_cos = np.stack([cos1d[grids[j][b_mask]] for j in range(d)], axis=0)  # (d, n_b1)
        dp = np.zeros((d + 1, n_b1), dtype=np.float64)
        dp[0] = 1.0
        for j in range(d):
            cj = coords_cos[j]
            for r in range(j + 1, 0, -1):
                dp[r] += cj * dp[r - 1]
        denom = (7.0 / VARTHETA_C7) ** d - 1.0
        targets = np.array([-(math.comb(d, r) * (2.0 ** r)) / denom for r in range(1, d + 1)], dtype=np.float64)
        exponent = lam @ (dp[1:] - targets[:, None])
        zm = float(exponent.max())
        log_z = zm + math.log(float(np.exp(exponent - zm).sum())) - math.log(n_b1)
        dkl_direct = -log_z

        # Compare e_1-only Gaussian mean-shift approximation on B>=1
        e1_vals = dp[1]
        mu_e1 = float(e1_vals.mean())
        var_e1 = float(e1_vals.var())
        mu_e1_exact = -d * mu_b0 * (5 ** d) / (7 ** d - 5 ** d)
        kl_e1_gauss = 0.5 * ((targets[0] - mu_e1) ** 2) / var_e1

        results[f"d{d}"] = {
            "n_b1": n_b1,
            "dkl_direct_all_coords": dkl_direct,
            "dkl_reported_w23": info["dkl_dual_certified_nats"],
            "abs_diff": abs(dkl_direct - info["dkl_dual_certified_nats"]),
            "baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
            "ratio_to_baseline": dkl_direct / ((3.0 / 7.0) ** d),
            "c5_at_sqrt5_dkl": c5_diag[f"d{d}"]["dkl_dual_certified_nats"],
            "c5_local_2_over_5_pow_d": (2.0 / 5.0) ** d,
            "vartheta_pow_d": VARTHETA_C7 ** d,
            "vartheta_pow_d_is_integer": abs(VARTHETA_C7 ** d - round(VARTHETA_C7 ** d)) < 1e-6,
            "e1_mean_B1": mu_e1,
            "e1_mean_B1_formula": mu_e1_exact,
            "e1_var_B1": var_e1,
            "e1_target": float(targets[0]),
            "e1_only_gaussian_kl_approx": kl_e1_gauss,
            "twentyfive_over_49_pow_d": (25.0 / 49.0) ** d,
            "max_q_over_fourier_cap": info["max_q_over_fourier_cap"],
        }
    return results


def verify_p3_w22_envelope() -> dict[str, Any]:
    getcontext().prec = 100
    # Compute cos(pi/7) to high precision via Newton on 8x^3 - 4x^2 - 4x + 1 = 0
    x = Decimal("0.9")
    for _ in range(25):
        f = 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
        fp = 24 * x ** 2 - 8 * x - 4
        x = x - f / fp
    th = Decimal(7) * x / (Decimal(1) + x)
    out = {}
    for d in (4, 5, 6, 7):
        td = th ** d
        fl = int(td)
        r = td - Decimal(fl)
        conc = (r * (Decimal(1) - r)) / td
        rnd = r / (Decimal(2) * td)
        env = max(conc, rnd)
        base = float(Fraction(3, 7) ** d)
        out[f"d{d}"] = {
            "floor_vartheta_pow_d": fl,
            "frac_r_d": float(r),
            "concavity_defect": float(conc),
            "rounding_defect": float(rnd),
            "envelope": float(env),
            "baseline_3_over_7_pow_d": base,
            "beats_baseline": float(env) > base,
        }
    return out


def main() -> int:
    t_start = time.monotonic()
    # 1. Worker inventory & schema audit
    inv = audit_workers_and_inventory()

    # 2. Fresh v7 verifier reruns
    reruns = rerun_verifier_all()

    # 3. Exact code checks + metric recomputation (stage12/25, stage22, C5, [5,3] linear code)
    s12_results = {}
    s12_sets = {}
    for name, q_m_d_path in [(n, (d, m, p)) for n, d, m, p in STAGE12_CODES]:
        d, m, path = q_m_d_path
        pts = load_points(path)
        s12_sets[name] = {tuple(int(v) for v in row) for row in pts}
        indep = exact_independence_check(pts, 7)
        met = compute_all_metrics(pts, 7)
        s12_results[name] = {"path": path, "independence": indep, **met}

    # Check consistency against official candidates_lead/*/output.json (min over stage12 codes at d)
    cand_cross_check = {}
    for cdir in sorted((POD_ROOT / "candidates_lead").iterdir()):
        if not cdir.is_dir():
            continue
        cid = cdir.name
        cout = json.loads((cdir / "output.json").read_text(encoding="utf-8"))
        cvals = cout["values"]
        recomp = {}
        diffs = {}
        for d in (4, 5, 6, 7):
            codes_d = [k for k, v in s12_results.items() if v["d"] == d]
            mval = min(s12_results[k]["metrics"][cid] for k in codes_d)
            recomp[f"d{d}"] = mval
            diffs[f"d{d}"] = abs(mval - float(cvals[f"d{d}"]))
        cand_cross_check[cid] = {
            "reported": cvals,
            "recomputed_stage12": recomp,
            "abs_diff": diffs,
            "max_abs_diff": max(diffs.values()),
        }

    # Stage 22 codes (compare sets and metrics against stage12/25)
    s22_results = {}
    s22_mins = {}
    for name, d, m, path in STAGE22_CODES:
        pts = load_points(path)
        pset = {tuple(int(v) for v in row) for row in pts}
        indep = exact_independence_check(pts, 7)
        met = compute_all_metrics(pts, 7)
        s22_results[name] = {
            "path": path,
            "equal_to_stage12": pset == s12_sets[name],
            "intersection_with_stage12": len(pset & s12_sets[name]),
            "independence": indep,
            **met,
        }
    for cid in sorted(cand_cross_check.keys()):
        s22_mins[cid] = {
            f"d{d}": min(s22_results[k]["metrics"][cid] for k, v in s22_results.items() if v["d"] == d)
            for d in (4, 5, 6, 7)
        }

    # C5 controls
    c5_codes = {
        "C5_d1_M2": np.array([[0], [2]], dtype=np.int64),
        "C5_d2_M5": np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64),
        "C5_d4_keyed_flat_M25": make_c5_nonlinear_4d(),
    }
    c5_results = {}
    for cname, pts in c5_codes.items():
        c5_results[cname] = {
            "independence": exact_independence_check(pts, 5),
            **compute_all_metrics(pts, 5),
        }

    # [5,3] linear code counterexample in C7^5 (M=343)
    lin5 = make_linear_c7_d5_343()
    lin5_res = {
        "independence": exact_independence_check(lin5, 7),
        **compute_all_metrics(lin5, 7),
        "ratio_to_d5_record_367": 343.0 / 367.0,
    }

    # Independent verification of unrostered p3_w23 and p3_w22
    w23_check = verify_p3_w23_all_coords()
    w22_check = verify_p3_w22_envelope()

    # Check worker submission vs candidate gate_result consistency
    cand_by_id = {r["candidate_id"]: r for r in reruns["official_results"]}
    worker_to_cand = {
        "p3-w04": "P3-BOHR-LINF",
        "p3-w05": "P3-L4-ENERGY",
        "p3-w06": "P3-B1-SURPLUS",
        "p3-w07": "P3-SPEC-ENTROPY",
        "p3-w08": "P3-CLIQUE-BALANCE",
        "p3-w09": "P3-SIXTH-MOMENT",
        "p3-w10": "P3-BOHR-RANK",
        "p3-w11": "P3-SLAB3",
        "p3-w13": "P3-SIZE-ENTROPY",
        "p3-w14": "P3-LOCAL-DECAY-KILL",
        "p3-w15": "P3-PHASE-KILL",
        "p3-w16": "P3-B0-LEAK",
        "p3-w17": "P3-FOURIER-L1L2",
        "p3-w18": "P3-PAIRMI-KILL",
        "p3-w19": "P3-HEAVY-MASS",
        "p3-w21": "P3-IPR",
        "p3-w22": "P3-COLLISION",
    }
    w_cand_sync = {}
    for wname, cid in worker_to_cand.items():
        wrec = next(w for w in inv["official_workers"] if w["name"] == wname)
        crec = cand_by_id[cid]
        w_cand_sync[wname] = {
            "candidate_id": cid,
            "worker_gate_passed": wrec["gate_passed"],
            "rerun_gate_passed": crec["rerun_gate_passed"],
            "agrees": wrec["gate_passed"] == crec["rerun_gate_passed"],
        }

    # Check POD3_DEFINITIONS.md vs POD_REPORT.md L4 discrepancy
    l4_discrepancy = {
        k: {
            "l4_nonprincipal_over_M4": v["metrics"]["P3-L4-ENERGY"],
            "l4_all_modes_over_M4": v["l4_all_over_M4"],
            "difference": v["l4_all_over_M4"] - v["metrics"]["P3-L4-ENERGY"],
        }
        for k, v in s12_results.items()
    }

    # Classification ledger: certified all-7^d-coordinate bound vs empirical vs tautological vs killed
    classification = {
        "P3-B0-LEAK": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Measured on 5 fixed codes only; decays toward 0; exact certified B0 floor given M is below (3/7)^d (Bucket 22)."},
        "P3-B1-SURPLUS": {"official": True, "gate_v7": False, "certified_all_7d_bound": False, "class": "killed_gate_fail", "note": "Negative at d=7 (-0.065127 M3670, -0.023757 M3686); fails d=7 gate (Bucket 18)."},
        "P3-BOHR-LINF": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Measured on 5 fixed codes only; refuted universally by flat codes (Bucket 18 / map R2: d=4 M=103 gives 0.3479, d=7 M=2746 gives 0.1491)."},
        "P3-BOHR-RANK": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "counterexample_refuted_universal_claim", "note": "Saturates at 1.0 on 5 records, but exact [5,3] linear code in C7^5 (M=343 = 93.46% of 367) has heavy b=1 F7-rank = 2/5 = 0.40 (also map R1)."},
        "P3-CLIQUE-BALANCE": {"official": True, "gate_v7": False, "certified_all_7d_bound": False, "class": "killed_gate_fail_tautology", "note": "Algebraically identical to (3/7)^d - 1/M < (3/7)^d; fails d=5,6,7 (Buckets 12/19/26/27)."},
        "P3-COLLISION": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "E_add/M^3 measured on 5 fixed codes; Bucket 12 shows sharpest universal L4 CS LB is vacuous (<1); drops from 0.198 (d4) to 0.037 (d7), and stage22 d6_1109 drops further to 0.0274."},
        "P3-FOURIER-L1L2": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "tautological_trivial_lower_bound", "note": "Unweighted (sum|xhat|/sqrt(sum|xhat|^2))^{1/d} >= 1 trivially (and maximized on flat uniform spectra, achieving ~7^(1/2)=2.646 per coord!)."},
        "P3-HEAVY-MASS": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Drops steeply 0.412 -> 0.291 -> 0.079 -> 0.056 across d=4..7; fails on flat/low-rank codes (Bucket 18 / map R2)."},
        "P3-IPR": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Monotone rescaling of fourth-moment additive energy (Bucket 12); measured on 5 fixed codes only; C5^4 keyed-flat gives 0.3037 (same scale as C7!)."},
        "P3-L4-ENERGY": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Non-monotone empirical L4 ratio on 5 fixed codes; stage22 d6_1109 gives 2.337 vs stage12 3.287; Bucket 12."},
        "P3-LOCAL-DECAY-KILL": {"official": True, "gate_v7": False, "certified_all_7d_bound": True, "class": "killed_negative_control", "note": "Exact negative control equal to (3/7)^d (excess 0); fails d=5,6,7 (Bucket 27)."},
        "P3-PAIRMI-KILL": {"official": True, "gate_v7": False, "certified_all_7d_bound": False, "class": "killed_gate_fail", "note": "Fails d=5 gate (0.005476 < 0.014458) (Bucket 7)."},
        "P3-PHASE-KILL": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "killed_bucket22_duplicate", "note": "Worker status='killed' (Bucket 22 duplicate); passes weak v7 gate numerically because S3/S3_abs > (3/7)^d on 5 fixed codes (stage22 d6_1109 drops to 0.0827)."},
        "P3-SIXTH-MOMENT": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Empirical L6 moment on 5 fixed codes; non-monotone (stage22 d6_1109 drops sharply); no universal LB proved."},
        "P3-SIZE-ENTROPY": {"official": True, "gate_v7": True, "certified_all_7d_bound": True, "class": "tautological_trivial_lower_bound", "note": "For ANY independent set |I| <= vartheta(C7)^d, (1/d)log(7^d/|I|) >= log(7/vartheta) = 0.74667755 trivially (restates vartheta(C7) < 7; C5 gives log(sqrt(5)) = 0.804719!)."},
        "P3-SLAB3": {"official": True, "gate_v7": True, "certified_all_7d_bound": True, "class": "tautological_trivial_lower_bound", "note": "By pigeonhole over 7 cyclic 3-windows, max 3-window mass >= 3/7 = 0.42857143 for EVERY nonzero function on Z_7^d! Zero graph dependence."},
        "P3-SPEC-ENTROPY": {"official": True, "gate_v7": True, "certified_all_7d_bound": False, "class": "empirical_record_code_diagnostic", "note": "Measured on 5 fixed codes only; note C5^4 keyed-flat gives 0.4792 (higher than C7 d=4..7!); no universal non-trivial lower bound proved."},
        "UNROSTERED:P3-W23-EDGE-SHELL-GIBBS-KL": {"official": False, "gate_v7": True, "certified_all_7d_bound": True, "class": "certified_necessary_condition_not_theta_obstruction", "note": "Unrostered top-level backup artifact (excluded from official 24 roster). Dual-certified all-7^d D_KL(q||u_{B>=1}) lower bound assuming |I|=vartheta^d (irrational for finite d, so hypothesis is vacuous for literal finite 0-1 sets; float64 exp/log not interval-certified). Beats (3/7)^d purely via B>=1 e_1 mean shift -> Omega(d*(25/49)^d) vs (21/49)^d; ALSO positive on tight C5@sqrt(5), q* is flat (max q*/cap=0.0298->0.0032), and dual to degree-2 edge-zero equations (Bucket 25). Does NOT prove Theta(C7) < vartheta(C7)."},
        "UNROSTERED:p3_w21_dichotomy_gap": {"official": False, "gate_v7": False, "certified_all_7d_bound": True, "class": "killed_gate_fail", "note": "Exact Delsarte LP Bohr+flat dichotomy gap equals 0.0 for all d=1..7."},
        "UNROSTERED:p3_w22_booleanity_envelope": {"official": False, "gate_v7": False, "certified_all_7d_bound": True, "class": "killed_gate_fail", "note": "Exact certified all-7^d defect max(r_d(1-r_d)/th^d, r_d/(2 th^d)) is 12.3x..92.7x below (3/7)^d at d=5,6,7."},
    }

    output = {
        "audit_agent": "p3_lead",
        "pod": "pod3_globald",
        "verifier_version_current": "2026-12-20-v7",
        "runtime_seconds": round(time.monotonic() - t_start, 3),
        "inventory": inv,
        "worker_candidate_gate_sync": w_cand_sync,
        "all_worker_cand_sync_ok": all(v["agrees"] for v in w_cand_sync.values()),
        "verifier_reruns": reruns,
        "stage12_codes": s12_results,
        "candidate_output_cross_check": cand_cross_check,
        "stage22_codes": s22_results,
        "stage22_candidate_mins": s22_mins,
        "c5_calibration": c5_results,
        "linear_c7_d5_343_counterexample": lin5_res,
        "p3_w23_independent_all_coords_check": w23_check,
        "p3_w22_envelope_check": w22_check,
        "l4_normalization_discrepancy": l4_discrepancy,
        "classification": classification,
        "headline_verdict": {
            "official_workers_complete": f"{inv['official_workers_schema_clean']}/23",
            "official_candidates_total": reruns["official_count"],
            "official_candidates_gate_v7_passed": reruns["official_passed_count"],
            "official_candidates_gate_v7_failed": reruns["official_failed_count"],
            "official_nontrivial_certified_all_7d_bounds_beating_3_7_d": 0,
            "official_trivial_all_7d_bounds_beating_3_7_d": ["P3-SIZE-ENTROPY", "P3-SLAB3", "P3-FOURIER-L1L2"],
            "official_theta_c7_bounds": 0,
            "unrostered_nontrivial_certified_all_7d_bounds_beating_3_7_d": [
                "P3-W23-EDGE-SHELL-GIBBS-KL (necessary KL condition at irrational |I|=vartheta^d; NOT a Theta(C7) obstruction)"
            ],
            "unrostered_theta_c7_bounds": 0,
        },
    }
    print(json.dumps(output, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
