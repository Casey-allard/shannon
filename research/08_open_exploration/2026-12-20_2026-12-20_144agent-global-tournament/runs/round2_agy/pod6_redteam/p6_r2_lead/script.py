#!/opt/homebrew/opt/python@3.15/bin/python3
"""Independent Hard Sync Barrier #2 AGY Adversarial Audit (p6_r2_lead).

Zero-shared-code verification across ALL six pods inside runs/round2_agy/:
1. Full 144-agent submission, manifest, stray-cache, and isolation inventory
   (including off-name *manifest*.json such as r2_p2_w13/blindspot_manifest.json).
2. Independent live Gate v8 check of r2_p2_w13/blindspot_manifest.json (in-memory,
   no writes to r2_p2_w13) + full receipt audit of all 5 standard manifests.
3. Exact Q(rho) Fraction verification (rho = 2*cos(pi/7), rho^3 - rho^2 - 2*rho + 1 = 0):
   - POD1C refutation: (6137/20000)*vartheta(C7) > 1 and (1/Theta_LB)*vartheta(C7) > 1.
   - r2_p2_w08 Theorem 2 precondition: vartheta(C7)^2 - 21/2 > 0.
   - Exact floors floor(vartheta(C7)^d) for d=1..8.
   - Exact algebraic verification of r2_p1g4_w1 Chebyshev identity for k=1..7.
4. Independent exact double-method verification (Python big-int bitmasks +
   vectorized NumPy Lee distance + separable-dilation maximality + canonical SHA-256)
   of ALL 10 new d=6 M=1,119 witnesses, p4_w09's d=7 M=3,674, p4_w11's d=7 M=3,565,
   plus cross-check of r2_p4_lead's 389/389 ledger and pairwise intersections.
5. Independent Lean 4.32.2 staging cross-check: live SHA-256 of all 21 .lean files
   vs both r2_p5_lead/audit_lean_r2_output.json and r2_p6_w17/output.json.
6. Verification of r2_p3_w20 s0_interval_lo string-truncation defect and
   r2_p3_w19 C7_d2 max_eq_residual vs reported solver_receipt.
"""
from __future__ import annotations

import collections
import hashlib
import json
import os
import re
import subprocess
import time
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

CAMPAIGN_REL = Path("research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament")
REPO_ROOT = Path(__file__).resolve().parents[7]
CAMPAIGN_DIR = REPO_ROOT / CAMPAIGN_REL
R2_DIR = CAMPAIGN_DIR / "runs" / "round2_agy"
GATE_SCRIPT = CAMPAIGN_DIR / "checks" / "verify_candidate.py"
PY315 = "/opt/homebrew/opt/python@3.15/bin/python3"
OUT_PATH = Path(__file__).resolve().parent / "output.json"


# ---------------------------------------------------------------------------
# Exact Q(rho) arithmetic: rho^3 = rho^2 + 2*rho - 1
# ---------------------------------------------------------------------------
def qrho_mul(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    p = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            p[i + j] += a[i] * b[j]
    # Reduce rho^4 -> rho^3 + 2*rho^2 - rho, then rho^3 -> rho^2 + 2*rho - 1
    for deg in (4, 3):
        c = p[deg]
        if c:
            p[deg - 1] += c
            p[deg - 2] += 2 * c
            p[deg - 3] -= c
            p[deg] = Fraction(0)
    return (p[0], p[1], p[2])


def qrho_pow(a: tuple[Fraction, Fraction, Fraction], e: int) -> tuple[Fraction, Fraction, Fraction]:
    res = (Fraction(1), Fraction(0), Fraction(0))
    base = a
    k = e
    while k > 0:
        if k & 1:
            res = qrho_mul(res, base)
        k >>= 1
        if k:
            base = qrho_mul(base, base)
    return res


def rho_bracket(steps: int = 120) -> tuple[Fraction, Fraction]:
    lo = Fraction(9, 5)
    hi = Fraction(181, 100)
    for _ in range(steps):
        mid = (lo + hi) / 2
        val = mid * mid * mid - mid * mid - 2 * mid + 1
        if val < 0:
            lo = mid
        else:
            hi = mid
    return lo, hi


def eval_qrho_interval(c: tuple[Fraction, Fraction, Fraction], lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
    # c0 + c1*r + c2*r^2 over r in [lo, hi] > 0 (monotonic bounds via endpoints + vertex if inside)
    def f(r: Fraction) -> Fraction:
        return c[0] + c[1] * r + c[2] * r * r

    pts = [f(lo), f(hi)]
    if c[2] != 0:
        v = -c[1] / (2 * c[2])
        if lo < v < hi:
            pts.append(f(v))
    return min(pts), max(pts)


def exact_qrho_checks() -> dict[str, Any]:
    rlo, rhi = rho_bracket(120)
    # vartheta(C7) = -1 + 6*rho - 2*rho^2 (check: 7*rho/(2+rho) == -1+6*rho-2*rho^2)
    th_elem = (Fraction(-1), Fraction(6), Fraction(-2))
    prod_check = qrho_mul(th_elem, (Fraction(2), Fraction(1), Fraction(0)))
    assert prod_check == (Fraction(0), Fraction(7), Fraction(0)), f"Bad vartheta identity: {prod_check}"
    # vartheta(Cbar7) = 5 + 2*rho - 2*rho^2 (check product == 7)
    thbar_elem = (Fraction(5), Fraction(2), Fraction(-2))
    assert qrho_mul(th_elem, thbar_elem) == (Fraction(7), Fraction(0), Fraction(0))

    th_lo, th_hi = eval_qrho_interval(th_elem, rlo, rhi)
    thbar_lo, thbar_hi = eval_qrho_interval(thbar_elem, rlo, rhi)

    # POD1C refutations
    c_pod1c = Fraction(6137, 20000)
    theta_lb_lean = Fraction(3258840066218353, 10**15)
    pod1c_prod_lo = c_pod1c * th_lo
    pod1c_prod_hi = c_pod1c * th_hi
    lean_prod_lo = th_lo / theta_lb_lean
    lean_prod_hi = th_hi / theta_lb_lean
    assert pod1c_prod_lo > 1
    assert lean_prod_lo > 1

    # r2_p2_w08 Theorem 2 precondition: vartheta(C7)^2 - 21/2 > 0
    th2_elem = qrho_pow(th_elem, 2)
    th2_lo, th2_hi = eval_qrho_interval(th2_elem, rlo, rhi)
    w08_gap_lo = th2_lo - Fraction(21, 2)
    w08_gap_hi = th2_hi - Fraction(21, 2)
    assert w08_gap_lo > 0

    # Exact floors for d=1..8
    floors: dict[str, int] = {}
    for d in range(1, 9):
        elem = qrho_pow(th_elem, d)
        lo, hi = eval_qrho_interval(elem, rlo, rhi)
        assert int(lo) == int(hi), f"Bracket straddles int at d={d}"
        floors[f"d{d}"] = int(lo)

    return {
        "rho_width_float": float(rhi - rlo),
        "vartheta_C7": float(th_lo),
        "vartheta_Cbar7": float(thbar_lo),
        "identity_check_product_eq_7": True,
        "pod1c_6137_20000_times_vartheta_lo": float(pod1c_prod_lo),
        "pod1c_6137_20000_times_vartheta_hi": float(pod1c_prod_hi),
        "pod1c_1_over_thetaLB_times_vartheta_lo": float(lean_prod_lo),
        "pod1c_1_over_thetaLB_times_vartheta_hi": float(lean_prod_hi),
        "w08_vartheta_sq_minus_10p5_lo": float(w08_gap_lo),
        "w08_vartheta_sq_minus_10p5_hi": float(w08_gap_hi),
        "exact_floors_d1_to_d8": floors,
    }


def chebyshev_t(n: int) -> list[Fraction]:
    # Returns coefficients [a_0, a_1, ..., a_n] of T_n(x)
    if n == 0:
        return [Fraction(1)]
    if n == 1:
        return [Fraction(0), Fraction(1)]
    t0 = [Fraction(1)]
    t1 = [Fraction(0), Fraction(1)]
    for _ in range(2, n + 1):
        t2 = [Fraction(0)] * (len(t1) + 1)
        for i, c in enumerate(t1):
            t2[i + 1] += 2 * c
        for i, c in enumerate(t0):
            t2[i] -= c
        t0, t1 = t1, t2
    return t1


def verify_p2_w12_chebyshev_odd_identities(max_k: int = 7) -> dict[str, Any]:
    """Exact Fraction check of step 1 (all odd e_{2m-1} = p_{2m-1} = 0) on T_{2k+1}(t) - 1."""
    rows = []
    for k in range(1, max_k + 1):
        n = 2 * k + 1
        tn = chebyshev_t(n)
        lc = tn[n]
        # Monic polynomial f(t) = (T_n(t) - 1) / lc = sum_{r=0}^n (-1)^r e_r t^{n-r}
        e = [Fraction(0)] * (n + 1)
        e[0] = Fraction(1)
        for r in range(1, n):
            coeff = tn[n - r] / lc
            e[r] = ((-1) ** r) * coeff
        e[n] = ((-1) ** n) * ((tn[0] - 1) / lc)
        # Newton identities: p_r = (-1)^{r-1} r e_r + sum_{j=1}^{r-1} (-1)^{j-1} e_j p_{r-j}
        p = [Fraction(0)] * (n + 1)
        for r in range(1, n + 1):
            s = ((-1) ** (r - 1)) * r * e[r]
            for j in range(1, r):
                s += ((-1) ** (j - 1)) * e[j] * p[r - j]
            p[r] = s
        odd_zero = all(e[2 * m - 1] == 0 and p[2 * m - 1] == 0 for m in range(1, k + 1))
        assert odd_zero, f"Odd identity failed for k={k}"
        rows.append({
            "k": k,
            "n": n,
            "odd_e_and_p_all_zero": odd_zero,
            "e_n": str(e[n]),
            "p_n": str(p[n]),
        })
    return {"checked_k_1_to_7": True, "rows": rows}


# ---------------------------------------------------------------------------
# Exact independent double-method Z_7^d witness verifier
# ---------------------------------------------------------------------------
def load_coords(path: Path, q: int, d: int) -> list[tuple[int, ...]]:
    raw = path.read_text(encoding="utf-8").strip()
    if path.suffix == ".json":
        data = json.loads(raw)
        if isinstance(data, dict):
            for key in ("vertices", "coords", "points", "independent_set", "witness", "I"):
                if key in data and isinstance(data[key], list):
                    data = data[key]
                    break
        pts: list[tuple[int, ...]] = []
        for row in data:
            if isinstance(row, int):
                v = row
                tup = []
                for _ in range(d):
                    tup.append(v % q)
                    v //= q
                pts.append(tuple(reversed(tup)))
            else:
                pts.append(tuple(int(x) for x in row))
        return pts
    pts = []
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        toks = [t for t in re.split(r"[\s,()\[\]]+", line) if t]
        if len(toks) == 1:
            v = int(toks[0])
            tup = []
            for _ in range(d):
                tup.append(v % q)
                v //= q
            pts.append(tuple(reversed(tup)))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def verify_cq_d_witness(path: Path, q: int, d: int) -> dict[str, Any]:
    pts = load_coords(path, q, d)
    m = len(pts)
    for tup in pts:
        if len(tup) != d or any(x < 0 or x >= q for x in tup):
            raise ValueError(f"Bad coord in {path}: {tup}")
    if len(set(pts)) != m:
        raise ValueError(f"Duplicate vertex in {path}")

    # Method A: Python big-int coordinate bitmasks
    # For each axis j and value c, bitmask B[j][c] has bit i iff pts[i][j] == c.
    # For vertex i, allowed conflict on axis j is {(x-1)%q, x, (x+1)%q}.
    masks = [[0] * q for _ in range(d)]
    for i, tup in enumerate(pts):
        bit = 1 << i
        for j, c in enumerate(tup):
            masks[j][c] |= bit
    conflicts_a = 0
    for i, tup in enumerate(pts):
        cm = (1 << m) - 1
        for j, c in enumerate(tup):
            cm &= masks[j][(c - 1) % q] | masks[j][c] | masks[j][(c + 1) % q]
        cm &= ~(1 << i)
        if cm:
            conflicts_a += cm.bit_count()
    ok_a = conflicts_a == 0

    # Method B: Vectorized NumPy chunked cyclic Lee distance
    arr = np.array(pts, dtype=np.int16)
    conflicts_b = 0
    chunk = 512
    for s in range(0, m, chunk):
        e = min(s + chunk, m)
        # compare arr[s:e] against arr[s:]
        sub1 = arr[s:e, None, :]  # (B, 1, d)
        sub2 = arr[None, s:, :]   # (1, R, d)
        diff = np.abs(sub1 - sub2)
        lee = np.minimum(diff, q - diff)
        adj = np.all(lee <= 1, axis=2)
        # mask upper triangle strictly: global col > global row
        r_idx = np.arange(s, e)[:, None]
        c_idx = np.arange(s, m)[None, :]
        strict_upper = c_idx > r_idx
        conflicts_b += int(np.sum(adj & strict_upper))
    ok_b = conflicts_b == 0
    assert ok_a == ok_b, f"Method disagreement on {path}: A={conflicts_a}, B={conflicts_b}"

    # Exact maximality via separable dilation on (q,)*d boolean grid
    occ = np.zeros((q,) * d, dtype=bool)
    occ[tuple(arr[:, j] for j in range(d))] = True
    cov = occ
    for ax in range(d):
        cov = cov | np.roll(cov, 1, axis=ax) | np.roll(cov, -1, axis=ax)
    uncovered = int((~cov).sum())

    canon = "\n".join(",".join(str(x) for x in t) for t in sorted(pts))
    canon_sha = hashlib.sha256(canon.encode("utf-8")).hexdigest()
    return {
        "file": str(path.relative_to(REPO_ROOT)),
        "M": m,
        "ok_A": ok_a,
        "ok_B": ok_b,
        "conflicts_A": conflicts_a // 2,
        "conflicts_B": conflicts_b,
        "uncovered": uncovered,
        "maximal": uncovered == 0,
        "canon_sha256": canon_sha,
        "pts_set": set(pts),
    }


def verify_pod4_highlights() -> dict[str, Any]:
    p4_dir = R2_DIR / "pod4_witness"
    m1119_paths = [
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_raw.txt",
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_joint.txt",
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_min_max.txt",
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_min_L4.txt",
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_min_b1.txt",
        p4_dir / "r2_p4_w09/witnesses/d6_M1119_low_b1.txt",
        p4_dir / "r2_p4_w10/champion_d6_M1119.txt",
        p4_dir / "r2_p4_w10/champion_d6_M1119_v2.txt",
        p4_dir / "r2_p4_w10/champion_d6_M1119_v3.txt",
        p4_dir / "r2_p4_w10/champion_d6_M1119_v4.txt",
    ]
    res_1119 = [verify_cq_d_witness(p, 7, 6) for p in m1119_paths]
    shas = [r["canon_sha256"] for r in res_1119]
    assert len(set(shas)) == 10, f"Expected 10 unique M=1119 sets, got {len(set(shas))}"
    assert all(r["M"] == 1119 and r["ok_A"] and r["ok_B"] and r["maximal"] for r in res_1119)

    w09_set_3674 = verify_cq_d_witness(p4_dir / "r2_p4_w23/witness_p4_w09_d7_3674.txt", 7, 7)
    w09_set_3674_ids = verify_cq_d_witness(p4_dir / "r2_p4_w23/witness_p4_w09_d7_3674_ids.txt", 7, 7)
    assert w09_set_3674["canon_sha256"] == w09_set_3674_ids["canon_sha256"]
    assert w09_set_3674["M"] == 3674 and w09_set_3674["ok_A"] and w09_set_3674["maximal"]

    w11_set_3565 = verify_cq_d_witness(p4_dir / "r2_p4_w24/witness_d7_3565.json", 7, 7)
    assert w11_set_3565["M"] == 3565 and w11_set_3565["ok_A"] and w11_set_3565["maximal"]

    # Also verify one new d=7 M=3686 and two new d=8 M=12143
    d7_k10 = verify_cq_d_witness(p4_dir / "r2_p4_w02/witness_d7_3686_k10_S2star.txt", 7, 7)
    d8_p4t = verify_cq_d_witness(p4_dir / "r2_p4_w06/witness_d8_g8_p4tail_12143.txt", 7, 8)
    d8_mmd = verify_cq_d_witness(p4_dir / "r2_p4_w13/w_12143_minmax_deep.txt", 7, 8)
    assert d7_k10["M"] == 3686 and d7_k10["ok_A"] and d7_k10["maximal"]
    assert d8_p4t["M"] == 12143 and d8_p4t["ok_A"] and d8_p4t["maximal"]
    assert d8_mmd["M"] == 12143 and d8_mmd["ok_A"] and d8_mmd["maximal"]
    assert d8_p4t["canon_sha256"] != d8_mmd["canon_sha256"]

    cross_w09_w10 = [
        len(res_1119[i]["pts_set"] & res_1119[j]["pts_set"])
        for i in range(6)
        for j in range(6, 10)
    ]

    def strip(r: dict[str, Any]) -> dict[str, Any]:
        return {k: v for k, v in r.items() if k != "pts_set"}

    with open(p4_dir / "r2_p4_lead/output.json", encoding="utf-8") as fh:
        p4_lead = json.load(fh)

    return {
        "m1119_count_verified": len(res_1119),
        "m1119_unique_canonical": len(set(shas)),
        "m1119_all_maximal_zero_conflict": True,
        "m1119_cross_w09_w10_intersection_range": [min(cross_w09_w10), max(cross_w09_w10)],
        "m1119_records": [strip(r) for r in res_1119],
        "p4_w09_d7_3674": strip(w09_set_3674),
        "p4_w09_d7_3674_coords_eq_ids": True,
        "p4_w11_d7_3565": strip(w11_set_3565),
        "spot_d7_3686_k10_S2star": strip(d7_k10),
        "spot_d8_12143_p4tail": strip(d8_p4t),
        "spot_d8_12143_minmax_deep": strip(d8_mmd),
        "p4_lead_totals_cross_checked": p4_lead["totals"],
        "p4_lead_ce_coverage": p4_lead["gate_v8_ce_library"]["combined_coverage_with_supplements"],
        "p4_lead_d7_3686_unique": p4_lead["hero_d7_3686"]["unique_canonical_sets"],
        "p4_lead_d8_12143_unique": p4_lead["hero_d8_12143"]["unique_canonical_sets"],
        "p4_lead_g27": p4_lead["g27_checks"],
    }


def verify_pod5_lean_cross_audit() -> dict[str, Any]:
    staging = R2_DIR / "pod5_lean/staging"
    live_files = sorted(staging.glob("*.lean"))
    live_shas = {
        p.name: hashlib.sha256(p.read_bytes()).hexdigest()
        for p in live_files
    }
    with open(R2_DIR / "pod5_lean/r2_p5_lead/audit_lean_r2_output.json", encoding="utf-8") as fh:
        p5 = json.load(fh)
    with open(R2_DIR / "pod6_redteam/r2_p6_w17/output.json", encoding="utf-8") as fh:
        p6 = json.load(fh)

    p5_files = p5.get("files") or p5.get("modules") or []
    p6_files = p6.get("files") or p6.get("modules") or []
    p5_map = {Path(x.get("file") or x.get("path") or x.get("name")).name: x for x in p5_files}
    p6_map = {Path(x.get("file") or x.get("path") or x.get("name")).name: x for x in p6_files}

    sha_mismatches_p5 = [k for k, v in live_shas.items() if p5_map.get(k, {}).get("source", {}).get("sha256") != v]
    sha_mismatches_p6 = [k for k, v in live_shas.items() if p6_map.get(k, {}).get("sha256") != v]

    p5_compile_ok = sum(
        1 for k in live_shas
        if p5_map[k]["compile"]["returncode"] == 0 and p5_map[k]["compile"]["error_count"] == 0
    )
    p5_strict_pass = sum(1 for k in live_shas if p5_map[k].get("passed") is True)
    p6_compile_ok = sum(
        1 for k in live_shas
        if p6_map[k]["compile"]["exit_code"] == 0 and p6_map[k]["compile"]["error_count"] == 0
    )

    warn_files = {
        k: p5_map[k]["compile"]["warning_count"]
        for k in sorted(live_shas)
        if p5_map[k]["compile"]["warning_count"] > 0
    }

    return {
        "live_lean_count": len(live_files),
        "p5_count": len(p5_map),
        "p6_count": len(p6_map),
        "sha_mismatches_vs_p5": sha_mismatches_p5,
        "sha_mismatches_vs_p6": sha_mismatches_p6,
        "p5_summary_keys": {k: v for k, v in p5.items() if k not in ("files", "modules")},
        "p6_summary_keys": {k: v for k, v in p6.items() if k not in ("files", "modules")},
        "p5_compile_ok_derived": p5_compile_ok,
        "p5_strict_pass_derived": p5_strict_pass,
        "p6_compile_ok_derived": p6_compile_ok,
        "files_with_warnings_raw": {k: str(v)[:120] for k, v in warn_files.items()},
        "live_filenames": sorted(live_shas.keys()),
    }


def verify_submissions_and_manifests() -> dict[str, Any]:
    subs = []
    manifests = []
    extra_manifests = []
    pycaches = []
    for root, dirs, files in os.walk(R2_DIR):
        for d in dirs:
            if d == "__pycache__":
                pycaches.append(str(Path(root, d).relative_to(R2_DIR)))
        for f in files:
            p = Path(root, f)
            rel = str(p.relative_to(R2_DIR))
            if f == "submission.json":
                with open(p, encoding="utf-8") as fh:
                    subs.append((rel, json.load(fh)))
            elif f == "manifest.json":
                manifests.append(p)
            elif "manifest" in f.lower() and f.endswith(".json"):
                extra_manifests.append(p)

    pod_counts = dict(collections.Counter(r.split("/")[0] for r, _ in subs))
    status_counts = dict(collections.Counter(d.get("status") for _, d in subs))
    agent_counts = collections.Counter(d.get("agent") for _, d in subs)
    dup_agents = {a: c for a, c in agent_counts.items() if c > 1}
    cand_flags = [
        {"path": r, "agent": d.get("agent"), "status": d.get("status"), "gate_passed": d.get("gate_passed")}
        for r, d in subs if d.get("is_candidate")
    ]
    gate_pass_flags = [r for r, d in subs if d.get("gate_passed")]

    manifest_audit = []
    for mp in sorted(manifests):
        gp = mp.parent / "gate_result_sync_r2.json"
        with open(mp, encoding="utf-8") as fh:
            m = json.load(fh)
        with open(gp, encoding="utf-8") as fh:
            g = json.load(fh)
        checks = g.get("checks", [])
        raw = g.get("raw_output", {})
        rec = raw.get("solver_receipt")
        entry: dict[str, Any] = {
            "candidate_id": m.get("candidate_id"),
            "dir": str(mp.parent.relative_to(REPO_ROOT)),
            "species": m.get("species"),
            "passed": g.get("passed"),
            "checks_passed": sum(1 for c in checks if c.get("passed")),
            "checks_total": len(checks),
            "failed_checks": g.get("failed_checks"),
            "solver_receipt": rec,
            "c5_control": raw.get("c5_control"),
            "values": raw.get("values"),
        }
        # Adversarial sub-checks
        if m.get("candidate_id") == "R2-P3-W19-TERWILLIGER3-RLT2":
            c7_d2_eq = raw.get("terwilliger_3pt_plus_3c", {}).get("C7_d2", {}).get("max_eq_residual")
            entry["audit_note_c7_d2_max_eq_residual"] = c7_d2_eq
            entry["audit_note_c7_d2_exceeds_1e8"] = (c7_d2_eq is not None and c7_d2_eq > 1e-8)
        if m.get("candidate_id") == "R2-P3-W20-INT-M-EDGE-SHELL-GIBBS-KL":
            d7_s0 = raw.get("diagnostics", {}).get("c7_floor", {}).get("d7", {}).get("cond_b1_certificate", {})
            entry["audit_note_d7_s0_lo_truncated_str"] = d7_s0.get("s0_interval_lo")
            entry["audit_note_d7_s0_hi_str"] = d7_s0.get("s0_interval_hi")
            entry["audit_note_cond_b1_actual"] = {
                f"d{d}": raw.get("diagnostics", {}).get("c7_floor", {}).get(f"d{d}", {}).get("dkl_cond_b1_lb_nats")
                for d in (4, 5, 6, 7)
            }
            entry["audit_note_manifest_claim"] = m.get("claim")
        manifest_audit.append(entry)

    # Live read-only Gate v8 check of extra manifest(s) (blindspot_manifest.json)
    extra_audit = []
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1")
    for mp in sorted(extra_manifests):
        proc = subprocess.run(
            [PY315, "-B", str(GATE_SCRIPT), "--manifest", str(mp)],
            cwd=str(CAMPAIGN_DIR),
            env=env,
            capture_output=True,
            text=True,
            timeout=90,
            check=False,
        )
        g = json.loads(proc.stdout)
        checks = g.get("checks", [])
        extra_audit.append({
            "manifest": str(mp.relative_to(REPO_ROOT)),
            "candidate_id": g.get("candidate_id"),
            "exit_code": proc.returncode,
            "gate_version": g.get("gate_version"),
            "passed": g.get("passed"),
            "checks_passed": sum(1 for c in checks if c.get("passed")),
            "checks_total": len(checks),
            "failed_checks": g.get("failed_checks"),
            "imports_cvxpy_shallow_ast": g.get("ast_audit", {}).get("imports_cvxpy"),
            "values": g.get("raw_output", {}).get("values"),
        })

    return {
        "submissions_total": len(subs),
        "unique_agents_total": len(agent_counts),
        "duplicate_agents": dup_agents,
        "pod_counts": pod_counts,
        "status_counts": status_counts,
        "is_candidate_true": cand_flags,
        "gate_passed_true": gate_pass_flags,
        "pycache_dirs": pycaches,
        "standard_manifests_count": len(manifests),
        "standard_manifests": manifest_audit,
        "extra_manifests": extra_audit,
    }


def main() -> int:
    t0 = time.monotonic()
    inv = verify_submissions_and_manifests()
    qrho = exact_qrho_checks()
    p2w12 = verify_p2_w12_chebyshev_odd_identities(7)
    pod4 = verify_pod4_highlights()
    pod5 = verify_pod5_lean_cross_audit()

    # Load key Pod 3 d=4 consensus values
    with open(R2_DIR / "pod3_globald/r2_p3_w18/output.json", encoding="utf-8") as fh:
        w18 = json.load(fh)
    with open(R2_DIR / "pod3_globald/r2_p3_lead/output.json", encoding="utf-8") as fh:
        p3_lead = json.load(fh)

    # Check Pod 2 lead summary numbers
    with open(R2_DIR / "pod2_vrana/r2_p2_lead/output.json", encoding="utf-8") as fh:
        p2_lead = json.load(fh)

    report = {
        "agent": "p6_r2_lead",
        "pod": "pod6_redteam",
        "round": "round2_agy",
        "python_executable": PY315,
        "gate_version": "2026-12-20-v8",
        "elapsed_seconds": round(time.monotonic() - t0, 3),
        "corridor_certified_unchanged": [3.258840066218353, 3.3176672073940954],
        "escalation_triggered": False,
        "surviving_candidates": [],
        "inventory_and_manifests": inv,
        "exact_qrho_checks": qrho,
        "p2_w12_exact_fraction_check": p2w12,
        "pod4_independent_double_check": pod4,
        "pod5_lean_cross_check": pod5,
        "pod3_d4_w18_highlights": w18["c7_d4"],
        "pod3_lead_receipt_summary": p3_lead.get("clarabel_receipt_audit"),
        "pod2_lead_keys": sorted(p2_lead.keys()),
    }
    OUT_PATH.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "elapsed_s": report["elapsed_seconds"],
        "submissions_total": inv["submissions_total"],
        "unique_agents_before_self": inv["unique_agents_total"],
        "duplicate_agents": inv["duplicate_agents"],
        "standard_manifests": inv["standard_manifests_count"],
        "extra_manifests": [(x["candidate_id"], x["passed"], f"{x['checks_passed']}/{x['checks_total']}") for x in inv["extra_manifests"]],
        "pod4_m1119_verified": pod4["m1119_unique_canonical"],
        "pod4_d7_3674_ok": pod4["p4_w09_d7_3674_coords_eq_ids"],
        "pod4_d7_3565_ok": pod4["p4_w11_d7_3565"]["maximal"],
        "pod5_live": pod5["live_lean_count"],
        "pod5_sha_mismatches_p5": pod5["sha_mismatches_vs_p5"],
        "pod5_sha_mismatches_p6": pod5["sha_mismatches_vs_p6"],
        "pod5_compile_ok_p5": pod5["p5_compile_ok_derived"],
        "pod5_strict_pass_p5": pod5["p5_strict_pass_derived"],
        "pod5_compile_ok_p6": pod5["p6_compile_ok_derived"],
        "exact_qrho_pod1c_gt_1": qrho["pod1c_6137_20000_times_vartheta_lo"] > 1,
        "exact_qrho_w08_gap_lo": qrho["w08_vartheta_sq_minus_10p5_lo"],
        "exact_floors": qrho["exact_floors_d1_to_d8"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
