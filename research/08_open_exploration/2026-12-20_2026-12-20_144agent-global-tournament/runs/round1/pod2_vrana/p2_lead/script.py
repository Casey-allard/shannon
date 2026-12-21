#!/usr/bin/env python3
"""Pod 2 (pod2_vrana) lead audit script for workers p2_w01..p2_w23.

Audits all 23 worker directories strictly inside runs/round1/pod2_vrana/:
- Checks required files, submission.json schema, valid status vocabulary, and
  closed_bucket_check fields.
- Audits gate_result.json versions (v1/v2/v3), pass/fail status, and failed checks.
- Incorporates live gate v3 re-checks for p2_w11 and p2_w12 (saved in p2_lead/).
- Independently checks p2_w11 (T_G(a=1.75)) for:
  * exact Vrana Axiom 3 co-homomorphism witnesses (Cbar7 <= C5, Cbar9 <= Cbar7, C5 <= C7),
  * uniform formula vs true simplex min on odd cycles C_5..C_19 and P_6,
  * Fourier cubic symbol T_hat(2,2,3) vs quadratic denominators,
  * graph-level T_{G x H} Gate 1 failure values.
- Briefly notes the legacy hyphenated agents/ and candidates/ directory in pod2_vrana/.
"""
from __future__ import annotations

import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

VALID_STATUSES = {
    "proved (Lean)",
    "proved (written proof)",
    "computer-assisted (exact arithmetic)",
    "numerical",
    "refuted",
    "conjecture",
    "killed",
}
REQUIRED_SUBMISSION_KEYS = {
    "agent",
    "pod",
    "subteam",
    "claim",
    "status",
    "is_candidate",
    "gate_passed",
    "scripts",
    "outputs",
    "files",
    "falsifier",
    "closed_bucket_check",
}
SPECIES2_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9

LEAD_DIR = Path(__file__).resolve().parent
POD_DIR = LEAD_DIR.parent


def _cycle_adj(n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        adj[i, (i + 1) % n] = 1
        adj[i, (i - 1) % n] = 1
    return adj


def _path_adj(n: int) -> np.ndarray:
    adj = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        adj[i, i + 1] = 1
        adj[i + 1, i] = 1
    return adj


def _comp_adj(adj: np.ndarray) -> np.ndarray:
    n = adj.shape[0]
    return (1 - adj - np.eye(n, dtype=np.int8)).astype(np.int8)


def _check_cohom(adj_g: np.ndarray, adj_h: np.ndarray, mapping: list[int]) -> bool:
    """G <= H iff mapping is a graph homomorphism Gbar -> Hbar."""
    g_bar = _comp_adj(adj_g)
    h_bar = _comp_adj(adj_h)
    n = adj_g.shape[0]
    if len(mapping) != n:
        return False
    for u in range(n):
        for v in range(u + 1, n):
            if g_bar[u, v] == 1 and h_bar[mapping[u], mapping[v]] != 1:
                return False
    return True


def _make_sym_tensor3(adj: np.ndarray, a: float = 1.75) -> np.ndarray:
    n = adj.shape[0]
    t = np.zeros((n, n, n), dtype=np.float64)
    c = a / 3.0
    for i in range(n):
        t[i, i, i] = 1.0
        for j in range(n):
            if adj[i, j] == 1:
                t[i, i, j] = c
                t[i, j, i] = c
                t[j, i, i] = c
    return t


def _phi3_min(t: np.ndarray, seed: int = 0) -> tuple[float, int]:
    n = t.shape[0]

    def vg(x: np.ndarray) -> tuple[float, np.ndarray]:
        v1 = np.einsum("ijk,j,k->i", t, x, x, optimize=True)
        return float(x @ v1), 3.0 * v1

    rng = np.random.default_rng(seed)
    starts = [np.full(n, 1.0 / n)]
    if n >= 3:
        isv = np.zeros(n)
        isv[0 : n - 1 : 2] = 1.0
        if isv.sum() > 0:
            isv /= isv.sum()
            starts.append(isv)
            starts.append(0.8 * isv + 0.2 / n)
    for _ in range(12):
        starts.append(rng.dirichlet(np.full(n, 0.35)))
    bnds = [(0.0, 1.0)] * n
    cons = {"type": "eq", "fun": lambda x: float(x.sum() - 1.0), "jac": lambda x: np.ones(n)}
    best_v = vg(starts[0])[0]
    best_x = starts[0]
    for x0 in starts:
        res = minimize(
            vg,
            x0,
            method="SLSQP",
            jac=True,
            bounds=bnds,
            constraints=cons,
            options={"ftol": 1e-14, "maxiter": 250},
        )
        xc = np.clip(res.x, 0.0, None)
        s = float(xc.sum())
        if s > 0:
            xc /= s
            vc = vg(xc)[0]
            if vc < best_v:
                best_v = vc
                best_x = xc
    return float(best_v ** -0.5), int((best_x > 1e-6).sum())


def _eval_v3_rules(values: dict | None) -> dict:
    if not isinstance(values, dict) or not all(k in values for k in SPECIES2_KEYS):
        return {"evaluatable": False}
    v = {k: float(values[k]) for k in SPECIES2_KEYS}
    checks = {
        "gate0.known_lower_bound.C5_sq": v["C5_sq"] >= 5.0 - 1e-12,
        "gate0.known_lower_bound.C7": v["C7"] >= THETA_LOWER_LEAN - 1e-12,
        "gate0.known_lower_bound.C7_sq": v["C7_sq"] >= 10.0 - 1e-12,
        "gate0.known_lower_bound.C7_x_Cbar7": v["C7_x_Cbar7"] >= 7.0 - 1e-12,
        "gate1.validity.Kbar_2": v["Kbar_2"] >= 2.0 - 1e-12,
        "gate1.validity.Kbar_3": v["Kbar_3"] >= 3.0 - 1e-12,
        "gate1.validity.Kbar_4": v["Kbar_4"] >= 4.0 - 1e-12,
        "gate1.submultiplicative.C5_sq": v["C5_sq"] <= v["C5"] * v["C5"] + 1e-12,
        "gate1.submultiplicative.C7_sq": v["C7_sq"] <= v["C7"] * v["C7"] + 1e-12,
        "gate1.submultiplicative.C7_x_Cbar7": v["C7_x_Cbar7"] <= v["C7"] * v["Cbar7"] + 1e-12,
        "gate2.C5": v["C5"] >= SQRT5 - 1e-12,
        "gate3.C7_below_vartheta": v["C7"] < VARTHETA_C7 - STRICT_MARGIN,
        "gate3.Cbar7_above_vartheta": v["Cbar7"] > VARTHETA_CBAR7 + STRICT_MARGIN,
        "complement_duality.C7_Cbar7": v["C7"] * v["Cbar7"] >= 7.0 - 1e-9,
    }
    failed = [k for k, ok in checks.items() if not ok]
    return {"evaluatable": True, "passed_numeric_v3": len(failed) == 0, "failed_numeric_v3": failed}


def _t_hat_c7(k1: int, k2: int, k3: int, a: float = 1.75) -> float:
    return 1.0 + (2.0 * a / 3.0) * (
        math.cos(2.0 * math.pi * k1 / 7.0)
        + math.cos(2.0 * math.pi * k2 / 7.0)
        + math.cos(2.0 * math.pi * k3 / 7.0)
    )


def main() -> int:
    workers = []
    status_counts: Counter[str] = Counter()
    bucket_counts: Counter[int] = Counter()
    gate_version_counts: Counter[str] = Counter()

    for idx in range(1, 24):
        wid = f"p2_w{idx:02d}"
        wdir = POD_DIR / wid
        files = sorted(
            str(p.relative_to(wdir))
            for p in wdir.rglob("*")
            if p.is_file() and "__pycache__" not in str(p)
        )
        sub_path = wdir / "submission.json"
        sub = json.loads(sub_path.read_text(encoding="utf-8")) if sub_path.is_file() else None
        gr_path = wdir / "gate_result.json"
        gr = json.loads(gr_path.read_text(encoding="utf-8")) if gr_path.is_file() else None
        mf_path = wdir / "manifest.json"
        mf = json.loads(mf_path.read_text(encoding="utf-8")) if mf_path.is_file() else None

        missing_sub_keys = sorted(REQUIRED_SUBMISSION_KEYS - set(sub.keys())) if isinstance(sub, dict) else sorted(REQUIRED_SUBMISSION_KEYS)
        status = sub.get("status") if isinstance(sub, dict) else None
        status_valid = status in VALID_STATUSES
        if status is not None:
            status_counts[str(status)] += 1

        cb = (sub or {}).get("closed_bucket_check") or {}
        closest = cb.get("closest_buckets") or []
        for b in closest:
            if isinstance(b, int):
                bucket_counts[b] += 1

        has_base_files = all((wdir / f).is_file() for f in ("submission.json", "script.py", "output.json", "README.md"))
        has_gate_files = all((wdir / f).is_file() for f in ("manifest.json", "evaluate.py", "gate_result.json"))

        raw_vals = ((gr or {}).get("raw_output") or {}).get("values") if gr else None
        v3_replay = _eval_v3_rules(raw_vals)
        gver = gr.get("gate_version") if gr else "none"
        gate_version_counts[str(gver)] += 1

        workers.append(
            {
                "worker": wid,
                "exists": wdir.is_dir(),
                "has_base_files": has_base_files,
                "has_gate_files": has_gate_files,
                "file_count": len(files),
                "subteam": (sub or {}).get("subteam"),
                "status": status,
                "status_valid": status_valid,
                "missing_submission_keys": missing_sub_keys,
                "is_candidate": (sub or {}).get("is_candidate"),
                "submission_gate_passed": (sub or {}).get("gate_passed"),
                "closest_buckets": closest,
                "manifest_candidate_id": (mf or {}).get("candidate_id"),
                "gate_version": None if gr is None else gr.get("gate_version"),
                "gate_passed_recorded": None if gr is None else gr.get("passed"),
                "gate_failed_checks_recorded": [] if gr is None else gr.get("failed_checks", []),
                "gate_runtime_seconds": None if gr is None else (gr.get("run") or {}).get("runtime_seconds"),
                "gate_values": raw_vals,
                "numeric_v3_recheck": v3_replay,
            }
        )

    # Load live v3 re-checks stored in p2_lead/
    rechecks = {}
    for wid in ("p2_w11", "p2_w12"):
        rp = LEAD_DIR / f"recheck_{wid}_gate_v3.json"
        if rp.is_file():
            data = json.loads(rp.read_text(encoding="utf-8"))
            rechecks[wid] = {
                "gate_version": data.get("gate_version"),
                "passed": data.get("passed"),
                "failed_checks": data.get("failed_checks"),
                "runtime_seconds": (data.get("run") or {}).get("runtime_seconds"),
                "values": (data.get("raw_output") or {}).get("values"),
            }

    # Independent audit of p2_w11: T_G(a=1.75)
    c5 = _cycle_adj(5)
    c7 = _cycle_adj(7)
    cbar7 = _comp_adj(c7)
    c9 = _cycle_adj(9)
    cbar9 = _comp_adj(c9)
    p6 = _path_adj(6)

    cohom_checks = {
        "Cbar7_le_C5": {
            "hom_Gbar_to_Hbar_witness": [0, 1, 2, 3, 4, 0, 1],
            "valid": _check_cohom(cbar7, c5, [0, 1, 2, 3, 4, 0, 1]),
        },
        "Cbar9_le_Cbar7": {
            "hom_Gbar_to_Hbar_witness": [0, 1, 0, 1, 2, 3, 4, 5, 6],
            "valid": _check_cohom(cbar9, cbar7, [0, 1, 0, 1, 2, 3, 4, 5, 6]),
        },
        "C5_le_C7": {
            "hom_Gbar_to_Hbar_witness": [0, 2, 4, 6, 3],
            "valid": _check_cohom(c5, c7, [0, 2, 4, 6, 3]),
        },
    }

    p2_w11_graphs = {}
    for name, adj in [
        ("P6", p6),
        ("C5", c5),
        ("C7", c7),
        ("Cbar7", cbar7),
        ("C9", c9),
        ("Cbar9", cbar9),
        ("C11", _cycle_adj(11)),
        ("C19", _cycle_adj(19)),
    ]:
        phi, nnz = _phi3_min(_make_sym_tensor3(adj, 1.75), seed=17)
        deg = int(adj.sum(axis=1)[0])
        is_reg = bool(np.all(adj.sum(axis=1) == deg))
        unif = float(adj.shape[0] / math.sqrt(1.0 + 1.75 * deg)) if is_reg else None
        p2_w11_graphs[name] = {
            "n": int(adj.shape[0]),
            "uniform_formula": unif,
            "phi3_min": phi,
            "nnz": nnz,
        }

    phi_p6 = p2_w11_graphs["P6"]["phi3_min"]
    p2_w11_axiom3_violations = {
        "Cbar7_le_C5_excess": p2_w11_graphs["Cbar7"]["phi3_min"] - p2_w11_graphs["C5"]["phi3_min"],
        "Cbar9_le_Cbar7_excess": p2_w11_graphs["Cbar9"]["phi3_min"] - p2_w11_graphs["Cbar7"]["phi3_min"],
        "C5_le_C7_excess": p2_w11_graphs["C5"]["phi3_min"] - p2_w11_graphs["C7"]["phi3_min"],
        "uniform_Cbar7_le_C5_min_a": 12.0,
        "graph_level_C5_sq_a175": 25.0 / math.sqrt(1.0 + 1.75 * 8.0),
        "tensor_level_C5_sq_a175": 25.0 / 4.5,
        "graph_level_C7_sq_a175": 49.0 / math.sqrt(1.0 + 1.75 * 8.0),
        "tensor_level_C7_sq_a175": 49.0 / 4.5,
        "odd_cycle_detachment_vs_P6_plus_isolated": {
            "C9_minus_(phi_P6+1)": p2_w11_graphs["C9"]["phi3_min"] - (phi_p6 + 1.0),
            "C11_minus_(phi_P6+2)": p2_w11_graphs["C11"]["phi3_min"] - (phi_p6 + 2.0),
            "C19_minus_(phi_P6+6)": p2_w11_graphs["C19"]["phi3_min"] - (phi_p6 + 6.0),
        },
        "C19_alpha_validity": {
            "alpha": 9,
            "uniform_formula": p2_w11_graphs["C19"]["uniform_formula"],
            "true_phi3_min": p2_w11_graphs["C19"]["phi3_min"],
            "validity_holds": p2_w11_graphs["C19"]["phi3_min"] >= 9.0,
        },
    }

    t0 = _t_hat_c7(0, 0, 0, 1.75)
    t340 = _t_hat_c7(3, 4, 0, 1.75)
    t250 = _t_hat_c7(2, 5, 0, 1.75)
    t160 = _t_hat_c7(1, 6, 0, 1.75)
    t331 = _t_hat_c7(3, 3, 1, 1.75)
    t223 = _t_hat_c7(2, 2, 3, 1.75)
    p2_w11_fourier = {
        "T_hat_000": t0,
        "T_hat_160": t160,
        "T_hat_250": t250,
        "T_hat_340": t340,
        "T_hat_331": t331,
        "T_hat_223": t223,
        "ratio_abs_t223_over_t250_sqrt_t340": abs(t223) / (t250 * math.sqrt(t340)),
        "ratio_abs_t331_over_t340_sqrt_t160": abs(t331) / (t340 * math.sqrt(t160)),
    }

    # Check legacy hyphenated candidates/ dir summary (read-only metadata only)
    legacy_candidates = []
    cdir = POD_DIR / "candidates"
    if cdir.is_dir():
        for p in sorted(cdir.iterdir()):
            if p.is_dir() and (p / "gate_result.json").is_file():
                lgr = json.loads((p / "gate_result.json").read_text(encoding="utf-8"))
                legacy_candidates.append(
                    {
                        "candidate_id": lgr.get("candidate_id"),
                        "passed": lgr.get("passed"),
                        "failed_checks": lgr.get("failed_checks"),
                    }
                )

    result = {
        "pod": "pod2_vrana",
        "lead": "p2_lead",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "theta_lower_lean": THETA_LOWER_LEAN,
            "strict_margin": STRICT_MARGIN,
        },
        "summary": {
            "workers_audited": len(workers),
            "all_23_present": all(w["exists"] for w in workers),
            "all_23_base_files_complete": all(w["has_base_files"] for w in workers),
            "all_23_status_valid": all(w["status_valid"] for w in workers),
            "all_23_submission_keys_present": all(len(w["missing_submission_keys"]) == 0 for w in workers),
            "workers_with_gate_files": sum(1 for w in workers if w["has_gate_files"]),
            "diagnostic_workers_without_gate": [w["worker"] for w in workers if not w["has_gate_files"]],
            "recorded_gate_pass_workers": [w["worker"] for w in workers if w["gate_passed_recorded"] is True],
            "recorded_gate_json_true_workers": [w["worker"] for w in workers if w["gate_passed_recorded"] is True],
            "v3_live_recheck_pass_workers": [k for k, v in rechecks.items() if v["passed"] is True],
            "v3_numeric_replay_pass_workers": [
                w["worker"] for w in workers if w["numeric_v3_recheck"].get("passed_numeric_v3") is True
            ],
            "status_counts": dict(sorted(status_counts.items())),
            "gate_version_counts": dict(sorted(gate_version_counts.items())),
            "closest_bucket_mentions": {str(k): v for k, v in sorted(bucket_counts.items())},
        },
        "live_v3_rechecks": rechecks,
        "p2_w11_independent_audit": {
            "cohom_checks": cohom_checks,
            "graphs_a175": p2_w11_graphs,
            "axiom3_and_validity_checks": p2_w11_axiom3_violations,
            "fourier_symbols_c7_a175": p2_w11_fourier,
        },
        "legacy_hyphenated_candidates_dir_note": legacy_candidates,
        "workers": workers,
    }

    out_path = LEAD_DIR / "output.json"
    out_path.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result["summary"], indent=2, sort_keys=True))
    print("p2_w11 axiom3:", json.dumps(p2_w11_axiom3_violations, indent=2, sort_keys=True))
    print("p2_w11 fourier:", json.dumps(p2_w11_fourier, indent=2, sort_keys=True))
    print("live_v3_rechecks:", json.dumps({k: {"passed": v["passed"], "failed": v["failed_checks"], "rt": v["runtime_seconds"]} for k, v in rechecks.items()}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
