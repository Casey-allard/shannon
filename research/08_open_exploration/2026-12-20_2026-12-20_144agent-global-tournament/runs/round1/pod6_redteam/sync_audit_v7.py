#!/usr/bin/env python3
"""Pod 6 Round-2 hard-sync independent audit under gate v7.

Reruns the shared v7 verifier fresh on every manifest found under runs/round2 plus
the frozen Round-1 provisional originals; independently re-implements the v7
Species-1/2 gate (v6 checks + four added co-homomorphism monotonicities, never
importing verify_candidate); reruns each evaluator twice for determinism and
records stale shipped gate records. Output: sync2_audit_results.json.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
ROUND2 = ROUND1.parent / "round2"
CAMPAIGN = POD.parents[2]
REPO = POD.parents[5]
VERIFIER = CAMPAIGN / "checks" / "verify_candidate.py"

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
LOWER_BOUND_EPS = 1e-14
SPECIES2_KEYS = (
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
)
SPECIES1_DIMS = (4, 5, 6, 7)
ENV = dict(os.environ)
ENV["CUDA_VISIBLE_DEVICES"] = ""
ENV["PYTHONDONTWRITEBYTECODE"] = "1"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def _finite_number(x: object) -> bool:
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        return False
    try:
        return math.isfinite(float(x))
    except (OverflowError, ValueError):
        return False


def _norm_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _get_dim(values: dict, d: int):
    for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
        if key in values:
            return values[key]
    return None


def independent_check(manifest: dict, out: dict, manifest_path: Path) -> dict:
    """Independent v6 gate check; returns passed + failed check ids."""
    failed: list[str] = []

    def chk(cid: str, ok: bool) -> None:
        if not ok:
            failed.append(cid)

    cid = manifest.get("candidate_id")
    chk("metadata.candidate_id", isinstance(cid, str) and bool(cid.strip()))
    claim = manifest.get("claim")
    chk("metadata.claim", isinstance(claim, str) and len(claim.strip()) >= 20)
    definitions = manifest.get("definitions")
    chk("metadata.definitions", isinstance(definitions, str) and len(definitions.strip()) >= 20)
    source = manifest.get("source")
    chk("metadata.source", isinstance(source, dict) and isinstance(source.get("pod"), str)
        and isinstance(source.get("agent"), str) and bool(source.get("pod", "").strip())
        and bool(source.get("agent", "").strip()))
    novelty = manifest.get("novelty")
    if not isinstance(novelty, dict):
        chk("metadata.novelty", False)
    else:
        closest = novelty.get("closest_buckets")
        chk("metadata.closest_buckets", isinstance(closest, list) and len(closest) > 0
            and all(isinstance(x, int) and not isinstance(x, bool) and 1 <= x <= 28 for x in closest))
        why = novelty.get("why_not_any_closed_bucket")
        chk("metadata.why_not_closed", isinstance(why, str) and len(why.strip()) >= 40)
        qs = novelty.get("prior_art_queries")
        chk("metadata.prior_art_queries", isinstance(qs, list) and len(qs) > 0
            and all(isinstance(q, str) and q.strip() for q in qs))
    species = _norm_species(manifest.get("species"))
    chk("metadata.species", species in {"species1", "species2"})
    script_raw = manifest.get("script")
    if not isinstance(script_raw, str) or not script_raw.strip():
        chk("metadata.script", False)
        return {"passed": False, "failed_checks": failed, "species": species}
    rel = Path(script_raw)
    script = (manifest_path.parent / rel).resolve()
    contained = (not rel.is_absolute()) and script.is_relative_to(manifest_path.parent.resolve())
    chk("metadata.script_path_contained", contained)
    if not contained:
        return {"passed": False, "failed_checks": failed, "species": species}
    chk("metadata.script", script.is_file())
    if not script.is_file():
        return {"passed": False, "failed_checks": failed, "species": species}

    sid = _norm_species(out.get("species"))
    chk("output.species", sid == species)
    out_cid = out.get("candidate_id")
    chk("output.candidate_id", out_cid is None or out_cid == manifest.get("candidate_id"))
    values = out.get("values")
    if not isinstance(values, dict):
        chk("output.values", False)
        return {"passed": False, "failed_checks": failed, "species": species}

    if species == "species2":
        present = all(k in values for k in SPECIES2_KEYS)
        chk("output.values_present", present)
        if not present or not all(k in values and _finite_number(values[k]) for k in SPECIES2_KEYS):
            chk("output.values_finite", False)
            return {"passed": False, "failed_checks": failed, "species": species}
        chk("output.values_finite", True)
        v = {k: float(values[k]) for k in SPECIES2_KEYS}
        chk("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - LOWER_BOUND_EPS)
        chk("gate0.known_lower_bound.C7", v["C7"] >= THETA_LOWER_LEAN - LOWER_BOUND_EPS)
        chk("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - LOWER_BOUND_EPS)
        chk("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - LOWER_BOUND_EPS)
        for key, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
            chk(f"gate0.known_lower_bound.{key}", v[key] >= lb - LOWER_BOUND_EPS)
        chk("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12)
        chk("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12)
        chk("gate0.monotonicity.P3_le_Kbar_2", v["P3"] <= v["Kbar_2"] + 1e-12)
        chk("gate0.monotonicity.C4_le_Kbar_2", v["C4"] <= v["Kbar_2"] + 1e-12)
        chk("gate0.monotonicity.P6_le_Kbar_3", v["P6"] <= v["Kbar_3"] + 1e-12)
        chk("gate0.monotonicity.P6_le_C7", v["P6"] <= v["C7"] + 1e-12)
        for m in (2, 3, 4):
            chk(f"gate1.validity.Kbar_{m}", v[f"Kbar_{m}"] >= m - 1e-12)
        for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
            chk(f"gate1.submultiplicative.{lhs}", v[lhs] <= v[a] * v[b] + 1e-12)
        chk("gate2.C5", v["C5"] >= SQRT5 - 1e-12)
        chk("gate3.C7_below_vartheta",
            v["C7"] < VARTHETA_C7 - STRICT_MARGIN * max(1.0, abs(VARTHETA_C7)))
        chk("gate3.Cbar7_above_vartheta",
            v["Cbar7"] > VARTHETA_C7_COMP + STRICT_MARGIN * max(1.0, abs(VARTHETA_C7_COMP)))
        chk("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9)
        margins = {
            "C7_abs_margin": VARTHETA_C7 - v["C7"],
            "C7_rel_margin": (VARTHETA_C7 - v["C7"]) / VARTHETA_C7,
            "Cbar7_abs_margin": v["Cbar7"] - VARTHETA_C7_COMP,
            "Cbar7_rel_margin": (v["Cbar7"] - VARTHETA_C7_COMP) / VARTHETA_C7_COMP,
            "duality_product": v["C7"] * v["Cbar7"],
        }
    elif species == "species1":
        metric = out.get("metric_name", manifest.get("metric_name"))
        chk("output.metric_name", isinstance(metric, str) and len(metric.strip()) >= 5)
        direction = str(out.get("direction", manifest.get("direction", ""))).strip().lower()
        chk("output.direction", direction in {"higher_is_better", "higher", "higher_is_better_nonnegative"})
        got = {d: _get_dim(values, d) for d in SPECIES1_DIMS}
        finite = {d: _finite_number(got[d]) for d in SPECIES1_DIMS}
        chk("output.values_finite_d4_d5_d6_d7", all(finite.values()))
        if all(finite.values()):
            margins = {}
            for d in (5, 6, 7):
                baseline = Fraction(3, 7) ** d
                value = float(got[d])
                vf = Fraction(str(value))
                chk(f"species1.beats_local_decay.d{d}", vf > baseline * (1 + Fraction(STRICT_MARGIN)))
                margins[f"d{d}"] = value
                margins[f"d{d}_baseline_exact"] = str(baseline)
            margins["d4"] = float(got[4])
        else:
            margins = {}
    else:
        return {"passed": False, "failed_checks": failed, "species": species}
    return {"passed": len(failed) == 0, "failed_checks": failed, "species": species, "margins": margins}


def run_evaluator(script: Path, timeout: float = 65.0) -> dict:
    t0 = time.monotonic()
    try:
        proc = subprocess.run([sys.executable, "-B", "-W", "error", str(script)],
                              cwd=str(script.parent), env=ENV, capture_output=True, text=True,
                              timeout=timeout, check=False)
        elapsed = time.monotonic() - t0
        if proc.returncode != 0:
            return {"ok": False, "exit_code": proc.returncode, "runtime": elapsed,
                    "stderr": proc.stderr[-500:]}
        try:
            parsed = json.loads(proc.stdout)
        except Exception as exc:  # noqa: BLE001
            return {"ok": False, "exit_code": proc.returncode, "runtime": elapsed,
                    "json_error": str(exc), "stderr": proc.stderr[-500:]}
        if not isinstance(parsed, dict):
            return {"ok": False, "exit_code": proc.returncode, "runtime": elapsed,
                    "json_error": "top-level not object"}
        return {"ok": True, "exit_code": 0, "runtime": elapsed, "output": parsed,
                "stdout_sha256": hashlib.sha256(proc.stdout.encode("utf-8")).hexdigest()}
    except subprocess.TimeoutExpired:
        return {"ok": False, "timeout": True, "runtime": time.monotonic() - t0}
    except Exception as exc:  # noqa: BLE001
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}"}


def audit_candidate(mpath: Path) -> dict:
    rec: dict = {"manifest": str(mpath.relative_to(CAMPAIGN)), "candidate_dir": str(mpath.parent.relative_to(ROUND1.parent))}
    try:
        manifest = json.loads(mpath.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        rec.update({"error": f"manifest parse: {exc}", "gate_passed": False, "independent_passed": False})
        return rec
    rec["candidate_id"] = manifest.get("candidate_id")
    rec["species"] = _norm_species(manifest.get("species"))
    rec["manifest_sha256"] = sha256_file(mpath)
    script_raw = manifest.get("script")
    script = (mpath.parent / str(script_raw)).resolve() if isinstance(script_raw, str) else None
    if script and script.is_file():
        rec["script_sha256"] = sha256_file(script)
    rec["has_shipped_output"] = (mpath.parent / "output.json").is_file()
    rec["has_shipped_gate_result"] = (mpath.parent / "gate_result.json").is_file()
    rec["has_readme"] = (mpath.parent / "README.md").is_file()
    if rec["has_shipped_gate_result"]:
        try:
            sg = json.loads((mpath.parent / "gate_result.json").read_text(encoding="utf-8"))
            rec["shipped_gate_version"] = sg.get("gate_version")
            rec["shipped_gate_passed"] = sg.get("passed")
            rec["shipped_gate_failed_checks"] = sg.get("failed_checks")
        except Exception as exc:  # noqa: BLE001
            rec["shipped_gate_error"] = str(exc)

    with tempfile.TemporaryDirectory(prefix="pod6_sync_") as td:
        gout = Path(td) / "gate_result.json"
        t0 = time.monotonic()
        try:
            gp = subprocess.run(
                [sys.executable, "-B", "-W", "error", str(VERIFIER),
                 "--manifest", str(mpath), "--json-out", str(gout)],
                cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=100, check=False)
            rec["gate_exit_code"] = gp.returncode
            rec["gate_wall_seconds"] = time.monotonic() - t0
            gate = json.loads(gout.read_text(encoding="utf-8")) if gout.is_file() else {}
            rec["gate_version"] = gate.get("gate_version")
            rec["gate_passed"] = bool(gate.get("passed") is True)
            rec["gate_failed_checks"] = gate.get("failed_checks")
            rec["gate_check_count"] = len(gate.get("checks") or [])
            rec["gate_raw_output"] = gate.get("raw_output")
            rec["gate_run_runtime"] = (gate.get("run") or {}).get("runtime_seconds")
            if gate.get("error"):
                rec["gate_error"] = gate.get("error")
            if gp.stderr:
                rec["gate_stderr_tail"] = gp.stderr[-300:]
        except subprocess.TimeoutExpired:
            rec["gate_passed"] = False
            rec["gate_timeout"] = True
            gate = {}
        except Exception as exc:  # noqa: BLE001
            rec["gate_passed"] = False
            rec["gate_error"] = f"{type(exc).__name__}: {exc}"
            gate = {}

    # Independent evaluator reruns (twice) + independent check on fresh output
    fresh_ok = False
    if script and script.is_file():
        r1 = run_evaluator(script)
        r2 = run_evaluator(script)
        rec["rerun1_ok"] = r1.get("ok", False)
        rec["rerun2_ok"] = r2.get("ok", False)
        rec["rerun_runtime"] = [round(r1.get("runtime", -1), 4), round(r2.get("runtime", -1), 4)]
        if r1.get("ok") and r2.get("ok"):
            fresh_ok = True
            rec["deterministic"] = (r1["output"] == r2["output"])
            rec["fresh_output"] = r1["output"]
            rec["fresh_raw_matches_gate"] = (rec.get("gate_raw_output") == r1["output"])
            indep = independent_check(manifest, r1["output"], mpath)
            rec["independent_passed"] = indep["passed"]
            rec["independent_failed_checks"] = indep["failed_checks"]
            rec["margins"] = indep.get("margins")
            # record which verifier checks mismatch (ids only)
            gate_failed = set(rec.get("gate_failed_checks") or [])
            indep_failed = set(indep["failed_checks"])
            rec["gate_vs_independent_failed_symdiff"] = sorted(gate_failed ^ indep_failed)
            shipped_out = mpath.parent / "output.json"
            if shipped_out.is_file():
                try:
                    so = json.loads(shipped_out.read_text(encoding="utf-8"))
                    rec["shipped_output_matches_fresh"] = (so == r1["output"])
                except Exception:  # noqa: BLE001
                    rec["shipped_output_matches_fresh"] = False
            rec["fresh_stdout_sha256"] = [r1.get("stdout_sha256"), r2.get("stdout_sha256")]
        else:
            rec["independent_passed"] = False
            rec["independent_failed_checks"] = ["fresh evaluator rerun failed"]
            rec["rerun_errors"] = [r1.get("stderr") or r1.get("json_error") or r1.get("error"),
                                   r2.get("stderr") or r2.get("json_error") or r2.get("error")]
    else:
        rec["independent_passed"] = False
        rec["independent_failed_checks"] = ["evaluator script missing"]
        fresh_ok = False

    rec["stale_shipped_gate"] = (
        rec["has_shipped_gate_result"] and (
            rec.get("shipped_gate_version") != "2026-12-20-v7"
            or bool(rec.get("shipped_gate_passed")) != bool(rec.get("gate_passed"))
            or (rec.get("shipped_gate_failed_checks") or []) != (rec.get("gate_failed_checks") or [])
        )
    )
    # trusted-gate-pass flag: shared v6 pass AND fresh deterministic AND independent agrees
    rec["trusted_gate_pass"] = bool(
        rec.get("gate_passed") and rec.get("independent_passed")
        and rec.get("deterministic") and rec.get("fresh_raw_matches_gate")
    )
    return rec


def discover() -> list[tuple[str, Path]]:
    out: list[tuple[str, Path]] = []
    if ROUND2.is_dir():
        for m in sorted(ROUND2.rglob("manifest.json")):
            try:
                d = json.loads(m.read_text(encoding="utf-8"))
            except Exception:  # noqa: BLE001
                continue
            if not all(k in d for k in ("candidate_id", "species", "script")):
                continue
            rel = m.relative_to(ROUND2)
            group = rel.parts[0] if len(rel.parts) > 1 else "round2_root"
            out.append((f"round2/{group}", m))
    # frozen Round-1 provisional originals (fresh v7 rerun, read-only)
    r1_extra = [
        ROUND1 / "pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/manifest.json",
        ROUND1 / "pod2_vrana/candidates/P2-W22-MS-QUAD-47/manifest.json",
        ROUND1 / "pod1_transplant/subteams/operator_spaces/agents/p1c-w3/candidates/finite_poset_ansatz/manifest.json",
    ]
    for m in r1_extra:
        if m.is_file():
            out.append(("round1_extra", m))
    return out


def main() -> int:
    gate_bytes = VERIFIER.read_bytes()
    gate_sha = hashlib.sha256(gate_bytes).hexdigest()
    import re
    mver = re.search(r'GATE_VERSION\s*=\s*"([^"]+)"', gate_bytes.decode())
    gate_version = mver.group(1) if mver else None
    st = subprocess.run([sys.executable, "-B", "-W", "error", str(VERIFIER), "--selftest"],
                        cwd=str(CAMPAIGN), env=ENV, capture_output=True, text=True, timeout=120, check=False)
    selftest_tail = (st.stdout.strip().splitlines() or [""])[-1]

    targets = discover()
    t0 = time.monotonic()
    results: list[dict] = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(audit_candidate, m): (pod, m) for pod, m in targets}
        for f in futs:
            pod, m = futs[f]
            try:
                r = f.result()
            except Exception as exc:  # noqa: BLE001
                r = {"manifest": str(m.relative_to(CAMPAIGN)), "error": f"{type(exc).__name__}: {exc}",
                     "gate_passed": False, "independent_passed": False}
            r["pod"] = pod
            results.append(r)
    results.sort(key=lambda r: (r.get("pod", ""), str(r.get("candidate_id")), r.get("manifest", "")))
    elapsed = time.monotonic() - t0

    summaries: dict = {}
    groups = sorted({r.get("pod", "") for r in results})
    for grp in groups:
        rs = [r for r in results if r.get("pod") == grp]
        summaries[grp] = {
            "total": len(rs),
            "gate_passed": sum(1 for r in rs if r.get("gate_passed")),
            "independent_passed": sum(1 for r in rs if r.get("independent_passed")),
            "trusted_gate_pass": sum(1 for r in rs if r.get("trusted_gate_pass")),
            "deterministic": sum(1 for r in rs if r.get("deterministic") is True),
            "stale_shipped_gate": sum(1 for r in rs if r.get("stale_shipped_gate")),
            "gate_passed_ids": sorted({r.get("candidate_id") for r in rs if r.get("gate_passed")}),
            "trusted_gate_pass_ids": sorted({r.get("candidate_id") for r in rs if r.get("trusted_gate_pass")}),
            "gate_failed_ids": sorted({r.get("candidate_id") for r in rs if not r.get("gate_passed")}),
            "gate_vs_independent_mismatch_ids": sorted({
                r.get("candidate_id") for r in rs if r.get("gate_vs_independent_failed_symdiff")}),
            "failed_check_tally": {},
        }
        for r in rs:
            for cid in (r.get("gate_failed_checks") or []):
                summaries[grp]["failed_check_tally"][cid] = summaries[grp]["failed_check_tally"].get(cid, 0) + 1

    # unique candidate_id view (prefer ring2 non-copy rows; record consistency across copies)
    uniq: dict = {}
    for r in results:
        cid = r.get("candidate_id")
        if cid not in uniq:
            uniq[cid] = {"candidate_id": cid, "copies": [], "species": r.get("species"),
                         "gate_passed_values": set(), "failed_checks_values": set()}
        uniq[cid]["copies"].append(r.get("manifest"))
        uniq[cid]["gate_passed_values"].add(bool(r.get("gate_passed")))
        uniq[cid]["failed_checks_values"].add(tuple(sorted(r.get("gate_failed_checks") or [])))
    unique_summary = {}
    for cid, u in sorted(uniq.items(), key=lambda kv: str(kv[0])):
        unique_summary[cid] = {
            "copies": len(u["copies"]),
            "species": u["species"],
            "gate_passed": (True in u["gate_passed_values"] and len(u["gate_passed_values"]) == 1),
            "consistent_across_copies": len(u["gate_passed_values"]) == 1 and len(u["failed_checks_values"]) == 1,
            "failed_checks": list(next(iter(u["failed_checks_values"]))) if len(u["failed_checks_values"]) == 1 else None,
        }

    out = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "gate": {"path": str(VERIFIER.relative_to(REPO)), "sha256": gate_sha,
                 "version": gate_version, "selftest_tail": selftest_tail,
                 "selftest_ok": bool(st.returncode == 0 and "/" in selftest_tail)},
        "candidate_sets": {
            "round2": "all gate manifests under runs/round2 (T-2, T-3, T-4, refutation-audit copies, PO-1/PO-2 v7 rechecks)",
            "round1_extra": "frozen Round-1 P2-W04-CLOSEDWALK-FCC, P2-W22-MS-QUAD-47, POD1C-FINITE-POSET-ANSATZ fresh v7 reruns",
        },
        "audit_runtime_seconds": round(elapsed, 2),
        "summaries": summaries,
        "unique_candidates": unique_summary,
        "candidates": results,
    }
    out_path = POD / "sync2_audit_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    compact = {
        "gate": out["gate"],
        "audit_runtime_seconds": out["audit_runtime_seconds"],
        "summaries": summaries,
        "unique_candidates": unique_summary,
    }
    print(json.dumps(compact, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
