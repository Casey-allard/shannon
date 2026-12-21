#!/usr/bin/env python3
"""T-4 validator (worker p3-w23, Round 2 workstream t4_globald).

Read-only inspection of runs/round2/t4_globald/contrib/p3-wXX/ for the seven
official T-4 agents (p3-w01, p3-w02, p3-w03, p3-w12, p3-w18, p3-w20, p3-w23)
and of every candidate directory found beneath them.

Worker checks (deliverables from the T-4 assignment):
  * submission.json, at least one direct .py script, output.json, README.md;
  * submission.json parses as an object: agent matches directory name, pod is
    "pod3_globald", workstream is "t4_globald", non-empty claim, status from
    the campaign vocabulary, scripts/outputs/files non-empty lists of strings,
    closed_bucket_check.closest_buckets non-empty ints 1..28,
    closed_bucket_check.why_not_closed >= 40 stripped chars; advisory template
    fields is_candidate/gate_passed/falsifier/subteam are warnings only.

Candidate checks:
  * required files manifest.json, evaluate.py, output.json, gate_result.json;
  * manifest metadata mirrors the frozen checks/verify_candidate.py:
    candidate_id, species1, claim>=20, definitions>=20, metric_name>=5,
    direction higher_is_better, script relative + contained inside the
    candidate directory + existing, source.pod/agent non-empty,
    novelty.closest_buckets 1..28 non-empty, why_not_any_closed_bucket>=40,
    prior_art_queries non-empty;
  * output.json: object, species1, metric_name>=5, direction higher_is_better,
    finite non-boolean margins at d=4,5,6,7 found with the verifier's key
    aliases (canonical d4..d7 preferred), optional candidate_id matches;
  * gate_result.json: object, strict boolean "passed", gate_version reported
    and compared with the current frozen gate file's GATE_VERSION
    (v6/v7 are known compatible species-1 semantics; anything else is an
    error), failed_checks reported, stored species1.beats_local_decay.d5..d7
    check flags compared with an independent EXACT rational recomputation
    (Fraction(str(value)) > Fraction(3,7)^d * (1 + Fraction(STRICT_MARGIN)),
    STRICT_MARGIN parsed from the gate file), raw_output values compared with
    output.json, and passed vs expected_pass compared (explained mismatch is
    a warning only when passed=False and the gate failed solely on
    non-inequality checks).

Output: one JSON object on stdout (and optionally --json-out).  Never executes
evaluators; never writes outside --json-out; robust to absent/bad files.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

VALIDATOR_NAME = "t4-globald-p3-w23-validator"
VALIDATOR_VERSION = "1.0"
EXPECTED_AGENTS = ("p3-w01", "p3-w02", "p3-w03", "p3-w12", "p3-w18", "p3-w20", "p3-w23")
POD_NAME = "pod3_globald"
WORKSTREAM = "t4_globald"
STATUS_VOCAB = frozenset(
    {
        "proved (lean)",
        "proved (written proof)",
        "proved (written proof, independently reviewed)",
        "computer-assisted (exact arithmetic)",
        "numerical",
        "refuted",
        "conjecture",
        "killed",
    }
)
DIRECTION_ACCEPTED = frozenset({"higher_is_better", "higher", "higher_is_better_nonnegative"})
KNOWN_GATE_VERSIONS = frozenset({"2026-12-20-v6", "2026-12-20-v7"})
REQUIRED_CANDIDATE_FILES = ("manifest.json", "evaluate.py", "output.json", "gate_result.json")
DIM_CANONICAL = ("d4", "d5", "d6", "d7")


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def _short(value: object, limit: int = 300) -> str:
    text = value if isinstance(value, str) else repr(value)
    text = " ".join(str(text).split())
    if len(text) <= limit:
        return text
    return text[: max(0, limit - 3)] + "..."


def _finite_number(x: object) -> bool:
    if not isinstance(x, (int, float)) or isinstance(x, bool):
        return False
    try:
        return math.isfinite(float(x))
    except (OverflowError, ValueError, TypeError):
        return False


def _valid_buckets(x: object) -> bool:
    return (
        isinstance(x, list)
        and len(x) > 0
        and all(isinstance(b, int) and not isinstance(b, bool) and 1 <= b <= 28 for b in x)
    )


def _norm_species(raw: object) -> str | None:
    text = str(raw).strip().lower().replace("-", "_").replace(" ", "_")
    if text in {"species2", "species_2", "2", "multiplicative_functional", "multiplicative"}:
        return "species2"
    if text in {"species1", "species_1", "1", "d_asymptotic_obstruction", "d_asymptotic"}:
        return "species1"
    return None


def _norm_status(raw: object) -> str:
    return " ".join(str(raw).strip().split()).lower()


def _norm_direction(raw: object) -> str:
    return str(raw).strip().lower() if isinstance(raw, str) else ""


def _within(path: Path, root: Path) -> bool:
    try:
        rp = path.resolve()
        rr = root.resolve()
    except OSError:
        return False
    try:
        rp.relative_to(rr)
        return True
    except ValueError:
        return False


def _safe_is_dir(path: Path) -> bool:
    try:
        return path.is_dir()
    except OSError:
        return False


def _safe_is_file(path: Path) -> bool:
    try:
        return path.is_file()
    except OSError:
        return False


def _load_json_file(path: Path) -> tuple[object | None, str | None]:
    try:
        text = path.read_text(encoding="utf-8")
    except Exception as exc:  # noqa: BLE001
        return None, f"read_error: {type(exc).__name__}: {_short(str(exc), 200)}"
    try:
        return json.loads(text), None
    except Exception as exc:  # noqa: BLE001
        return None, f"json_error: {type(exc).__name__}: {_short(str(exc), 200)}"


def _read_text_file(path: Path) -> tuple[str | None, str | None]:
    try:
        return path.read_text(encoding="utf-8"), None
    except Exception as exc:  # noqa: BLE001
        return None, f"read_error: {type(exc).__name__}: {_short(str(exc), 200)}"


def _issue(severity: str, code: str, path: str, detail: object) -> dict:
    return {"severity": severity, "code": code, "path": path, "detail": _short(detail)}


def _get_dim_value(values: dict, d: int) -> object:
    """Mirror checks/verify_candidate.py::_get_dim_value."""
    for key in (f"d{d}", f"d={d}", str(d), f"dimension_{d}", f"d_{d}"):
        if key in values:
            return values[key]
    return None


def detect_gate(t4_root: Path) -> dict:
    """Read the current frozen gate version and STRICT_MARGIN from checks/."""
    campaign = t4_root.parents[2]  # t4_globald -> round2 -> runs -> campaign
    gate_path = campaign / "checks" / "verify_candidate.py"
    info = {
        "path": str(gate_path),
        "relpath": "checks/verify_candidate.py",
        "exists": False,
        "version": None,
        "strict_margin": 1e-9,
        "error": None,
    }
    try:
        text = gate_path.read_text(encoding="utf-8")
    except Exception as exc:  # noqa: BLE001
        info["error"] = f"{type(exc).__name__}: {_short(str(exc), 200)}"
        return info
    info["exists"] = True
    match = re.search(r'^GATE_VERSION\s*=\s*["\']([^"\']+)["\']', text, re.M)
    if match:
        info["version"] = match.group(1)
    match = re.search(r"^STRICT_MARGIN\s*=\s*([0-9eE.+\-]+)", text, re.M)
    if match:
        try:
            info["strict_margin"] = float(match.group(1))
        except ValueError:
            pass
    return info


# --------------------------------------------------------------------------- #
# worker validation
# --------------------------------------------------------------------------- #
def validate_worker_dir(
    wdir: Path, rel: str, name: str, t4_root: Path, self_dir: Path | None = None
) -> tuple[dict, list, list, list]:
    errors: list = []
    warnings: list = []
    missing: list = []
    present_files: list = []
    sub_summary: dict = {}
    info: dict = {
        "worker": name,
        "dir": rel,
        "present": False,
        "complete": False,
        "files": present_files,
        "missing": missing,
        "errors": [],
        "warnings": [],
        "submission": sub_summary,
    }

    def err(code: str, detail: object, sub: str | None = None) -> None:
        errors.append(_issue("error", code, rel if sub is None else f"{rel}/{sub}", detail))

    def warn(code: str, detail: object, sub: str | None = None) -> None:
        warnings.append(_issue("warning", code, rel if sub is None else f"{rel}/{sub}", detail))

    def finish() -> tuple[dict, list, list, list]:
        info["errors"] = [i["code"] for i in errors]
        info["warnings"] = [i["code"] for i in warnings]
        info["complete"] = bool(info["present"]) and len(errors) == 0
        return info, errors, warnings, missing

    if not _safe_is_dir(wdir):
        err("worker_dir_missing", "official T-4 agent directory is absent")
        missing.append(rel)
        return finish()
    info["present"] = True
    if not _within(wdir, t4_root):
        err("path_escapes_pod", "worker directory resolves outside the t4_globald root; refused to inspect")
        return finish()
    try:
        entries = sorted(wdir.iterdir(), key=lambda p: p.name)
    except OSError as exc:
        err("worker_dir_unreadable", f"cannot list directory: {type(exc).__name__}: {exc}")
        return finish()
    files = [entry for entry in entries if _safe_is_file(entry)]
    file_names = {p.name for p in files}
    present_files.extend(sorted(file_names))

    # ---- submission.json -------------------------------------------------- #
    if "submission.json" not in file_names:
        missing.append(f"{rel}/submission.json")
        err("worker_file_missing", "required file submission.json is absent", "submission.json")
    else:
        spath = wdir / "submission.json"
        if not _within(spath, t4_root):
            err("path_escapes_pod", "submission.json resolves outside t4 root; refused to read", "submission.json")
        else:
            data, load_err = _load_json_file(spath)
            if load_err is not None:
                err("submission_parse_error", load_err, "submission.json")
            elif not isinstance(data, dict):
                err(
                    "submission_not_object",
                    f"top-level JSON value is {type(data).__name__}, expected object",
                    "submission.json",
                )
            else:
                agent = data.get("agent")
                pod = data.get("pod")
                ws = data.get("workstream")
                claim = data.get("claim")
                status = data.get("status")
                sub_summary.update(
                    {
                        "agent": agent if isinstance(agent, str) else None,
                        "pod": pod if isinstance(pod, str) else None,
                        "workstream": ws if isinstance(ws, str) else None,
                        "status": status if isinstance(status, str) else None,
                        "claim_present": isinstance(claim, str) and bool(claim.strip()),
                        "is_candidate": data.get("is_candidate") if isinstance(data.get("is_candidate"), bool) else None,
                        "gate_passed": data.get("gate_passed") if isinstance(data.get("gate_passed"), bool) else None,
                        "scripts": data.get("scripts") if isinstance(data.get("scripts"), list) else None,
                        "outputs": data.get("outputs") if isinstance(data.get("outputs"), list) else None,
                        "files": data.get("files") if isinstance(data.get("files"), list) else None,
                    }
                )
                if not isinstance(agent, str) or not agent.strip():
                    err("submission_agent_missing", "submission.agent must be a non-empty string matching the directory name", "submission.json")
                elif agent.strip() != name:
                    err("submission_agent_mismatch", f"submission.agent={agent!r} does not match directory name {name!r}", "submission.json")
                if not isinstance(pod, str) or pod.strip() != POD_NAME:
                    err("submission_pod_mismatch", f"submission.pod={pod!r}, expected {POD_NAME!r}", "submission.json")
                if not isinstance(ws, str) or not ws.strip():
                    warn("submission_workstream_missing", "submission.workstream is absent or empty (expected t4_globald)", "submission.json")
                elif ws.strip() != WORKSTREAM:
                    err("submission_workstream_mismatch", f"submission.workstream={ws!r}, expected {WORKSTREAM!r}", "submission.json")
                if not isinstance(claim, str) or not claim.strip():
                    err("submission_claim_empty", "submission.claim must be a non-empty string", "submission.json")
                if not isinstance(status, str) or _norm_status(status) not in STATUS_VOCAB:
                    err(
                        "submission_status_invalid",
                        f"submission.status={status!r} is not in the campaign vocabulary {sorted(STATUS_VOCAB)}",
                        "submission.json",
                    )
                for key in ("scripts", "outputs", "files"):
                    val = data.get(key)
                    if (
                        not isinstance(val, list)
                        or len(val) == 0
                        or not all(isinstance(item, str) and item.strip() for item in val)
                    ):
                        err(
                            f"submission_{key}_invalid",
                            f"submission.{key} must be a non-empty list of non-empty relative path strings; got {val!r}",
                            "submission.json",
                        )
                    else:
                        for ref in val:
                            raw_ref = ref.strip()
                            parts = Path(raw_ref).parts
                            if raw_ref.startswith("/") or raw_ref.startswith("~") or ".." in parts:
                                warn(
                                    "submission_referenced_path_nonlocal",
                                    f"submission.{key} entry {ref!r} is not a plain relative path inside the worker dir",
                                    "submission.json",
                                )
                                continue
                            if not (wdir / raw_ref).exists():
                                warn(
                                    "submission_referenced_file_missing",
                                    f"submission.{key} entry {ref!r} does not exist under {rel}",
                                    "submission.json",
                                )
                cbc = data.get("closed_bucket_check")
                if not isinstance(cbc, dict):
                    err(
                        "submission_closed_bucket_check_invalid",
                        f"closed_bucket_check must be an object; got {type(cbc).__name__}",
                        "submission.json",
                    )
                else:
                    buckets = cbc.get("closest_buckets")
                    if not _valid_buckets(buckets):
                        err(
                            "submission_closest_buckets_invalid",
                            f"closed_bucket_check.closest_buckets={buckets!r}; must be a non-empty list of ints in 1..28",
                            "submission.json",
                        )
                    why = cbc.get("why_not_closed")
                    if not isinstance(why, str):
                        err("submission_why_not_closed_invalid", "closed_bucket_check.why_not_closed must be a string", "submission.json")
                    elif len(why.strip()) < 40:
                        err(
                            "submission_why_not_closed_too_short",
                            f"closed_bucket_check.why_not_closed has stripped length {len(why.strip())}, need >= 40",
                            "submission.json",
                        )
                if "is_candidate" not in data:
                    warn("submission_is_candidate_missing", "template field is_candidate is absent", "submission.json")
                elif not isinstance(data.get("is_candidate"), bool):
                    warn("submission_is_candidate_nonbool", "template field is_candidate should be a boolean", "submission.json")
                if "gate_passed" not in data:
                    warn("submission_gate_passed_missing", "template field gate_passed is absent", "submission.json")
                elif not isinstance(data.get("gate_passed"), bool):
                    warn("submission_gate_passed_nonbool", "template field gate_passed should be a boolean", "submission.json")
                falsifier = data.get("falsifier")
                if not isinstance(falsifier, str) or not falsifier.strip():
                    warn("submission_falsifier_missing", "template field falsifier is absent or empty", "submission.json")
                subteam = data.get("subteam")
                if not isinstance(subteam, str) or not subteam.strip():
                    warn("submission_subteam_missing", "template field subteam is absent or empty", "submission.json")

    # ---- at least one direct .py script ----------------------------------- #
    if not any(p.suffix == ".py" for p in files):
        missing.append(f"{rel}/*.py")
        err("worker_py_script_missing", "no .py script file directly inside the worker directory")

    # ---- output.json (worker-level exact captured output) ----------------- #
    if "output.json" not in file_names:
        missing.append(f"{rel}/output.json")
        err("worker_file_missing", "required file output.json is absent", "output.json")
    else:
        opath = wdir / "output.json"
        if not _within(opath, t4_root):
            err("path_escapes_pod", "output.json resolves outside t4 root; refused to read", "output.json")
        else:
            own_dir = False
            if self_dir is not None:
                try:
                    own_dir = wdir.resolve() == self_dir.resolve()
                except OSError:
                    own_dir = False
            try:
                size = opath.stat().st_size
            except OSError:
                size = None
            data, load_err = _load_json_file(opath)
            if load_err is not None and own_dir and size == 0:
                warn(
                    "validator_self_output_pending",
                    "output.json of the validator's own directory is zero bytes because stdout is currently redirected into it; the fresh valid report replaces it at the end of this run",
                    "output.json",
                )
            elif load_err is not None:
                err("output_parse_error", load_err, "output.json")
            elif not isinstance(data, dict):
                warn(
                    "worker_output_not_object",
                    f"output.json top-level JSON is {type(data).__name__} (worker outputs have no fixed schema; advisory)",
                    "output.json",
                )

    # ---- README.md -------------------------------------------------------- #
    if "README.md" not in file_names:
        missing.append(f"{rel}/README.md")
        err("worker_file_missing", "required file README.md is absent", "README.md")
    else:
        rpath = wdir / "README.md"
        if not _within(rpath, t4_root):
            err("path_escapes_pod", "README.md resolves outside t4 root; refused to read", "README.md")
        else:
            text, read_err = _read_text_file(rpath)
            if read_err is not None:
                err("readme_unreadable", read_err, "README.md")
            elif not text.strip():
                err("readme_empty", "README.md is empty", "README.md")

    return finish()


# --------------------------------------------------------------------------- #
# candidate discovery / validation
# --------------------------------------------------------------------------- #
def find_candidate_dirs(wdir: Path) -> list[Path]:
    """Find candidate dirs under a worker dir robustly (never the worker dir itself)."""
    found: set[Path] = set()
    try:
        for manifest_path in wdir.rglob("manifest.json"):
            if _safe_is_file(manifest_path) and manifest_path.parent != wdir:
                found.add(manifest_path.parent)
    except OSError:
        pass
    for base_name in ("candidates", "candidates_lead", "candidate"):
        try:
            bases = list(wdir.rglob(base_name))
        except OSError:
            bases = []
        for base in bases:
            if not _safe_is_dir(base):
                continue
            try:
                children = sorted(base.iterdir(), key=lambda p: p.name)
            except OSError:
                continue
            for child in children:
                if _safe_is_dir(child) and child != wdir:
                    found.add(child)
    # keep only dirs strictly beneath wdir and drop parents of other candidates
    found = {p for p in found if _safe_is_dir(p) and p != wdir}
    minimal = []
    for p in sorted(found, key=lambda q: str(q)):
        if not any(parent in found and parent != p for parent in p.parents):
            minimal.append(p)
    return minimal


def validate_candidate_dir(
    cdir: Path, rel: str, t4_root: Path, gate_info: dict
) -> tuple[dict, list, list, list]:
    errors: list = []
    warnings: list = []
    missing: list = []
    present_files: list = []
    info: dict = {
        "dir": rel,
        "present": False,
        "complete": False,
        "files": present_files,
        "missing": missing,
        "errors": [],
        "warnings": [],
        "candidate_id": None,
        "species": None,
        "metric_name": None,
        "gate_version": None,
        "gate_passed": False,
        "passed": False,
        "failed_checks": [],
        "expected_failed_checks": [],
        "expected_pass": False,
        "gate_expected_match": False,
        "values": {},
    }

    def err(code: str, detail: object) -> None:
        errors.append(_issue("error", code, rel, detail))

    def warn(code: str, detail: object) -> None:
        warnings.append(_issue("warning", code, rel, detail))

    def finish() -> tuple[dict, list, list, list]:
        info["errors"] = [i["code"] for i in errors]
        info["warnings"] = [i["code"] for i in warnings]
        info["complete"] = bool(info["present"]) and len(errors) == 0
        info["passed"] = bool(info["gate_passed"])
        return info, errors, warnings, missing

    if not _safe_is_dir(cdir):
        err("candidate_dir_missing", "candidate path is absent or not a readable directory")
        missing.append(rel)
        return finish()
    info["present"] = True
    if not _within(cdir, t4_root):
        err("path_escapes_pod", "candidate directory resolves outside the t4_globald root; refused to inspect")
        return finish()
    try:
        entries = sorted(cdir.iterdir(), key=lambda p: p.name)
    except OSError as exc:
        err("candidate_dir_unreadable", f"cannot list candidate directory: {type(exc).__name__}: {exc}")
        return finish()
    present_files.extend(entry.name for entry in entries if _safe_is_file(entry))
    have = {fname: _safe_is_file(cdir / fname) for fname in REQUIRED_CANDIDATE_FILES}
    for fname in REQUIRED_CANDIDATE_FILES:
        if not have[fname]:
            missing.append(f"{rel}/{fname}")
            err("candidate_file_missing", f"required candidate file {fname} is absent")

    # ---- manifest.json ---------------------------------------------------- #
    manifest: dict | None = None
    if have["manifest.json"]:
        mpath = cdir / "manifest.json"
        if not _within(mpath, t4_root):
            err("path_escapes_pod", "manifest.json resolves outside t4 root; refused to read")
        else:
            data, load_err = _load_json_file(mpath)
            if load_err is not None:
                err("manifest_parse_error", load_err)
            elif not isinstance(data, dict):
                err("manifest_not_object", f"manifest top-level JSON is {type(data).__name__}, expected object")
            else:
                manifest = data

    raw_values: dict | None = None
    if manifest is not None:
        cid_raw = manifest.get("candidate_id")
        if isinstance(cid_raw, str) and cid_raw.strip():
            info["candidate_id"] = cid_raw.strip()
        else:
            err("manifest.candidate_id_invalid", f"manifest.candidate_id={cid_raw!r}; must be a non-empty string")

        raw_species = manifest.get("species")
        info["species"] = raw_species if isinstance(raw_species, str) else None
        if _norm_species(raw_species) != "species1":
            err("manifest.species_invalid", f"manifest.species={raw_species!r}; required species1 for T-4")

        claim = manifest.get("claim")
        if not (isinstance(claim, str) and len(claim.strip()) >= 20):
            err("manifest.claim_invalid", f"manifest.claim must be a string with >= 20 stripped chars; got {claim!r}")

        definitions = manifest.get("definitions")
        if not (isinstance(definitions, str) and len(definitions.strip()) >= 20):
            err(
                "manifest.definitions_invalid",
                f"manifest.definitions must be a string with >= 20 stripped chars; got {definitions!r}",
            )

        metric_name = manifest.get("metric_name")
        info["metric_name"] = metric_name if isinstance(metric_name, str) else None
        if not (isinstance(metric_name, str) and len(metric_name.strip()) >= 5):
            err("manifest.metric_name_invalid", f"manifest.metric_name must be a string with >= 5 stripped chars; got {metric_name!r}")

        mdir = _norm_direction(manifest.get("direction"))
        if mdir not in DIRECTION_ACCEPTED:
            err("manifest.direction_invalid", f"manifest.direction={manifest.get('direction')!r}; expected higher_is_better")
        elif mdir != "higher_is_better":
            warn("manifest.direction_not_canonical", f"manifest.direction={manifest.get('direction')!r} is a verifier-accepted alias")

        script_raw = manifest.get("script")
        if not isinstance(script_raw, str) or not script_raw.strip():
            err("manifest.script_invalid", f"manifest.script must be a non-empty relative path string; got {script_raw!r}")
        elif Path(script_raw.strip()).is_absolute():
            err("manifest.script_not_relative", f"manifest.script={script_raw!r}; gate v6/v7 requires a relative path contained in the manifest directory")
        else:
            spath = cdir / script_raw.strip()
            if not _within(spath, cdir):
                err("manifest.script_not_contained", f"manifest.script={script_raw!r} resolves outside the manifest directory (gate metadata.script_path_contained)")
            elif not _safe_is_file(spath):
                err("manifest.script_missing", f"manifest.script={script_raw!r} does not resolve to an existing file relative to the manifest directory")
            elif script_raw.strip() not in ("evaluate.py", "./evaluate.py"):
                warn("manifest.script_not_evaluate_py", f"manifest.script={script_raw!r} is not evaluate.py (required evaluate.py is checked separately)")

        source = manifest.get("source")
        source_ok = (
            isinstance(source, dict)
            and isinstance(source.get("pod"), str)
            and bool(source.get("pod", "").strip())
            and isinstance(source.get("agent"), str)
            and bool(source.get("agent", "").strip())
        )
        if not source_ok:
            err("manifest.source_invalid", f"manifest.source={source!r}; requires non-empty string pod and agent")
        elif source.get("pod", "").strip() != POD_NAME:
            warn("manifest.source_pod_not_pod3_globald", f"manifest.source.pod={source.get('pod')!r} (advisory; non-empty is the verifier requirement)")

        novelty = manifest.get("novelty")
        if not isinstance(novelty, dict):
            err("manifest.novelty_invalid", "manifest.novelty must be an object with Buckets 1-28 attestation")
        else:
            closest = novelty.get("closest_buckets")
            if not _valid_buckets(closest):
                err("manifest.closest_buckets_invalid", f"novelty.closest_buckets={closest!r}; must be a non-empty list of ints in 1..28")
            why = novelty.get("why_not_any_closed_bucket")
            if not isinstance(why, str):
                err("manifest.why_not_closed_invalid", "novelty.why_not_any_closed_bucket must be a string")
            elif len(why.strip()) < 40:
                err(
                    "manifest.why_not_closed_too_short",
                    f"novelty.why_not_any_closed_bucket has stripped length {len(why.strip())}, need >= 40",
                )
            queries = novelty.get("prior_art_queries")
            if not (
                isinstance(queries, list)
                and len(queries) > 0
                and all(isinstance(q, str) and q.strip() for q in queries)
            ):
                err("manifest.prior_art_queries_invalid", f"novelty.prior_art_queries={queries!r}; must be a non-empty list of non-empty strings")

    # ---- output.json ------------------------------------------------------ #
    output: dict | None = None
    manifest_metric = manifest.get("metric_name") if isinstance(manifest, dict) else None
    if have["output.json"]:
        opath = cdir / "output.json"
        if not _within(opath, t4_root):
            err("path_escapes_pod", "output.json resolves outside t4 root; refused to read")
        else:
            data, load_err = _load_json_file(opath)
            if load_err is not None:
                err("output_parse_error", load_err)
            elif not isinstance(data, dict):
                err("output.not_object", f"output.json top-level JSON is {type(data).__name__}, expected object")
            else:
                output = data

    values: dict = {}
    finite_dims: dict[int, bool] = {}
    beats: dict[int, bool] = {}
    if output is not None:
        raw_species = output.get("species")
        if _norm_species(raw_species) != "species1":
            err("output.species_invalid", f"output.species={raw_species!r}; required species1")
        out_cid = output.get("candidate_id")
        if out_cid is not None:
            manifest_cid = manifest.get("candidate_id") if isinstance(manifest, dict) else None
            if not isinstance(out_cid, str):
                err("output.candidate_id_invalid", f"output.candidate_id={out_cid!r}; must be absent or a string equal to manifest.candidate_id")
            elif isinstance(manifest_cid, str) and out_cid != manifest_cid:
                err("output.candidate_id_mismatch", f"output.candidate_id={out_cid!r} differs from manifest.candidate_id={manifest_cid!r}")
        out_metric = output.get("metric_name")
        if not (isinstance(out_metric, str) and len(out_metric.strip()) >= 5):
            err("output.metric_name_invalid", f"output.metric_name must be a string with >= 5 stripped chars; got {out_metric!r}")
        elif isinstance(manifest_metric, str) and out_metric.strip() != manifest_metric.strip():
            warn("output.metric_name_differs_from_manifest", f"output.metric_name={out_metric!r} differs from manifest.metric_name={manifest_metric!r} (advisory)")
        odir = _norm_direction(output.get("direction"))
        if odir not in DIRECTION_ACCEPTED:
            err("output.direction_invalid", f"output.direction={output.get('direction')!r}; expected higher_is_better")
        elif odir != "higher_is_better":
            warn("output.direction_not_canonical", f"output.direction={output.get('direction')!r} is a verifier-accepted alias")

        raw_values = output.get("values") if isinstance(output.get("values"), dict) else None
        if not isinstance(output.get("values"), dict):
            err("output.values_invalid", f"output.values must be an object with d4,d5,d6,d7; got {type(output.get('values')).__name__}")
        else:
            missing_exact = [k for k in DIM_CANONICAL if k not in raw_values]
            if missing_exact:
                alias_used = {k: str(_get_dim_value(raw_values, int(k[1:]))) for k in missing_exact if _get_dim_value(raw_values, int(k[1:])) is not None}
                if alias_used:
                    warn("output.values_noncanonical_keys", f"canonical keys {missing_exact} absent; verifier-accepted aliases used: {alias_used}")
                else:
                    err("output.values_missing_dims", f"output.values lacks finite margins for dims {missing_exact}")
            for d in (4, 5, 6, 7):
                got = _get_dim_value(raw_values, d)
                finite_dims[d] = _finite_number(got)
                if finite_dims[d]:
                    values[f"d{d}"] = got
                elif got is not None:
                    err("output.value_not_finite", f"output.values[d{d}]={got!r} is not a finite non-boolean number")
            # independent EXACT rational recomputation of gate v6/v7 species-1 beats
            margin_frac = Fraction(gate_info.get("strict_margin", 1e-9))
            for d in (5, 6, 7):
                if finite_dims.get(d):
                    baseline_exact = Fraction(3, 7) ** d
                    value_fraction = Fraction(str(float(values[f"d{d}"])))
                    beats[d] = bool(value_fraction > baseline_exact * (1 + margin_frac))
                else:
                    beats[d] = False
            all_finite = all(finite_dims.get(d, False) for d in (4, 5, 6, 7))
            expected_failed = [f"species1.beats_local_decay.d{d}" for d in (5, 6, 7) if not beats[d]]
            info["expected_failed_checks"] = expected_failed
            info["expected_pass"] = bool(all_finite and not expected_failed)
    else:
        info["expected_pass"] = False
        info["expected_failed_checks"] = ["output.values_finite_d4_d5_d6_d7"]
    info["values"] = values

    # ---- gate_result.json ------------------------------------------------- #
    gate: dict | None = None
    if have["gate_result.json"]:
        gpath = cdir / "gate_result.json"
        if not _within(gpath, t4_root):
            err("path_escapes_pod", "gate_result.json resolves outside t4 root; refused to read")
        else:
            data, load_err = _load_json_file(gpath)
            if load_err is not None:
                err("gate_result_parse_error", load_err)
            elif not isinstance(data, dict):
                err("gate_result_not_object", f"gate_result.json top-level JSON is {type(data).__name__}, expected object")
            else:
                gate = data

    if gate is not None:
        gver = gate.get("gate_version")
        info["gate_version"] = gver if isinstance(gver, str) else None
        expected_version = gate_info.get("version")
        if not isinstance(gver, str) or not gver.strip():
            err("gate_result.gate_version_missing", f"gate_result.gate_version={gver!r}; must be a non-empty string")
        elif expected_version is None:
            warn("gate_version_undetected", "could not read GATE_VERSION from checks/verify_candidate.py; any non-empty gate_version accepted")
        elif gver != expected_version:
            if gver in KNOWN_GATE_VERSIONS and expected_version in KNOWN_GATE_VERSIONS:
                warn(
                    "gate_result.version_not_current",
                    f"gate_result.gate_version={gver!r} differs from current frozen gate_version={expected_version!r} (known species-1-compatible versions {sorted(KNOWN_GATE_VERSIONS)})",
                )
            else:
                err(
                    "gate_result.gate_version_unknown",
                    f"gate_result.gate_version={gver!r} is not the current frozen gate_version={expected_version!r} nor a known compatible version",
                )

        passed_raw = gate.get("passed")
        declared: bool | None = passed_raw if isinstance(passed_raw, bool) else None
        if declared is None:
            err("gate_result.passed_invalid", f"gate_result.passed={passed_raw!r}; must be a JSON boolean")
        else:
            info["gate_passed"] = declared
        failed = gate.get("failed_checks")
        info["failed_checks"] = failed if isinstance(failed, list) else []

        checks = gate.get("checks")
        actual_failed: list = []
        if isinstance(checks, list):
            by_id = {}
            for check in checks:
                if isinstance(check, dict) and isinstance(check.get("id"), str):
                    by_id[check["id"]] = check
                if isinstance(check, dict) and check.get("passed") is False and isinstance(check.get("id"), str):
                    actual_failed.append(check["id"])
            info["checks_failed_from_check_list"] = actual_failed
            for d in (5, 6, 7):
                check_id = f"species1.beats_local_decay.d{d}"
                check = by_id.get(check_id)
                if check is None or not isinstance(check.get("passed"), bool):
                    continue
                if finite_dims.get(d):
                    if check["passed"] != beats[d]:
                        err(
                            "gate_result.inequality_mismatch",
                            f"gate_result check {check_id} has passed={check['passed']} but independent exact rational recomputation "
                            f"from output.json values[d{d}]={values[f'd{d}']!r} gives beats={beats[d]} (threshold (3/7)^{d}*(1+{gate_info.get('strict_margin')}))",
                        )
                elif check["passed"] is True:
                    err("gate_result.inequality_mismatch", f"gate_result check {check_id} passed=True but output.json has no finite d{d} value")
            if declared is True and len(actual_failed) > 0:
                err("gate_result.passed_with_failed_checks", f"gate_result.passed=True but its checks list contains failed checks {actual_failed!r}")
        else:
            warn("gate_result.checks_missing", "gate_result has no checks list; only passed/expected_pass and stored inequality recomputation available")
        if isinstance(failed, list):
            if declared is True and len(failed) > 0:
                err("gate_result.passed_with_failed_checks", f"gate_result.passed=True but failed_checks={failed!r} is non-empty")
            if isinstance(checks, list) and sorted(str(x) for x in failed) != sorted(str(x) for x in actual_failed):
                err(
                    "gate_result.failed_checks_inconsistent",
                    f"gate_result.failed_checks={failed!r} differs from failed ids derived from checks list={actual_failed!r}",
                )
            if declared is False and len(failed) == 0 and "error" not in gate and not actual_failed:
                warn("gate_result.failed_without_failed_checks", "gate_result.passed=False with empty failed_checks and no error field")
        elif declared is not None:
            warn("gate_result.failed_checks_missing", "gate_result has no failed_checks list")

        if declared is not None:
            info["gate_expected_match"] = bool(declared == info["expected_pass"])
            if declared != info["expected_pass"]:
                failed_list = failed if isinstance(failed, list) else []
                explained = (
                    declared is False
                    and info["expected_pass"] is True
                    and len(failed_list) > 0
                    and all(isinstance(item, str) and not item.startswith("species1.beats_local_decay") for item in failed_list)
                )
                if explained:
                    warn(
                        "gate_mismatch_explained",
                        f"expected_pass=True but gate_result.passed=False; gate failed only non-inequality checks: {failed_list!r}",
                    )
                else:
                    err(
                        "gate_mismatch",
                        f"gate_result.passed={declared} does not match independent exact recomputation expected_pass={info['expected_pass']} "
                        f"(values={values!r}; failed_checks={failed!r})",
                    )

        gate_cid = gate.get("candidate_id")
        manifest_cid = manifest.get("candidate_id") if isinstance(manifest, dict) else None
        if isinstance(gate_cid, str) and isinstance(manifest_cid, str) and gate_cid != manifest_cid:
            err("gate_result.candidate_id_mismatch", f"gate_result.candidate_id={gate_cid!r} differs from manifest.candidate_id={manifest_cid!r}")

        raw_out = gate.get("raw_output")
        if isinstance(raw_out, dict) and isinstance(raw_values, dict):
            raw_out_vals = raw_out.get("values")
            if isinstance(raw_out_vals, dict):
                for d in (4, 5, 6, 7):
                    g = _get_dim_value(raw_out_vals, d)
                    o = _get_dim_value(raw_values, d)
                    if _finite_number(g) and _finite_number(o) and float(g) != float(o):
                        err(
                            "gate_result.raw_output_value_mismatch",
                            f"gate_result.raw_output.values[d{d}]={g!r} differs from captured output.json values[d{d}]={o!r} (stale or inconsistent gate record)",
                        )
            else:
                warn("gate_result.raw_output_values_missing", "raw_output is present but has no values object")
        elif declared is True and raw_out is None:
            warn("gate_result.raw_output_missing", "gate_result.passed=True but raw_output is absent from the gate record")

    return finish()


# --------------------------------------------------------------------------- #
# report
# --------------------------------------------------------------------------- #
def build_report(t4_root: Path, here: Path, gate_info: dict) -> dict:
    errors: list = []
    warnings: list = []
    missing: list = []
    workers: dict = {}
    extra_workers: dict = {}
    extra_issues: list = []
    extra_warnings: list = []
    extra_missing: list = []
    candidates: dict = {}
    candidate_details: dict = {}
    candidate_paths: list = []

    contrib = t4_root / "contrib"
    present_workers: list = []
    extra_agents: list = []
    if not _safe_is_dir(contrib):
        errors.append(_issue("error", "contrib_dir_missing", "contrib", "contrib directory is absent or not a directory"))
    elif not _within(contrib, t4_root):
        errors.append(_issue("error", "path_escapes_pod", "contrib", "contrib directory resolves outside the t4 root"))
    else:
        try:
            entries = sorted(contrib.iterdir(), key=lambda p: p.name)
        except OSError as exc:
            errors.append(_issue("error", "contrib_dir_unreadable", "contrib", f"cannot list contrib/: {exc}"))
            entries = []
        for entry in entries:
            if not _safe_is_dir(entry):
                warnings.append(_issue("warning", "unexpected_file_in_contrib", f"contrib/{entry.name}", "non-directory entry under contrib/; ignored"))
                continue
            if not re.fullmatch(r"p3-w\d\d", entry.name):
                warnings.append(_issue("warning", "unexpected_contrib_entry", f"contrib/{entry.name}", "non p3-wXX entry under T-4 contrib/; informational"))
                continue
            present_workers.append(entry.name)
            if entry.name not in EXPECTED_AGENTS:
                extra_agents.append(entry.name)

    # Official 7 agents -> primary counts and top-level issues.
    for name in EXPECTED_AGENTS:
        wdir = contrib / name
        rel = f"contrib/{name}"
        info, e, w, m = validate_worker_dir(wdir, rel, name, t4_root, self_dir=here)
        workers[name] = info
        errors.extend(e)
        warnings.extend(w)
        missing.extend(m)

    # Extra p3-wXX dirs present under contrib/ -> inspected, reported separately
    # as informational (not part of the official 7-agent contract counts).
    for name in [x for x in present_workers if x not in EXPECTED_AGENTS]:
        wdir = contrib / name
        rel = f"contrib/{name}"
        info, e, w, m = validate_worker_dir(wdir, rel, name, t4_root, self_dir=here)
        extra_workers[name] = info
        extra_issues.extend(e)
        extra_warnings.extend(w)
        extra_missing.extend(m)

    # discover + validate candidates under every present p3-wXX worker
    for name in present_workers:
        wdir = contrib / name
        for cdir in find_candidate_dirs(wdir):
            try:
                rel = cdir.resolve().relative_to(t4_root.resolve()).as_posix()
            except ValueError:
                rel = f"contrib/{name}/" + cdir.name
                errors.append(_issue("error", "path_escapes_pod", rel, "candidate dir resolves outside the t4 root; skipped"))
                continue
            if not _within(cdir, t4_root):
                errors.append(_issue("error", "path_escapes_pod", rel, "candidate dir resolves outside the t4 root; skipped"))
                continue
            cinfo, ce, cw, cm = validate_candidate_dir(cdir, rel, t4_root, gate_info)
            errors.extend(ce)
            warnings.extend(cw)
            missing.extend(cm)
            candidate_paths.append(rel)
            cid = cinfo.get("candidate_id") or cdir.name
            key = cid
            if key in candidates:
                errors.append(
                    _issue(
                        "error",
                        "duplicate_candidate_id",
                        rel,
                        f"candidate_id {cid!r} already used; key disambiguated as {rel}",
                    )
                )
                key = rel
            candidates[key] = {
                "path": rel,
                "candidate_id": cinfo.get("candidate_id"),
                "species": cinfo.get("species"),
                "metric_name": cinfo.get("metric_name"),
                "gate_version": cinfo.get("gate_version"),
                "passed": bool(cinfo.get("gate_passed", False)),
                "gate_passed": bool(cinfo.get("gate_passed", False)),
                "failed_checks": cinfo.get("failed_checks", []),
                "expected_pass": bool(cinfo.get("expected_pass", False)),
                "expected_failed_checks": cinfo.get("expected_failed_checks", []),
                "gate_expected_match": bool(cinfo.get("gate_expected_match", False)),
                "values": cinfo.get("values", {}),
                "schema_clean": bool(cinfo.get("complete", False)),
                "errors": cinfo.get("errors", []),
                "warnings": cinfo.get("warnings", []),
            }
            candidate_details[key] = {
                "dir": rel,
                "present_files": cinfo.get("files", []),
                "missing": cinfo.get("missing", []),
                "complete": cinfo.get("complete", False),
                "candidate_id": cinfo.get("candidate_id"),
                "species": cinfo.get("species"),
                "metric_name": cinfo.get("metric_name"),
                "gate_version": cinfo.get("gate_version"),
                "gate_passed": bool(cinfo.get("gate_passed", False)),
                "passed": bool(cinfo.get("gate_passed", False)),
                "failed_checks": cinfo.get("failed_checks", []),
                "checks_failed_from_check_list": cinfo.get("checks_failed_from_check_list", []),
                "expected_pass": bool(cinfo.get("expected_pass", False)),
                "expected_failed_checks": cinfo.get("expected_failed_checks", []),
                "gate_expected_match": bool(cinfo.get("gate_expected_match", False)),
                "values": cinfo.get("values", {}),
                "errors": cinfo.get("errors", []),
                "warnings": cinfo.get("warnings", []),
            }

    official_complete = sum(1 for name in EXPECTED_AGENTS if workers.get(name, {}).get("complete"))
    extra_complete = sorted(name for name, info in extra_workers.items() if info.get("complete"))
    all_complete = official_complete + len(extra_complete)
    gate_passed_keys = sorted(k for k, v in candidates.items() if v["gate_passed"])
    gate_failed_keys = sorted(k for k, v in candidates.items() if not v["gate_passed"])
    expected_keys = sorted(k for k, v in candidates.items() if v["expected_pass"])
    mismatch_keys = sorted(k for k, v in candidates.items() if not v["gate_expected_match"])
    summary = {
        "errors": len(errors),
        "warnings": len(warnings),
        "missing_item_count": len(missing),
        "official_agents_expected": len(EXPECTED_AGENTS),
        "official_agents_present": sum(1 for n in EXPECTED_AGENTS if workers.get(n, {}).get("present")),
        "official_agents_complete": official_complete,
        "workers_complete": official_complete,
        "extra_agents_present": extra_agents,
        "extra_agents_complete": extra_complete,
        "extra_agent_errors": len(extra_issues),
        "extra_agent_warnings": len(extra_warnings),
        "extra_agent_missing_items": len(extra_missing),
        "workers_complete_including_extra": all_complete,
        "workers_validated": sorted(workers),
        "candidate_dirs_total": len(candidates),
        "candidate_paths": candidate_paths,
        "candidates_schema_clean": sorted(k for k, v in candidates.items() if v["schema_clean"]),
        "candidates_gate_passed": gate_passed_keys,
        "candidates_gate_failed": gate_failed_keys,
        "candidates_expected_pass": expected_keys,
        "candidates_gate_expected_match": sorted(k for k, v in candidates.items() if v["gate_expected_match"]),
        "candidates_gate_expected_mismatch": mismatch_keys,
        "gate_expected_version": gate_info.get("version"),
        "gate_strict_margin": gate_info.get("strict_margin"),
    }

    try:
        script_rel = str((here / "validate_t4.py").resolve().relative_to(t4_root.resolve()))
    except Exception:  # noqa: BLE001
        script_rel = str(here / "validate_t4.py")

    return {
        "validator": {
            "name": VALIDATOR_NAME,
            "version": VALIDATOR_VERSION,
            "script": script_rel,
            "root": str(t4_root),
            "gate_file": gate_info.get("path"),
            "gate_version_detected": gate_info.get("version"),
            "gate_strict_margin": gate_info.get("strict_margin"),
            "gate_detection_error": gate_info.get("error"),
        },
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "official_agent_count_expected": len(EXPECTED_AGENTS),
        "expected_official_agents": list(EXPECTED_AGENTS),
        "workers_complete": official_complete,
        "gate_expected_version": gate_info.get("version"),
        "summary": summary,
        "workers": workers,
        "extra_workers": extra_workers,
        "candidates": candidates,
        "candidate_details": candidate_details,
        "issues": errors,
        "warnings": warnings,
        "missing_items": missing,
        "extra_agent_issues": extra_issues,
        "extra_agent_warnings": extra_warnings,
        "extra_agent_missing_items": extra_missing,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="T-4 (t4_globald) worker/candidate validator, p3-w23")
    parser.add_argument("--root", default=None, help="t4_globald directory (default: auto-detected as HERE.parents[1])")
    parser.add_argument("--json-out", default=None, help="also write the JSON report to this path")
    args = parser.parse_args(argv)

    here = Path(__file__).resolve().parent
    t4_root = Path(args.root).expanduser().resolve() if args.root else here.parents[1]
    gate_info = detect_gate(t4_root)
    try:
        report = build_report(t4_root, here, gate_info)
    except Exception as exc:  # noqa: BLE001
        report = {
            "validator": {"name": VALIDATOR_NAME, "version": VALIDATOR_VERSION},
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "gate_expected_version": gate_info.get("version"),
            "summary": {"errors": 1, "warnings": 0},
            "workers": {},
            "candidates": {},
            "issues": [_issue("error", "validator_internal_error", ".", f"{type(exc).__name__}: {exc}")],
            "warnings": [],
            "missing_items": [],
        }
    text = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.json_out:
        Path(args.json_out).write_text(text, encoding="utf-8")
    print(text, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
