#!/usr/bin/env python3
"""Pod-3 artifact/schema validator (worker p3-w23, subteam artifact_validation).

Read-only inspection of the pod directory runs/round1/pod3_globald:

  (a) the OFFICIAL roots (root resolution, final validation pass) are
      workers_lead/p3-w01 .. workers_lead/p3-w23 and candidates_lead/: each
      official worker directory contains submission.json, a .py script,
      output.json and README.md;
  (b) every submission.json parses, names its own directory as agent, declares
      pod "pod3_globald", has a non-empty claim, a status from the campaign
      vocabulary, lists scripts/outputs/files, and has a closed_bucket_check
      whose closest_buckets is a non-empty list of ints in 1..28 and whose
      why_not_closed has at least 40 stripped characters;
  (c) every candidate directory under candidates_lead/ contains manifest.json,
      evaluate.py, output.json and gate_result.json.  Manifest metadata is
      checked against the requirements of checks/verify_candidate.py
      (candidate_id, species1, claim>=20, definitions>=20, metric_name>=5,
      direction higher_is_better, existing script, source.pod/agent non-empty,
      novelty.closest_buckets 1..28 non-empty, why_not_any_closed_bucket>=40,
      prior_art_queries non-empty).  output.json must be an object with
      species1, metric_name, direction and finite numeric values under the
      exact keys d4,d5,d6,d7.  gate_result.json must parse as an object with a
      JSON-boolean "passed", and its verdict is compared with an independent
      recomputation of the gate inequalities d=5,6,7 strictly greater than
      (3/7)^d (reported as expected_pass);
  (d) emits one machine-readable JSON object on stdout with the keys
      headcount_expected, workers_complete, issues and candidates (plus
      summary/details/supplementary).

The script never reads outside the pod root, never executes evaluators, and
writes nothing unless --json-out is passed.  It is robust to absent
directories, absent files and malformed JSON.

Roster update: the pod lead redirected this worker's writes to
workers_lead/p3-w23/.  Root resolution for the final validation pass makes the
OFFICIAL primary roots workers_lead/p3-w01..p3-w23 and candidates_lead/; the
old workers/ and candidates/ directories are quarantined backup / pre-redirect
leftovers.  They are reported only as information under
"supplementary.quarantined_legacy" and are NEVER counted as errors or in the
required top-level keys.
"""
from __future__ import annotations

import argparse
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path

VALIDATOR_VERSION = "1.1"
HEADCOUNT_EXPECTED = 24  # 23 direct workers + pod lead
WORKER_COUNT = 23
WORKER_NAMES = tuple(f"p3-w{i:02d}" for i in range(1, WORKER_COUNT + 1))
POD_NAME = "pod3_globald"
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
REQUIRED_CANDIDATE_FILES = ("manifest.json", "evaluate.py", "output.json", "gate_result.json")
DIM_KEYS = ("d4", "d5", "d6", "d7")


# --------------------------------------------------------------------------- #
# Small helpers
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
    """True iff the resolved path is inside (or equal to) the resolved root."""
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
    except Exception as exc:  # noqa: BLE001 - validator must never crash on a bad file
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


# --------------------------------------------------------------------------- #
# Worker validation
# --------------------------------------------------------------------------- #
def validate_worker_dir(
    wdir: Path, rel: str, name: str, pod_root: Path, self_dir: Path | None = None
) -> tuple[dict, list, list, list]:
    """Validate one worker directory. Returns (info, errors, warnings, missing)."""
    errors: list = []
    warnings: list = []
    missing: list = []
    present_files: list = []
    info: dict = {
        "worker": name,
        "dir_exists": False,
        "complete": False,
        "present_files": present_files,
        "missing": missing,
        "errors": [],
        "warnings": [],
        "submission_agent": None,
        "status": None,
    }

    def err(code: str, detail: object, sub: str | None = None) -> None:
        errors.append(_issue("error", code, rel if sub is None else f"{rel}/{sub}", detail))

    def warn(code: str, detail: object, sub: str | None = None) -> None:
        warnings.append(_issue("warning", code, rel if sub is None else f"{rel}/{sub}", detail))

    def finish() -> tuple[dict, list, list, list]:
        info["errors"] = [i["code"] for i in errors]
        info["warnings"] = [i["code"] for i in warnings]
        info["complete"] = bool(info["dir_exists"]) and len(errors) == 0
        return info, errors, warnings, missing

    if not _safe_is_dir(wdir):
        exists = False
        try:
            exists = wdir.exists() or wdir.is_symlink()
        except OSError:
            exists = False
        if exists:
            err("worker_path_not_directory", "path exists but is not a readable directory")
        else:
            err(
                "worker_dir_missing",
                "worker directory is absent (required: submission.json, a .py script, output.json, README.md)",
            )
        missing.append(rel)
        return finish()

    info["dir_exists"] = True
    if not _within(wdir, pod_root):
        err("path_escapes_pod", "worker directory resolves outside the pod root; refused to inspect")
        return finish()
    try:
        entries = sorted(wdir.iterdir(), key=lambda p: p.name)
    except OSError as exc:
        err("worker_dir_unreadable", f"cannot list worker directory: {type(exc).__name__}: {exc}")
        return finish()
    files = []
    for entry in entries:
        if _safe_is_file(entry):
            files.append(entry)
    file_names = {p.name for p in files}
    present_files.extend(sorted(file_names))

    # ---- submission.json -------------------------------------------------- #
    if "submission.json" not in file_names:
        missing.append(f"{rel}/submission.json")
        err("worker_file_missing", "required file submission.json is absent", "submission.json")
    else:
        spath = wdir / "submission.json"
        if not _within(spath, pod_root):
            err("path_escapes_pod", "submission.json resolves outside pod root; refused to read", "submission.json")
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
                info["submission_agent"] = agent if isinstance(agent, str) else None
                if not isinstance(agent, str) or not agent.strip():
                    err(
                        "submission_agent_missing",
                        "submission.agent must be a non-empty string matching the worker directory name",
                        "submission.json",
                    )
                elif agent.strip() != name:
                    err(
                        "submission_agent_mismatch",
                        f"submission.agent={agent!r} does not match directory name {name!r}",
                        "submission.json",
                    )
                pod = data.get("pod")
                if not isinstance(pod, str) or pod.strip() != POD_NAME:
                    err("submission_pod_mismatch", f"submission.pod={pod!r}, expected {POD_NAME!r}", "submission.json")
                claim = data.get("claim")
                if not isinstance(claim, str) or not claim.strip():
                    err("submission_claim_empty", "submission.claim must be a non-empty string", "submission.json")
                status = data.get("status")
                if isinstance(status, str):
                    info["status"] = status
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
                scripts_val = data.get("scripts")
                if (
                    isinstance(scripts_val, list)
                    and len(scripts_val) > 0
                    and all(isinstance(x, str) for x in scripts_val)
                    and not any(x.strip().lower().endswith(".py") for x in scripts_val)
                ):
                    warn("submission_scripts_no_py", "submission.scripts lists no .py file", "submission.json")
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
                        err(
                            "submission_why_not_closed_invalid",
                            f"closed_bucket_check.why_not_closed must be a string; got {type(why).__name__}",
                            "submission.json",
                        )
                    elif len(why.strip()) < 40:
                        err(
                            "submission_why_not_closed_too_short",
                            f"closed_bucket_check.why_not_closed has stripped length {len(why.strip())}, need >= 40",
                            "submission.json",
                        )
                # Advisory template fields (templates/SUBMISSION_TEMPLATE.json)
                subteam = data.get("subteam")
                if not isinstance(subteam, str) or not subteam.strip():
                    warn("submission_subteam_missing", "template field subteam is absent or empty", "submission.json")
                if "is_candidate" not in data:
                    warn("submission_is_candidate_missing", "template field is_candidate is absent", "submission.json")
                elif not isinstance(data.get("is_candidate"), bool):
                    warn("submission_is_candidate_nonbool", "template field is_candidate should be a boolean", "submission.json")
                if "gate_passed" in data and not isinstance(data.get("gate_passed"), bool):
                    warn("submission_gate_passed_nonbool", "template field gate_passed should be a boolean when present", "submission.json")
                falsifier = data.get("falsifier")
                if not isinstance(falsifier, str) or not falsifier.strip():
                    warn("submission_falsifier_missing", "template field falsifier is absent or empty", "submission.json")

    # ---- at least one .py script directly in the worker dir --------------- #
    if not any(p.suffix == ".py" for p in files):
        missing.append(f"{rel}/*.py")
        err("worker_py_script_missing", "no .py script file directly inside the worker directory")

    # ---- output.json ------------------------------------------------------ #
    if "output.json" not in file_names:
        missing.append(f"{rel}/output.json")
        err("worker_file_missing", "required file output.json is absent", "output.json")
    else:
        opath = wdir / "output.json"
        if not _within(opath, pod_root):
            err("path_escapes_pod", "output.json resolves outside pod root; refused to read", "output.json")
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
                # Shell redirection into the validator's own output.json
                # truncates it to zero bytes before this process reads it; the
                # fresh valid report replaces it when this run finishes.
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
        if not _within(rpath, pod_root):
            err("path_escapes_pod", "README.md resolves outside pod root; refused to read", "README.md")
        else:
            text, read_err = _read_text_file(rpath)
            if read_err is not None:
                err("readme_unreadable", read_err, "README.md")
            elif not text.strip():
                err("readme_empty", "README.md is empty", "README.md")

    return finish()


# --------------------------------------------------------------------------- #
# Candidate validation
# --------------------------------------------------------------------------- #
def validate_candidate_dir(cdir: Path, rel: str, pod_root: Path) -> tuple[dict, list, list, list]:
    """Validate one candidate directory. Returns (info, errors, warnings, missing)."""
    errors: list = []
    warnings: list = []
    missing: list = []
    present_files: list = []
    info: dict = {
        "dir": rel,
        "dir_exists": False,
        "complete": False,
        "present_files": present_files,
        "missing": missing,
        "errors": [],
        "warnings": [],
        "candidate_id": None,
        "gate_passed": False,
        "expected_pass": False,
        "values": {},
    }

    def err(code: str, detail: object) -> None:
        errors.append(_issue("error", code, rel, detail))

    def warn(code: str, detail: object) -> None:
        warnings.append(_issue("warning", code, rel, detail))

    def finish() -> tuple[dict, list, list, list]:
        info["errors"] = [i["code"] for i in errors]
        info["warnings"] = [i["code"] for i in warnings]
        info["complete"] = bool(info["dir_exists"]) and len(errors) == 0
        return info, errors, warnings, missing

    if not _safe_is_dir(cdir):
        err("candidate_dir_missing", "candidate path is absent or not a readable directory")
        missing.append(rel)
        return finish()

    info["dir_exists"] = True
    if not _within(cdir, pod_root):
        err("path_escapes_pod", "candidate directory resolves outside the pod root; refused to inspect")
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
        if not _within(mpath, pod_root):
            err("path_escapes_pod", "manifest.json resolves outside pod root; refused to read")
        else:
            data, load_err = _load_json_file(mpath)
            if load_err is not None:
                err("manifest_parse_error", load_err)
            elif not isinstance(data, dict):
                err("manifest_not_object", f"manifest top-level JSON is {type(data).__name__}, expected object")
            else:
                manifest = data

    values: dict = {}
    if manifest is not None:
        cid_raw = manifest.get("candidate_id")
        if isinstance(cid_raw, str) and cid_raw.strip():
            info["candidate_id"] = cid_raw.strip()
        else:
            err("manifest.candidate_id_invalid", f"manifest.candidate_id={cid_raw!r}; must be a non-empty string")

        raw_species = manifest.get("species")
        if _norm_species(raw_species) != "species1":
            err(
                "manifest.species_invalid",
                f"manifest.species={raw_species!r}; required species1 (normalisation mirrors checks/verify_candidate.py)",
            )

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
        if not (isinstance(metric_name, str) and len(metric_name.strip()) >= 5):
            err(
                "manifest.metric_name_invalid",
                f"manifest.metric_name must be a string with >= 5 stripped chars; got {metric_name!r}",
            )

        mdir = manifest.get("direction")
        mdir_norm = _norm_direction(mdir)
        if mdir_norm not in DIRECTION_ACCEPTED:
            err("manifest.direction_invalid", f"manifest.direction={mdir!r}; expected higher_is_better")
        elif mdir_norm != "higher_is_better":
            warn(
                "manifest.direction_not_canonical",
                f"manifest.direction={mdir!r} is accepted by verify_candidate.py but not the canonical 'higher_is_better'",
            )

        script_raw = manifest.get("script")
        if not isinstance(script_raw, str) or not script_raw.strip():
            err("manifest.script_invalid", f"manifest.script must be a non-empty relative path string; got {script_raw!r}")
        else:
            spath = cdir / script_raw.strip()
            if not _within(spath, pod_root):
                err("manifest.script_outside_pod", f"manifest.script={script_raw!r} resolves outside the pod root")
            elif not _safe_is_file(spath):
                err(
                    "manifest.script_missing",
                    f"manifest.script={script_raw!r} does not resolve to an existing file relative to the manifest directory",
                )
            elif script_raw.strip() not in ("evaluate.py", "./evaluate.py"):
                warn(
                    "manifest.script_not_evaluate_py",
                    f"manifest.script={script_raw!r} is not evaluate.py (existing; required evaluate.py is checked separately)",
                )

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
            warn(
                "manifest.source_pod_not_pod3_globald",
                f"manifest.source.pod={source.get('pod')!r} (advisory; non-empty is the verifier requirement)",
            )

        novelty = manifest.get("novelty")
        if not isinstance(novelty, dict):
            err("manifest.novelty_invalid", "manifest.novelty must be an object with Buckets 1-28 attestation")
        else:
            closest = novelty.get("closest_buckets")
            if not _valid_buckets(closest):
                err(
                    "manifest.closest_buckets_invalid",
                    f"novelty.closest_buckets={closest!r}; must be a non-empty list of ints in 1..28",
                )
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
                err(
                    "manifest.prior_art_queries_invalid",
                    f"novelty.prior_art_queries={queries!r}; must be a non-empty list of non-empty strings",
                )

    # ---- output.json ------------------------------------------------------ #
    output: dict | None = None
    manifest_metric = manifest.get("metric_name") if isinstance(manifest, dict) else None
    if have["output.json"]:
        opath = cdir / "output.json"
        if not _within(opath, pod_root):
            err("path_escapes_pod", "output.json resolves outside pod root; refused to read")
        else:
            data, load_err = _load_json_file(opath)
            if load_err is not None:
                err("output_parse_error", load_err)
            elif not isinstance(data, dict):
                err("output.not_object", f"output.json top-level JSON is {type(data).__name__}, expected object")
            else:
                output = data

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
                err(
                    "output.candidate_id_mismatch",
                    f"output.candidate_id={out_cid!r} differs from manifest.candidate_id={manifest_cid!r}",
                )

        out_metric = output.get("metric_name")
        if not (isinstance(out_metric, str) and len(out_metric.strip()) >= 5):
            err("output.metric_name_invalid", f"output.metric_name must be a string with >= 5 stripped chars; got {out_metric!r}")
        elif isinstance(manifest_metric, str) and out_metric.strip() != manifest_metric.strip():
            warn(
                "output.metric_name_differs_from_manifest",
                f"output.metric_name={out_metric!r} differs from manifest.metric_name={manifest_metric!r} (advisory)",
            )

        odir = output.get("direction")
        odir_norm = _norm_direction(odir)
        if odir_norm not in DIRECTION_ACCEPTED:
            err("output.direction_invalid", f"output.direction={odir!r}; expected higher_is_better")
        elif odir_norm != "higher_is_better":
            warn(
                "output.direction_not_canonical",
                f"output.direction={odir!r} is accepted by verify_candidate.py but not the canonical 'higher_is_better'",
            )

        raw_values = output.get("values")
        if not isinstance(raw_values, dict):
            err("output.values_invalid", f"output.values must be an object with d4,d5,d6,d7; got {type(raw_values).__name__}")
        else:
            for d in (4, 5, 6, 7):
                key = f"d{d}"
                if key not in raw_values:
                    alias = next(
                        (a for a in (f"d={d}", str(d), f"dimension_{d}", f"d_{d}") if a in raw_values),
                        None,
                    )
                    extra = (
                        f" (verifier-accepted alias {alias!r} is present, but the Pod-3 contract requires the exact key {key!r})"
                        if alias
                        else ""
                    )
                    err("output.value_missing", f"output.values[{key!r}] is missing{extra}")
                elif not _finite_number(raw_values[key]):
                    err(
                        "output.value_not_finite",
                        f"output.values[{key!r}]={raw_values[key]!r} is not a finite non-boolean number",
                    )
            for d in (4, 5, 6, 7):
                key = f"d{d}"
                if key in raw_values and _finite_number(raw_values[key]):
                    values[key] = raw_values[key]
            if len(values) == 4:
                beats = all(float(values[f"d{d}"]) > (3.0 / 7.0) ** d for d in (5, 6, 7))
                info["expected_pass"] = bool(beats)
    info["values"] = values

    # ---- gate_result.json ------------------------------------------------- #
    gate: dict | None = None
    if have["gate_result.json"]:
        gpath = cdir / "gate_result.json"
        if not _within(gpath, pod_root):
            err("path_escapes_pod", "gate_result.json resolves outside pod root; refused to read")
        else:
            data, load_err = _load_json_file(gpath)
            if load_err is not None:
                err("gate_result_parse_error", load_err)
            elif not isinstance(data, dict):
                err("gate_result_not_object", f"gate_result.json top-level JSON is {type(data).__name__}, expected object")
            else:
                gate = data

    if gate is not None:
        passed_raw = gate.get("passed")
        declared: bool | None = passed_raw if isinstance(passed_raw, bool) else None
        if declared is None:
            err("gate_result.passed_invalid", f"gate_result.passed={passed_raw!r}; must be a JSON boolean")
        else:
            info["gate_passed"] = declared
        failed = gate.get("failed_checks")
        if isinstance(failed, list):
            if declared is True and len(failed) > 0:
                err(
                    "gate_result.passed_with_failed_checks",
                    f"gate_result.passed=True but failed_checks={failed!r} is non-empty",
                )
            if declared is False and len(failed) == 0 and "error" not in gate:
                warn(
                    "gate_result.failed_without_failed_checks",
                    "gate_result.passed=False with empty failed_checks and no error field (advisory)",
                )
        elif declared is False and "error" not in gate:
            warn("gate_result.failed_checks_missing", "gate_result.passed=False without a failed_checks list or error field")
        if declared is True and "raw_output" not in gate:
            warn("gate_result.raw_output_missing", "gate_result.passed=True but raw_output is absent from the gate record")

        checks = gate.get("checks")
        if isinstance(checks, list):
            by_id = {}
            for check in checks:
                if isinstance(check, dict) and isinstance(check.get("id"), str):
                    by_id[check["id"]] = check
            for d in (5, 6, 7):
                check_id = f"species1.beats_local_decay.d{d}"
                check = by_id.get(check_id)
                if check is None or not isinstance(check.get("passed"), bool):
                    continue
                key = f"d{d}"
                if key in values:
                    computed = float(values[key]) > (3.0 / 7.0) ** d
                    if check["passed"] != computed:
                        err(
                            "gate_result.inequality_mismatch",
                            f"gate_result check {check_id} has passed={check['passed']} but output.json values[{key!r}]="
                            f"{values[key]!r} gives {key} > (3/7)^{d} = {(3.0 / 7.0) ** d!r} -> {computed}",
                        )
                elif check["passed"] is True:
                    err(
                        "gate_result.inequality_mismatch",
                        f"gate_result check {check_id} passed=True but output.json has no finite values[{key!r}] to support it",
                    )
        else:
            warn("gate_result.checks_missing", "gate_result has no checks list; only the passed flag was compared")

        if declared is not None and declared != info["expected_pass"]:
            failed_list = failed if isinstance(failed, list) else []
            inequality_only = len(failed_list) > 0 and all(
                isinstance(item, str) and not item.startswith("species1.beats_local_decay") for item in failed_list
            )
            if declared is False and info["expected_pass"] is True and inequality_only:
                warn(
                    "gate_mismatch_explained",
                    "expected_pass=True but gate_result.passed=False; gate failed only non-inequality checks: "
                    f"{failed_list!r}",
                )
            else:
                err(
                    "gate_mismatch",
                    f"gate_result.passed={declared} does not match independent recomputation of d5,d6,d7 > (3/7)^d "
                    f"(expected_pass={info['expected_pass']}; values={values!r}; failed_checks={failed!r})",
                )

        gate_cid = gate.get("candidate_id")
        manifest_cid = manifest.get("candidate_id") if isinstance(manifest, dict) else None
        if isinstance(gate_cid, str) and isinstance(manifest_cid, str) and gate_cid != manifest_cid:
            err(
                "gate_result.candidate_id_mismatch",
                f"gate_result.candidate_id={gate_cid!r} differs from manifest.candidate_id={manifest_cid!r}",
            )

        raw_out = gate.get("raw_output")
        if isinstance(raw_out, dict):
            raw_vals = raw_out.get("values")
            if isinstance(raw_vals, dict):
                for d in (4, 5, 6, 7):
                    key = f"d{d}"
                    if key not in raw_vals or key not in values:
                        continue
                    if not _finite_number(raw_vals[key]):
                        warn(
                            "gate_result.raw_output_value_not_finite",
                            f"gate_result.raw_output.values[{key!r}]={raw_vals[key]!r} is not a finite number",
                        )
                        continue
                    if float(raw_vals[key]) != float(values[key]):
                        err(
                            "gate_result.raw_output_value_mismatch",
                            f"gate_result.raw_output.values[{key!r}]={raw_vals[key]!r} differs from captured "
                            f"output.json values[{key!r}]={values[key]!r} (stale or inconsistent gate record)",
                        )

    return finish()


def validate_candidates_dir(base: Path, pod_root: Path, label: str) -> dict:
    """Validate every candidate directory directly under *base*."""
    errors: list = []
    warnings: list = []
    missing: list = []
    candidates: dict = {}
    details: dict = {}
    present_dirs: list = []
    aggregate = {
        "candidates": candidates,
        "details": details,
        "issues": errors,
        "warnings": warnings,
        "missing": missing,
        "present_dirs": present_dirs,
    }
    if not _safe_is_dir(base):
        warnings.append(
            _issue(
                "warning",
                "candidates_dir_missing",
                label,
                "candidates directory is absent or not a directory; zero candidates validated",
            )
        )
        return aggregate
    if not _within(base, pod_root):
        errors.append(
            _issue("error", "path_escapes_pod", label, "candidates directory resolves outside pod root; refused to inspect")
        )
        return aggregate
    try:
        entries = sorted(base.iterdir(), key=lambda p: p.name)
    except OSError as exc:
        errors.append(_issue("error", "candidates_dir_unreadable", label, f"cannot list candidates directory: {exc}"))
        return aggregate
    for entry in entries:
        if _safe_is_dir(entry):
            present_dirs.append(entry.name)
            rel = f"{label}/{entry.name}"
            info, e, w, m = validate_candidate_dir(entry, rel, pod_root)
            errors.extend(e)
            warnings.extend(w)
            missing.extend(m)
            cid = info.get("candidate_id") or entry.name
            key = cid
            if key in candidates:
                errors.append(
                    _issue(
                        "error",
                        "duplicate_candidate_id",
                        rel,
                        f"candidate_id {cid!r} is already used by another candidate directory; key disambiguated as {entry.name!r}",
                    )
                )
                key = entry.name
                suffix = 2
                while key in candidates:
                    key = f"{entry.name}#{suffix}"
                    suffix += 1
            candidates[key] = {
                "gate_passed": bool(info.get("gate_passed", False)),
                "values": info.get("values", {}),
                "expected_pass": bool(info.get("expected_pass", False)),
            }
            details[key] = info
        else:
            warnings.append(
                _issue(
                    "warning",
                    "unexpected_file_in_candidates",
                    f"{label}/{entry.name}",
                    "non-directory entry under candidates/; ignored",
                )
            )
    return aggregate


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def _find_default_pod_root(here: Path) -> Path:
    for candidate in [here, *here.parents]:
        if _safe_is_dir(candidate / "workers") and _safe_is_dir(candidate / "candidates"):
            return candidate
    # here = <pod>/workers_lead/p3-w23 -> parents[1] = <pod>
    if len(here.parents) > 1:
        return here.parents[1]
    return here


def build_report(pod_root: Path, here: Path) -> dict:
    issues: list = []
    warnings: list = []
    missing: list = []

    # ---- (a)/(b) OFFICIAL workers_lead/p3-w01 .. p3-w23 ------------------- #
    workers_dir = pod_root / "workers_lead"
    worker_details: dict = {}
    for name in WORKER_NAMES:
        wdir = workers_dir / name
        info, e, w, m = validate_worker_dir(wdir, f"workers_lead/{name}", name, pod_root, self_dir=here)
        worker_details[name] = info
        issues.extend(e)
        warnings.extend(w)
        missing.extend(m)
    workers_complete = sum(1 for info in worker_details.values() if info["complete"])

    if _safe_is_dir(workers_dir):
        try:
            children = sorted(workers_dir.iterdir(), key=lambda p: p.name)
        except OSError as exc:
            warnings.append(_issue("warning", "workers_dir_unreadable", "workers_lead", f"cannot list workers_lead/: {exc}"))
            children = []
        expected = set(WORKER_NAMES)
        for child in children:
            if child.name not in expected:
                warnings.append(
                    _issue(
                        "warning",
                        "unexpected_worker_entry",
                        f"workers_lead/{child.name}",
                        "non-worker entry under official workers_lead/ (expected p3-w01..p3-w23 only; e.g. the pod3-lead aggregate is informational)",
                    )
                )
    else:
        warnings.append(
            _issue("warning", "workers_dir_missing", "workers_lead", "official workers_lead directory is absent or not a directory")
        )

    # ---- (c) OFFICIAL candidates_lead/ ------------------------------------ #
    cand = validate_candidates_dir(pod_root / "candidates_lead", pod_root, "candidates_lead")
    issues.extend(cand["issues"])
    warnings.extend(cand["warnings"])
    missing.extend(cand["missing"])

    # ---- quarantine (INFORMATIONAL ONLY): legacy workers/ + candidates/ --- #
    legacy_issues: list = []
    legacy_warnings: list = []
    legacy_missing: list = []
    legacy_details: dict = {}
    legacy_workers_dir = pod_root / "workers"
    if _safe_is_dir(legacy_workers_dir):
        try:
            legacy_entries = sorted(legacy_workers_dir.iterdir(), key=lambda p: p.name)
        except OSError as exc:
            legacy_warnings.append(
                _issue("warning", "legacy_workers_dir_unreadable", "workers", f"cannot list quarantined workers/: {exc}")
            )
            legacy_entries = []
        for entry in legacy_entries:
            if _safe_is_dir(entry) and re.fullmatch(r"p3-w\d\d", entry.name):
                info, e, w, m = validate_worker_dir(entry, f"workers/{entry.name}", entry.name, pod_root)
                legacy_details[entry.name] = info
                legacy_issues.extend(e)
                legacy_warnings.extend(w)
                legacy_missing.extend(m)
    legacy_complete = sum(1 for info in legacy_details.values() if info["complete"])
    cand_legacy = validate_candidates_dir(pod_root / "candidates", pod_root, "candidates")

    stray_root: list = []
    try:
        for entry in sorted(pod_root.iterdir(), key=lambda p: p.name):
            if _safe_is_dir(entry) and re.fullmatch(r"p3[_-]w\d\d", entry.name):
                stray_root.append(entry.name)
    except OSError:
        pass

    supplementary = {
        "note": (
            "INFORMATIONAL ONLY. Official roots per root resolution (final validation pass) are "
            "workers_lead/p3-w01..p3-w23 and candidates_lead/; they populate the required top-level keys "
            "(headcount_expected, workers_complete, issues, candidates). The legacy workers/ and candidates/ "
            "directories are quarantined backup / pre-redirect leftovers; their diagnostics are recorded below "
            "for the record and are NOT included in top-level issues, warnings, missing_items, workers_complete "
            "or candidates."
        ),
        "quarantined_legacy": {
            "note": "Quarantined legacy roots (workers/ and candidates/); informational only, not counted as errors.",
            "workers": {
                "dir_exists": _safe_is_dir(legacy_workers_dir),
                "dirs_present": sorted(legacy_details),
                "workers_complete": legacy_complete,
                "worker_details": legacy_details,
                "issues": legacy_issues,
                "warnings": legacy_warnings,
                "missing_items": legacy_missing,
            },
            "candidates": {
                "candidates": cand_legacy["candidates"],
                "candidate_details": cand_legacy["details"],
                "candidate_dirs": cand_legacy["present_dirs"],
                "issues": cand_legacy["issues"],
                "warnings": cand_legacy["warnings"],
                "missing_items": cand_legacy["missing"],
            },
        },
        "stray_pod_root_dirs": stray_root,
    }

    summary = {
        "errors": len(issues),
        "warnings": len(warnings),
        "workers_expected": WORKER_COUNT,
        "workers_present": sum(1 for info in worker_details.values() if info["dir_exists"]),
        "workers_complete": workers_complete,
        "missing_item_count": len(missing),
        "candidate_dirs": cand["present_dirs"],
        "candidates_total": len(cand["candidates"]),
        "candidates_schema_clean": sorted(k for k, v in cand["details"].items() if v["complete"]),
        "candidates_gate_passed": sorted(k for k, v in cand["candidates"].items() if v["gate_passed"]),
        "candidates_expected_pass": sorted(k for k, v in cand["candidates"].items() if v["expected_pass"]),
        "candidates_gate_expected_match": sorted(
            k for k, v in cand["candidates"].items() if v["gate_passed"] == v["expected_pass"]
        ),
        "candidates_gate_expected_mismatch": sorted(
            k for k, v in cand["candidates"].items() if v["gate_passed"] != v["expected_pass"]
        ),
        "official_roots": {"workers": "workers_lead", "candidates": "candidates_lead"},
        "quarantined_legacy_info": {
            "workers_complete": legacy_complete,
            "workers_dirs_present": len(legacy_details),
            "candidates_total": len(cand_legacy["candidates"]),
            "note": "informational only; never counted in top-level errors/workers_complete/candidates",
        },
    }

    try:
        script_rel = str(here.joinpath("script.py").resolve().relative_to(pod_root.resolve()))
    except Exception:  # noqa: BLE001
        script_rel = str(here / "script.py")

    return {
        "headcount_expected": HEADCOUNT_EXPECTED,
        "workers_complete": workers_complete,
        "issues": issues,
        "candidates": cand["candidates"],
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "validator": {
            "name": "p3-w23-artifact-validator",
            "version": VALIDATOR_VERSION,
            "script": script_rel,
            "pod_root": str(pod_root),
            "headcount_semantics": "headcount_expected=24 = 23 direct workers + pod lead; workers_complete counts the 23 OFFICIAL directories workers_lead/p3-w01..p3-w23 satisfying the artifact contract; workers/ and candidates/ are quarantined legacy roots reported for information only",
        },
        "summary": summary,
        "warnings": warnings,
        "missing_items": missing,
        "worker_details": worker_details,
        "supplementary": supplementary,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Pod-3 artifact/schema validator (worker p3-w23)")
    parser.add_argument("--pod-root", default=None, help="pod3_globald directory (default: auto-detected)")
    parser.add_argument("--json-out", default=None, help="also write the JSON report to this path")
    args = parser.parse_args(argv)

    here = Path(__file__).resolve().parent
    if args.pod_root:
        pod_root = Path(args.pod_root).expanduser().resolve()
    else:
        pod_root = _find_default_pod_root(here)

    try:
        report = build_report(pod_root, here)
    except Exception as exc:  # noqa: BLE001 - always emit a machine-readable record
        report = {
            "headcount_expected": HEADCOUNT_EXPECTED,
            "workers_complete": 0,
            "issues": [
                _issue(
                    "error",
                    "validator_internal_error",
                    ".",
                    f"{type(exc).__name__}: {exc}",
                )
            ],
            "candidates": {},
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "validator": {"name": "p3-w23-artifact-validator", "version": VALIDATOR_VERSION},
            "summary": {"errors": 1, "warnings": 0},
            "warnings": [],
            "missing_items": [],
            "worker_details": {},
            "supplementary": {},
        }

    text = json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.json_out:
        Path(args.json_out).write_text(text, encoding="utf-8")
    print(text, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
