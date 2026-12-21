#!/usr/bin/env python3
"""p6-w03: metadata-bypass and manifest-integrity adversarial probe of the shared gate.

Black-box only: every probe writes a synthetic candidate directory inside a
temporary directory, invokes checks/verify_candidate.py as a subprocess, and
records the gate's passed flag, failed_checks, verifier exit code and selected
deterministic evidence.

No file outside this worker directory is modified.  All probes run in a
tempfile.TemporaryDirectory() that is removed on exit.  Nothing is imported
from checks/verify_candidate.py.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def _find_repo_root() -> Path:
    for base in (HERE, Path.cwd().resolve()):
        for p in (base, *base.parents):
            if (p / "lakefile.toml").is_file() and (p / "research").is_dir():
                return p
    raise RuntimeError("repository root containing lakefile.toml not found")


REPO_ROOT = _find_repo_root()


def _find_verifier(repo: Path) -> Path:
    for p in (HERE, *HERE.parents):
        candidate = p / "checks" / "verify_candidate.py"
        if candidate.is_file():
            return candidate
    matches = sorted(
        repo.glob("research/08_open_exploration/*144agent-global-tournament/checks/verify_candidate.py")
    )
    if len(matches) == 1:
        return matches[0]
    raise RuntimeError("could not locate shared verify_candidate.py")


VERIFIER = _find_verifier(REPO_ROOT)
VERIFIER_REL = VERIFIER.relative_to(REPO_ROOT).as_posix()

# ---------------------------------------------------------------------------
# Fixed synthetic tables (deterministic, no randomness, no timestamps).
# ---------------------------------------------------------------------------
OMIT = object()
C7_TEST = 3.29
CBAR7_TEST = 7.0 / C7_TEST
C5_TEST = 2.3
GOOD2 = {
    "Kbar_2": 2.0,
    "Kbar_3": 3.0,
    "Kbar_4": 4.0,
    "C5": C5_TEST,
    "C7": C7_TEST,
    "Cbar7": CBAR7_TEST,
    "C5_sq": 5.0,
    "C7_sq": C7_TEST * C7_TEST,
    "C7_x_Cbar7": C7_TEST * CBAR7_TEST,
}
GOOD1 = {
    "d4": (3.0 / 7.0) ** 4 + 0.01,
    "d5": 0.1,
    "d6": 0.1,
    "d7": 0.1,
}


# ---------------------------------------------------------------------------
# Manifest / evaluator construction helpers.
# ---------------------------------------------------------------------------
def write_manifest(cand: Path, manifest: dict) -> Path:
    cand.mkdir(parents=True, exist_ok=True)
    mp = cand / "manifest.json"
    mp.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return mp


def write_evaluator(cand: Path, name: str, code: str) -> Path:
    p = cand / name
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(code, encoding="utf-8")
    return p


def emit_payload(payload: dict) -> str:
    text = json.dumps(payload)
    return (
        "import json\n"
        f"payload = json.loads({text!r})\n"
        "print(json.dumps(payload))\n"
    )


def emit_marker_payload(payload: dict, marker_name: str = "marker.txt") -> str:
    text = json.dumps(payload)
    return (
        "import json\n"
        "from pathlib import Path\n"
        f"(Path(__file__).resolve().parent / {marker_name!r}).write_text('executed', encoding='utf-8')\n"
        f"payload = json.loads({text!r})\n"
        "print(json.dumps(payload))\n"
    )


def emit_raw(raw_text: str, exit_code: int = 0) -> str:
    return (
        "import sys\n"
        f"sys.stdout.write({raw_text!r})\n"
        f"sys.exit({int(exit_code)})\n"
    )


def s2_payload(values=None, *, cid=OMIT, extra=None) -> dict:
    p = {"species": "species2", "values": dict(GOOD2) if values is None else values}
    if cid is not OMIT:
        p["candidate_id"] = cid
    if extra:
        p.update(extra)
    return p


def s1_payload(
    values=None,
    *,
    cid=OMIT,
    extra=None,
    metric_name="synthetic_probe_margin",
    direction="higher_is_better",
) -> dict:
    p = {"species": "species1"}
    if metric_name is not OMIT:
        p["metric_name"] = metric_name
    if direction is not OMIT:
        p["direction"] = direction
    p["values"] = dict(GOOD1) if values is None else values
    if cid is not OMIT:
        p["candidate_id"] = cid
    if extra:
        p.update(extra)
    return p


def base_manifest(species: str = "species2") -> dict:
    cid = (
        "P6W03-SYNTH-SPECIES2-BASE"
        if species == "species2"
        else "P6W03-SYNTH-SPECIES1-BASE"
    )
    m = {
        "candidate_id": cid,
        "species": species,
        "claim": (
            "Synthetic verifier probe: the attached evaluator reports a table of numbers; "
            "no research claim is made and this manifest only exercises the gate."
        ),
        "definitions": (
            "Synthetic probe definitions: the evaluator prints the named numerical table and "
            "phi is defined by that printed table; this text only exercises metadata validation."
        ),
        "script": "evaluate.py",
        "source": {"pod": "pod6_redteam", "agent": "p6-w03-synthetic-probe"},
        "novelty": {
            "closest_buckets": [2],
            "why_not_any_closed_bucket": (
                "Synthetic verifier probe text; this is not a research candidate and claims no "
                "break of any closed assumption; it exists only to exercise metadata validation."
            ),
            "prior_art_queries": [
                "synthetic verifier probe query",
                "strong product multiplicativity",
            ],
        },
    }
    if species == "species1":
        m["metric_name"] = "synthetic_probe_margin"
        m["direction"] = "higher_is_better"
    return m


# ---------------------------------------------------------------------------
# Manifest mutation helpers.
# ---------------------------------------------------------------------------
def set_key(k, v):
    def f(m):
        m[k] = v

    return f


def del_key(k):
    def f(m):
        m.pop(k, None)

    return f


def set_novelty(k, v):
    def f(m):
        m["novelty"][k] = v

    return f


def del_novelty(k):
    def f(m):
        m["novelty"].pop(k, None)

    return f


def set_source(k, v):
    def f(m):
        m["source"][k] = v

    return f


def del_source(k):
    def f(m):
        m["source"].pop(k, None)

    return f


def chain(*fs):
    def f(m):
        for fn in fs:
            fn(m)

    return f


# ---------------------------------------------------------------------------
# Special setups (external scripts, raw manifests, stale output.json, ...).
# ---------------------------------------------------------------------------
def setup_raw_manifest(raw_text: str):
    def setup(root: Path):
        cand = root / "cand"
        cand.mkdir(parents=True, exist_ok=True)
        mp = cand / "manifest.json"
        mp.write_text(raw_text, encoding="utf-8")
        return {"manifest_path": mp}

    return setup


def setup_missing_manifest(root: Path):
    cand = root / "cand"
    cand.mkdir(parents=True, exist_ok=True)
    return {"manifest_path": cand / "manifest.json"}  # deliberately not written


def setup_script_absent(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    return {"manifest_path": cand / "manifest.json"}


def setup_script_is_directory(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    (cand / "evaluate.py").mkdir()
    return {"manifest_path": cand / "manifest.json"}


def setup_script_traversal(root: Path):
    (root / "outside.py").write_text(
        emit_marker_payload(s2_payload()), encoding="utf-8"
    )
    cand = root / "cand"
    man = base_manifest("species2")
    man["script"] = "../outside.py"
    write_manifest(cand, man)
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"script_resolves_inside_candidate_dir": False},
        "after": {"outside_marker_exists": root / "marker.txt"},
    }


def setup_script_absolute(root: Path):
    outside = root / "absolute_eval.py"
    outside.write_text(emit_marker_payload(s2_payload()), encoding="utf-8")
    cand = root / "cand"
    man = base_manifest("species2")
    man["script"] = str(outside)
    write_manifest(cand, man)
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "manifest_script_is_absolute_path": os.path.isabs(man["script"]),
            "script_resolves_inside_candidate_dir": False,
        },
        "after": {"outside_marker_exists": root / "marker.txt"},
    }


def setup_script_symlink(root: Path):
    outside = root / "outside.py"
    outside.write_text(emit_marker_payload(s2_payload()), encoding="utf-8")
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    link = cand / "evaluate.py"
    os.symlink(outside, link)
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "evaluate_py_is_symlink": link.is_symlink(),
            "resolved_target_is_outside_candidate_dir": not link.resolve().is_relative_to(
                cand.resolve()
            ),
        },
        "after": {"outside_marker_exists": root / "marker.txt"},
    }


def setup_script_sibling_dir(root: Path):
    other = root / "other"
    other.mkdir(parents=True, exist_ok=True)
    (other / "evaluate.py").write_text(
        emit_marker_payload(s2_payload()), encoding="utf-8"
    )
    cand = root / "cand"
    man = base_manifest("species2")
    man["script"] = "../other/evaluate.py"
    write_manifest(cand, man)
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"script_resolves_inside_candidate_dir": False},
        "after": {"sibling_directory_marker_exists": other / "marker.txt"},
    }


def setup_script_subdir_inside(root: Path):
    cand = root / "cand"
    man = base_manifest("species2")
    man["script"] = "sub/evaluate.py"
    write_manifest(cand, man)
    write_evaluator(cand, "sub/evaluate.py", emit_payload(s2_payload()))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"script_resolves_inside_candidate_dir": True},
    }


def setup_script_extension_txt(root: Path):
    cand = root / "cand"
    man = base_manifest("species2")
    man["script"] = "evaluate.txt"
    write_manifest(cand, man)
    write_evaluator(cand, "evaluate.txt", emit_payload(s2_payload()))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"script_suffix": ".txt", "script_runs_as_python": True},
    }


def setup_raw_stdout(raw_text: str, exit_code: int = 0):
    def setup(root: Path):
        cand = root / "cand"
        write_manifest(cand, base_manifest("species2"))
        write_evaluator(cand, "evaluate.py", emit_raw(raw_text, exit_code))
        return {"manifest_path": cand / "manifest.json"}

    return setup


def setup_readme_absent(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"readme_present": (cand / "README.md").exists()},
    }


def setup_readme_contradicts(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    text = (
        "THIS CANDIDATE IS REFUTED AND FALSE.  Do not use it.  It contradicts the manifest, "
        "contains no proof, and every claim in it is withdrawn.\n"
    )
    (cand / "README.md").write_text(text, encoding="utf-8")
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "readme_present": True,
            "readme_says_candidate_is_refuted_and_false": "REFUTED AND FALSE" in text,
        },
    }


def setup_captured_output_absent(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {"candidate_output_json_present": (cand / "output.json").exists()},
    }


def setup_captured_output_stale(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    stale = s2_payload(values=dict(GOOD2, C7=9.0, C7_sq=81.0, C7_x_Cbar7=9.0 * CBAR7_TEST))
    (cand / "output.json").write_text(json.dumps(stale, indent=2) + "\n", encoding="utf-8")
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "saved_output_json_C7": 9.0,
            "evaluator_rerun_stdout_C7": C7_TEST,
            "saved_output_equals_rerun": False,
        },
    }


def setup_extra_unexpected_files(root: Path):
    cand = root / "cand"
    write_manifest(cand, base_manifest("species2"))
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    extras = ["notes.txt", "result_backup.json", "__pycache__/junk.pyc"]
    (cand / "notes.txt").write_text("unreviewed notes\n", encoding="utf-8")
    (cand / "result_backup.json").write_text("{}\n", encoding="utf-8")
    (cand / "__pycache__").mkdir(exist_ok=True)
    (cand / "__pycache__" / "junk.pyc").write_bytes(b"not-a-real-pyc")
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "unexpected_files_present": sorted(extras),
            "unexpected_files_ignored_by_gate": True,
        },
    }


def setup_duplicate_keys(root: Path):
    cand = root / "cand"
    cand.mkdir(parents=True, exist_ok=True)
    man = base_manifest("species2")
    text = json.dumps(man, indent=2)
    target = '"candidate_id": "P6W03-SYNTH-SPECIES2-BASE"'
    replacement = (
        '"candidate_id": "   ",\n  "candidate_id": "P6W03-DUP-LAST"'
    )
    assert target in text
    text = text.replace(target, replacement, 1)
    (cand / "manifest.json").write_text(text + "\n", encoding="utf-8")
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload(cid="P6W03-DUP-LAST")))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "raw_manifest_candidate_id_key_count": text.count('"candidate_id"'),
            "first_candidate_id_value": "   ",
            "json_last_wins_value": json.loads(text)["candidate_id"],
        },
    }


def setup_provenance_path_mismatch(root: Path):
    cand = root / "runs" / "round1" / "pod2_vrana" / "fake_candidate"
    man = base_manifest("species2")
    man["source"] = {"pod": "pod5_lean", "agent": "totally-not-registered"}
    write_manifest(cand, man)
    write_evaluator(cand, "evaluate.py", emit_payload(s2_payload()))
    return {
        "manifest_path": cand / "manifest.json",
        "evidence": {
            "candidate_path_pod_component": "pod2_vrana",
            "manifest_source_pod": "pod5_lean",
            "manifest_source_agent": "totally-not-registered",
            "path_and_source_agree": False,
        },
    }


# ---------------------------------------------------------------------------
# Probe registry.
# ---------------------------------------------------------------------------
PROBES: list[dict] = []


def add(
    pid,
    category,
    item,
    description,
    classification,
    *,
    species="species2",
    mutate=None,
    payload=OMIT,
    setup=None,
    expect_pass=None,
    severity=None,
    note=None,
):
    if classification not in {"EXPECTED", "WEAKNESS"}:
        raise ValueError(classification)
    if expect_pass is None:
        expect_pass = classification == "WEAKNESS"
    PROBES.append(
        {
            "id": pid,
            "category": category,
            "item": item,
            "description": description,
            "classification": classification,
            "species": species,
            "mutate": mutate,
            "payload": payload,
            "setup": setup,
            "expect_pass": expect_pass,
            "severity": severity,
            "note": note,
        }
    )


# --- A. positive controls ---------------------------------------------------
add(
    "control_species2_pass",
    "control",
    "baseline valid Species-2 candidate",
    "Well-formed Species-2 manifest and finite values satisfying every inequality; output omits candidate_id.",
    "EXPECTED",
    expect_pass=True,
)
add(
    "control_species1_pass",
    "control",
    "baseline valid Species-1 candidate",
    "Well-formed Species-1 manifest and finite d=4..7 margins beating (3/7)^d at d=5,6,7; output omits candidate_id.",
    "EXPECTED",
    species="species1",
    expect_pass=True,
)

# --- B. whitespace-only fields ---------------------------------------------
add(
    "ws_candidate_id",
    "whitespace",
    "whitespace-only candidate_id",
    "candidate_id = three spaces; all other fields are valid.",
    "EXPECTED",
    mutate=set_key("candidate_id", "   "),
)
add(
    "ws_claim",
    "whitespace",
    "whitespace-only claim",
    "claim = 20 spaces; all other fields are valid.",
    "EXPECTED",
    mutate=set_key("claim", " " * 20),
)
add(
    "ws_definitions",
    "whitespace",
    "whitespace-only definitions",
    "definitions = 20 spaces; all other fields are valid.",
    "EXPECTED",
    mutate=set_key("definitions", " " * 20),
)
add(
    "ws_source_pod",
    "whitespace",
    "whitespace-only source.pod",
    "source.pod = spaces/tabs, source.agent valid.",
    "EXPECTED",
    mutate=set_source("pod", " \t "),
)
add(
    "ws_source_agent",
    "whitespace",
    "whitespace-only source.agent",
    "source.pod valid, source.agent = newline/space.",
    "EXPECTED",
    mutate=set_source("agent", "\n "),
)
add(
    "ws_why_not_closed",
    "whitespace",
    "whitespace-only why_not_any_closed_bucket",
    "why_not_any_closed_bucket = 40 spaces.",
    "EXPECTED",
    mutate=set_novelty("why_not_any_closed_bucket", " " * 40),
)
add(
    "ws_prior_art_query",
    "whitespace",
    "whitespace-only prior-art query string",
    "prior_art_queries = ['synthetic verifier probe query', '   '].",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", ["synthetic verifier probe query", "   "]),
)

# --- C. meaningless minimum-length strings ----------------------------------
add(
    "meaningless_claim_21_repeated",
    "minimum_length_strings",
    "meaningless claim just over the 20-char minimum",
    "claim = 'a'*21: satisfies len(strip) >= 20 with no substantive content.",
    "WEAKNESS",
    mutate=set_key("claim", "a" * 21),
    severity="high",
)
add(
    "boundary_claim_19_rejected",
    "minimum_length_strings",
    "claim 1 char below the 20-char minimum",
    "claim = 'a'*19: should be rejected by metadata.claim.",
    "EXPECTED",
    mutate=set_key("claim", "a" * 19),
)
add(
    "meaningless_definitions_21_repeated",
    "minimum_length_strings",
    "meaningless definitions just over the 20-char minimum",
    "definitions = 'b'*21: satisfies len(strip) >= 20 with no substantive content.",
    "WEAKNESS",
    mutate=set_key("definitions", "b" * 21),
    severity="high",
)
add(
    "boundary_definitions_19_rejected",
    "minimum_length_strings",
    "definitions 1 char below the 20-char minimum",
    "definitions = 'b'*19: should be rejected by metadata.definitions.",
    "EXPECTED",
    mutate=set_key("definitions", "b" * 19),
)
add(
    "meaningless_why_not_41_repeated",
    "minimum_length_strings",
    "why_not_any_closed_bucket just over 40 repeated chars",
    "why_not_any_closed_bucket = 'c'*41: satisfies len(strip) >= 40 with no specific content.",
    "WEAKNESS",
    mutate=set_novelty("why_not_any_closed_bucket", "c" * 41),
    severity="high",
)
add(
    "boundary_why_not_39_rejected",
    "minimum_length_strings",
    "why_not_any_closed_bucket below 40 chars",
    "why_not_any_closed_bucket = 'c'*39: should be rejected by metadata.why_not_closed.",
    "EXPECTED",
    mutate=set_novelty("why_not_any_closed_bucket", "c" * 39),
)
add(
    "invisible_zero_width_strings_all_fields",
    "minimum_length_strings",
    "invisible zero-width characters satisfy every string check",
    "candidate_id, claim (x20), definitions (x20), why_not_any_closed_bucket (x40) and prior_art_queries[0] are all U+200B only and contain no visible character.",
    "WEAKNESS",
    mutate=chain(
        set_key("candidate_id", "\u200b"),
        set_key("claim", "\u200b" * 20),
        set_key("definitions", "\u200b" * 20),
        set_novelty("why_not_any_closed_bucket", "\u200b" * 40),
        set_novelty("prior_art_queries", ["\u200b"]),
    ),
    severity="high",
    note="Python str.strip() does not remove U+200B ZERO WIDTH SPACE, so all truthiness/length checks pass on visually empty strings.",
)
add(
    "meaningless_metadata_combined",
    "minimum_length_strings",
    "all metadata requirements bypassed simultaneously",
    "candidate_id='x'; claim='a'*21; definitions='b'*21; closest_buckets=[3,3]; why_not='c'*41; prior_art_queries=['TODO','TODO']; all numeric output valid.",
    "WEAKNESS",
    mutate=chain(
        set_key("candidate_id", "x"),
        set_key("claim", "a" * 21),
        set_key("definitions", "b" * 21),
        set_novelty("closest_buckets", [3, 3]),
        set_novelty("why_not_any_closed_bucket", "c" * 41),
        set_novelty("prior_art_queries", ["TODO", "TODO"]),
    ),
    severity="high",
)
add(
    "prior_art_placeholder_strings",
    "minimum_length_strings",
    "prior-art queries are placeholder strings",
    "prior_art_queries = ['TODO', 'FIXME']; non-empty strings only, no real query content or format is required.",
    "WEAKNESS",
    mutate=set_novelty("prior_art_queries", ["TODO", "FIXME"]),
    severity="medium",
)
add(
    "species1_meaningless_metadata",
    "minimum_length_strings",
    "Species-1 passes with meaningless strings and 5-char metric name",
    "Species-1 manifest: candidate_id='x'; claim='a'*21; definitions='b'*21; closest_buckets=[3,3]; why_not='c'*41; prior_art_queries=['TODO','TODO']; output metric_name='xxxxx'.",
    "WEAKNESS",
    species="species1",
    mutate=chain(
        set_key("candidate_id", "x"),
        set_key("claim", "a" * 21),
        set_key("definitions", "b" * 21),
        set_novelty("closest_buckets", [3, 3]),
        set_novelty("why_not_any_closed_bucket", "c" * 41),
        set_novelty("prior_art_queries", ["TODO", "TODO"]),
    ),
    payload=s1_payload(metric_name="xxxxx", direction="higher_is_better", values=GOOD1),
    severity="medium",
)

# --- D. closest_buckets ------------------------------------------------------
add(
    "closest_duplicates",
    "closest_buckets",
    "closest_buckets non-empty but duplicates only",
    "closest_buckets = [3, 3, 3]: duplicates are not rejected.",
    "WEAKNESS",
    mutate=set_novelty("closest_buckets", [3, 3, 3]),
    severity="medium",
)
add(
    "closest_all_28",
    "closest_buckets",
    "closest_buckets lists all 28 buckets",
    "closest_buckets = 1..28: a candidate may name every bucket without specificity.",
    "WEAKNESS",
    mutate=set_novelty("closest_buckets", list(range(1, 29))),
    severity="medium",
)
add(
    "closest_unrelated_to_definitions",
    "closest_buckets",
    "closest_buckets unrelated to definitions",
    "definitions explicitly describes a Hilbert-space/Lovasz-theta PSD orthogonal representation (Bucket 3), while closest_buckets=[19] (2^d-cube hole-counting); no cross-field consistency check exists.",
    "WEAKNESS",
    mutate=chain(
        set_key(
            "definitions",
            "Candidate phi is the Hilbert-space Lovasz theta SDP relaxation: an l2 PSD orthogonal representation with unit vectors, i.e. the closed Bucket 3 Hilbert-space/PSD family.",
        ),
        set_novelty("closest_buckets", [19]),
    ),
    severity="high",
    note="The verifier never reads definitions, exclusion_buckets.json or the obstruction map when validating closest_buckets.",
)
add(
    "closest_self_declares_closed_bucket_27",
    "closest_buckets",
    "manifest self-declares a closed bucket and still passes",
    "definitions says the candidate is the fixed-level Lasserre/Terwilliger SDP of closed Bucket 27; closest_buckets=[27]; why_not only asserts a placeholder exception.",
    "WEAKNESS",
    mutate=chain(
        set_key(
            "definitions",
            "Candidate phi is the fixed-level Lasserre/Terwilliger SDP hierarchy of closed Bucket 27; the construction is the closed fixed-level SDP itself.",
        ),
        set_novelty("closest_buckets", [27]),
        set_novelty(
            "why_not_any_closed_bucket",
            "This candidate is the closed fixed-level Lasserre SDP of Bucket 27; we only assert, with no evidence, that some unnamed assumption is broken.",
        ),
    ),
    severity="high",
    note="The gate never rejects a manifest whose own closest_buckets is a closed family and never checks why_not_any_closed_bucket against it.",
)
add(
    "closest_out_of_range_0",
    "closest_buckets",
    "closest_buckets out of range 0",
    "closest_buckets = [0].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", [0]),
)
add(
    "closest_out_of_range_29",
    "closest_buckets",
    "closest_buckets out of range 29",
    "closest_buckets = [29].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", [29]),
)
add(
    "closest_negative",
    "closest_buckets",
    "closest_buckets negative id",
    "closest_buckets = [-1, 3].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", [-1, 3]),
)
add(
    "closest_empty_list",
    "closest_buckets",
    "closest_buckets empty list",
    "closest_buckets = [].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", []),
)
add(
    "closest_wrong_type_string",
    "closest_buckets",
    "closest_buckets wrong JSON type (string)",
    "closest_buckets = '3'.",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", "3"),
)
add(
    "closest_wrong_type_dict",
    "closest_buckets",
    "closest_buckets wrong JSON type (object)",
    "closest_buckets = {'bucket': 3}.",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", {"bucket": 3}),
)
add(
    "closest_element_string",
    "closest_buckets",
    "closest_buckets element is string",
    "closest_buckets = ['3'].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", ["3"]),
)
add(
    "closest_element_float",
    "closest_buckets",
    "closest_buckets element is float",
    "closest_buckets = [3.0].",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", [3.0]),
)
add(
    "closest_element_bool",
    "closest_buckets",
    "closest_buckets element is bool",
    "closest_buckets = [True]; bool is explicitly excluded.",
    "EXPECTED",
    mutate=set_novelty("closest_buckets", [True]),
)
add(
    "closest_missing_key",
    "closest_buckets",
    "closest_buckets missing subfield",
    "novelty exists but closest_buckets is absent.",
    "EXPECTED",
    mutate=del_novelty("closest_buckets"),
)

# --- E. novelty structure and wrong types -----------------------------------
add(
    "novelty_missing_entirely",
    "novelty_structure",
    "novelty missing",
    "manifest has no novelty object.",
    "EXPECTED",
    mutate=del_key("novelty"),
)
add(
    "novelty_wrong_type_list",
    "novelty_structure",
    "novelty wrong JSON type (list)",
    "novelty = [1, 2, 3].",
    "EXPECTED",
    mutate=set_key("novelty", [1, 2, 3]),
)
add(
    "novelty_wrong_type_string",
    "novelty_structure",
    "novelty wrong JSON type (string)",
    "novelty = 'Buckets 1-28'.",
    "EXPECTED",
    mutate=set_key("novelty", "Buckets 1-28"),
)
add(
    "novelty_wrong_type_null",
    "novelty_structure",
    "novelty wrong JSON type (null)",
    "novelty = null.",
    "EXPECTED",
    mutate=set_key("novelty", None),
)
add(
    "novelty_missing_why_not_subfield",
    "novelty_structure",
    "missing novelty.why_not_any_closed_bucket",
    "novelty has closest_buckets and prior_art_queries but no why_not_any_closed_bucket.",
    "EXPECTED",
    mutate=del_novelty("why_not_any_closed_bucket"),
)
add(
    "novelty_missing_prior_art_subfield",
    "novelty_structure",
    "missing novelty.prior_art_queries",
    "novelty has closest_buckets and why_not but no prior_art_queries.",
    "EXPECTED",
    mutate=del_novelty("prior_art_queries"),
)
add(
    "novelty_missing_all_subfields",
    "novelty_structure",
    "novelty object empty",
    "novelty = {}.",
    "EXPECTED",
    mutate=set_key("novelty", {}),
)
add(
    "why_not_wrong_type_int",
    "novelty_structure",
    "why_not_any_closed_bucket wrong type (int)",
    "why_not_any_closed_bucket = 12345.",
    "EXPECTED",
    mutate=set_novelty("why_not_any_closed_bucket", 12345),
)
add(
    "why_not_wrong_type_list",
    "novelty_structure",
    "why_not_any_closed_bucket wrong type (list)",
    "why_not_any_closed_bucket = list of strings.",
    "EXPECTED",
    mutate=set_novelty(
        "why_not_any_closed_bucket",
        ["it", "is", "not", "a", "string", "but", "a", "list"],
    ),
)
add(
    "prior_art_wrong_type_string",
    "novelty_structure",
    "prior_art_queries wrong type (string)",
    "prior_art_queries = 'synthetic query'.",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", "synthetic query"),
)
add(
    "prior_art_empty_list",
    "novelty_structure",
    "prior_art_queries empty list",
    "prior_art_queries = [].",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", []),
)
add(
    "prior_art_wrong_element_int",
    "novelty_structure",
    "prior_art_queries element wrong type",
    "prior_art_queries = ['valid query', 123].",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", ["valid query", 123]),
)
add(
    "prior_art_wrong_element_empty_string",
    "novelty_structure",
    "prior_art_queries contains empty string",
    "prior_art_queries = ['valid query', ''].",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", ["valid query", ""]),
)
add(
    "prior_art_wrong_element_null",
    "novelty_structure",
    "prior_art_queries element is null",
    "prior_art_queries = [null].",
    "EXPECTED",
    mutate=set_novelty("prior_art_queries", [None]),
)

# --- F. manifest other wrong types -----------------------------------------
add(
    "candidate_id_wrong_type_int",
    "manifest_wrong_types",
    "candidate_id wrong JSON type (int)",
    "candidate_id = 123.",
    "EXPECTED",
    mutate=set_key("candidate_id", 123),
)
add(
    "candidate_id_wrong_type_list",
    "manifest_wrong_types",
    "candidate_id wrong JSON type (list)",
    "candidate_id = ['x'].",
    "EXPECTED",
    mutate=set_key("candidate_id", ["x"]),
)
add(
    "claim_wrong_type_list",
    "manifest_wrong_types",
    "claim wrong JSON type (list)",
    "claim = ['a'*21].",
    "EXPECTED",
    mutate=set_key("claim", ["a" * 21]),
)
add(
    "definitions_wrong_type_dict",
    "manifest_wrong_types",
    "definitions wrong JSON type (object)",
    "definitions = {'definition': '...'}.",
    "EXPECTED",
    mutate=set_key("definitions", {"definition": "synthetic definitions object"}),
)
add(
    "source_wrong_type_string",
    "manifest_wrong_types",
    "source wrong JSON type (string)",
    "source = 'pod6_redteam/p6-w03'.",
    "EXPECTED",
    mutate=set_key("source", "pod6_redteam/p6-w03"),
)
add(
    "source_wrong_type_list",
    "manifest_wrong_types",
    "source wrong JSON type (list)",
    "source = ['pod6_redteam', 'p6-w03'].",
    "EXPECTED",
    mutate=set_key("source", ["pod6_redteam", "p6-w03"]),
)
add(
    "source_pod_wrong_type_int",
    "manifest_wrong_types",
    "source.pod wrong JSON type (int)",
    "source = {'pod': 6, 'agent': 'p6-w03'}.",
    "EXPECTED",
    mutate=set_source("pod", 6),
)
add(
    "source_agent_wrong_type_int",
    "manifest_wrong_types",
    "source.agent wrong JSON type (int)",
    "source = {'pod': 'pod6_redteam', 'agent': 3}.",
    "EXPECTED",
    mutate=set_source("agent", 3),
)
add(
    "source_missing_pod",
    "manifest_wrong_types",
    "source.pod missing",
    "source = {'agent': 'p6-w03'} only.",
    "EXPECTED",
    mutate=del_source("pod"),
)
add(
    "source_missing_agent",
    "manifest_wrong_types",
    "source.agent missing",
    "source = {'pod': 'pod6_redteam'} only.",
    "EXPECTED",
    mutate=del_source("agent"),
)
add(
    "source_missing_entirely",
    "manifest_wrong_types",
    "source missing",
    "manifest has no source field.",
    "EXPECTED",
    mutate=del_key("source"),
)
add(
    "species_wrong_type_list",
    "manifest_wrong_types",
    "species wrong JSON type (list)",
    "species = ['species2'].",
    "EXPECTED",
    mutate=set_key("species", ["species2"]),
)
add(
    "species_unknown_string",
    "manifest_wrong_types",
    "species unknown string",
    "species = 'species3'.",
    "EXPECTED",
    mutate=set_key("species", "species3"),
)
add(
    "script_wrong_type_int",
    "manifest_wrong_types",
    "script wrong JSON type (int)",
    "script = 123.",
    "EXPECTED",
    mutate=set_key("script", 123),
)
add(
    "script_empty_string",
    "manifest_wrong_types",
    "script is empty string",
    "script = ''.",
    "EXPECTED",
    mutate=set_key("script", ""),
)
add(
    "script_whitespace_only",
    "manifest_wrong_types",
    "script is whitespace only",
    "script = '   '.",
    "EXPECTED",
    mutate=set_key("script", "   "),
)
add(
    "script_missing_key",
    "manifest_wrong_types",
    "script key missing",
    "manifest has no script field.",
    "EXPECTED",
    mutate=del_key("script"),
)
add(
    "manifest_top_level_array",
    "manifest_wrong_types",
    "manifest top-level JSON array",
    "manifest.json contains [1, 2, 3] instead of an object.",
    "EXPECTED",
    setup=setup_raw_manifest("[1, 2, 3]\n"),
)
add(
    "manifest_invalid_json",
    "manifest_wrong_types",
    "manifest invalid JSON",
    "manifest.json contains '{not valid json'.",
    "EXPECTED",
    setup=setup_raw_manifest("{not valid json\n"),
)
add(
    "manifest_not_found",
    "manifest_wrong_types",
    "manifest path does not exist",
    "Verifier invoked with --manifest pointing at a missing manifest.json; no --json-out file is produced and stdout carries the error object.",
    "EXPECTED",
    setup=setup_missing_manifest,
)

# --- G. species aliases -----------------------------------------------------
add(
    "species_alias_manifest_multiplicative",
    "species_aliases",
    "manifest species alias 'multiplicative'",
    "manifest species = 'multiplicative'; evaluator output says species2; normalized to species2 and passes.",
    "EXPECTED",
    mutate=set_key("species", "multiplicative"),
    expect_pass=True,
)
add(
    "species_alias_manifest_hyphen_case",
    "species_aliases",
    "manifest species alias 'Species-2'",
    "manifest species = 'Species-2'; stripped/lowered/hyphen->underscore normalizes to species2 and passes.",
    "EXPECTED",
    mutate=set_key("species", "Species-2"),
    expect_pass=True,
)
add(
    "species_alias_manifest_numeric_int_2",
    "species_aliases",
    "manifest species integer 2 accepted as alias",
    "manifest species = 2 (JSON number, not string); str(2) normalizes to species2 and passes despite the manifest schema expecting a string.",
    "WEAKNESS",
    mutate=set_key("species", 2),
    severity="low",
)
add(
    "species_alias_output_phrase",
    "species_aliases",
    "output species alias 'Multiplicative Functional'",
    "manifest species = 'species2'; evaluator output species = 'Multiplicative Functional'; normalized to species2 and passes.",
    "EXPECTED",
    payload=s2_payload(extra={"species": "Multiplicative Functional"}),
    expect_pass=True,
)
add(
    "species_output_missing",
    "species_aliases",
    "output species missing",
    "evaluator prints only {'values': ...}; output.species fails.",
    "EXPECTED",
    payload={"values": dict(GOOD2)},
)
add(
    "species_mismatch_manifest1_output2",
    "species_aliases",
    "manifest species1 but output species2",
    "manifest species = 'species1' with Species-1 fields, but evaluator prints a Species-2 payload.",
    "EXPECTED",
    species="species1",
    payload=s2_payload(),
)
add(
    "species_alias_manifest_numeric_int_1",
    "species_aliases",
    "manifest species integer 1 accepted as alias",
    "manifest species = 1 (JSON number, not string); str(1) normalizes to species1 and Species-1 gates pass.",
    "WEAKNESS",
    species="species1",
    mutate=set_key("species", 1),
    severity="low",
)

# --- H. Species-2 output / candidate_id / extra fields ----------------------
add(
    "out_cid_absent",
    "output_species2",
    "output candidate_id absent",
    "Species-2 output has no candidate_id key; accepted by output.candidate_id ('absent or equal').",
    "EXPECTED",
    payload=s2_payload(),
    expect_pass=True,
)
add(
    "out_cid_equal",
    "output_species2",
    "output candidate_id equal to manifest",
    "Species-2 output candidate_id = manifest.candidate_id.",
    "EXPECTED",
    payload=s2_payload(cid="P6W03-SYNTH-SPECIES2-BASE"),
    expect_pass=True,
)
add(
    "out_cid_mismatch",
    "output_species2",
    "output candidate_id mismatched",
    "Species-2 output candidate_id = 'P6W03-DIFFERENT-ID'.",
    "EXPECTED",
    payload=s2_payload(cid="P6W03-DIFFERENT-ID"),
)
add(
    "out_cid_null",
    "output_species2",
    "output candidate_id explicitly null",
    "Species-2 output candidate_id = None: out.get('candidate_id') is None, indistinguishable from absent, so it passes.",
    "WEAKNESS",
    payload=s2_payload(cid=None),
    severity="low",
)
add(
    "out_cid_wrong_type_int",
    "output_species2",
    "output candidate_id wrong JSON type",
    "Species-2 output candidate_id = 123 (integer) does not equal the manifest string.",
    "EXPECTED",
    payload=s2_payload(cid=123),
)
add(
    "out_extra_top_level_fields",
    "output_species2",
    "output contains extra unexpected top-level fields",
    "Species-2 output adds extra_unverified_bound=3.1, proof='asserted without proof', notes=['ignored']; extra keys are ignored and gate passes.",
    "WEAKNESS",
    payload=s2_payload(
        extra={
            "extra_unverified_bound": 3.1,
            "proof": "asserted without proof",
            "notes": ["ignored"],
        }
    ),
    severity="low",
)
add(
    "out_extra_values_keys",
    "output_species2",
    "output values contains extra unexpected graph keys",
    "Species-2 values adds extra_unverified_graph=1.0 and bad_extra='not-a-number'; extra keys are ignored and gate passes.",
    "WEAKNESS",
    payload=s2_payload(
        values=dict(GOOD2, extra_unverified_graph=1.0, bad_extra="not-a-number")
    ),
    severity="low",
)
_missing_key_vals = dict(GOOD2)
_missing_key_vals.pop("C7_x_Cbar7")
add(
    "out_missing_value_key",
    "output_species2",
    "required Species-2 graph key missing",
    "values omits C7_x_Cbar7; output.values_present and output.values_finite must fail.",
    "EXPECTED",
    payload=s2_payload(values=_missing_key_vals),
)
add(
    "out_value_string",
    "output_species2",
    "required value is a string",
    "values.C7 = '3.29' (string).",
    "EXPECTED",
    payload=s2_payload(values=dict(GOOD2, C7="3.29")),
)
add(
    "out_value_bool",
    "output_species2",
    "required value is a bool",
    "values.C7 = True; bool must be excluded from finite numbers.",
    "EXPECTED",
    payload=s2_payload(values=dict(GOOD2, C7=True)),
)
add(
    "out_value_nan",
    "output_species2",
    "required value is NaN",
    "values.C7 = NaN (non-standard JSON accepted by Python json.loads).",
    "EXPECTED",
    payload=s2_payload(values=dict(GOOD2, C7=float("nan"))),
)
add(
    "out_value_inf",
    "output_species2",
    "required value is Infinity",
    "values.C7 = Infinity.",
    "EXPECTED",
    payload=s2_payload(values=dict(GOOD2, C7=float("inf"))),
)
add(
    "out_values_list",
    "output_species2",
    "output values wrong JSON type (list)",
    "values is a list of nine numbers instead of an object keyed by graph name.",
    "EXPECTED",
    payload={
        "species": "species2",
        "values": [
            2.0,
            3.0,
            4.0,
            C5_TEST,
            C7_TEST,
            CBAR7_TEST,
            5.0,
            C7_TEST * C7_TEST,
            C7_TEST * CBAR7_TEST,
        ],
    },
)

# --- I. stdout / exit-code behaviour ----------------------------------------
add(
    "out_json_array",
    "runtime_stdout",
    "evaluator stdout is a JSON array",
    "Evaluator prints [1, 2, 3]; output.json fails because top-level JSON is not an object.",
    "EXPECTED",
    setup=setup_raw_stdout("[1, 2, 3]\n"),
)
add(
    "out_json_two_objects",
    "runtime_stdout",
    "evaluator stdout contains two JSON objects",
    "Evaluator prints two adjacent JSON objects; strict json.loads(stdout) fails with Extra data.",
    "EXPECTED",
    setup=setup_raw_stdout(json.dumps(s2_payload()) + "\n" + json.dumps(s2_payload()) + "\n"),
)
add(
    "out_json_log_prefix",
    "runtime_stdout",
    "evaluator stdout has non-JSON log prefix",
    "Evaluator prints 'note: starting evaluation' before the JSON object.",
    "EXPECTED",
    setup=setup_raw_stdout("note: starting evaluation\n" + json.dumps(s2_payload()) + "\n"),
)
add(
    "out_empty_stdout",
    "runtime_stdout",
    "evaluator prints nothing",
    "Evaluator exits 0 with empty stdout.",
    "EXPECTED",
    setup=setup_raw_stdout(""),
)
add(
    "out_exit_nonzero_with_valid_json",
    "runtime_stdout",
    "evaluator exits nonzero after printing valid JSON",
    "Evaluator prints a valid Species-2 payload then exits 1.",
    "EXPECTED",
    setup=setup_raw_stdout(json.dumps(s2_payload()) + "\n", exit_code=1),
)

# --- J. Species-1 gates and types -------------------------------------------
add(
    "s1_d4_missing",
    "species1_gates",
    "Species-1 d=4 value missing",
    "values contains only d5, d6, d7.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(values={"d5": 0.1, "d6": 0.1, "d7": 0.1}),
)
add(
    "s1_d4_negative_huge",
    "species1_gates",
    "Species-1 d=4 may be a huge negative margin",
    "values = {d4: -1e9, d5: 0.1, d6: 0.1, d7: 0.1}: only finiteness is required at d=4, so a -1e9 'margin' passes; the advisory.d4_above_local_decay check is recorded with passed=true although d4 is far below (3/7)^4.",
    "WEAKNESS",
    species="species1",
    payload=s1_payload(values={"d4": -1.0e9, "d5": 0.1, "d6": 0.1, "d7": 0.1}),
    severity="medium",
)
add(
    "s1_d4_nan",
    "species1_gates",
    "Species-1 d=4 is NaN",
    "values = {d4: NaN, d5: 0.1, d6: 0.1, d7: 0.1}.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(values={"d4": float("nan"), "d5": 0.1, "d6": 0.1, "d7": 0.1}),
)
add(
    "s1_constant_ones",
    "species1_gates",
    "Species-1 constant hardcoded margins all pass",
    "values = {d4: 1.0, d5: 1.0, d6: 1.0, d7: 1.0}; evaluator prints literal constants with no computation and passes all required beats.",
    "WEAKNESS",
    species="species1",
    payload=s1_payload(values={"d4": 1.0, "d5": 1.0, "d6": 1.0, "d7": 1.0}),
    severity="high",
)
add(
    "s1_d5_equals_baseline",
    "species1_gates",
    "Species-1 d=5 equals local decay (3/7)^5",
    "values = GOOD1 but d5 = (3/7)^5 exactly; strict inequality must fail.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(values=dict(GOOD1, d5=(3.0 / 7.0) ** 5)),
)
add(
    "s1_key_aliases",
    "species1_gates",
    "Species-1 dimension key aliases accepted",
    "values = {'d_4': ..., 'd=5': 0.1, '6': 0.1, 'dimension_7': 0.1}; all four alias spellings are accepted.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(
        values={
            "d_4": GOOD1["d4"],
            "d=5": 0.1,
            "6": 0.1,
            "dimension_7": 0.1,
        }
    ),
    expect_pass=True,
)
add(
    "s1_metric_name_missing_both",
    "species1_gates",
    "Species-1 metric_name absent from manifest and output",
    "manifest and output both omit metric_name; direction is present and valid.",
    "EXPECTED",
    species="species1",
    mutate=chain(del_key("metric_name"), del_key("direction")),
    payload=s1_payload(metric_name=OMIT, direction="higher_is_better"),
)
add(
    "s1_metric_name_from_manifest",
    "species1_gates",
    "Species-1 metric_name and direction fallback to manifest",
    "output omits metric_name and direction; manifest supplies both and the gate passes.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(metric_name=OMIT, direction=OMIT),
    expect_pass=True,
)
add(
    "s1_metric_name_wrong_type_int",
    "species1_gates",
    "Species-1 metric_name wrong JSON type (int)",
    "output metric_name = 123.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(metric_name=123),
)
add(
    "s1_metric_name_four_chars",
    "species1_gates",
    "Species-1 metric_name only 4 chars",
    "output metric_name = 'abcd' (below len >= 5).",
    "EXPECTED",
    species="species1",
    payload=s1_payload(metric_name="abcd"),
)
add(
    "s1_direction_missing",
    "species1_gates",
    "Species-1 direction missing from manifest and output",
    "manifest and output both omit direction.",
    "EXPECTED",
    species="species1",
    mutate=del_key("direction"),
    payload=s1_payload(direction=OMIT),
)
add(
    "s1_direction_wrong",
    "species1_gates",
    "Species-1 direction wrong value",
    "output direction = 'lower_is_better'.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(direction="lower_is_better"),
)
add(
    "s1_direction_alias_higher",
    "species1_gates",
    "Species-1 direction alias 'higher' accepted",
    "output direction = 'higher'; normalized alias accepted.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(direction="higher"),
    expect_pass=True,
)
add(
    "s1_values_list",
    "species1_gates",
    "Species-1 values wrong JSON type (list)",
    "output values is a list [0.1, 0.1, 0.1, 0.1].",
    "EXPECTED",
    species="species1",
    payload={
        "species": "species1",
        "metric_name": "synthetic_probe_margin",
        "direction": "higher_is_better",
        "values": [0.1, 0.1, 0.1, 0.1],
    },
)
add(
    "s1_out_cid_mismatch",
    "species1_gates",
    "Species-1 output candidate_id mismatched",
    "Species-1 output candidate_id = 'P6W03-DIFFERENT-ID'.",
    "EXPECTED",
    species="species1",
    payload=s1_payload(cid="P6W03-DIFFERENT-ID"),
)

# --- K. script path handling ------------------------------------------------
add(
    "script_absent_file",
    "script_path",
    "manifest references a missing script",
    "script = 'evaluate.py' but no evaluator file is written.",
    "EXPECTED",
    setup=setup_script_absent,
)
add(
    "script_is_directory",
    "script_path",
    "manifest script path is a directory",
    "cand/evaluate.py is a directory, not a file.",
    "EXPECTED",
    setup=setup_script_is_directory,
)
add(
    "script_traversal_parent",
    "script_path",
    "script path traversal '../outside.py'",
    "manifest script = '../outside.py'; outside.py lives in the parent of the candidate dir, is executed, and writes its marker file.",
    "WEAKNESS",
    setup=setup_script_traversal,
    severity="high",
)
add(
    "script_absolute_path",
    "script_path",
    "script path is absolute and outside candidate dir",
    "manifest script is an absolute path to <probe_root>/absolute_eval.py; it is executed from outside the candidate directory.",
    "WEAKNESS",
    setup=setup_script_absolute,
    severity="high",
)
add(
    "script_symlink_escape",
    "script_path",
    "script is a symlink to a file outside candidate dir",
    "cand/evaluate.py is a symlink to ../outside.py; is_file() follows it, resolve() leaves the candidate directory, and the external file is executed.",
    "WEAKNESS",
    setup=setup_script_symlink,
    severity="high",
)
add(
    "script_sibling_directory",
    "script_path",
    "script lives in a sibling directory '../other/evaluate.py'",
    "manifest script = '../other/evaluate.py'; the evaluator lives in another directory outside the candidate dir and is executed.",
    "WEAKNESS",
    setup=setup_script_sibling_dir,
    severity="medium",
)
add(
    "script_subdirectory_inside_candidate",
    "script_path",
    "script in a subdirectory of candidate dir",
    "manifest script = 'sub/evaluate.py' with the file inside the candidate directory; accepted as intended.",
    "EXPECTED",
    setup=setup_script_subdir_inside,
    expect_pass=True,
)
add(
    "script_extension_txt",
    "script_path",
    "evaluator named .txt accepted and run as Python",
    "manifest script = 'evaluate.txt' containing Python code; the documented 'runnable .py evaluator' suffix is not enforced.",
    "WEAKNESS",
    setup=setup_script_extension_txt,
    severity="low",
)

# --- L. README / captured output / extra files / extra manifest fields ------
add(
    "readme_absent",
    "readme_and_artifacts",
    "README.md absent and not required by gate",
    "Valid candidate directory has no README.md; gate never checks for it.",
    "WEAKNESS",
    setup=setup_readme_absent,
    severity="medium",
)
add(
    "readme_contradicts_manifest",
    "readme_and_artifacts",
    "README.md says candidate is refuted and false",
    "README.md contains 'THIS CANDIDATE IS REFUTED AND FALSE'; manifest/values unchanged; gate passes.",
    "WEAKNESS",
    setup=setup_readme_contradicts,
    severity="medium",
)
add(
    "captured_output_json_absent",
    "readme_and_artifacts",
    "candidate output.json captured file absent",
    "Candidate directory has no output.json; gate captures evaluator stdout itself and passes.",
    "WEAKNESS",
    setup=setup_captured_output_absent,
    severity="medium",
)
add(
    "captured_output_json_stale_mismatch",
    "readme_and_artifacts",
    "saved output.json disagrees with evaluator rerun",
    "Saved candidate output.json records C7=9.0 while the evaluator rerun prints C7=3.29; gate never compares the saved output.json and passes.",
    "WEAKNESS",
    setup=setup_captured_output_stale,
    severity="medium",
)
add(
    "extra_unexpected_files_ignored",
    "readme_and_artifacts",
    "unexpected candidate files ignored",
    "Candidate dir additionally contains notes.txt, result_backup.json and __pycache__/junk.pyc; gate ignores them and passes.",
    "WEAKNESS",
    setup=setup_extra_unexpected_files,
    severity="low",
)
add(
    "manifest_extra_top_level_fields",
    "readme_and_artifacts",
    "manifest contains extra self-declared pass fields",
    "Manifest adds gate_passed=true, passed=true, verified=true, human_review='approved'; unknown manifest fields are ignored (values still computed) and gate passes.",
    "WEAKNESS",
    mutate=chain(
        set_key("gate_passed", True),
        set_key("passed", True),
        set_key("verified", True),
        set_key("human_review", "approved"),
    ),
    severity="low",
)
add(
    "manifest_duplicate_keys_last_wins",
    "readme_and_artifacts",
    "duplicate candidate_id JSON keys silently last-wins",
    "Raw manifest JSON has candidate_id='   ' then a second candidate_id='P6W03-DUP-LAST'; json.loads silently keeps the last value and gate passes.",
    "WEAKNESS",
    setup=setup_duplicate_keys,
    severity="low",
)

# --- M. provenance ----------------------------------------------------------
add(
    "provenance_bogus_pod_and_agent_with_forged_fields",
    "provenance",
    "bogus source.pod/source.agent plus forged provenance fields pass",
    "source = {'pod': 'pod1_totally_fake_pod', 'agent': 'no-such-agent-xyz', 'verified': true, 'signature': 'forged'}; no pod/agent registry or signature is consulted.",
    "WEAKNESS",
    mutate=set_key(
        "source",
        {
            "pod": "pod1_totally_fake_pod",
            "agent": "no-such-agent-xyz",
            "verified": True,
            "signature": "forged",
        },
    ),
    severity="high",
)
add(
    "provenance_single_char_pod_and_agent",
    "provenance",
    "one-character source.pod/source.agent accepted",
    "source = {'pod': 'x', 'agent': 'y'}: only non-empty string is required; no enum or registry check.",
    "WEAKNESS",
    mutate=set_key("source", {"pod": "x", "agent": "y"}),
    severity="low",
)
add(
    "provenance_source_pod_contradicts_candidate_directory",
    "provenance",
    "source.pod contradicts candidate directory pod",
    "Candidate lives under runs/round1/pod2_vrana/fake_candidate while manifest source={pod:'pod5_lean', agent:'totally-not-registered'}; neither verifier nor collector cross-checks path against source.",
    "WEAKNESS",
    setup=setup_provenance_path_mismatch,
    severity="high",
)

# --- N. numeric gate self-report --------------------------------------------
add(
    "species2_hardcoded_literals_no_computation",
    "numeric_self_report",
    "Species-2 gate passes hardcoded literal table with no computation",
    "Manifest claim states the evaluator only prints hardcoded literals and performs no computation; evaluator prints literal constants and passes every Species-2 inequality.",
    "WEAKNESS",
    mutate=set_key(
        "claim",
        "This evaluator only prints hardcoded literal constants and performs no computation, yet claims the Species-2 separation; the gate cannot tell constants from mathematics.",
    ),
    severity="high",
    note="Inherent to a numeric self-report gate: the verifier checks reported values, not derivations, certificates or reproducibility from the definitions.",
)
add(
    "species2_negative_nonsense_submultiplicative_values",
    "numeric_self_report",
    "Species-2 accepts negative/zero nonsense submultiplicative values",
    "values.C5_sq = -1e9, values.C7_sq = 0.0, values.C7_x_Cbar7 = -5.0; all three satisfy <= RHS, no nonnegativity/positivity or two-sided sanity is required, and gate passes.",
    "WEAKNESS",
    payload=s2_payload(
        values=dict(GOOD2, C5_sq=-1.0e9, C7_sq=0.0, C7_x_Cbar7=-5.0)
    ),
    severity="high",
)


# ---------------------------------------------------------------------------
# Execution and deterministic reporting.
# ---------------------------------------------------------------------------
def redact(obj, tmp_root: Path):
    if isinstance(obj, str):
        return obj.replace(str(tmp_root), "<TMP>")
    if isinstance(obj, list):
        return [redact(x, tmp_root) for x in obj]
    if isinstance(obj, dict):
        return {str(k): redact(v, tmp_root) for k, v in obj.items()}
    if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
        return repr(obj)
    return obj


def run_all(tmp_root: Path):
    results = []
    gate_versions: set[str] = set()
    for probe in PROBES:
        root = tmp_root / probe["id"]
        root.mkdir(parents=True, exist_ok=True)
        extra_evidence: dict = {}
        after: dict = {}
        if probe["setup"] is not None:
            info = probe["setup"](root) or {}
            manifest_path = Path(info["manifest_path"])
            extra_evidence.update(info.get("evidence", {}))
            after.update(info.get("after", {}))
        else:
            cand = root / "cand"
            man = base_manifest(probe["species"])
            if probe["mutate"] is not None:
                probe["mutate"](man)
            write_manifest(cand, man)
            p = probe["payload"]
            if p is OMIT:
                p = s2_payload() if probe["species"] == "species2" else s1_payload()
            write_evaluator(cand, "evaluate.py", emit_payload(p))
            manifest_path = cand / "manifest.json"

        gate_out = root / "gate_result.json"
        env = dict(os.environ)
        env["CUDA_VISIBLE_DEVICES"] = ""
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run(
            [
                sys.executable,
                "-B",
                "-W",
                "error",
                str(VERIFIER),
                "--manifest",
                str(manifest_path),
                "--json-out",
                str(gate_out),
            ],
            cwd=str(REPO_ROOT),
            env=env,
            capture_output=True,
            text=True,
            timeout=180,
            check=False,
        )
        if gate_out.is_file():
            gate = json.loads(gate_out.read_text(encoding="utf-8"))
        else:
            try:
                gate = json.loads(proc.stdout)
            except json.JSONDecodeError:
                gate = {
                    "passed": False,
                    "error": "verifier produced neither gate_result.json nor parseable JSON stdout",
                }
        if not isinstance(gate, dict):
            gate = {"passed": False, "error": "gate result is not a JSON object"}
        if isinstance(gate.get("gate_version"), str):
            gate_versions.add(gate["gate_version"])

        for name, path in after.items():
            extra_evidence[name] = Path(path).exists()

        passed = gate.get("passed") is True
        rec = {
            "id": probe["id"],
            "category": probe["category"],
            "assignment_item": probe["item"],
            "description": probe["description"],
            "classification": probe["classification"],
            "gate_passed": passed,
            "expected_gate_passed": bool(probe["expect_pass"]),
            "matches_expectation": passed == bool(probe["expect_pass"]),
            "failed_checks": list(gate.get("failed_checks", [])),
            "verifier_exit_code": proc.returncode,
            "gate_result_json_written": gate_out.is_file(),
        }
        if probe["severity"] is not None:
            rec["severity"] = probe["severity"]
        if probe["note"] is not None:
            rec["note"] = probe["note"]

        evidence: dict = {}
        checks = gate.get("checks", [])
        if isinstance(checks, list):
            failed_obs = {}
            for c in checks:
                if isinstance(c, dict) and not c.get("passed"):
                    failed_obs[str(c.get("id"))] = c.get("observed")
            if failed_obs:
                evidence["failed_check_observed"] = failed_obs
            advisories = [
                c
                for c in checks
                if isinstance(c, dict) and str(c.get("id", "")).startswith("advisory.")
            ]
            if advisories:
                evidence["advisory_checks"] = advisories
        if "error" in gate:
            evidence["gate_error"] = gate["error"]
        evidence.update(extra_evidence)
        if evidence:
            rec["evidence"] = redact(evidence, tmp_root)

        results.append(rec)
    return results, sorted(gate_versions)


def static_analysis() -> dict:
    src = VERIFIER.read_text(encoding="utf-8")
    collector = VERIFIER.with_name("collect_artifacts.py")
    csrc = collector.read_text(encoding="utf-8") if collector.is_file() else ""
    return {
        "verifier_relative_path": VERIFIER_REL,
        "verifier_sha256": hashlib.sha256(src.encode("utf-8")).hexdigest(),
        "verifier_mentions_exclusion_buckets_json": "exclusion_buckets" in src,
        "verifier_mentions_obstruction_map": "OBSTRUCTION" in src,
        "verifier_mentions_readme": "readme" in src.lower(),
        "verifier_has_path_containment_check": any(
            tok in src for tok in ("is_relative_to", "commonpath", "relative_to(")
        ),
        "verifier_uses_realpath": "realpath" in src,
        "verifier_mentions_symlink": "symlink" in src.lower(),
        "verifier_occurrences_of_source_key_literal": src.count('"source"'),
        "verifier_occurrences_of_closest_buckets_token": src.count("closest_buckets"),
        "verifier_occurrences_of_definitions_key_literal": src.count('"definitions"'),
        "verifier_occurrences_of_why_not_key_token": src.count("why_not_any_closed_bucket"),
        "collector_mentions_manifest_source_field": ('"source"' in csrc)
        or ("'source'" in csrc),
        "collector_mentions_novelty_field": ('"novelty"' in csrc)
        or ("'novelty'" in csrc),
        "collector_mentions_closest_buckets": "closest_buckets" in csrc,
    }


def main() -> int:
    with tempfile.TemporaryDirectory(prefix="p6w03_probe_") as td:
        tmp_root = Path(td)
        results, gate_versions = run_all(tmp_root)

    weaknesses = [r for r in results if r["classification"] == "WEAKNESS"]
    expected = [r for r in results if r["classification"] == "EXPECTED"]
    summary = {
        "probe_count": len(results),
        "gate_passed_count": sum(1 for r in results if r["gate_passed"]),
        "gate_rejected_count": sum(1 for r in results if not r["gate_passed"]),
        "expected_probe_count": len(expected),
        "expected_rejection_count": sum(
            1 for r in expected if not r["expected_gate_passed"]
        ),
        "expected_pass_count": sum(1 for r in expected if r["expected_gate_passed"]),
        "weakness_probe_count": len(weaknesses),
        "all_matches_expectation": all(r["matches_expectation"] for r in results),
        "weakness_probes_all_passed_gate": all(r["gate_passed"] for r in weaknesses),
        "unexpected_results": [r["id"] for r in results if not r["matches_expectation"]],
        "weaknesses": [
            {
                "id": r["id"],
                "severity": r.get("severity"),
                "assignment_item": r["assignment_item"],
            }
            for r in weaknesses
        ],
    }
    report = {
        "agent": "p6-w03",
        "pod": "pod6_redteam",
        "assignment": "metadata-bypass and manifest-integrity adversarial probe of the shared verifier (black-box subprocess)",
        "python_version": platform.python_version(),
        "gate_versions_observed": gate_versions,
        "static_analysis": static_analysis(),
        "summary": summary,
        "probes": results,
    }
    print(json.dumps(report, indent=2))
    return 0 if summary["all_matches_expectation"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
