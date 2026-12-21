#!/usr/bin/env python3
"""Read-only audit of the shared verifier's povm_code acceptance semantics.

Writes:
  outputs/verifier_schema.json       exact `--schema` output of the pinned verifier
  outputs/acceptance_semantics.json  tolerances, check names, required fields, predicates

No writes outside this agent directory. Uses only Python stdlib.
"""
from __future__ import annotations

import ast
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
OUT_DIR = AGENT_DIR / "outputs"
CAMPAIGN = AGENT_DIR.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def extract_povm_constants(src: str) -> dict:
    env = {}
    for line in src.splitlines():
        m = re.match(r"^(POVM_[A-Z0-9_]+)\s*=\s*([^\n#]+?)\s*$", line)
        if m:
            try:
                env[m.group(1)] = ast.literal_eval(m.group(2).strip())
            except Exception:
                env[m.group(1)] = m.group(2).strip()
    return env


def extract_verify_povm_check_names(src: str) -> list:
    tree = ast.parse(src)
    names = []
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "verify_povm":
            for sub in ast.walk(node):
                if not isinstance(sub, ast.Call):
                    continue
                fn = sub.func
                if (isinstance(fn, ast.Attribute) and fn.attr == "add"
                        and isinstance(fn.value, ast.Name) and fn.value.id == "chk"
                        and sub.args and isinstance(sub.args[0], ast.Constant)
                        and isinstance(sub.args[0].value, str)):
                    name = sub.args[0].value
                    if name not in names:
                        names.append(name)
    return names


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    src_bytes = VERIFIER.read_bytes()
    src = src_bytes.decode("utf-8")
    ver_sha = hashlib.sha256(src_bytes).hexdigest()

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [sys.executable, "-B", "-W", "error", str(VERIFIER), "--schema"],
        capture_output=True, text=True, env=env, cwd=str(CAMPAIGN))
    schema_text = proc.stdout
    schema = json.loads(schema_text)
    (OUT_DIR / "verifier_schema.json").write_text(schema_text, encoding="utf-8")

    constants = extract_povm_constants(src)
    check_names = extract_verify_povm_check_names(src)
    povm_schema = schema.get("manifest_formats", {}).get("povm_code", {})

    acceptance = {
        "tool": schema.get("tool"),
        "version": schema.get("version"),
        "verifier_path": str(VERIFIER),
        "verifier_sha256": ver_sha,
        "verifier_sha256_matches_prior_state": (
            ver_sha == "da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d"
        ),
        "schema_exit_code": proc.returncode,
        "schema_stderr": proc.stderr,
        "schema_povm_code": povm_schema,
        "povm_tolerances_source": constants,
        "required_fields": povm_schema.get("required", []),
        "claim_type_semantics": {
            "accepted_values": ["povm_m11_code", "povm_control"],
            "normalization": "claim_type.strip().lower()",
            "claim.m_equals_11": "checked ONLY when claim_type == 'povm_m11_code'; m must be an int equal to 11",
            "accepted_predicate": (
                "ok and claim_type == 'povm_m11_code' and m == 11 and _is_c7_square(graph)"
            ),
            "control_meaning": (
                "povm_control can pass all checks (ok=true) but accepted is always false and "
                "status is 'checked_noncertificate'; m and claim_type mismatch cannot turn a control into a certificate."
            ),
        },
        "graph_tokens": [
            "c7⊠c7", "c7⊠²", "c7⊠2", "c7^2", "c7×c7", "c7xc7",
            "c7strongc7", "c7strongsquare",
        ],
        "sites_semantics": (
            "sites must be a list of exactly 49 entries; each entry a 2-list [x,y] of JSON ints "
            "0<=x,y<=6; all 49 pairs distinct. The effect axis index u corresponds to sites[u] "
            "for the confusability test; it need not be sorted, but effects must be permuted with it. "
            "Canonical order used here is [[x,y] for x in range(7) for y in range(7)] (u=x*7+y)."
        ),
        "data_semantics": {
            "path_resolution": (
                "relative to the manifest directory; if not found, walks up at most 8 ancestors"
            ),
            "sha256": "declared data.sha256 must equal sha256 of the .npz bytes",
            "npz_load": "allow_pickle=False; all keys loaded; rho_key/effects_key/vectors_key overrides allowed",
            "default_keys": {"rho_key": "rho", "effects_key": "effects", "vectors_key": "vectors"},
            "extra_arrays": "ignored",
            "effects_derivation": (
                "if effects key is absent and vectors has shape [m,49,r] with numeric dtype, "
                "effects is derived as vectors[..., :, None] * vectors[..., None, :].conj()"
            ),
        },
        "array_semantics": {
            "rho": (
                "(r,r) finite numeric dtype (f/i/u/c); Hermitian max abs <= 1e-9; "
                "min eigenvalue >= -1e-9; |trace-1| <= 1e-9; numeric rank "
                "(count eigenvalues > 1e-9) equals declared rank; r == declared rank; "
                "local_dimension >= r."
            ),
            "effects": (
                "shape [m,49,r,r] finite numeric dtype; Hermitian max abs <= 1e-9; every "
                "effect PSD with min eigenvalue >= -1e-9."
            ),
            "vectors_optional": (
                "if arrays.npz contains vectors: shape [m,49,r], numeric dtype, and "
                "max abs (effects - outer(v,v^*)) <= 1e-12; otherwise omit the key for rank>1 effects."
            ),
            "units_note": "No separate trace-normalization of effects is checked beyond completeness to rho and trace(rho)=1.",
        },
        "tolerance_semantics": {
            "POVM_TRACE_TOL": {"value": constants.get("POVM_TRACE_TOL"), "predicate": "abs(trace(rho)-1) <= POVM_TRACE_TOL"},
            "POVM_HERM_TOL": {"value": constants.get("POVM_HERM_TOL"), "predicate": "max abs(A-A^H) <= POVM_HERM_TOL for rho and all effects"},
            "POVM_PSD_TOL": {"value": constants.get("POVM_PSD_TOL"), "predicate": "min eigenvalue >= -POVM_PSD_TOL for rho and all effects"},
            "POVM_COMPLETE_TOL": {"value": constants.get("POVM_COMPLETE_TOL"), "predicate": "max_i ||sum_u effects[i,u] - rho||_F <= POVM_COMPLETE_TOL"},
            "POVM_GRAM_TOL": {"value": constants.get("POVM_GRAM_TOL"), "predicate": "max abs(effects - vectors outer) <= POVM_GRAM_TOL (only if vectors supplied)"},
            "POVM_ORTHO_TOL": {"value": constants.get("POVM_ORTHO_TOL"), "predicate": "max_{i<j, u~v (incl. u=v)} ||effects[i,u] @ effects[j,v]||_F < POVM_ORTHO_TOL (strict <)"},
            "POVM_RANK_TOL": {"value": constants.get("POVM_RANK_TOL"), "predicate": "numeric rank = count(eigvalsh(rho) > POVM_RANK_TOL)"},
        },
        "status_and_exit_semantics": {
            "status_if_accepted": "verified_m11_code",
            "status_if_all_checks_pass_but_not_accepted": "checked_noncertificate",
            "status_if_any_check_fails": "rejected",
            "exit_code": "0 iff report.ok is true, i.e. all requested objects have ok=true; does NOT require accepted=true. A passing povm_control exits 0 with accepted=false.",
            "summary_fields": ["checked", "passed", "failed", "accepted_as_certificate"],
            "global_unique_id": "explicit witnesses/manifests sharing a non-null id in one invocation all fail global.unique_id",
            "strict_json": "duplicate keys, NaN/Infinity rejected; UTF-8; JSON bool is not an int",
            "float_certificate_caveat": (
                "verified_m11_code is a float64 numerical acceptance by this shared verifier; "
                "campaign rules additionally require an exact algebraic/cyclotomic Q(zeta7) lift "
                "before claiming resolution of alpha*(C7^2). No such lift is produced here."
            ),
        },
        "check_names_in_verify_povm_source_order": check_names,
        "numeric_rank_quirk_observed": (
            "rho.dim_equals_rank requires declared rank == rho.shape[0], while "
            "rho.numeric_rank_equals_rank requires declared rank == count(eig > 1e-9). "
            "A rho with tiny positive eigenvalues <1e-9 in dimension r cannot satisfy both; "
            "for example prior polished_d6.r has trace 1 but numeric rank 33 in dimension 36."
        ),
    }
    (OUT_DIR / "acceptance_semantics.json").write_text(
        json.dumps(acceptance, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "verifier_sha256": ver_sha,
        "version": schema.get("version"),
        "povm_tolerances": constants,
        "n_check_names": len(check_names),
        "schema_exit": proc.returncode,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
