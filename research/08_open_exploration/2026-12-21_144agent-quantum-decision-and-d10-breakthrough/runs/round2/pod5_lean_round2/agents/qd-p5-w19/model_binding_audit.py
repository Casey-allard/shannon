#!/usr/bin/env python3
"""Model-binding audit for the corrected C7^2 VQ degree-4 rational_farkas system.

Reads (read-only) the Round-2 Pod-1 artifacts:
  runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/outputs/vq_exact_package/
  runs/round2/pod1_quantum_upper_vq/model/
and verifies the exact byte-level SHA-256 hashes, canonical system hashes,
block dimensions (32 dual slack blocks Y_k up to size 96 + 44 1x1 lambda blocks),
749 free y_eq variables and L = 4958 equations (4957 stationarity + 1 normalisation),
and that the shipped rational_farkas manifest is DIAGNOSTIC ONLY (no certificate).
Writes model_binding_audit.json next to this script.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
PKG = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w10/outputs/vq_exact_package"
MODEL = CAMPAIGN / "runs/round2/pod1_quantum_upper_vq/model"

EXPECTED_DIMS = [42, 20, 12, 6, 24, 12, 24, 12, 48, 24, 50, 49,
                 84, 40, 24, 12, 48, 24, 48, 24, 96, 48,
                 84, 40, 24, 12, 48, 24, 48, 24, 96, 48]
EXPECTED_LABELS = ["old:A1_triv", "old:A1_std", "old:A2_triv", "old:A2_std",
                   "old:B1_triv", "old:B1_std", "old:B2_triv", "old:B2_std",
                   "old:E_triv", "old:E_std", "old:M2_triv", "old:M2_std",
                   "clique_K:A1_triv", "clique_K:A1_std", "clique_K:A2_triv", "clique_K:A2_std",
                   "clique_K:B1_triv", "clique_K:B1_std", "clique_K:B2_triv", "clique_K:B2_std",
                   "clique_K:E_triv", "clique_K:E_std",
                   "VQ:A1_triv", "VQ:A1_std", "VQ:A2_triv", "VQ:A2_std",
                   "VQ:B1_triv", "VQ:B1_std", "VQ:B2_triv", "VQ:B2_std",
                   "VQ:E_triv", "VQ:E_std"]
PRE_FIX_PREFIXES = ["d31132f7", "e856cdd3", "ff7e1246"]
CORRECTED_MODEL_HASH_PREFIX = "ab7f1a54"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_json(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False)


def canonical_sha256(obj) -> str:
    return sha256_bytes(canonical_json(obj).encode("utf-8"))


def load(path: Path):
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


class Checks:
    def __init__(self):
        self.items = []

    def add(self, name, ok, detail=""):
        self.items.append({"name": name, "ok": bool(ok), "detail": detail})

    def ok(self):
        return all(c["ok"] for c in self.items)


def main() -> int:
    chk = Checks()
    hashes = {}
    chk.add("paths.package_exists", PKG.is_dir(), str(PKG))
    chk.add("paths.model_dir_exists", MODEL.is_dir(), str(MODEL))
    if not chk.ok():
        print(json.dumps({"ok": False, "checks": chk.items}, indent=1))
        return 1

    # --- raw on-disk byte hashes of the key Pod-1 artifacts -----------------
    for name in ["vq_system.json", "system_hashes.json", "binding.json",
                 "rational_farkas_manifest.json", "VQ_BINDING.md", "build_report.json"]:
        p = PKG / name
        chk.add(f"artifact.exists.{name}", p.is_file(), str(p))
        if p.is_file():
            hashes[name] = sha256_file(p)
    for name in ["VQ_MODEL_SHA256.json", "VQ_exact_rational_SHA256.json",
                 "VQ_exact_rational_meta.json", "VQ_psd_dims.npy", "VQ_psd_labels.json"]:
        p = MODEL / name
        chk.add(f"model.exists.{name}", p.is_file(), str(p))
        if p.is_file():
            hashes[f"model/{name}"] = sha256_file(p)

    sh = load(PKG / "system_hashes.json")
    binding = load(PKG / "binding.json")
    manifest = load(PKG / "rational_farkas_manifest.json")
    mh = load(MODEL / "VQ_MODEL_SHA256.json")
    sysh = load(PKG / "vq_system.json")

    # --- hash-level checks ---------------------------------------------------
    raw_sys = hashes["vq_system.json"]
    chk.add("hash.vq_system_raw_equals_canonical",
            raw_sys == sh["canonical"]["system_sha256"],
            {"raw": raw_sys, "declared_canonical": sh["canonical"]["system_sha256"]})
    chk.add("hash.vq_system_raw_equals_system_hashes_record",
            raw_sys == sh["system_file_sha256"], raw_sys)
    blocks_sha = canonical_sha256(sysh["psd_blocks"])
    equations_sha = canonical_sha256({"rhs": sysh["rhs"], "free_variables": sysh["free_variables"]})
    chk.add("hash.blocks_sha256", blocks_sha == sh["canonical"]["blocks_sha256"],
            {"computed": blocks_sha, "declared": sh["canonical"]["blocks_sha256"]})
    chk.add("hash.equations_sha256", equations_sha == sh["canonical"]["equations_sha256"],
            {"computed": equations_sha, "declared": sh["canonical"]["equations_sha256"]})
    chk.add("hash.binding_canonical_matches",
            binding["canonical_hashes"] == sh["canonical"], binding["canonical_hashes"])
    chk.add("hash.manifest_system_sha_matches",
            manifest["system"]["sha256"] == raw_sys,
            manifest["system"].get("sha256"))
    chk.add("hash.model_sha256_json_is_corrected",
            hashes["model/VQ_MODEL_SHA256.json"].startswith(CORRECTED_MODEL_HASH_PREFIX),
            hashes["model/VQ_MODEL_SHA256.json"])
    chk.add("sign.model_hash_record_declares_corrected_sign",
            "corrected" in mh.get("sign_convention", "").lower()
            and "erratum" in mh.get("sign_convention", "").lower(),
            mh.get("sign_convention", ""))

    # pre-fix hashes must not appear as any accepted (current) system hash
    accepted_hashes = {raw_sys, blocks_sha, equations_sha,
                       hashes["model/VQ_MODEL_SHA256.json"], hashes["model/VQ_exact_rational_SHA256.json"]}
    rejected = {}
    for pre in PRE_FIX_PREFIXES:
        hit = [h for h in accepted_hashes if h.startswith(pre)]
        rejected[pre] = {"accepted_anywhere": bool(hit), "hits": hit}
    chk.add("sign.no_pre_fix_hash_accepted",
            not any(v["accepted_anywhere"] for v in rejected.values()), rejected)

    # --- structural checks on the exact rational_farkas system ---------------
    blocks = sysh["psd_blocks"]
    fvs = sysh["free_variables"]
    rhs = sysh["rhs"]
    L = len(rhs)
    chk.add("shape.L_equations_4958", L == 4958, L)
    chk.add("shape.n_blocks_76", len(blocks) == 76, len(blocks))
    chk.add("shape.n_free_variables_749", len(fvs) == 749, len(fvs))
    chk.add("shape.rhs_nonempty", L > 0, L)

    yb = blocks[:32]
    lb = blocks[32:]
    y_sizes = [b["size"] for b in yb]
    y_names = [b["name"] for b in yb]
    chk.add("blocks.Y_count_32", len(yb) == 32, len(yb))
    chk.add("blocks.Y_sizes_equal_VQ_dims", y_sizes == EXPECTED_DIMS,
            {"sizes": y_sizes, "expected": EXPECTED_DIMS})
    chk.add("blocks.max_size_96", max(b["size"] for b in blocks) == 96,
            max(b["size"] for b in blocks))
    chk.add("blocks.Y_names_match_labels",
            y_names == ["Y_" + lab for lab in EXPECTED_LABELS], y_names[:3])
    chk.add("blocks.Y_constraint_coeffs_length_L",
            all(len(b["constraint_coeffs"]) == L for b in yb),
            "all 32 Y blocks have constraint_coeffs of length L")
    chk.add("blocks.lambda_count_44", len(lb) == 44, len(lb))
    chk.add("blocks.lambda_all_1x1", all(b["size"] == 1 for b in lb),
            sorted({b["size"] for b in lb}))
    chk.add("blocks.lambda_names",
            [b["name"] for b in lb] == [f"lambda_{j:03d}" for j in range(44)],
            [b["name"] for b in lb[:3]])
    chk.add("blocks.lambda_constraint_coeffs_length_L",
            all(len(b["constraint_coeffs"]) == L for b in lb),
            "all 44 lambda blocks have constraint_coeffs of length L")

    chk.add("free.names_ordered",
            [fv["name"] for fv in fvs] == [f"y_eq_{r:03d}" for r in range(749)],
            [fv["name"] for fv in fvs[:3]])
    sparse = [fv.get("sparse") for fv in fvs]
    chk.add("free.all_sparse_encoded", all(isinstance(s, list) for s in sparse), "all 749 sparse")
    bad_k = []
    for fv in fvs:
        for ent in fv.get("sparse", []):
            if not (isinstance(ent, list) and len(ent) == 2 and isinstance(ent[0], int)
                    and 0 <= ent[0] < L):
                bad_k.append((fv["name"], ent))
    chk.add("free.sparse_indices_in_range", not bad_k, bad_k[:5] or "all in [0,L)")
    chk.add("free.total_sparse_nnz_positive", sum(len(s) for s in sparse) > 0,
            sum(len(s) for s in sparse))

    # diagnostic template: rhs = [0]*4957 + [1]; no certificate present
    def _is_zero_rat(x):
        return str(x).strip() in ("0", "0/1", "+0", "+0/1")

    def _is_one_rat(x):
        return str(x).strip() in ("1", "1/1", "+1", "+1/1")

    chk.add("rhs.stationarity_4957_zero_plus_normalisation",
            L == 4958 and all(_is_zero_rat(x) for x in rhs[:4957]) and _is_one_rat(rhs[4957]),
            {"first_nonzero": next((i for i, x in enumerate(rhs) if not _is_zero_rat(x)), None),
             "rhs_last": rhs[4957] if L == 4958 else None,
             "rational_encoding": "strings (verifier rational encoding)"})
    chk.add("manifest.claim_type_diagnostic",
            manifest.get("claim_type") == "diagnostic",
            manifest.get("claim_type"))
    chk.add("manifest.kind_rational_farkas",
            manifest.get("manifest_kind") == "rational_farkas",
            manifest.get("manifest_kind"))
    cert = manifest.get("certificate", {})
    chk.add("manifest.certificate_empty_template",
            cert.get("kind") == "feasibility_primal" and not cert.get("blocks"),
            {"kind": cert.get("kind"), "blocks_present": bool(cert.get("blocks"))})
    rep = load(PKG / "pod6_verifier_report.json")
    chk.add("manifest.no_certificate_claimed_in_verifier_report",
            rep is None, rep)

    # --- binding records and exact rational model source hashes -------------
    chk.add("binding.block_real_dims", binding["block_real_dims"] == EXPECTED_DIMS,
            binding["block_real_dims"])
    chk.add("binding.block_order_labels", binding["block_order_labels"] == EXPECTED_LABELS,
            binding["block_order_labels"][:3])
    ref = str(binding.get("reference", ""))
    chk.add("binding.model_reference_corrected_hashes",
            "51caee1a" in ref and "cd68fa43" in ref
            and not any(pre in ref for pre in PRE_FIX_PREFIXES),
            ref[:240])
    vfile = CAMPAIGN / "checks/verify_rational_farkas.py"
    vsha = sha256_file(vfile) if vfile.is_file() else None
    if vsha is not None:
        hashes["checks/verify_rational_farkas.py"] = vsha
    chk.add("binding.verifier_sha_matches_on_disk",
            vsha == binding.get("verifier", {}).get("sha256_at_build"),
            {"on_disk": vsha, "at_build": binding.get("verifier", {}).get("sha256_at_build")})

    src = binding.get("model_source", {}).get("files", {})
    src_ok = {}
    for name, rec in src.items():
        p = MODEL / name
        if p.is_file() and isinstance(rec, dict) and "sha256" in rec:
            actual = sha256_file(p)
            src_ok[name] = {"ok": actual == rec["sha256"], "actual": actual, "declared": rec["sha256"]}
    chk.add("binding.model_source_files_verified",
            bool(src_ok) and all(v["ok"] for v in src_ok.values()),
            {k: v["ok"] for k, v in src_ok.items()})

    ex = load(MODEL / "VQ_exact_rational_SHA256.json")
    ex_files = ex.get("files", ex) if isinstance(ex, dict) else {}
    ex_ok = {}
    if isinstance(ex_files, dict):
        for name, rec in ex_files.items():
            p = MODEL / name
            expected = rec.get("sha256") if isinstance(rec, dict) else rec
            if p.is_file() and isinstance(expected, str):
                ex_ok[name] = {"ok": sha256_file(p) == expected, "sha256": sha256_file(p)}
    chk.add("model.exact_rational_source_hashes_verified",
            bool(ex_ok) and all(v["ok"] for v in ex_ok.values()),
            {k: v["ok"] for k, v in ex_ok.items()})

    # dimensions summary for the report
    counts = {
        "primal_variables": 4957,
        "psd_blocks_total": len(blocks),
        "dual_slack_blocks_Y": len(yb),
        "dual_slack_block_sizes": y_sizes,
        "max_dual_slack_block_size": max(y_sizes),
        "lambda_1x1_blocks": len(lb),
        "free_y_variables": len(fvs),
        "L_equations": L,
        "stationarity_equations": 4957,
        "normalisation_equations": 1,
        "free_sparse_nnz": sum(len(s) for s in sparse),
    }

    report = {
        "tool": "model_binding_audit.py",
        "version": "1.0.0",
        "ok": chk.ok(),
        "n_checks": len(chk.items),
        "n_failed": sum(1 for c in chk.items if not c["ok"]),
        "checks": chk.items,
        "hashes": hashes,
        "counts": counts,
        "pre_fix_hash_prefixes_rejected": rejected,
        "corrected_float_model_sha256": hashes["model/VQ_MODEL_SHA256.json"],
        "exact_rational_model_hash_record_sha256": hashes["model/VQ_exact_rational_SHA256.json"],
        "vq_system_canonical": sh["canonical"],
        "certificate_status": "DIAGNOSTIC TEMPLATE ONLY; no exclusion certificate exists",
        "no_pre_fix_certificate_claim": True,
        "binding_to_lean": {
            "lean_structure": "Pod5.RFSystem K B V L",
            "B_blocks": "76 = 32 Y_k dual slack blocks + 44 lambda_j 1x1 blocks",
            "V_free": "749 = y_eq free equality multipliers",
            "L_equations": "4958 = 4957 stationarity + 1 normalisation",
            "certificate_semantics": "Pod5.RFSystem.Feasible = verifier feasibility_primal; "
                                     "Pod5.RFSystem.FarkasCert + Pod5.rational_farkas_infeasible = "
                                     "verifier infeasibility_farkas (native encoding)",
            "encoding_note": "Pod1 vq_system.json is the dual-feasibility/feasibility_primal encoding; "
                             "a feasible point is a Farkas witness proving the primal VQ SDP infeasible. "
                             "It is not an infeasibility_farkas certificate for the system itself."
        },
    }
    out = HERE / "model_binding_audit.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({"ok": report["ok"], "n_checks": report["n_checks"],
                      "n_failed": report["n_failed"],
                      "counts": counts, "vq_system_sha256": raw_sys,
                      "blocks_sha256": blocks_sha,
                      "equations_sha256": equations_sha}, indent=2, sort_keys=True))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
