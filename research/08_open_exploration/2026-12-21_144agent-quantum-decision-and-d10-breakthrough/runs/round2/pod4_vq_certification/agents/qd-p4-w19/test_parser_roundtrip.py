#!/usr/bin/env python3
"""test_parser_roundtrip.py (qd-p4-w19) -- deterministic round-trip tests of
checks/verify_rational_farkas.py v1.0.1 against synthetic fixtures built by
build_rational_manifest.py:

  * accepted: Farkas exclusion (inline / referenced file / non-identity
    reconstruction map / explicit PSD factors in weights+vectors and L,D forms),
    feasibility primal (dense and sparse), diagnostic-with-valid-algebra;
  * rejected: zero/positive/wrong-objective/margin, non-PSD slack, free-var
    non-stationarity, mismatched hashes, wrong reconstruction dimensions,
    float/bool/bad-denominator tokens, non-symmetric and malformed sparse
    systems, claim-kind mismatch, bad/incomplete psd_factors, primal
    non-PSD/equation mismatch/missing free_values, referenced-file hash
    mismatch and missing file, duplicate JSON key, NaN, malformed JSON;
  * V_Q-shape smoke test on the 32-block placeholder system template;
  * CLI probes (--hash-system, --reference-system, --verify, wrap_psd_block).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
     /opt/homebrew/opt/python@3.15/bin/python3 -B -W error test_parser_roundtrip.py
"""
from __future__ import annotations
import copy, hashlib, json, os, subprocess, sys
from pathlib import Path

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

HERE = Path(__file__).resolve().parent
CAMP = HERE.parents[4]
VERIFIER = CAMP / "checks" / "verify_rational_farkas.py"
sys.path.insert(0, str(HERE))
from build_rational_manifest import (  # noqa: E402
    canonical_json, canonical_sha256, sha256_bytes, system_hashes,
    build_manifest, write_manifest_files, rat_str,
)

FIX = HERE / "fixtures"
SYSD = FIX / "systems"
MAND = FIX / "manifests"
RAW = FIX / "raw"
OUT = HERE / "outputs" / "roundtrip"
for _d in (SYSD, MAND, RAW, OUT, FIX / "psd_wrap"):
    _d.mkdir(parents=True, exist_ok=True)


def wjson(path: Path, obj, compact=True, indent=None):
    if compact:
        txt = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True,
                         allow_nan=False) + "\n"
    else:
        txt = json.dumps(obj, indent=indent if indent is not None else 1, sort_keys=True,
                         ensure_ascii=True, allow_nan=False) + "\n"
    path.write_text(txt, encoding="utf-8")
    return path


def run_verifier(path: Path):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER), "--manifest", str(path)]
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    try:
        rep = json.loads(p.stdout)
    except Exception:
        rep = {"_raw_stdout": p.stdout[-1000:], "_stderr": p.stderr[-1000:]}
    return p.returncode, rep, p.stderr


def run_tool(args):
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    p = subprocess.run([sys.executable, "-B", "-W", "error"] + [str(a) for a in args],
                       capture_output=True, text=True, env=env)
    try:
        out = json.loads(p.stdout)
    except Exception:
        out = {"_raw_stdout": p.stdout[-2000:], "_stderr": p.stderr[-1000:]}
    return p.returncode, out, p.stderr


# --------------------------------------------------------------------------
# base synthetic systems (documented in fixtures/README)
# --------------------------------------------------------------------------
S_FARKAS = {
    "psd_blocks": [
        {"name": "B0", "size": 2, "constraint_coeffs": [
            {"sparse": [[0, 0, "1"], [1, 1, "1"]]},   # C0 = I2
            {"sparse": [[1, 1, "1"]]},                # C1 = diag(0,1)
        ]},
        {"name": "B1", "size": 1, "constraint_coeffs": [
            {"sparse": [[0, 0, "1"]]},                # C0 = 1
            {"sparse": []},                            # C1 = 0
        ]},
    ],
    "rhs": ["-1", "0"],
    "free_variables": [{"name": "z", "coeffs": ["0", "1"]}],
}
S_PRIMAL = {
    "psd_blocks": [
        {"name": "B0", "size": 2, "constraint_coeffs": [{"sparse": [[0, 0, "1"], [1, 1, "1"]]}]},
        {"name": "B1", "size": 1, "constraint_coeffs": [{"sparse": [[0, 0, "1"]]}]},
    ],
    "rhs": ["4"],
    "free_variables": [{"name": "z", "coeffs": ["1"]}],
}


def main():
    results = []
    cases_meta = {}

    def record(name, manifest_path, exp_ok, exp_accepted, expected_failed_substr=None):
        rc, rep, err = run_verifier(manifest_path)
        res = (rep.get("results") or [{}])[0] if isinstance(rep, dict) else {}
        actual_ok = bool(res.get("ok"))
        actual_accepted = bool(res.get("accepted"))
        failed = res.get("failed_checks", [])
        passed = (actual_ok == exp_ok and actual_accepted == exp_accepted)
        if expected_failed_substr is not None:
            passed = passed and any(expected_failed_substr in f for f in failed)
        item = {
            "case": name, "manifest": str(manifest_path.relative_to(HERE)),
            "manifest_sha256": sha256_bytes(Path(manifest_path).read_bytes()),
            "returncode": rc, "ok": actual_ok, "accepted": actual_accepted,
            "expected_ok": exp_ok, "expected_accepted": exp_accepted,
            "failed_checks": failed, "expect_failed_substr": expected_failed_substr,
            "pass": passed,
            "dual_objective": (res.get("summary") or {}).get("dual_objective"),
            "margin": (res.get("summary") or {}).get("margin"),
        }
        results.append(item)
        (OUT / f"{name}.json").write_text(json.dumps(rep, indent=1, sort_keys=True) + "\n")
        return item, res

    # ---------------- accepted Farkas: inline, y_full ----------------
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-farkas-accepted-inline",
                               y_full=[1, 0])
    p = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_inline.json", False)
    record("accepted_farkas_inline", p, True, True)
    wjson(SYSD / "system_farkas.json", S_FARKAS)
    wjson(SYSD / "y_accept.json", [1, 0])

    # ---------------- accepted Farkas: referenced system ----------------
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-farkas-accepted-reference",
                               y_full=[1, 0])
    p = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_reference.json", True,
                             system_name="system_farkas.json")
    record("accepted_farkas_reference", p, True, True)

    # ---------------- accepted Farkas: non-identity reconstruction map ----------------
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-farkas-reduced-map",
                               reduced_y=["1/2"], map_rows=[[2], [0]])
    p = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_reduced_map.json", False)
    record("accepted_farkas_reduced_map", p, True, True)

    # ---------------- accepted Farkas: explicit psd_factors (weights/vectors) ----------------
    factors_wv = {
        "B0": {"weights": ["1", "1"], "vectors": [["1", "0"], ["0", "1"]]},
        "B1": {"weights": ["1"], "vectors": [["1"]]},
    }
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-farkas-factors-wv",
                               y_full=[1, 0], psd_factors=factors_wv)
    p = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_factors_wv.json", False)
    record("accepted_farkas_factors_wv", p, True, True)

    # ---------------- accepted Farkas: explicit psd_factors (L,D) ----------------
    factors_ld = {
        "B0": {"L": [["1", "0"], ["0", "1"]], "D": ["1", "1"]},
        "B1": {"L": [["1"]], "D": ["1"]},
    }
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-farkas-factors-ld",
                               y_full=[1, 0], psd_factors=factors_ld)
    p = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_factors_ld.json", False)
    record("accepted_farkas_factors_ld", p, True, True)

    # ---------------- accepted primal (dense) ----------------
    blocks_dense = {"B0": [["1", "0"], ["0", "1/2"]], "B1": [["3/2"]]}
    man, _, _ = build_manifest(S_PRIMAL, "primal", "w19-fixture-primal-accepted",
                               blocks=blocks_dense, free_values=["1"])
    p = write_manifest_files(man, S_PRIMAL, MAND / "accepted_primal_inline.json", False)
    record("accepted_primal_inline", p, True, True)

    # ---------------- accepted primal (sparse) ----------------
    blocks_sparse = {"B0": {"sparse": [[0, 0, "1"], [1, 1, "1/2"]]},
                     "B1": {"sparse": [[0, 0, "3/2"]]}}
    man, _, _ = build_manifest(S_PRIMAL, "primal", "w19-fixture-primal-sparse",
                               blocks=blocks_sparse, free_values=["1"])
    p = write_manifest_files(man, S_PRIMAL, MAND / "accepted_primal_sparse.json", False)
    record("accepted_primal_sparse", p, True, True)

    # ---------------- diagnostic: ok true, accepted false ----------------
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-diagnostic-valid",
                               claim_type="diagnostic", y_full=[1, 0])
    p = write_manifest_files(man, S_FARKAS, MAND / "diagnostic_valid_algebra.json", False)
    record("diagnostic_valid_algebra", p, True, False)

    # ---------------- helper: load accepted inline manifest for mutations ----------------
    acc = json.loads((MAND / "accepted_farkas_inline.json").read_text())
    prim = json.loads((MAND / "accepted_primal_inline.json").read_text())

    def mutate(name, base, fn, exp_ok=False, exp_accepted=False, sub=None):
        o = copy.deepcopy(base)
        fn(o)
        pp = wjson(MAND / f"{name}.json", o)
        return record(name, pp, exp_ok, exp_accepted, sub)

    # zero y (template default)
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-zero-y", y_full=[0, 0])
    p = write_manifest_files(man, S_FARKAS, MAND / "rejected_zero_y.json", False)
    record("rejected_zero_y", p, False, False, "farkas.dual_objective_negative")

    # non-PSD slack + non-stationary free variable
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-nonpsd", y_full=[1, -10])
    p = write_manifest_files(man, S_FARKAS, MAND / "rejected_nonpsd.yaml.json".replace(".yaml", ""), False)
    record("rejected_nonpsd_and_nonstationary", p, False, False, "psd.block:B0")

    mutate("rejected_claimed_obj", acc,
           lambda o: o["certificate"].__setitem__("claimed_dual_objective", "-2"),
           sub="farkas.claimed_dual_objective")
    mutate("rejected_claimed_margin", acc,
           lambda o: o["certificate"].__setitem__("claimed_margin", "-1"),
           sub="farkas.claimed_margin")
    mutate("rejected_full_y_mismatch", acc,
           lambda o: o["certificate"].__setitem__("y", ["0", "0"]),
           sub="certificate.y_equals_map_reduced_y")
    mutate("rejected_system_hash", acc,
           lambda o: o["reconstruction"].__setitem__("system_sha256", "0" * 64),
           sub="reconstruction.system_sha256")
    mutate("rejected_blocks_hash", acc,
           lambda o: o["reconstruction"].__setitem__("blocks_sha256", "0" * 64),
           sub="reconstruction.blocks_sha256")
    mutate("rejected_equations_hash", acc,
           lambda o: o["reconstruction"].__setitem__("equations_sha256", "0" * 64),
           sub="reconstruction.equations_sha256")
    mutate("rejected_missing_reconstruction", acc,
           lambda o: o.pop("reconstruction"),
           sub="reconstruction.present")
    mutate("rejected_float_token", acc,
           lambda o: o["reconstruction"].__setitem__("reduced_y", ["1.0"]))
    mutate("rejected_bool_token", acc,
           lambda o: o["reconstruction"].__setitem__("reduced_y", [True]))
    mutate("rejected_bad_denominator", acc,
           lambda o: o["reconstruction"].__setitem__("reduced_y", ["1/-2"]))
    mutate("rejected_zero_denominator", acc,
           lambda o: o["reconstruction"].__setitem__("reduced_y", ["1/0"]))

    def mut_non_sym(o):
        o["system"]["psd_blocks"][0]["constraint_coeffs"][1] = [[0, 1], [2, 0]]
        o["reconstruction"].update(system_hashes(o["system"]))
    mutate("rejected_non_symmetric", acc, mut_non_sym, sub="system.structure")

    def mut_sparse_dup(o):
        o["system"]["psd_blocks"][1]["constraint_coeffs"][0] = {"sparse": [[0, 0, "1"], [0, 0, "1"]]}
        o["reconstruction"].update(system_hashes(o["system"]))
    mutate("rejected_sparse_dup", acc, mut_sparse_dup, sub="system.structure")

    def mut_sparse_oob(o):
        o["system"]["psd_blocks"][1]["constraint_coeffs"][0] = {"sparse": [[0, 1, "1"]]}
        o["reconstruction"].update(system_hashes(o["system"]))
    mutate("rejected_sparse_oob", acc, mut_sparse_oob, sub="system.structure")

    def mut_sparse_lower(o):
        o["system"]["psd_blocks"][1]["constraint_coeffs"][0] = {"sparse": [[1, 0, "1"]]}
        o["reconstruction"].update(system_hashes(o["system"]))
    mutate("rejected_sparse_lower_triangle", acc, mut_sparse_lower, sub="system.structure")

    mutate("rejected_claim_type_mismatch", prim,
           lambda o: o.__setitem__("claim_type", "exclusion_certificate"),
           sub="claim_type_matches_certificate")
    mutate("rejected_wrong_manifest_kind", acc,
           lambda o: o.__setitem__("manifest_kind", "rational_farkas_v2"),
           sub="manifest.kind")
    mutate("rejected_missing_claim_id", acc,
           lambda o: o.pop("claim_id"), sub="claim_id")
    mutate("rejected_map_dim", json.loads((MAND / "accepted_farkas_reduced_map.json").read_text()),
           lambda o: o["reconstruction"].__setitem__("map", [[2]]),
           sub="reconstruction.map")

    # referenced-system failures
    ref = json.loads((MAND / "accepted_farkas_reference.json").read_text())
    mutate("rejected_reference_hash_mismatch", ref,
           lambda o: o["system"].__setitem__("sha256", "0" * 64), sub="system.sha256")
    mutate("rejected_reference_missing_file", ref,
           lambda o: o["system"].__setitem__("path", "does_not_exist_system.json"),
           sub="system.load")

    # primal failures
    mutate("rejected_primal_missing_block", prim,
           lambda o: o["certificate"]["blocks"].pop("B1"), sub="primal.block_keys")
    mutate("rejected_primal_nonpsd", prim,
           lambda o: o["certificate"]["blocks"].__setitem__("B0", [[1, 2], [2, 1]]),
           sub="primal.psd:B0")
    mutate("rejected_primal_eq_mismatch", prim,
           lambda o: o["certificate"]["blocks"].__setitem__("B1", [["1"]]),
           sub="primal.equation:0")
    mutate("rejected_primal_missing_free_values", prim,
           lambda o: o["certificate"].pop("free_values"), sub="primal.free_values")

    fac = json.loads((MAND / "accepted_farkas_factors_wv.json").read_text())
    mutate("rejected_psd_factors_bad", fac,
           lambda o: o["certificate"]["psd_factors"]["B0"].__setitem__("vectors", [["1", "0"], ["0", "2"]]),
           sub="psd.factor:B0")
    mutate("rejected_psd_factors_incomplete", fac,
           lambda o: o["certificate"]["psd_factors"].pop("B1"),
           sub="psd_factors.complete")

    # raw syntax failures (write raw strings)
    raw_dup = '{"manifest_kind":"rational_farkas","claim_id":"a","claim_id":"b","claim_type":"diagnostic","system":{},"certificate":{},"reconstruction":{}}'
    p = RAW / "dup_key.json"
    p.write_text(raw_dup)
    record("rejected_duplicate_json_key", p, False, False, "load")

    # NaN inside a mutation of acc: write via string replace of a numeric token
    raw_nan = json.dumps(acc).replace('"reduced_y":["1","0"]', '"reduced_y":["1",NaN]')
    # the compact file has reduced_y ["1","0"]; fall back to explicit construction if not found
    if "NaN" not in raw_nan:
        o = copy.deepcopy(acc)
        txt = json.dumps(o, sort_keys=True, separators=(",", ":"))
        # add NaN as an extra ignored metadata field value to test strict JSON
        txt = txt[:-1] + ',"metadata_nan":NaN}'
        raw_nan = txt
    p = RAW / "nan.json"
    p.write_text(raw_nan)
    record("rejected_nan", p, False, False, "load")

    p = RAW / "malformed.json"
    p.write_text('{"manifest_kind": "rational_farkas", ')
    record("rejected_malformed_json", p, False, False, "load")

    # ---------------- V_Q-shape template smoke (placeholder zero system) ----------------
    tpl = HERE / "templates" / "VQ_full_shape_TEMPLATE.json"
    if tpl.exists():
        vqsys = json.loads(tpl.read_text())
        man, _, _ = build_manifest(vqsys, "primal", "w19-VQ-SHAPE-SMOKE-PLACEHOLDER-ZERO-SYSTEM",
                                   zero_primal=True)
        p = write_manifest_files(man, vqsys, MAND / "accepted_zero_primal_VQ_shape_placeholder.json", False)
        record("accepted_zero_primal_VQ_shape_placeholder", p, True, True)
        man, _, _ = build_manifest(vqsys, "farkas", "w19-VQ-SHAPE-SMOKE-ZERO-RAY",
                                   y_full=None)
        p = write_manifest_files(man, vqsys, MAND / "rejected_zero_y_VQ_shape.json", False)
        record("rejected_zero_y_VQ_shape", p, False, False, "farkas.dual_objective_negative")

    # ---------------- CLI probes ----------------
    probes = {}
    # 1. --hash-system matches independent canonical hashes
    rc, out, err = run_tool([HERE / "build_rational_manifest.py", "--hash-system", SYSD / "system_farkas.json"])
    expected_h = system_hashes(S_FARKAS)
    probes["hash_system"] = {"rc": rc, "matches_independent": out.get("hashes") == expected_h,
                             "hashes": out.get("hashes"), "expected": expected_h,
                             "raw_file_sha256": out.get("raw_file_sha256")}
    # also compare against pinned verifier's own --hash-system
    rc2, out2, err2 = run_tool([VERIFIER, "--hash-system", SYSD / "system_farkas.json"])
    probes["hash_system_vs_verifier"] = {"rc": rc2, "match": out2.get("hashes") == expected_h,
                                         "raw_file_sha256": out2.get("raw_file_sha256")}
    # 2. builder CLI: accepted referenced Farkas, --verify --require-accepted
    ptool = MAND / "cli_farkas_ref.json"
    rc, out, err = run_tool([HERE / "build_rational_manifest.py",
                             "--system", SYSD / "system_farkas.json",
                             "--out", ptool, "--mode", "farkas",
                             "--claim-id", "w19-cli-farkas-ref",
                             "--claim-type", "exclusion_certificate",
                             "--y-full", SYSD / "y_accept.json",
                             "--reference-system", "--verify", "--require-accepted"])
    probes["builder_cli_farkas_ref"] = {"rc": rc, "accepted": out.get("accepted"),
                                        "verifier_ok": out.get("verifier_ok"),
                                        "failed_checks": out.get("failed_checks"),
                                        "manifest_sha256": sha256_bytes(ptool.read_bytes()) if ptool.exists() else None}
    # 3. builder CLI: zero primal on V_Q shape template (placeholder)
    ptool2 = MAND / "cli_vq_zero_primal.json"
    rc, out, err = run_tool([HERE / "build_rational_manifest.py",
                             "--system", tpl, "--out", ptool2, "--mode", "primal",
                             "--claim-id", "w19-cli-VQ-shape-zero-primal",
                             "--zero-primal", "--verify", "--require-accepted"])
    probes["builder_cli_vq_zero_primal"] = {"rc": rc, "accepted": out.get("accepted"),
                                            "verifier_ok": out.get("verifier_ok"),
                                            "manifest_sha256": sha256_bytes(ptool2.read_bytes()) if ptool2.exists() else None}
    # 4. wrap PSD block: positive 3x3 (from Pod5 w23 fixture) and negative 2x2
    psd3 = [["4", "2", "2"], ["2", "5", "-1"], ["2", "-1", "4"]]
    nonpsd2 = [["1", "2"], ["2", "1"]]
    wjson(SYSD / "psd3.json", psd3)
    wjson(SYSD / "nonpsd2.json", nonpsd2)
    rc, out, err = run_tool([HERE / "wrap_psd_block.py", "--matrix", SYSD / "psd3.json",
                             "--out-dir", FIX / "psd_wrap", "--name", "PSD3",
                             "--verify", "--require-accepted"])
    probes["wrap_psd_block_positive"] = {"rc": rc, "accepted": out.get("accepted"),
                                         "verifier_ok": out.get("verifier_ok"),
                                         "failed_checks": out.get("failed_checks")}
    rc, out, err = run_tool([HERE / "wrap_psd_block.py", "--matrix", SYSD / "nonpsd2.json",
                             "--out-dir", FIX / "psd_wrap", "--name", "NONPSD2",
                             "--verify", "--require-accepted"])
    probes["wrap_psd_block_negative"] = {"rc": rc, "accepted": out.get("accepted"),
                                         "verifier_ok": out.get("verifier_ok"),
                                         "failed_checks": out.get("failed_checks")}

    # 5. corrected-sign binding guard probes (toy system stands in for corrected VQ system)
    sign_meta = json.loads((HERE / "templates" / "sign_binding_metadata.json").read_text())
    corrected_hash = canonical_sha256(S_FARKAS)
    target_meta = {"sign_binding": dict(sign_meta["sign_binding"]),
                   "corrected": {"corrected_system_sha256": corrected_hash},
                   "note": "SYNTHETIC toy stands in for corrected-sign VQ system; test of binding contract only"}
    man, _, _ = build_manifest(S_FARKAS, "farkas", "w19-fixture-sign-bound-toy",
                               target=target_meta, y_full=[1, 0])
    psign = write_manifest_files(man, S_FARKAS, MAND / "accepted_farkas_sign_bound_toy.json", False)
    rc1, out1, _ = run_tool([HERE / "sign_binding_check.py",
                             "--manifest", MAND / "accepted_farkas_inline.json"])
    rc2, out2, _ = run_tool([HERE / "sign_binding_check.py",
                             "--manifest", MAND / "accepted_farkas_inline.json",
                             "--allow-missing-banner", "--allow-unbound"])
    rc3, out3, _ = run_tool([HERE / "sign_binding_check.py",
                             "--manifest", psign,
                             "--corrected-system", SYSD / "system_farkas.json"])
    rc4, out4, _ = run_tool([HERE / "sign_binding_check.py",
                             "--manifest", psign,
                             "--corrected-system", SYSD / "system_farkas.json",
                             "--forbidden-system-hash", corrected_hash])
    rc5, out5, _ = run_tool([HERE / "sign_binding_check.py",
                             "--manifest", psign,
                             "--corrected-system", SYSD / "system_farkas.json",
                             "--published-model-hash", HERE / "templates" / "sign_binding_metadata.json"])
    probes["sign_binding_guard"] = {
        "unbanner_manifest_rc": rc1, "unbanner_ok": out1.get("ok"),
        "unbanner_allow_rc": rc2, "unbanner_allow_ok": out2.get("ok"),
        "bound_manifest_rc": rc3, "bound_ok": out3.get("ok"),
        "forbidden_hash_rc": rc4, "forbidden_hash_ok": out4.get("ok"),
        "published_model_hash_rc": rc5, "published_model_hash_ok": out5.get("ok"),
        "expected": {"unbanner_ok": False, "unbanner_allow_ok": True, "bound_ok": True,
                     "forbidden_hash_ok": False, "published_model_hash_ok": True},
        "manifest_sha256": sha256_bytes(psign.read_bytes()),
    }

    # ---------------- summary ----------------
    npass = sum(1 for r in results if r["pass"])
    summary = {
        "tool": "test_parser_roundtrip.py",
        "verifier": str(VERIFIER),
        "verifier_sha256": sha256_bytes(VERIFIER.read_bytes()),
        "verifier_version": "1.0.1",
        "cases_total": len(results),
        "cases_passed": npass,
        "all_pass": npass == len(results),
        "cases": results,
        "cli_probes": probes,
        "asset_hashes": {
            "templates/VQ_full_shape_TEMPLATE.json": sha256_bytes(tpl.read_bytes()) if tpl.exists() else None,
            "build_rational_manifest.py": sha256_bytes((HERE / "build_rational_manifest.py").read_bytes()),
            "wrap_psd_block.py": sha256_bytes((HERE / "wrap_psd_block.py").read_bytes()),
            "make_templates.py": sha256_bytes((HERE / "make_templates.py").read_bytes()),
        },
    }
    (HERE / "outputs" / "roundtrip_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    # copy representative valid templates for handoff
    for src, dst in [
        (MAND / "accepted_farkas_reduced_map.json", HERE / "templates" / "template_exclusion_farkas.json"),
        (MAND / "accepted_primal_inline.json", HERE / "templates" / "template_feasibility_primal.json"),
    ]:
        (HERE / "templates" / dst.name).write_text(src.read_text())

    # console log
    lines = []
    for r in results:
        lines.append(f"[{'PASS' if r['pass'] else 'FAIL'}] {r['case']}: rc={r['returncode']} ok={r['ok']} accepted={r['accepted']} failed={r['failed_checks']}")
    lines.append("-" * 72)
    for k, v in probes.items():
        lines.append(f"probe {k}: {json.dumps(v, sort_keys=True)}")
    lines.append("-" * 72)
    lines.append(f"CASES {npass}/{len(results)} passed; all_pass={summary['all_pass']}")
    text = "\n".join(lines) + "\n"
    (HERE / "outputs" / "roundtrip_stdout.log").write_text(text)
    print(text)
    return 0 if (summary["all_pass"] and probes["hash_system"]["matches_independent"]
                 and probes["hash_system_vs_verifier"]["match"]
                 and probes["builder_cli_farkas_ref"]["accepted"]
                 and probes["builder_cli_vq_zero_primal"]["accepted"]
                 and probes["wrap_psd_block_positive"]["accepted"]
                 and not probes["wrap_psd_block_negative"]["accepted"]
                 and probes["sign_binding_guard"]["unbanner_ok"] is False
                 and probes["sign_binding_guard"]["unbanner_allow_ok"] is True
                 and probes["sign_binding_guard"]["bound_ok"] is True
                 and probes["sign_binding_guard"]["forbidden_hash_ok"] is False
                 and probes["sign_binding_guard"]["published_model_hash_ok"] is True) else 1


if __name__ == "__main__":
    raise SystemExit(main())
