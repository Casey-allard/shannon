#!/usr/bin/env python3
"""CLI-level / path / determinism probes for the shared verifier (read-only)."""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
VERIFIER = Path(os.environ.get("LQ_VERIFIER_PATH", str(CAMPAIGN / "checks" / "verify_lower_and_quantum.py")))
PY = "/opt/homebrew/opt/python@3.15/bin/python3"
TRACEBACK_RE = re.compile(r"Traceback \(most recent call last\)")


def sha(p: Path):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(args, timeout=180, hashseed="0"):
    env = dict(os.environ, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED=hashseed)
    t0 = time.monotonic()
    try:
        cp = subprocess.run([PY, "-B", "-W", "error", str(VERIFIER)] + args, cwd=str(HERE),
                            env=env, capture_output=True, text=True, errors="replace", timeout=timeout)
        return {"returncode": cp.returncode, "stdout": cp.stdout, "stderr": cp.stderr,
                "elapsed_s": round(time.monotonic() - t0, 3), "timeout": False}
    except subprocess.TimeoutExpired:
        return {"returncode": None, "stdout": "", "stderr": "", "elapsed_s": timeout, "timeout": True}


def parse(res):
    try:
        return json.loads(res["stdout"])
    except Exception:
        return None


def main():
    out = {"verifier_sha256": sha(VERIFIER), "probes": []}
    work = HERE / "clidata"
    if work.exists():
        shutil.rmtree(work)
    work.mkdir()

    def add(name, res, extra=None):
        rep = parse(res)
        entry = {"name": name, "returncode": res["returncode"], "timeout": res["timeout"],
                 "elapsed_s": res["elapsed_s"], "crash_traceback": bool(TRACEBACK_RE.search(res["stderr"] or "")),
                 "report_parsed": rep is not None,
                 "report_ok": None if rep is None else rep.get("ok"),
                 "summary": None if rep is None else rep.get("summary"),
                 "discovery": None if rep is None else rep.get("discovery"),
                 "stderr_tail": res["stderr"][-900:],
                 "stdout_head": res["stdout"][:300]}
        if extra:
            entry.update(extra)
        out["probes"].append(entry)
        print(name, {k: entry[k] for k in ("returncode", "timeout", "crash_traceback", "report_parsed",
                                           "report_ok", "summary", "discovery") if k in entry})
        if entry["crash_traceback"]:
            print("   TRACEBACK:", entry["stderr_tail"].strip().splitlines()[-3:])
        return rep

    # 1. selftest determinism across hash seeds and repeats
    st_runs = [run(["--selftest"], hashseed=h) for h in ("0", "1", "12345", "0")]
    rep0 = parse(st_runs[0])
    same_all = all(r["stdout"] == st_runs[0]["stdout"] and r["returncode"] == st_runs[0]["returncode"]
                   for r in st_runs)
    out["selftest"] = {"all_identical_across_hashseeds": same_all,
                       "returncodes": [r["returncode"] for r in st_runs],
                       "total": None if rep0 is None else rep0["selftest"]["total"],
                       "passed": None if rep0 is None else rep0["selftest"]["passed"],
                       "failed": None if rep0 is None else rep0["selftest"]["failed"],
                       "test_names": [] if rep0 is None else [t["name"] for t in rep0["selftest"]["tests"]]}
    print("selftest identical:", same_all, "rcs:", out["selftest"]["returncodes"],
          "total/pass/fail:", out["selftest"]["total"], out["selftest"]["passed"], out["selftest"]["failed"])

    # 2. schema
    add("schema", run(["--schema"]))

    # 3. multi witness valid+invalid
    rep = add("multi_witness_valid_plus_invalid",
              run(["--witness", "cases/d1_valid_3.json", "--witness", "cases/d2_dup.json"]))
    if rep:
        out["probes"][-1]["results_ok"] = [r["ok"] for r in rep["results"]]

    # 4. duplicate id across two different valid files
    dupdir = work / "dupid"
    dupdir.mkdir()
    for i, pts in enumerate(([[0], [2], [4]], [[0], [2], [5]])):
        obj = {"witness_id": "same-id-adv", "kind": "discrete_z7", "d": 1,
               "claimed_M": 3, "points": pts,
               "source": {"pod": "redteam", "agent": "lq-p6-w23"}}
        (dupdir / f"v{i}.json").write_text(json.dumps(obj))
    rep = add("duplicate_id_two_files", run(["--witness", str(dupdir / "v0.json"), "--witness", str(dupdir / "v1.json")]))
    if rep:
        out["probes"][-1]["results_ok"] = [r["ok"] for r in rep["results"]]
        out["probes"][-1]["global_unique_flags"] = [
            any(c["name"] == "global.unique_id" and not c["ok"] for c in r["checks"]) for r in rep["results"]]

    # 5. same path twice -> dedupe
    rep = add("same_path_twice", run(["--witness", "cases/d1_valid_3.json", "--witness", "cases/d1_valid_3.json"]))
    if rep:
        out["probes"][-1]["results_count"] = len(rep["results"])

    # 6. scan-dir with curated contents
    sd = work / "scandir"
    sd.mkdir()
    shutil.copy(HERE / "cases" / "d1_valid_3.json", sd / "a_disc.json")
    shutil.copy(HERE / "cases" / "t1_valid_3.json", sd / "b_torus.json")
    shutil.copy(HERE / "qcases" / "psd2.npy", sd / "psd2.npy")
    shutil.copy(HERE / "qcases" / "npa_good_matrix.json", sd / "c_npa.json")
    (sd / "d_random.json").write_text('{"hello": "world"}\n')
    (sd / "e_malformed.json").write_text('{"witness_id": "broken"\n')
    (sd / "note.txt").write_text("ignored\n")
    rep = add("scan_dir_curated", run(["--scan-dir", str(sd)]))
    if rep:
        out["probes"][-1]["results_kinds"] = [r["kind"] for r in rep["results"]]
        out["probes"][-1]["accepted_count"] = rep["summary"]["accepted_as_certificate"]

    # 7. scan-dir nonexistent
    rep = add("scan_dir_nonexistent", run(["--scan-dir", str(work / "no_such_dir")]))

    # 8. scan-dir only malformed json
    badsd = work / "badsd"
    badsd.mkdir()
    (badsd / "bad.json").write_text("{not json")
    rep = add("scan_dir_only_malformed", run(["--scan-dir", str(badsd)]))

    # 9. --json-out normal: file equals stdout
    outfile = work / "nested" / "deeper" / "report.json"
    res = run(["--witness", "cases/d1_valid_3.json", "--json-out", str(outfile)])
    add("json_out_normal", res, {"file_exists": outfile.is_file(),
                                 "file_equals_stdout": outfile.is_file() and outfile.read_text() == res["stdout"]})

    # 10. --json-out to existing directory
    add("json_out_to_directory", run(["--witness", "cases/d1_valid_3.json", "--json-out", str(work)]))

    # 11. unreadable explicit witness (chmod 000)
    unr = work / "unreadable_witness.json"
    shutil.copy(HERE / "cases" / "d1_valid_3.json", unr)
    os.chmod(unr, 0)
    add("unreadable_explicit_witness", run(["--witness", str(unr)]))
    os.chmod(unr, 0o600)

    # 12. explicit directory / missing / broken symlink (clean io_error expected)
    add("explicit_directory", run(["--witness", "cases/subdir"]))
    add("explicit_missing", run(["--witness", "cases/definitely_missing_xyz.json"]))
    add("explicit_broken_symlink", run(["--witness", "cases/symlink_broken.json"]))

    # 13. --witness on manifest kind and vice versa
    add("witness_flag_on_npa_manifest", run(["--witness", "qcases/npa_good_matrix.json"]))
    add("manifest_flag_on_discrete_witness", run(["--manifest", "cases/d1_valid_3.json"]))

    # 14. selftest + verify combination
    rep = add("selftest_plus_valid_witness",
              run(["--selftest", "--witness", "cases/d1_valid_3.json"]))

    out["verifier_sha256_after"] = sha(VERIFIER)
    out["verifier_unchanged"] = out["verifier_sha256_after"] == out["verifier_sha256"]
    (HERE / "cliprobe_results.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    print("verifier unchanged:", out["verifier_unchanged"])
    print("selftest test count:", len(out["selftest"]["test_names"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
