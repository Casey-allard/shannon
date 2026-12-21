#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Cross-check the independent checker verdicts against the pinned verifier.

* Generates deterministic small random / structured discrete_z7 witnesses
  under random_witnesses/ and validates them with the pinned verifier
  checks/verify_lower_and_quantum.py via its --witness CLI.
* Compares the verifier's accepted/rejected verdict with the independent
  checker's zero-conflict/conflict verdict.
* Compares the four campaign seeds (using captured verifier outputs, or
  reruns the verifier on them with --rerun-seeds).

This script never imports verifier code; the pinned verifier is run as an
external subprocess.  Run with pinned Python:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      crosscheck_with_pinned_verifier.py [--rerun-seeds]
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import random
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import independent_z7_checker as z  # noqa: E402

CAMPAIGN = HERE.parents[4]
VERIFIER = CAMPAIGN / "checks" / "verify_lower_and_quantum.py"
OUT_DIR = HERE / "outputs"
WIT_DIR = HERE / "random_witnesses"
MANIFEST_PATH = WIT_DIR / "MANIFEST.json"


def sha256_bytes(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def witness_obj(wid: str, d: int, points):
    return {
        "witness_id": wid,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(points),
        "points": [list(p) for p in points],
        "source": {
            "pod": "pod6",
            "agent": "qd-p6-w11",
            "method": "deterministic cross-check witness for pinned verifier agreement",
        },
    }


def random_greedy(rng, d, target_size):
    cells = [tuple(c) for c in itertools.product(range(7), repeat=d)]
    rng.shuffle(cells)
    selected = []
    for p in cells:
        if len(selected) >= target_size:
            break
        if all(z.cyclic_chebyshev_distance(p, q) > 1 for q in selected):
            selected.append(p)
    return selected


def build_random_witnesses():
    WIT_DIR.mkdir(parents=True, exist_ok=True)
    rng = random.Random(0xC0FFEE5EED)
    cases = []

    def add(wid, d, pts, tag):
        cases.append({"id": wid, "d": d, "points": [tuple(p) for p in pts], "tag": tag})

    # Arbitrary random subsets with distinct points (verdict can be either).
    arbitrary_M = {
        1: [2, 3, 4, 5],
        2: [3, 4, 6, 8],
        3: [5, 8, 12, 16],
        4: [6, 10, 15, 20],
        5: [8, 12, 18, 24],
        6: [10, 15, 22, 28],
    }
    for d, ms in arbitrary_M.items():
        all_cells = list(itertools.product(range(7), repeat=d))
        for i, M in enumerate(ms):
            pts = rng.sample(all_cells, M)
            add(f"rand_arbitrary_d{d}_{i}", d, pts, "random_arbitrary_distinct")

    # Random greedy zero-conflict codes (small sizes).
    greedy_targets = {1: 3, 2: 8, 3: 20, 4: 30, 5: 24, 6: 24}
    for d in range(1, 7):
        for i in range(2):
            pts = random_greedy(rng, d, greedy_targets[d])
            add(f"rand_greedy_d{d}_{i}", d, pts, "random_greedy_zero_conflict")

    # Structured edge cases, including the literal-wording counterexample.
    add("struct_single_point_d1", 1, [(3,)], "zero_conflict")
    add("struct_gap2_d1", 1, [(0,), (2,), (4,)], "zero_conflict")
    add("struct_literal_counterexample_0_1_d1", 1, [(0,), (1,)], "adjacent_conflict")
    add("struct_cyclic_wrap_0_6_d1", 1, [(0,), (6,)], "adjacent_conflict")
    add("struct_duplicate_d2", 2, [(0, 0), (1, 1), (0, 0)], "duplicate_conflict")
    add("struct_corner_wrap_d2", 2, [(0, 0), (6, 6)], "adjacent_conflict")
    add("struct_gap2_one_coord_d2", 2, [(0, 0), (2, 0)], "zero_conflict")
    add("struct_diag_valid_d2", 2, [(0, 0), (2, 2), (4, 4)], "zero_conflict")

    manifest = []
    for case in cases:
        obj = witness_obj(case["id"], case["d"], case["points"])
        path = WIT_DIR / f"{case['id']}.json"
        raw = (json.dumps(obj, separators=(",", ":")) + "\n").encode("utf-8")
        path.write_bytes(raw)
        manifest.append({
            "id": case["id"],
            "d": case["d"],
            "M": len(case["points"]),
            "tag": case["tag"],
            "path": str(path.relative_to(HERE)),
            "sha256": sha256_bytes(raw),
        })
    with open(MANIFEST_PATH, "w", encoding="utf-8") as f:
        json.dump({"witnesses": manifest}, f, indent=2)
        f.write("\n")
    return cases


def run_verifier_on_witnesses(paths):
    cmd = [sys.executable, "-B", "-W", "error", str(VERIFIER)]
    for p in paths:
        cmd += ["--witness", str(p)]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=str(CAMPAIGN), env=env, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    if proc.returncode not in (0, 1):
        raise RuntimeError(f"verifier exit {proc.returncode}: {proc.stderr[:2000]}")
    out = json.loads(proc.stdout)
    return out, proc.returncode, proc.stderr, dt


def check_seeds(rerun_seeds: bool):
    seed_meta = {
        "d5_M367": {"d": 5, "M": 367},
        "d6_M1120": {"d": 6, "M": 1120},
        "d8_M12143": {"d": 8, "M": 12143},
        "d10_M134705": {"d": 10, "M": 134705},
    }
    summary = {}
    for key, meta in seed_meta.items():
        wit_path = HERE / "seed_witnesses" / f"{key}_witness.json"
        ver_path = OUT_DIR / f"verifier_{key}.json"
        if rerun_seeds or not ver_path.exists():
            out, rc, err, dt = run_verifier_on_witnesses([wit_path])
            with open(ver_path, "w", encoding="utf-8") as f:
                json.dump(out, f, indent=2, sort_keys=True)
                f.write("\n")
            with open(OUT_DIR / f"verifier_{key}.time", "w", encoding="utf-8") as f:
                f.write(f"exit={rc}\nseconds={dt:.3f}\n")
        else:
            with open(ver_path, encoding="utf-8") as f:
                out = json.load(f)
            dt = None
        results = out.get("results", [])
        assert len(results) == 1, (key, len(results))
        res = results[0]
        checks = {c["name"]: c for c in res.get("checks", [])}
        with open(wit_path, encoding="utf-8") as f:
            wit = json.load(f)
        pts = wit["points"]
        d = wit["d"]
        # Independent verdict from all three implementations.
        ra = z.conflict_bigint_difference_shifts(pts, d)
        ri = z.conflict_bigint_index_symbols(pts, d)
        rb = z.conflict_direct_fast(pts, d)
        our_zero = (not ra[0]) and (not ri[0]) and (not rb[0])
        ver_accepted = bool(res.get("accepted"))
        # our_zero is zero-conflict iff no conflicts; verifier accepted iff zero-conflict
        agree = (our_zero == ver_accepted) and (ra[0] is False) and (ri[0] is False) and (rb[0] is False)
        assert agree, (key, res.get("status"), ra, ri, rb)
        summary[key] = {
            "d": d,
            "M": len(pts),
            "seed_sha256": sha256_file(CAMPAIGN / "seeds" / (
                "d5_M367.txt" if key == "d5_M367" else
                "d6_M1120.json" if key == "d6_M1120" else
                "d8_M12143.txt" if key == "d8_M12143" else
                "d10_M134705.json")),
            "verifier_output": str(ver_path.relative_to(HERE)),
            "verifier_status": res.get("status"),
            "verifier_ok": res.get("ok"),
            "verifier_accepted": ver_accepted,
            "verifier_methods": res.get("details", {}).get("methods"),
            "verifier_conflict_bigint_ok": checks.get("conflict_bigint_bitmask", {}).get("ok"),
            "verifier_conflict_direct_ok": checks.get("conflict_direct_cyclic", {}).get("ok"),
            "verifier_methods_agree": checks.get("methods_agree", {}).get("ok"),
            "verifier_duplicates_unique_ok": checks.get("duplicates_unique", {}).get("ok"),
            "independent_A_grid_conflict": ra[0],
            "independent_A_index_conflict": ri[0],
            "independent_B_fast_conflict": rb[0],
            "independent_zero_conflict": our_zero,
            "agreement": agree,
            "verifier_rerun_seconds": round(dt, 3) if dt is not None else None,
        }
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rerun-seeds", action="store_true")
    args = ap.parse_args()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    start = time.perf_counter()

    print("Building deterministic small witnesses...")
    cases = build_random_witnesses()
    paths = [WIT_DIR / f"{c['id']}.json" for c in cases]

    print(f"Running pinned verifier on {len(paths)} witnesses...")
    out, rc, err, dt = run_verifier_on_witnesses(paths)
    random_ver_path = OUT_DIR / "verifier_random_small_codes.json"
    with open(random_ver_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=True)
        f.write("\n")
    results = out.get("results", [])
    assert len(results) == len(cases), (len(results), len(cases))
    by_id = {r.get("id"): r for r in results}
    rows = []
    mismatches = []
    for case in cases:
        wid = case["id"]
        d = case["d"]
        pts = case["points"]
        ra = z.conflict_bigint_difference_shifts(pts, d)
        ri = z.conflict_bigint_index_symbols(pts, d)
        rb = z.conflict_direct_pairwise(pts, d)
        rcheck = z.check_code(pts, d)
        our_conflict = bool(ra[0])
        assert bool(ri[0]) == our_conflict == bool(rb[0]) == rcheck["method_A_conflict"], wid
        assert rcheck["methods_agree"], wid
        res = by_id[wid]
        checks = {c["name"]: c for c in res.get("checks", [])}
        ver_accepted = bool(res.get("accepted"))
        agree = (ver_accepted == (not our_conflict)) and rcheck["methods_agree"]
        row = {
            "id": wid,
            "d": d,
            "M": len(pts),
            "tag": case["tag"],
            "independent_conflict": our_conflict,
            "independent_zero_conflict": not our_conflict,
            "independent_methods_agree": rcheck["methods_agree"],
            "independent_witness_pair": list(ra[1]) if ra[1] is not None else None,
            "independent_witness_d_inf": ra[2],
            "verifier_ok": res.get("ok"),
            "verifier_accepted": ver_accepted,
            "verifier_status": res.get("status"),
            "verifier_duplicates_unique_ok": checks.get("duplicates_unique", {}).get("ok"),
            "verifier_conflict_bigint_ok": checks.get("conflict_bigint_bitmask", {}).get("ok"),
            "verifier_conflict_direct_ok": checks.get("conflict_direct_cyclic", {}).get("ok"),
            "agreement": agree,
        }
        rows.append(row)
        if not agree:
            mismatches.append(row)

    print(f"Random/structured witnesses: {len(rows)}, verifier accepted={sum(r['verifier_accepted'] for r in rows)}, "
          f"rejected={sum(not r['verifier_accepted'] for r in rows)}, mismatches={len(mismatches)}")
    for row in rows[:8]:
        print(f"  {row['id']}: d={row['d']} M={row['M']} conflict={row['independent_conflict']} "
              f"verifier={row['verifier_status']}")
    print(f"  ... ({len(rows)} total; full list in verifier_crosscheck.json)")

    print("Checking campaign seeds against pinned verifier captures...")
    seed_summary = check_seeds(args.rerun_seeds)
    for key, row in seed_summary.items():
        print(f"  {key}: d={row['d']} M={row['M']} independent_zero={row['independent_zero_conflict']} "
              f"verifier_accepted={row['verifier_accepted']} status={row['verifier_status']} "
              f"methods={row['verifier_methods']} agree={row['agreement']}")
    seeds_all_agree = all(row["agreement"] for row in seed_summary.values())
    out_obj = {
        "schema": "qd-p6-w11-verifier-crosscheck-v1",
        "verifier": {
            "path": "checks/verify_lower_and_quantum.py",
            "sha256": sha256_file(VERIFIER),
            "version": out.get("version"),
            "tool": out.get("tool"),
        },
        "random_structured": {
            "witness_count": len(rows),
            "verifier_exit_code": rc,
            "verifier_stderr": err,
            "verifier_seconds": round(dt, 3),
            "verifier_accepted": sum(1 for r in rows if r["verifier_accepted"]),
            "verifier_rejected": sum(1 for r in rows if not r["verifier_accepted"]),
            "mismatches": mismatches,
            "all_agree": (len(mismatches) == 0),
            "witness_manifest": str(MANIFEST_PATH.relative_to(HERE)),
            "verifier_output": str(random_ver_path.relative_to(HERE)),
            "details": rows,
        },
        "seeds": {
            "all_agree": seeds_all_agree,
            "details": seed_summary,
        },
        "total_seconds": round(time.perf_counter() - start, 3),
    }
    out_path = OUT_DIR / "verifier_crosscheck.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out_obj, f, indent=2, sort_keys=True)
        f.write("\n")
    print("WROTE", out_path)
    print("ALL_AGREE", out_obj["random_structured"]["all_agree"] and seeds_all_agree,
          "TOTAL_SECONDS", out_obj["total_seconds"])
    if mismatches or not seeds_all_agree:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
