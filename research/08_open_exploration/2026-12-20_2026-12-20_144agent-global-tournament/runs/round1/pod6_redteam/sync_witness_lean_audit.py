#!/usr/bin/env python3
"""Pod 6 hard-sync independent verification of Pod 4 witnesses and Pod 5 Lean inventory.

Pod4: exact integer checker for independent sets in C7^strong-d (offset membership), plus
      Fourier flat-spectrum check, periodic-set stabilizer/rank check, and slice counterexamples.
Pod5: static + log audit of all 25 compiled scratch Lean files (no kernel recompile; Pod 5's
      compile logs and #print axioms lines are parsed and cross-checked against the inventory).
Output: sync_witness_lean_results.json
"""
from __future__ import annotations

import hashlib
import itertools
import json
import re
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

POD = Path(__file__).resolve().parent
ROUND1 = POD.parent
REPO = POD.parents[5]
P4 = ROUND1 / "pod4_witness"
P5 = ROUND1 / "pod5_lean"
ALLOWED_AXIOMS = {"propext", "Classical.choice", "choice", "Quot.sound"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for ch in iter(lambda: fh.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def parse_coords(path: Path, d: int):
    rows = []
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.replace(",", " ").split()
            if len(parts) != d:
                raise ValueError(f"{path}: line with {len(parts)} entries, expected {d}")
            rows.append([int(x) % 7 for x in parts])
    return rows


def check_independent(coords, d: int) -> dict:
    arr = np.asarray(coords, dtype=np.int16)
    M = int(arr.shape[0])
    weights = (7 ** np.arange(d, dtype=np.int64))
    codes = arr.astype(np.int64) @ weights
    uniq = np.unique(codes)
    # half of nonzero {0,1,6}^d offsets: first nonzero entry == 1
    offs = []
    for tup in itertools.product((0, 1, 6), repeat=d):
        nz = next((x for x in tup if x != 0), 0)
        if nz == 1:
            offs.append(tup)
    offs = np.asarray(offs, dtype=np.int16)
    sc = np.sort(codes)
    conflicts = 0
    for s in offs:
        sh = (arr + s) % 7
        scodes = sh.astype(np.int64) @ weights
        idx = np.searchsorted(sc, scodes)
        idx = np.clip(idx, 0, M - 1)
        conflicts += int(np.sum(sc[idx] == scodes))
    return {
        "d": d, "M": M, "parsed_rows": int(arr.shape[0]), "unique_vertices": int(len(uniq)),
        "out_of_range_or_duplicate": int(M - len(uniq)),
        "offsets_checked": int(len(offs)), "conflicts": conflicts,
    }


def check_file(path: Path, d: int, expected_M: int) -> dict:
    coords = parse_coords(path, d)
    r = check_independent(coords, d)
    r["file"] = str(path.relative_to(ROUND1))
    r["expected_M"] = expected_M
    r["claimed_M_matches"] = (r["parsed_rows"] == expected_M and r["unique_vertices"] == expected_M)
    r["pass"] = bool(r["claimed_M_matches"] and r["conflicts"] == 0 and r["out_of_range_or_duplicate"] == 0)
    r["sha256"] = sha256_file(path)
    return r


def fourier_flat_check(path: Path, d: int, expected_M: int) -> dict:
    coords = parse_coords(path, d)
    r = check_independent(coords, d)
    arr = np.zeros((7,) * d, dtype=np.float64)
    for v in coords:
        arr[tuple(v)] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)
    M = len(coords)
    dc_index = (0,) * d
    absF_np = absF.copy()
    absF_np[dc_index] = 0.0
    max_over_M = float(absF_np.max() / M)
    modes_above_half = int(np.sum(absF_np > 0.5 * M))
    # non-principal L4 ratio sum_{chi != 0}|F|^4 / (sum_{chi != 0}|F|^2)^2
    absF_np = absF.copy()
    absF_np[dc_index] = 0.0
    s2 = float(np.sum(absF_np ** 2))
    s4 = float(np.sum(absF_np ** 4))
    l4_dc4 = float(s4 / (s2 ** 2)) if s2 > 0 else 0.0
    out = {
        "file": str(path.relative_to(ROUND1)), "d": d, "M": M,
        "parsed_rows": r["parsed_rows"], "conflicts": r["conflicts"],
        "claimed_M_matches": (M == expected_M), "max_F_over_M": max_over_M,
        "modes_above_half_M": modes_above_half, "L4_over_DC4": l4_dc4,
        "pass": bool(r["conflicts"] == 0 and M == expected_M and max_over_M < 0.5 and modes_above_half == 0),
    }
    return out


def check_periodic_d8(path: Path, d: int = 8) -> dict:
    coords = parse_coords(path, d)
    arr = np.asarray(coords, dtype=np.int16)
    M = len(arr)
    base = check_independent(coords, d)
    weights = 7 ** np.arange(d, dtype=np.int64)
    codes = np.sort(arr.astype(np.int64) @ weights)
    # translations t must map v0 to some w in I: t = w - v0 mod 7
    v0 = arr[0]
    cand = (arr - v0) % 7
    cand = np.unique(cand, axis=0)
    stab = []
    all_codes = arr.astype(np.int64) @ weights
    for t in cand:
        sh = (arr + t) % 7
        sc = sh.astype(np.int64) @ weights
        idx = np.searchsorted(codes, sc)
        idx = np.clip(idx, 0, M - 1)
        if bool(np.all(codes[idx] == sc)):
            stab.append(t)
    H = np.asarray(stab, dtype=np.int16) if stab else np.zeros((0, d), dtype=np.int16)
    # rank over F7 by Gaussian elimination
    mat = H.astype(np.int64).copy() % 7
    rank = 0
    r = 0
    for c in range(d):
        piv = None
        for i in range(r, mat.shape[0]):
            if mat[i, c] % 7 != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[[r, piv]] = mat[[piv, r]]
        inv = pow(int(mat[r, c]), -1, 7)
        mat[r] = (mat[r] * inv) % 7
        for i in range(mat.shape[0]):
            if i != r and mat[i, c] % 7 != 0:
                mat[i] = (mat[i] - mat[i, c] * mat[r]) % 7
        r += 1
        rank += 1
    occupied_cosets = M // max(1, len(stab)) if stab else None
    return {
        "file": str(path.relative_to(ROUND1)), "d": d, "M": M,
        "conflicts": base["conflicts"], "unique_vertices": base["unique_vertices"],
        "stabilizer_order": len(stab), "stabilizer_F7_rank": rank,
        "occupied_cosets": occupied_cosets,
        "translation_invariant": len(stab) > 1,
        "fourier_support_rank_upper_bound": d - rank,
        "pass": bool(base["conflicts"] == 0 and len(stab) == 49 and rank == 2 and occupied_cosets == M // 49),
    }


def slice_facts(coords, d: int) -> dict:
    arr = np.asarray(coords, dtype=np.int16)
    slices = []
    for j in range(d):
        vals = np.unique(arr[:, j]).tolist()
        counts = [int(np.sum(arr[:, j] == v)) for v in range(7)]
        slices.append({"coord": j, "nonempty_values": len(vals), "empty_values": 7 - len(vals),
                       "counts": counts})
    return {"d": d, "M": int(arr.shape[0]), "empty_1d_slices": sum(s["empty_values"] for s in slices),
            "slices": slices,
            "min_nonzero": min(min([c for c in s["counts"] if c > 0]) for s in slices),
            "max": max(max(s["counts"]) for s in slices)}


def pod4_audit() -> dict:
    recs = {}
    specs = [
        ("d6_M1118_a", P4 / "data/d6_stage25_1118.txt", 6, 1118),
        ("d6_M1118_b", P4 / "data/d6_stage25_1118_cycle2.txt", 6, 1118),
        ("d8_M12143", P4 / "data/d8_stage21_12143.txt", 8, 12143),
        ("d8_M12119", P4 / "data/d8_venn_12119.txt", 8, 12119),
        ("d8_M12111", P4 / "data/d8_WIT_STRIKE3_12111_coords.txt", 8, 12111),
    ]
    for name, path, d, M in specs:
        recs[name] = check_file(path, d, M)
    # intersection/union of two d6 M=1118 sets
    a = parse_coords(P4 / "data/d6_stage25_1118.txt", 6)
    b = parse_coords(P4 / "data/d6_stage25_1118_cycle2.txt", 6)
    sa = {tuple(x) for x in a}; sb = {tuple(x) for x in b}
    recs["d6_M1118_pair_relations"] = {
        "intersection": len(sa & sb), "union": len(sa | sb), "distinct": sa != sb,
        "pass": len(sa & sb) == 718 and len(sa | sb) == 1518 and sa != sb,
    }
    # flat-spectrum witnesses
    flat = {}
    for d, M in ((4, 103), (5, 314), (6, 942), (7, 2746)):
        p = P4 / f"p4-w12/witnesses/flat_d{d}_M{M}.txt"
        flat[f"d{d}_M{M}"] = fourier_flat_check(p, d, M)
    recs["flat_spectrum"] = flat
    # periodic / rank-deficient d8 M=10633
    recs["periodic_d8_M10633"] = check_periodic_d8(P4 / "data/d8_quotient_10633.txt", 8)
    # slice counterexamples built from verified sets
    d6 = parse_coords(P4 / "data/seed_d6_1109.txt", 6)
    d7 = parse_coords(P4 / "data/seed_d7_3686.txt", 7)
    embed_d7_in_d8 = [[0] + v for v in d7]  # d7 3686 -> d8 {(0,v)}
    embed_d6_in_d7 = [[5] + v for v in d6]  # d6 1109 at coord0=5 in d7
    recs["slice_counterexamples"] = {
        "embed_d7_3686_in_d8": {"M": len(embed_d7_in_d8), **slice_facts(embed_d7_in_d8, 8)},
        "embed_d6_1109_in_d7_coord0_5": {"M": len(embed_d6_in_d7), **slice_facts(embed_d6_in_d7, 7)},
    }
    recs["slice_counterexamples"]["embed_d7_3686_in_d8"]["pass"] = (
        recs["slice_counterexamples"]["embed_d7_3686_in_d8"]["empty_1d_slices"] == 6)
    recs["slice_counterexamples"]["embed_d6_1109_in_d7_coord0_5"]["pass"] = (
        recs["slice_counterexamples"]["embed_d6_1109_in_d7_coord0_5"]["empty_1d_slices"] == 6)
    return recs


def strip_lean_comments_strings(text: str) -> str:
    text = re.sub(r"/-.*?-/", " ", text, flags=re.S)
    text = re.sub(r"--[^\n]*", " ", text)
    text = re.sub(r'"(?:\\.|[^"\\])*"', '""', text)
    return text


def pod5_audit() -> dict:
    inv = json.loads((P5 / "LEAN_INVENTORY.json").read_text(encoding="utf-8"))
    cf = inv.get("compiled_files") or []
    file_results = []
    all_axioms = set()
    total_axiom_checks = 0
    total_decls = 0
    for c in cf:
        fp = P5 / c["file"]
        lp = P5 / c["log"]
        rec = {"worker": c.get("worker"), "file": c.get("file"), "log": c.get("log")}
        rec["file_exists"] = fp.is_file()
        rec["log_exists"] = lp.is_file()
        if fp.is_file():
            src = fp.read_text(encoding="utf-8")
            stripped = strip_lean_comments_strings(src)
            toks = {}
            for tok in ("sorry", "admit", "axiom", "unsafe", "native_decide"):
                toks[tok] = len(re.findall(rf"\b{tok}\b", stripped))
            rec["forbidden_token_counts"] = toks
            rec["source_sha256"] = sha256_file(fp)
            rec["source_lines"] = src.count("\n") + 1
            decls = c.get("declarations") or []
            if isinstance(decls, str):
                try:
                    decls = json.loads(decls)
                except Exception:  # noqa: BLE001
                    decls = []
            rec["declared_count"] = len(decls)
            rec["all_declarations_in_source"] = all(
                re.search(rf"\b{re.escape(d.get('name', ''))}\b", stripped) for d in decls
                if d.get("name"))
            total_decls += len(decls)
        if lp.is_file():
            log = lp.read_text(encoding="utf-8", errors="replace")
            rec["log_exit_code_0"] = ("exit_code=0" in log)
            rec["log_has_sorryAx"] = ("sorryAx" in log)
            ax_lines = re.findall(r"'([^']+)' depends on axioms: \[(.*?)\]", log, flags=re.S)
            log_axioms = set()
            for _, axs in ax_lines:
                for a in axs.split(","):
                    a = a.strip()
                    if a:
                        log_axioms.add(a)
                        all_axioms.add(a)
            rec["log_axiom_check_count"] = len(ax_lines)
            rec["log_axioms"] = sorted(log_axioms)
            rec["log_axioms_allowed"] = log_axioms.issubset(ALLOWED_AXIOMS)
            rec["log_error_lines"] = sum(1 for ln in log.splitlines() if re.match(r"^.*error:", ln))
            total_axiom_checks += len(ax_lines)
            rec["log_sha256"] = sha256_file(lp)
        rec["pass"] = bool(
            rec.get("file_exists") and rec.get("log_exists")
            and all(v == 0 for v in rec.get("forbidden_token_counts", {"x": 1}).values())
            and rec.get("log_exit_code_0") and not rec.get("log_has_sorryAx")
            and rec.get("log_axioms_allowed") and rec.get("log_error_lines", 1) == 0
            and rec.get("all_declarations_in_source", False)
        )
        file_results.append(rec)

    staging = {
        "shannonc7_dir_exists": (P5 / "staging/ShannonC7").is_dir(),
        "compiled_module_count_inventory": len(inv.get("staging", {}).get("built_shannonC7_modules") or []),
        "build_logs": {},
        "lake_dir_present": (P5 / "staging/.lake").is_dir(),
    }
    for lf in sorted((P5 / "logs").glob("staging_build_*.log")):
        txt = lf.read_text(encoding="utf-8", errors="replace")
        staging["build_logs"][lf.name] = {
            "build_exit_0": "build_exit=0" in txt,
            "size": lf.stat().st_size,
            "sha256": sha256_file(lf),
        }
    mc = P5 / "logs/mathlib_cache_get.log"
    staging["mathlib_cache_log"] = {
        "exists": mc.is_file(), "cache_exit_0": ("cache_exit=0" in mc.read_text(encoding="utf-8", errors="replace")) if mc.is_file() else False
    }
    return {
        "inventory_counts": {
            "total_members": inv.get("total_members"), "worker_count": inv.get("worker_count"),
            "compiled_files": len(cf), "reusable_existing_definitions": len(inv.get("reusable_existing_definitions") or []),
            "reusable_existing_theorems": len(inv.get("reusable_existing_theorems") or []),
            "inventory_files": len(inv.get("inventory_files") or []),
            "incomplete_or_missing": inv.get("incomplete_or_missing"), "blockers": inv.get("blockers"),
            "hygiene": inv.get("hygiene"),
        },
        "compiled_files_total": len(file_results),
        "compiled_files_passed": sum(1 for r in file_results if r.get("pass")),
        "all_compiled_files_pass": all(r.get("pass") for r in file_results),
        "total_axiom_checks_from_logs": total_axiom_checks,
        "all_log_axioms": sorted(all_axioms),
        "all_log_axioms_allowed": all_axioms.issubset(ALLOWED_AXIOMS),
        "total_declarations_in_compiled_files": total_decls,
        "inventory_allowed_axioms_only_all": all(bool(c.get("allowed_axioms_only")) for c in cf),
        "inventory_sorry_axiom_in_log_none": all(not bool(c.get("sorry_axiom_in_log")) for c in cf),
        "inventory_exit_codes_zero": all(c.get("exit_code") == 0 for c in cf),
        "staging": staging,
        "files": file_results,
    }


def main() -> int:
    p4 = pod4_audit()
    p5 = pod5_audit()
    out = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "pod4_witness_audit": p4,
        "pod5_lean_audit": p5,
    }
    (POD / "sync_witness_lean_results.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    summary = {
        "pod4_records": {k: {kk: v.get(kk) for kk in ("d", "M", "parsed_rows", "unique_vertices", "conflicts", "pass")} for k, v in p4.items() if isinstance(v, dict) and "conflicts" in v},
        "pod4_d6_pair": p4["d6_M1118_pair_relations"],
        "pod4_flat": {k: {kk: v.get(kk) for kk in ("d", "M", "conflicts", "max_F_over_M", "modes_above_half_M", "pass")} for k, v in p4["flat_spectrum"].items()},
        "pod4_periodic": {kk: p4["periodic_d8_M10633"].get(kk) for kk in ("M", "conflicts", "stabilizer_order", "stabilizer_F7_rank", "occupied_cosets", "fourier_support_rank_upper_bound", "pass")},
        "pod4_slice_empty": {k: v.get("empty_1d_slices") for k, v in p4["slice_counterexamples"].items() if isinstance(v, dict)},
        "pod5_counts": {k: p5[k] for k in ("compiled_files_total", "compiled_files_passed", "all_compiled_files_pass", "total_axiom_checks_from_logs", "all_log_axioms_allowed", "total_declarations_in_compiled_files", "inventory_allowed_axioms_only_all", "inventory_sorry_axiom_in_log_none", "inventory_exit_codes_zero")},
        "pod5_staging": p5["staging"],
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
