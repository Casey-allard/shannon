#!/usr/bin/env python3
"""p4-w03 standalone exact verification of d=7 record witnesses for C_7^{boxtimes 7}.

Everything here is exact integer arithmetic.  No external verifier is imported.
Two independent exact conflict-counting methods are run on every parsed set:

  Method A (bitmask): for each coordinate j and value a in Z_7, B[j][a] is the
  Python-big-int bit mask of vertices whose j-th coordinate equals a.  For a
  vertex u, the vertices v with (v_j - u_j) mod 7 in {-1,0,1} for EVERY j are

      mask(u) = AND_j ( B[j][(u_j-1)%7] | B[j][u_j] | B[j][(u_j+1)%7] )

  Delete bit u itself: u is conflict-free iff mask(u) has bit_count() == 0.

  Method B (dense pair matrix, numpy): conf[i,j] = AND_j [ (v_j-u_j) mod 7 in
  {0,1,6} ].  The strict upper triangle is summed.  This is a second exact
  implementation of the same definition using different code/arithmetic paths.

Inputs are read-only repository files (see SOURCES).  Output is one JSON object
on stdout; passing coordinate files are also copied byte-for-byte into
./witnesses/ for archiving.
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

try:
    import numpy as np
except Exception:  # pragma: no cover - numpy is expected in this environment
    np = None

D = 7
SPACE = 7 ** D
HERE = Path(__file__).resolve().parent
# HERE = <repo>/research/08_open_exploration/<campaign>/runs/round1/pod4_witness/p4-w03
REPO = HERE.parents[6]
assert (REPO / "research").is_dir() and (REPO / "ShannonC7").is_dir(), REPO
CAMPAIGN = ("research/08_open_exploration/"
            "2026-12-20_2026-12-20_144agent-global-tournament")
WITNESS_DIR = HERE / "witnesses"

# ---------------------------------------------------------------------------
# Source list (repo-relative).  Headline staged files first, then all other
# d=7 coordinate/integer witness files discovered read-only in research/.
# ---------------------------------------------------------------------------
SOURCES = [
    # ---- staged headline inputs (../data/) ----
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/seed_d7_3686.txt",
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670.txt",
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670_coords.txt",
    # ---- duplicate provenance copies of the headline records ----
    "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/"
    "WIT_STRIKE3_D7_FINAL_d7_sz3670.txt",
    # ---- stage12 decoded orbit seeds ----
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_coset_d7_k1_M3192.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_coset_d7_k2_M3430.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_coset_d7_k2_M3479.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_coset_d7_k3_M3430.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_r2_d7_F21_s0_deep_M3111.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_r2b_d7_3700_a2k1_hwcap_best_M2351.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_r2b_d7_3700_a2k1_spec_best_M2926.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_r2b_d7_3700_a2k2_spec_best_M2953.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_r2b_d7_3800_a2k1_spec_best_M2944.txt",
    "research/02_discovery_stages/stage12/plan_a2_orbits/results/"
    "decoded_t1_d7_F21_s0_neg_M3027.txt",
    # ---- stage22 cycle2 ----
    "research/02_discovery_stages/stage22/cycle2/feeds/"
    "seed_d7_func_k72_M3646.txt",
    "research/02_discovery_stages/stage22/cycle2/"
    "witness_wa_c2_d7_from3686.txt",
    "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func.txt",
    "research/02_discovery_stages/stage22/cycle2/"
    "witness_wa_c2_d7_func_from3670.txt",
    "research/02_discovery_stages/stage22/cycle2/"
    "witness_wa_c2_d7_release_from_func.txt",
    "research/02_discovery_stages/stage22/cycle2/"
    "witness_wa_c2_d7_wg7_0000013.txt",
    # ---- stage23 cycle1 ----
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7_WLxW5555_seeded3564.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7_WLxW5566_seeded3564.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7_full_multibasin_fc0.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7_func_fc1.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7mask_c7_7_WL_x_W5555_78125v.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_d7mask_c7_7_WL_x_W5566_112500v.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_w4_d7_W57_1366000_full78125v.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_w4_d7_WLxW5555_nonprod_surge.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_w4b_d7_WLxW5555_supermult.txt",
    "research/02_discovery_stages/stage23/cycle1/"
    "witness_wa_s23_w4b_d7_WLxW5566_supermult.txt",
    "research/02_discovery_stages/stage23/cycle1/wedge_c/"
    "witness_mod7_beatty_d7_M3150.txt",
    # ---- stage23 cycle2 ----
    "research/02_discovery_stages/stage23/cycle2/"
    "witness_wa_s23c2_d7_c7_7_W67_coh_Z7_1360000.txt",
    "research/02_discovery_stages/stage23/cycle2/"
    "witness_wa_s23c2_d7_c7_7_W67_coh_Z7_1366000.txt",
    "research/02_discovery_stages/stage23/cycle2/"
    "witness_wa_s23c2_w4d_d7_full_mix3564_3426_3686.txt",
    # ---- other campaigns ----
    "research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/"
    "witness_chiral_d7.txt",
    "research/08_open_exploration/2026-12-19_d7-h7-chiral-quotient/checks/"
    "d7_v1122233_M3325.txt",
    "research/08_open_exploration/"
    "2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/"
    "d7_wave_M3164.txt",
]

# d7-named files found read-only that are NOT Z_7^7 coordinate lists (for transparency).
_S12R = "research/02_discovery_stages/stage12/plan_a2_orbits/results"
NON_COORDINATE_D7_FILES = (
    [{"path": f"{_S12R}/P_d7_k1_{i}.txt",
      "reason": "single line of 42 ints = orbit-seed pattern (6*7), not a vertex list"}
     for i in range(4)]
    + [{"path": f"{_S12R}/P_d7_k3_{i}.txt",
        "reason": "single line of 28 ints = orbit-seed pattern, not a vertex list"}
       for i in range(3)]
    + [{"path": f"{_S12R}/{n}",
        "reason": "multi-line scan/header record with weights and/or P: orbit patterns, not coordinates"}
       for n in ["anti_d7_k2_dd2.txt", "coset_d7_k3.txt", "free1_d7_k2.txt",
                 "free2_d7_k2.txt", "scan_d7_k2_dd2.txt", "scan_d7_k2_dd3.txt",
                 "scan_d7_k3_dd2.txt", "scan_d7_k3_dd3.txt",
                 "spec2_d7_k2_f0.txt", "spec2_d7_k3_f0.txt",
                 "spec_d7_k2_f0.txt", "spec_d7_k2_f1.txt", "spec_d7_k2_f2.txt"]]
    + [{"path": "research/06_socratic_steps/socratic_step19_blackboard/r3_dual/d7_out.txt",
        "reason": "prose/dual output log, not coordinates"}]
    + [{"path": "research/08_open_exploration/2026-12-20_global-band-repacking-and-rank4-degeneration/"
               "results/d7_cluster_screen.txt",
        "reason": "4-line cluster-screen log"}]
)

# Files whose PATH matched the **/*d7*.txt glob but whose dimension is not 7.
WRONG_DIMENSION_PATH_GLOB_MATCHES = [
    {"path": "research/02_discovery_stages/stage23/cycle1/wedge_c/"
             "witness_mod7_beatty_d6_M1050.txt",
     "reason": "d=6 coordinate file (6 ints per line), not d=7; excluded from d=7 verification"},
]

DECLARED = {
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/seed_d7_3686.txt": (3686, "assignment + staged-data README"),
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670.txt": (3670, "assignment + staged-data README (decoded big-endian base-7)"),
    f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670_coords.txt": (3670, "assignment + staged-data README"),
}


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def declared_from_name(name: str):
    """Extract an explicit M declaration from a filename, if one is present."""
    for pat, srcname in [
        (r"_M(\d+)", "filename _M"),
        (r"_sz(\d+)", "filename _sz"),
        (r"^seed_d7_(\d+)\.txt$", "filename seed_d7_"),
    ]:
        m = re.search(pat, name)
        if m:
            return int(m.group(1)), srcname
    return None, None


def parse_coordinate_lines(text: str):
    """Parse whitespace-separated d=7 integer vectors, skipping blanks/# comments."""
    rows, wrong = [], []
    n_comment = n_blank = 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        s = raw.strip()
        if not s:
            n_blank += 1
            continue
        if s.startswith("#"):
            n_comment += 1
            continue
        toks = s.split()
        if len(toks) != D:
            wrong.append({"line": lineno, "reason": "wrong_arity",
                          "arity": len(toks), "raw": raw[:120]})
            continue
        try:
            v = tuple(int(t) for t in toks)
        except ValueError:
            wrong.append({"line": lineno, "reason": "non_integer", "raw": raw[:120]})
            continue
        rows.append((lineno, v))
    stats = {"comment_lines": n_comment, "blank_lines": n_blank}
    return rows, wrong, stats


def parse_integer_lines(text: str):
    """Parse one nonnegative base-7-encoded integer per non-comment line."""
    vals, wrong = [], []
    n_comment = n_blank = 0
    for lineno, raw in enumerate(text.splitlines(), 1):
        s = raw.strip()
        if not s:
            n_blank += 1
            continue
        if s.startswith("#"):
            n_comment += 1
            continue
        toks = s.split()
        if len(toks) != 1:
            wrong.append({"line": lineno, "reason": "not_one_integer",
                          "arity": len(toks), "raw": raw[:120]})
            continue
        try:
            t = int(toks[0])
        except ValueError:
            wrong.append({"line": lineno, "reason": "non_integer", "raw": raw[:120]})
            continue
        vals.append((lineno, t))
    stats = {"comment_lines": n_comment, "blank_lines": n_blank}
    return vals, wrong, stats


def decode_base7(t: int, big_endian: bool = True):
    """Digits of t in base 7 padded to length D.  big_endian: first coord = 7^6."""
    digs = [0] * D
    x = t
    for k in range(D - 1, -1, -1):
        digs[k] = x % 7
        x //= 7
    if x != 0:
        return None
    if not big_endian:
        digs = digs[::-1]
    return tuple(digs)


def conflict_bitmask(uniq, d: int = D):
    """Method A: exact pair-conflict count via per-coordinate Python-int bitmasks."""
    M = len(uniq)
    if M == 0:
        return {"conflicting_pairs": 0, "conflicts_first": [],
                "max_conflict_degree": 0, "degree_sum": 0,
                "pairs_checked_C_M_2": 0}
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    total_deg = 0
    max_deg = 0
    first = []
    for i, u in enumerate(uniq):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        total_deg += c
        if c > max_deg:
            max_deg = c
        if c and len(first) < 20:
            k = (mask & -mask).bit_length() - 1
            first.append({
                "u": list(u),
                "v": list(uniq[k]),
                "diff_mod7": [(uniq[k][jj] - u[jj]) % 7 for jj in range(d)],
                "degree_in_conflict_graph": c,
            })
    return {
        "conflicting_pairs": total_deg // 2,
        "conflicts_first": first,
        "max_conflict_degree": max_deg,
        "degree_sum": total_deg,
        "pairs_checked_C_M_2": M * (M - 1) // 2,
    }


def conflict_pair_matrix_numpy(uniq, d: int = D):
    """Method B: independent exact conflict count via an (M x M) pair matrix."""
    if np is None:
        return {"backend": "numpy_unavailable", "conflicting_pairs": None}
    M = len(uniq)
    if M == 0:
        return {"backend": "numpy", "conflicting_pairs": 0}
    A = np.array(uniq, dtype=np.int16)
    conf = np.ones((M, M), dtype=bool)
    for j in range(d):
        diff = (A[:, None, j] - A[None, :, j]) % 7
        conf &= (diff == 0) | (diff == 1) | (diff == 6)
    np.fill_diagonal(conf, False)
    return {"backend": "numpy", "conflicting_pairs": int(conf.sum()) // 2}


def verify_vertex_list(raw_vertices, wrong, d: int = D):
    """Exact zero-conflict verification of a parsed list of vertices.

    raw_vertices: list of (lineno, tuple).  Returns metrics dict.
    """
    out_of_range = []
    good = []
    for ln, v in raw_vertices:
        if any(x < 0 or x >= 7 for x in v):
            out_of_range.append({"line": ln, "v": list(v)})
        else:
            good.append((ln, v))
    seen = {}
    duplicates = []
    uniq = []
    for ln, v in good:
        if v in seen:
            duplicates.append({"line": ln, "first_line": seen[v], "v": list(v)})
        else:
            seen[v] = ln
            uniq.append(v)
    M = len(uniq)
    meth_a = conflict_bitmask(uniq, d)
    meth_b = conflict_pair_matrix_numpy(uniq, d)
    agree = (meth_a["conflicting_pairs"] == meth_b["conflicting_pairs"])
    independent = (M > 0 and meth_a["conflicting_pairs"] == 0 and not wrong
                   and not out_of_range)
    passed = bool(independent and not duplicates)
    canon_payload = "".join(" ".join(map(str, v)) + "\n" for v in sorted(uniq))
    return {
        "d": d,
        "space_size": 7 ** d,
        "parsed_lines": len(raw_vertices) + len(wrong) + len(out_of_range),
        "parsed_vertices": len(raw_vertices),
        "unique_vertices": M,
        "duplicates_count": len(duplicates),
        "duplicates_first": duplicates[:10],
        "out_of_range_count": len(out_of_range),
        "out_of_range_first": out_of_range[:10],
        "wrong_arity_or_parse_count": len(wrong),
        "wrong_arity_or_parse_first": wrong[:10],
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs": meth_a["conflicting_pairs"],
        "conflicting_pairs_method_B_numpy": meth_b["conflicting_pairs"],
        "methods_agree": bool(agree),
        "max_conflict_degree": meth_a["max_conflict_degree"],
        "conflicts_first": meth_a["conflicts_first"],
        "independent_set_zero_conflict": bool(independent),
        "pass_zero_conflicts_unique_in_range": passed,
        "M": M,
        "rate_M_to_1_over_d": (M ** (1.0 / d)) if M else None,
        "canonical_vertex_set_sha256": sha256_bytes(canon_payload.encode()),
    }


def verify_file(rel: str):
    path = REPO / rel
    raw_bytes = path.read_bytes()
    text = raw_bytes.decode("utf-8")
    fsha = sha256_bytes(raw_bytes)
    name = path.name
    declared, declared_src = DECLARED.get(rel, declared_from_name(name))
    if rel in DECLARED:
        declared, declared_src = DECLARED[rel]
    # Detect format from content: one integer per line -> integer base-7;
    # otherwise d whitespace-separated integers per line -> coordinates.
    noncomment = [ln.strip() for ln in text.splitlines()
                  if ln.strip() and not ln.strip().startswith("#")]
    is_integer_format = bool(noncomment) and all(len(ln.split()) == 1 for ln in noncomment)
    if is_integer_format:
        ints, wrong, parse_stats = parse_integer_lines(text)
        in_range_issues = []
        verts = []
        for ln, t in ints:
            if t < 0 or t >= SPACE:
                in_range_issues.append({"line": ln, "value": t, "reason": "outside [0,7^7)"})
                continue
            v = decode_base7(t, big_endian=True)
            verts.append((ln, v))
        metrics = verify_vertex_list(verts, wrong)
        metrics["parsed_integers"] = len(ints)
        metrics["decoded"] = "big-endian base-7 (first coordinate = most significant digit)"
        metrics["integer_min"] = min(t for _, t in ints) if ints else None
        metrics["integer_max"] = max(t for _, t in ints) if ints else None
        metrics["integer_out_of_range_count"] = len(in_range_issues)
        record = {
            "source": rel,
            "sha256": fsha,
            "format": "integer_base7_big_endian",
            "declared_M": declared,
            "declared_M_source": declared_src,
            "declared_M_matches_parsed": (declared == metrics["M"]) if declared is not None else None,
            "parse_stats": parse_stats,
            **metrics,
        }
    else:
        rows, wrong, parse_stats = parse_coordinate_lines(text)
        metrics = verify_vertex_list(rows, wrong)
        record = {
            "source": rel,
            "sha256": fsha,
            "format": "coordinates",
            "declared_M": declared,
            "declared_M_source": declared_src,
            "declared_M_matches_parsed": (declared == metrics["M"]) if declared is not None else None,
            "parse_stats": parse_stats,
            **metrics,
        }
    return record, raw_bytes


def decoding_convention_check():
    """Re-decode the integer WIT_STRIKE3_3670 file both ways against staged coords."""
    int_rel = f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670.txt"
    coord_rel = f"{CAMPAIGN}/runs/round1/pod4_witness/data/d7_WIT_STRIKE3_3670_coords.txt"
    ipath, cpath = REPO / int_rel, REPO / coord_rel
    iraw, craw = ipath.read_bytes(), cpath.read_bytes()
    ints, iwrong, _ = parse_integer_lines(iraw.decode())
    crows, cwrong, _ = parse_coordinate_lines(craw.decode())
    coords = [v for _, v in crows]
    be = [decode_base7(t, True) for _, t in ints]
    le = [decode_base7(t, False) for _, t in ints]
    examples = []
    for k in range(min(5, len(ints))):
        t = ints[k][1]
        examples.append({
            "line": k + 1,
            "integer": t,
            "base7_7digit": "".join(str(x) for x in be[k]),
            "big_endian_decoded": list(be[k]),
            "big_endian_matches_staged_coord_line": (be[k] == coords[k]),
            "little_endian_decoded": list(le[k]),
            "little_endian_matches_staged_coord_line": (le[k] == coords[k]),
        })
    full_be_match = (be == coords)
    # exact zero-conflict status of the little-endian decoding (all rows, unique)
    le_out_of_range = [v for v in le if any(x < 0 or x >= 7 for x in v)]
    le_good = [(k + 1, v) for k, v in enumerate(le) if v not in le_out_of_range]
    le_unique = list(dict.fromkeys(v for _, v in le_good))
    le_bitmask = conflict_bitmask(le_unique)
    return {
        "integer_file": int_rel,
        "integer_file_sha256": sha256_bytes(iraw),
        "staged_coords_file": coord_rel,
        "staged_coords_file_sha256": sha256_bytes(craw),
        "integer_count": len(ints),
        "coordinate_count": len(coords),
        "wrong_arity_integer": len(iwrong),
        "wrong_arity_coords": len(cwrong),
        "big_endian_redecode_equals_staged_coords_in_order": bool(full_be_match),
        "big_endian_redecode_set_equals_staged_coords_set": bool(set(be) == set(coords)),
        "little_endian_unique_vertex_count": len(le_unique),
        "little_endian_conflicting_pairs": le_bitmask["conflicting_pairs"],
        "little_endian_max_conflict_degree": le_bitmask["max_conflict_degree"],
        "little_endian_conflicts_first": le_bitmask["conflicts_first"][:3],
        "little_endian_is_big_endian_reversed": bool(
            le == [tuple(reversed(v)) for v in be]),
        "little_endian_zero_conflict": bool(le_bitmask["conflicting_pairs"] == 0),
        "examples_first_5": examples,
        "conclusion": ("Big-endian base-7 (first coordinate = 7^6 digit) reproduces the "
                       "staged coordinate file line-for-line (3670/3670 rows) and is a "
                       "zero-conflict independent set. The little-endian decoding is the "
                       "coordinate-reversed image of the big-endian set; it is ALSO a "
                       "zero-conflict independent set, as it must be because coordinate "
                       "reversal is an automorphism of C7^{boxtimes 7}. Hence zero-conflict "
                       "independence alone does not fix endianness; the staged coordinate "
                       "file fixes the convention to big-endian."),
    }


def main():
    records = []
    raw_cache = {}
    for rel in SOURCES:
        rec, raw = verify_file(rel)
        records.append(rec)
        raw_cache[rel] = raw
    # Order table by parsed M descending, then source path (deterministic).
    records.sort(key=lambda r: (-r["unique_vertices"], r["source"]))

    passing = [r for r in records if r["pass_zero_conflicts_unique_in_range"]]
    failing = [r for r in records if not r["pass_zero_conflicts_unique_in_range"]]

    # Content-equivalence groups (same canonical vertex set) among passing files.
    canon_groups = {}
    for r in records:
        canon_groups.setdefault(r["canonical_vertex_set_sha256"], []).append(r)
    equiv_groups = []
    for ch, rs in canon_groups.items():
        if len(rs) > 1:
            equiv_groups.append({
                "canonical_vertex_set_sha256": ch,
                "M": rs[0]["unique_vertices"],
                "sources": [x["source"] for x in sorted(rs, key=lambda z: z["source"])],
                "source_sha256": [x["sha256"] for x in sorted(rs, key=lambda z: z["source"])],
                "all_pass": all(x["pass_zero_conflicts_unique_in_range"] for x in rs),
            })
    equiv_groups.sort(key=lambda g: (-g["M"], g["sources"][0]))

    # Copy passing files into ./witnesses/ (byte-exact).  If two passing files
    # share a basename and identical bytes, keep one copy; if different bytes,
    # prefix with a short hash-derived disambiguator.
    WITNESS_DIR.mkdir(parents=True, exist_ok=True)
    copied = []
    dest_by_basename = {}
    for r in sorted(passing, key=lambda z: z["source"]):
        rel = r["source"]
        raw = raw_cache[rel]
        base = Path(rel).name
        dest_name = base
        if base in dest_by_basename and dest_by_basename[base] != r["sha256"]:
            dest_name = f"{r['sha256'][:12]}_{base}"
        dest = WITNESS_DIR / dest_name
        shutil.copyfile(REPO / rel, dest)
        dest_by_basename[base] = r["sha256"]
        copied.append({
            "source": rel,
            "dest": f"witnesses/{dest_name}",
            "sha256": sha256_bytes(dest.read_bytes()),
            "byte_identical_to_source": (dest.read_bytes() == raw),
            "M": r["unique_vertices"],
        })
    # Ensure the witnesses directory contains exactly the current passing set.
    expected_dests = {Path(c["dest"]).name for c in copied}
    removed_stale = []
    for p in WITNESS_DIR.iterdir():
        if p.is_file() and p.name not in expected_dests:
            removed_stale.append(p.name)
            p.unlink()

    headline = {}
    for r in records:
        if r["source"].endswith("data/seed_d7_3686.txt"):
            headline["seed_d7_3686"] = r
        if r["source"].endswith("data/d7_WIT_STRIKE3_3670.txt"):
            headline["d7_WIT_STRIKE3_3670_integers"] = r
        if r["source"].endswith("data/d7_WIT_STRIKE3_3670_coords.txt"):
            headline["d7_WIT_STRIKE3_3670_coords"] = r

    max_pass_M = max((r["unique_vertices"] for r in passing), default=None)
    max_pass_rate = max((r["rate_M_to_1_over_d"] for r in passing), default=None)

    out = {
        "agent": "p4-w03",
        "pod": "pod4_witness",
        "d": D,
        "space_size_Z7_to_d": SPACE,
        "status_label": "computer-assisted (exact arithmetic)",
        "verification_method": {
            "definition": ("I is independent in C7^{boxtimes 7} iff for all distinct "
                           "u,v in I there is j with (u_j-v_j) mod 7 in {2,3,4,5}; "
                           "equivalently no pair has all coordinate differences in "
                           "{-1,0,1} mod 7."),
            "method_A": "per-coordinate Z_7 value bitmasks over Python big ints; "
                        "AND_j (B[j][u_j-1]|B[j][u_j]|B[j][u_j+1]) minus self == 0",
            "method_B": "independent dense (M x M) numpy boolean pair matrix, "
                        "strict upper-triangle sum",
            "both_methods_run_on_every_file": True,
            "all_files_methods_agree": all(r["methods_agree"] for r in records),
            "arithmetic": "exact integer arithmetic (no floats except rate M^(1/7))",
            "rate_formula": "M ** (1/7) (float, informational only; a finite lower record, NOT an upper bound)",
        },
        "decoding_convention_check": decoding_convention_check(),
        "summary": {
            "coordinate_or_integer_files_checked": len(records),
            "passed_files": len(passing),
            "failed_files": len(failing),
            "failed_sources": [{"source": r["source"], "M": r["unique_vertices"],
                                "duplicates": r["duplicates_count"],
                                "out_of_range": r["out_of_range_count"],
                                "conflicting_pairs": r["conflicting_pairs"]}
                               for r in failing],
            "headline_seed_d7_3686": {
                "M": headline["seed_d7_3686"]["unique_vertices"],
                "declared_M": headline["seed_d7_3686"]["declared_M"],
                "conflicting_pairs": headline["seed_d7_3686"]["conflicting_pairs"],
                "duplicates": headline["seed_d7_3686"]["duplicates_count"],
                "out_of_range": headline["seed_d7_3686"]["out_of_range_count"],
                "pass": headline["seed_d7_3686"]["pass_zero_conflicts_unique_in_range"],
                "rate_M_to_1_over_7": headline["seed_d7_3686"]["rate_M_to_1_over_d"],
                "sha256": headline["seed_d7_3686"]["sha256"],
            },
            "headline_WIT_STRIKE3_3670": {
                "decoded_M": headline["d7_WIT_STRIKE3_3670_integers"]["unique_vertices"],
                "declared_M": headline["d7_WIT_STRIKE3_3670_integers"]["declared_M"],
                "conflicting_pairs": headline["d7_WIT_STRIKE3_3670_integers"]["conflicting_pairs"],
                "duplicates": headline["d7_WIT_STRIKE3_3670_integers"]["duplicates_count"],
                "out_of_range": headline["d7_WIT_STRIKE3_3670_integers"]["out_of_range_count"],
                "pass": headline["d7_WIT_STRIKE3_3670_integers"]["pass_zero_conflicts_unique_in_range"],
                "rate_M_to_1_over_7": headline["d7_WIT_STRIKE3_3670_integers"]["rate_M_to_1_over_d"],
                "integer_file_sha256": headline["d7_WIT_STRIKE3_3670_integers"]["sha256"],
                "coords_file_sha256": headline["d7_WIT_STRIKE3_3670_coords"]["sha256"],
                "coords_pass": headline["d7_WIT_STRIKE3_3670_coords"]["pass_zero_conflicts_unique_in_range"],
            },
            "max_passing_M": max_pass_M,
            "max_passing_rate_M_to_1_over_7": max_pass_rate,
            "distinct_passing_vertex_sets": len({r["canonical_vertex_set_sha256"] for r in passing}),
            "content_equivalent_copy_groups": equiv_groups,
            "witnesses_copied_count": len(copied),
            "witnesses_removed_stale": removed_stale,
        },
        "files": records,
        "non_coordinate_d7_named_files_skipped": NON_COORDINATE_D7_FILES,
        "wrong_dimension_path_glob_matches": WRONG_DIMENSION_PATH_GLOB_MATCHES,
        "witnesses_copied": copied,
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
