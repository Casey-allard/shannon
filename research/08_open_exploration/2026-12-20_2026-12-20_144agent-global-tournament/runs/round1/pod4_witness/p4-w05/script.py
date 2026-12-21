#!/usr/bin/env python3
"""p4-w05 standalone exact verifier (d=8 secondary records + prior H49 claim).

No imports outside the Python standard library. Reads only files shipped
verbatim inside this directory (witnesses/). Exact integer bitmask arithmetic
is used for all conflict counts; no floating point is used in any test.

Run:  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
      python3 -B -W error script.py
"""
import hashlib
import json
from pathlib import Path

D = 8
POW7 = 7 ** D
BASE = Path(__file__).resolve().parent
W = BASE / "witnesses"
EXTRA = W / "extra"
PRIOR = W / "prior"

# SHA-256 of the pre-existing file checks/d8_M10633.txt in the prior campaign,
# recorded read-only during this task. The staged target must be byte-identical.
PRIOR_CHECKS_D8_M10633_SHA256 = (
    "8b7e0a13868f065260fcbe9ac6d18c64986e728026f478530f2239c0dda6e2c0"
)

TARGETS = [
    (
        "d8_quotient_10633",
        "d8_quotient_10633.txt",
        "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/d8_M10633.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line",
    ),
    (
        "d8_chiral_10290",
        "d8_chiral_10290.txt",
        "research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d8.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line",
    ),
    (
        "d8_top5404_9996",
        "d8_top5404_9996.txt",
        "research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_top5404_M9996.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line",
    ),
    (
        "d8_func_9009",
        "d8_func_9009.txt",
        "research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_func_cpu_M9009.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line",
    ),
    (
        "d8_func_probe_8060",
        "d8_func_probe_8060.txt",
        "research/08_open_exploration/2026-12-19_d8-chiral-functional-and-bethe-entropy/checks/d8_func_cpu_probe_M8060.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line",
    ),
]

EXTRA_TEXT_FILES = [
    (
        "stage12_decoded_coset_d8_k3_M11319",
        "decoded_coset_d8_k3_M11319.txt",
        "research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d8_k3_M11319.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line (text)",
    ),
    (
        "stage12_decoded_r2_d8_PSL2_7_8pt_s0_M8849",
        "decoded_r2_d8_PSL2_7_8pt_s0_M8849.txt",
        "research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2_d8_PSL2_7_8pt_s0_M8849.txt",
        "z7^8 coordinates, 8 whitespace-separated integers per line (text)",
    ),
]

EXTRA_JSON_FILES = [
    (
        "stage25_d8_h6_3x5_nonbase_12117",
        "d8_h6_3x5_nonbase_12117.json",
        "research/04_specialized_attacks/stage25_theta_c7/primal/d8_h6_3x5_nonbase_12117.json",
        "JSON: top-level d=8, size=12117, vertices=[[8 ints],...]",
    ),
    (
        "stage25_d8_column_lns_champion",
        "d8_column_lns_champion.json",
        "research/04_specialized_attacks/stage25_theta_c7/primal/d8_column_lns_champion.json",
        "JSON: top-level d=8, size=12117, vertices=[[8 ints],...] + best_chiral block",
    ),
    (
        "stage25_d8_sprint25_champion",
        "d8_sprint25_champion.json",
        "research/04_specialized_attacks/stage25_theta_c7/primal/d8_sprint25_champion.json",
        "JSON: top-level d=8, size=12119, vertices=[[8 ints],...] + best_chiral block",
    ),
    (
        "stage25_d8_venn_v2x4_12119",
        "d8_venn_v2x4_12119.json",
        "research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_v2x4_12119.json",
        "JSON: top-level d=8, size=12119, vertices=[[8 ints],...]",
    ),
    (
        "stage25_d8_venn_champion_11668",
        "d8_venn_champion.json",
        "research/04_specialized_attacks/stage25_theta_c7/primal/d8_venn_champion.json",
        "JSON: top-level d=8, size=11668, vertices=[[8 ints],...]",
    ),
]

WIT_ENCODED_SOURCE = (
    "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/"
    "WIT_STRIKE3_D8_FINAL_d8_sz12111.txt"
)
WIT_REF_SOURCE = (
    "research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/"
    "runs/round1/pod4_witness/data/d8_WIT_STRIKE3_12111_coords.txt"
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def canonical_digest(rows):
    """SHA-256 of the sorted set of vertices (order/duplicate independent)."""
    text = "\n".join(" ".join(map(str, r)) for r in sorted(set(map(tuple, rows))))
    return hashlib.sha256(text.encode("ascii")).hexdigest()


def parse_text_coords(path: Path):
    meta = {
        "nonblank_lines": 0,
        "comment_lines": 0,
        "blank_lines": 0,
        "nonint_lines": 0,
        "arity_errors": 0,
    }
    rows = []
    text = path.read_bytes().decode("ascii")
    for line in text.splitlines():
        s = line.strip()
        if not s:
            meta["blank_lines"] += 1
            continue
        if s.startswith("#"):
            meta["comment_lines"] += 1
            continue
        meta["nonblank_lines"] += 1
        parts = s.split()
        if len(parts) != D:
            meta["arity_errors"] += 1
            continue
        try:
            rows.append([int(x) for x in parts])
        except ValueError:
            meta["nonint_lines"] += 1
    meta["parsed_rows"] = len(rows)
    return rows, meta


def verify_rows(rows, d=D):
    """Exact verification of a list of raw integer rows.

    Rule for independence in C7^{boxtimes d}: for every pair of distinct
    vertices u,v there exists coordinate j with (u_j - v_j) mod 7 in
    {2,3,4,5}. A pair conflicts iff every coordinate difference lies in
    {-1,0,1} mod 7. Bitmasks are Python arbitrary-precision integers.
    """
    arity_errors = sum(1 for r in rows if len(r) != d)
    out_of_range = sum(
        1 for r in rows if len(r) == d for x in r if not (0 <= x <= 6)
    )
    unique = []
    seen = set()
    for r in rows:
        t = tuple(r)
        if t in seen:
            continue
        seen.add(t)
        unique.append(t)
    duplicates = len(rows) - len(unique)
    n = len(unique)

    conflicts = None
    bad_vertices = None
    if arity_errors == 0 and out_of_range == 0:
        masks = [[0] * 7 for _ in range(d)]
        for i, v in enumerate(unique):
            bit = 1 << i
            for j in range(d):
                masks[j][v[j]] |= bit
        total_incidences = 0
        bad_vertices = 0
        for i, v in enumerate(unique):
            m = (1 << n) - 1
            for j in range(d):
                a = v[j]
                m &= (
                    masks[j][(a - 1) % 7]
                    | masks[j][a]
                    | masks[j][(a + 1) % 7]
                )
            m &= ~(1 << i)
            pc = m.bit_count()
            if pc:
                bad_vertices += 1
                total_incidences += pc
        assert total_incidences % 2 == 0
        conflicts = total_incidences // 2

    passed = (
        arity_errors == 0
        and out_of_range == 0
        and duplicates == 0
        and conflicts == 0
    )
    return {
        "d": d,
        "M": n,
        "parsed_count": len(rows),
        "unique_count": n,
        "duplicate_count": duplicates,
        "arity_errors": arity_errors,
        "out_of_range_count": out_of_range,
        "conflicting_pairs": conflicts,
        "vertices_with_conflicts": bad_vertices,
        "rate": (n ** (1.0 / d)) if n else None,
        "pass": bool(passed),
        "canonical_set_sha256": canonical_digest(rows),
    }


def decode_base7_big_endian(n, d=D):
    if n < 0 or n >= 7 ** d:
        return None
    out = [0] * d
    t = n
    for k in range(d - 1, -1, -1):
        out[k] = t % 7
        t //= 7
    return out


def main():
    results = {}

    # ---------------- target witnesses ----------------
    target_results = {}
    for label, fname, source, fmt in TARGETS:
        p = W / fname
        rows, meta = parse_text_coords(p)
        res = verify_rows(rows)
        res.update(
            {
                "file": str(p.relative_to(BASE)),
                "source_path": source,
                "format": fmt,
                "sha256": sha256_file(p),
                "parse": meta,
            }
        )
        target_results[label] = res
    results["targets"] = target_results

    all_targets_pass = all(r["pass"] for r in target_results.values())
    results["targets_summary"] = {
        "count": len(target_results),
        "all_pass": all_targets_pass,
        "labels": list(target_results),
        "verified_M": {
            k: v["M"] for k, v in target_results.items()
        },
        "verified_rates": {
            k: v["rate"] for k, v in target_results.items()
        },
        "total_verified_vertices": sum(
            v["M"] for v in target_results.values()
        ),
    }

    # ---------------- prior |H|=49 linear-quotient claim ----------------
    quotient = target_results["d8_quotient_10633"]
    prior_ver_path = PRIOR / "d8_M10633_verification.json"
    prior_ver = json.loads(prior_ver_path.read_text())
    prior_ver_matches = (
        prior_ver.get("d") == 8
        and prior_ver.get("M") == quotient["M"] == 10633
        and prior_ver.get("unique") == quotient["unique_count"] == 10633
        and prior_ver.get("duplicates") == quotient["duplicate_count"] == 0
        and prior_ver.get("conflicts") == quotient["conflicting_pairs"] == 0
        and prior_ver.get("pass") is True
        and quotient["pass"] is True
    )
    prior_checks_hash_matches = (
        quotient["sha256"] == PRIOR_CHECKS_D8_M10633_SHA256
    )

    # Parse results/best_d8_h49_cosets.txt (copied as-is to witnesses/prior/).
    coset_path = PRIOR / "best_d8_h49_cosets.txt"
    coset_header = {}
    coset_ids = []
    for line in coset_path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith("#"):
            body = s[1:].strip()
            if body.startswith("deg="):
                for tok in body.split():
                    if "=" in tok:
                        a, b = tok.split("=", 1)
                        if a in ("deg", "K", "M"):
                            coset_header[a] = int(b)
            elif body.startswith("v1:"):
                coset_header["v1"] = [int(x) for x in body[3:].split()]
            elif body.startswith("v2:"):
                coset_header["v2"] = [int(x) for x in body[3:].split()]
        else:
            coset_ids.append(int(s))

    v1 = tuple(coset_header.get("v1", []))
    v2 = tuple(coset_header.get("v2", []))
    H = sorted(
        {
            tuple((a * v1[j] + b * v2[j]) % 7 for j in range(D))
            for a in range(7)
            for b in range(7)
        }
    )
    zero = (0,) * D
    bad_H_combos = [
        h
        for h in H
        if h != zero and all(min(c, 7 - c) <= 1 for c in h)
    ]
    H_info = {
        "v1": list(v1),
        "v2": list(v2),
        "v1_v2_from": str(coset_path.relative_to(BASE)),
        "order": len(H),
        "contains_zero": zero in set(H),
        "all_49_combinations_distinct": len(H) == 49,
        "nonzero_elements_in_minus1_0_1_cube": len(bad_H_combos),
        "valid_quotient_subspace": bool(
            len(v1) == D
            and len(v2) == D
            and len(H) == 49
            and zero in set(H)
            and not bad_H_combos
        ),
    }

    # Explicit H-invariance of the staged/prior M=10633 coordinate file.
    qrows = [
        tuple(int(x) for x in line.split())
        for line in (W / "d8_quotient_10633.txt").read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    Sset = set(qrows)
    closure_v1 = all(
        tuple((x[j] + v1[j]) % 7 for j in range(D)) in Sset for x in Sset
    )
    closure_v2 = all(
        tuple((x[j] + v2[j]) % 7 for j in range(D)) in Sset for x in Sset
    )
    orbit_reps = set()
    for x in Sset:
        orbit_reps.add(
            min(
                tuple((x[j] + h[j]) % 7 for j in range(D))
                for h in H
            )
        )
    orbit_count = len(orbit_reps)
    orbit_sizes_all_49 = (
        len(H) == 49 and len(Sset) == orbit_count * len(H)
    )

    # Independently unwrap the 215-coset baseline stored in
    # results/best_d8_h49_cosets.txt using the documented parity check.
    def mod7(x):
        return x % 7

    def build_parity_check(a, b):
        M = [list(a), list(b)]
        piv = []
        r = 0
        for c in range(D):
            if r >= 2:
                break
            found = None
            for i in range(r, 2):
                if mod7(M[i][c]) != 0:
                    found = i
                    break
            if found is None:
                continue
            if found != r:
                M[r], M[found] = M[found], M[r]
            inv = pow(mod7(M[r][c]), -1, 7)
            M[r] = [mod7(M[r][j] * inv) for j in range(D)]
            for i in range(2):
                if i != r and mod7(M[i][c]) != 0:
                    fac = M[i][c]
                    M[i] = [mod7(M[i][j] - fac * M[r][j]) for j in range(D)]
            piv.append(c)
            r += 1
        if len(piv) < 2:
            return None
        free_cols = [c for c in range(D) if c not in piv]
        P = [[0] * D for _ in range(6)]
        for i, fc in enumerate(free_cols):
            P[i][fc] = 1
            P[i][piv[0]] = mod7(-M[0][fc])
            P[i][piv[1]] = mod7(-M[1][fc])
        return P, piv, free_cols

    pc = build_parity_check(v1, v2)
    baseline_unwrapped = None
    if pc is not None:
        P, piv, free_cols = pc
        unwrapped = []
        for cid in coset_ids:
            digs = []
            t = cid
            for _ in range(6):
                digs.append(t % 7)
                t //= 7
            if t:
                unwrapped = []
                break
            x0 = [0] * D
            for i, fc in enumerate(free_cols):
                x0[fc] = digs[i]
            for a in range(7):
                for b in range(7):
                    unwrapped.append(
                        tuple(
                            (x0[j] + a * v1[j] + b * v2[j]) % 7
                            for j in range(D)
                        )
                    )
        if unwrapped:
            baseline_rows = [list(x) for x in unwrapped]
            baseline_unwrapped = verify_rows(baseline_rows)
            baseline_unwrapped["unwrapped_expected_from_K_times_49"] = (
                len(coset_ids) * 49
            )

    cosets_file_info = {
        "file": "witnesses/prior/best_d8_h49_cosets.txt",
        "source_path": (
            "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/"
            "results/best_d8_h49_cosets.txt"
        ),
        "sha256": sha256_file(coset_path),
        "header": coset_header,
        "declared_K": coset_header.get("K"),
        "declared_M": coset_header.get("M"),
        "actual_noncomment_ids": len(coset_ids),
        "unique_ids": len(set(coset_ids)),
        "K_times_49": len(coset_ids) * 49,
        "this_file_is_the_217_coset_final": bool(
            len(coset_ids) == 217 and coset_header.get("M") == 10633
        ),
        "note": (
            "This results file holds only the 215-coset baseline (M=10535); "
            "the archived final M=10633/217-coset witness is "
            "checks/d8_M10633.txt (byte-identical to the staged target)."
        ),
        "unwrapped_baseline_verification": baseline_unwrapped,
    }

    consistency_checks = {
        "staged_sha256_equals_prior_checks_d8_M10633_txt": bool(
            prior_checks_hash_matches
        ),
        "prior_verification_json_matches_independent_verification": bool(
            prior_ver_matches
        ),
        "target_pass": bool(quotient["pass"]),
        "target_M_equals_10633": bool(quotient["M"] == 10633),
        "target_conflicting_pairs_zero": bool(
            quotient["conflicting_pairs"] == 0
        ),
        "target_duplicates_zero": bool(quotient["duplicate_count"] == 0),
        "H_order_49_and_valid": bool(H_info["valid_quotient_subspace"]),
        "target_invariant_under_v1": bool(closure_v1),
        "target_invariant_under_v2": bool(closure_v2),
        "orbit_count_equals_217": bool(orbit_count == 217),
        "orbit_count_times_49_equals_10633": bool(
            orbit_count * 49 == 10633 and orbit_sizes_all_49
        ),
        "217_times_49_equals_10633": bool(217 * 49 == 10633),
    }
    prior_block = {
        "prior_claim": (
            "d=8 |H|=49 linear-quotient best: 217 cosets, M=10633, "
            "0 conflicts, 0 duplicates, 10633^(1/8)=3.18663247 "
            "(README.md lines 11-14, 55-62)."
        ),
        "prior_readme_path": (
            "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/README.md"
        ),
        "prior_verification_json": prior_ver,
        "prior_verification_json_sha256": sha256_file(prior_ver_path),
        "prior_checks_d8_M10633_txt_sha256": PRIOR_CHECKS_D8_M10633_SHA256,
        "staged_target_sha256": quotient["sha256"],
        "independent_coordinate_verification": {
            k: quotient[k]
            for k in (
                "d",
                "M",
                "parsed_count",
                "unique_count",
                "duplicate_count",
                "arity_errors",
                "out_of_range_count",
                "conflicting_pairs",
                "vertices_with_conflicts",
                "rate",
                "pass",
            )
        },
        "H": H_info,
        "target_translation_closure": {
            "closed_under_v1": bool(closure_v1),
            "closed_under_v2": bool(closure_v2),
            "explicit_orbit_count": orbit_count,
            "orbit_size": 49,
            "all_orbits_size_49": bool(orbit_sizes_all_49),
            "M_equals_217_cosets_times_49": bool(
                quotient["M"] == 217 * 49
            ),
        },
        "results_best_d8_h49_cosets_file": cosets_file_info,
        "consistency_checks": consistency_checks,
        "prior_claim_consistent": bool(all(consistency_checks.values())),
    }
    results["prior_linear_quotient_claim"] = prior_block

    # ---------------- additional explicit d=8 coordinate files ----------------
    extras = {}
    for label, fname, source, fmt in EXTRA_TEXT_FILES:
        p = EXTRA / fname
        rows, meta = parse_text_coords(p)
        res = verify_rows(rows)
        res.update(
            {
                "file": str(p.relative_to(BASE)),
                "source_path": source,
                "format": fmt,
                "sha256": sha256_file(p),
                "parse": meta,
            }
        )
        extras[label] = res

    for label, fname, source, fmt in EXTRA_JSON_FILES:
        p = EXTRA / fname
        data = json.loads(p.read_text())
        raw_vertices = data["vertices"]
        rows = [list(v) for v in raw_vertices]
        res = verify_rows(rows)
        extra_meta = {
            "json_d_field": data.get("d"),
            "json_size_field": data.get("size"),
            "json_rate_field": data.get("rate"),
            "vertices_list_length": len(rows),
            "size_matches_vertices": data.get("size") == len(rows),
            "d_field_is_8": data.get("d") == 8,
        }
        if "best_chiral" in data and isinstance(data["best_chiral"], dict):
            bc = data["best_chiral"].get("vertices")
            extra_meta["best_chiral_vertices_identical"] = (
                [list(v) for v in bc] == rows if bc is not None else None
            )
            extra_meta["best_chiral_size"] = data["best_chiral"].get("size")
        res.update(
            {
                "file": str(p.relative_to(BASE)),
                "source_path": source,
                "format": fmt,
                "sha256": sha256_file(p),
                "json_meta": extra_meta,
            }
        )
        extras[label] = res

    # WIT_STRIKE3_D8 file: decimal big-endian base-7 encodings, one per line.
    enc_path = EXTRA / "WIT_STRIKE3_D8_FINAL_d8_sz12111.txt"
    enc_entries = [
        int(s.strip())
        for s in enc_path.read_text().splitlines()
        if s.strip()
    ]
    decoded_rows = []
    invalid_encodings = 0
    for n in enc_entries:
        row = decode_base7_big_endian(n)
        if row is None:
            invalid_encodings += 1
        else:
            decoded_rows.append(row)
    wit_res = verify_rows(decoded_rows)
    ref_path = EXTRA / "d8_WIT_STRIKE3_12111_coords_decoded.txt"
    ref_rows, ref_meta = parse_text_coords(ref_path)
    wit_res.update(
        {
            "file": str(enc_path.relative_to(BASE)),
            "source_path": WIT_ENCODED_SOURCE,
            "format": (
                "one decimal integer per line, big-endian base-7 encoding of "
                "an 8-coordinate vector in Z_7^8"
            ),
            "sha256": sha256_file(enc_path),
            "encoded_entry_count": len(enc_entries),
            "max_entry": max(enc_entries) if enc_entries else None,
            "max_allowed_entry": POW7 - 1,
            "invalid_base7_encodings": invalid_encodings,
            "decoded_rows_count": len(decoded_rows),
            "decoded_reference_file": str(ref_path.relative_to(BASE)),
            "decoded_reference_source_path": WIT_REF_SOURCE,
            "decoded_reference_sha256": sha256_file(ref_path),
            "decoded_equals_staged_decoded_coords": bool(
                decoded_rows == ref_rows
            ),
            "decoded_reference_parse": ref_meta,
        }
    )
    extras["stage5_WIT_STRIKE3_D8_FINAL_d8_sz12111_decoded"] = wit_res

    # canonical duplicate groups among extras
    digest_groups = {}
    for label, res in extras.items():
        digest_groups.setdefault(res["canonical_set_sha256"], []).append(label)
    results["additional_explicit_d8_coordinate_files"] = {
        "files": extras,
        "all_verified_pass": all(r["pass"] for r in extras.values()),
        "canonical_set_duplicate_groups": [
            g for g in digest_groups.values() if len(g) > 1
        ],
        "note": (
            "Read-only repository scan found these additional explicit Z_7^8 "
            "coordinate files. The two stage25 12119 files overlap the top "
            "record assigned to p4-w04, and the WIT_STRIKE3_D8 file encodes "
            "the same 12111 record; they are verified here independently for "
            "completeness, not claimed as p4-w05 discoveries."
        ),
    }

    # ---------------- final summary ----------------
    results["overall"] = {
        "all_targets_pass": bool(all_targets_pass),
        "all_additional_explicit_coordinate_files_pass": bool(
            results["additional_explicit_d8_coordinate_files"][
                "all_verified_pass"
            ]
        ),
        "prior_M10633_claim_consistent": bool(
            prior_block["prior_claim_consistent"]
        ),
        "status": "computer-assisted (exact arithmetic)",
        "asymptotic_upper_bound_claimed": False,
    }

    print(json.dumps(results, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
