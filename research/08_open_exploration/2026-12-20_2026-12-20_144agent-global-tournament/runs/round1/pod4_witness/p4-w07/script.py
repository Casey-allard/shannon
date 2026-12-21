#!/usr/bin/env python3
"""p4-w07 -- Product-lift provenance for the high-d C7 records.

Standalone, deterministic script (stdlib + numpy only; exact integer arithmetic
for every zero-conflict check).  It recomputes, from explicit coordinates copied
into ./witnesses/:

  1. Exact zero-conflict verification of the base witnesses
        d=1 M=3, d=2 M=10, d=3 M=33, d=4 M=108, d=5 M=367
     and of the staged records
        d=6 M=1109, d=7 M=3686, d=8 M=12143,
        d=7 WIT_STRIKE3 M=3670, d=8 WIT_STRIKE3 M=12111.
  2. Coordinate-split factorization tests for every record: is the point set a
     pure Cartesian product?  (All C(d,k) coordinate subsets are tested, which
     covers arbitrary coordinate permutations; translations and per-coordinate
     dihedral relabelings act coordinate-wise and preserve the product
     property, so the test is invariant under the full group D14 wr S_d.)
  3. Exhaustive enumeration of all strong products of the verified record codes
     (integer partitions of d with at least two parts, d=6,7,8): explicit
     coordinates are materialized under ./witnesses/products/ and every product
     is verified exactly (zero conflicts).
  4. Provenance of the two WIT_STRIKE3 records: the original integer-encoded
     files are re-decoded (big-endian base 7) and compared with the staged
     coordinate files; the unique tensors factors of d7 3670 and d8 12111 are
     extracted and identified.  The d5 factor is shown to be exactly the decoded
     WIT_STRIKE2/CRYSTAL367 d5 witness, not the stage12 seed.

Output: one JSON object on stdout (redirect to captured_output.txt / output.json).
Also (re)writes ./provenance.json, ./witnesses/factors/*.txt and
./witnesses/products/*.txt deterministically.
"""
from __future__ import annotations

import hashlib
import json
import sys
from itertools import combinations, product as it_product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
WIT = HERE / "witnesses"

# ---------------------------------------------------------------------------
# External provenance archive (read-only repository sources; sha256 recorded
# at the time of writing).  These files are NOT read by this script; their
# relevant contents were copied into ./witnesses/.  They document where each
# input witness came from.
# ---------------------------------------------------------------------------
A = "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/graphs/"
B = "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1d_gpu_e8/"
C = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/"
D = "research/04_specialized_attacks/stage25_theta_c7/primal/"
E = "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/"
F = "research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1a_q2/"

SOURCE_ARCHIVE = [
    {"path": A + "seed_c7_d2_best.txt",
     "sha256": "326e5c34bdb4dcaa7361663d1198b5a44f131c83c39a5cc037dc7b5aaed0cf4c",
     "role": "d=2 M=10 source witness (integer-encoded big-endian base-7 vertex ids 6 17 19 4 30 44 32 35 8 21, header 100/10/10); decoded to witnesses/base/seed_d2_10.txt"},
    {"path": E + "seed_C7_d3_M33.txt",
     "sha256": "efd82d500694d1b7592259ecb071f1969e57447026c6d6813c5e0b87473f2ffe",
     "role": "d=3 M=33 witness extracted from Stage36 receipts (flux-lp README); copied verbatim to witnesses/base/seed_d3_33.txt"},
    {"path": "search/upper/c7_cube_33_orbits.txt",
     "sha256": None,
     "role": "Stage36 exhaustive 1016-orbit C7^3 M=33 census (source pool for d=3 seed; not needed by the verifier)"},
    {"path": C + "seed_d4_108.txt",
     "sha256": "fe438f33338f2401d4647edf6a8596988621ba101363ea1637e6561bb693ee20",
     "role": "d=4 M=108 base seed (stage12); identical file staged by lead at ../data/seed_d4_108.txt"},
    {"path": C + "seed_d5_367.txt",
     "sha256": "d10f43a2b03eb020099dce3502ce8f9b07d4d8d9adaf416816be1d311a1837d0",
     "role": "d=5 M=367 base seed (stage12); identical file staged by lead at ../data/seed_d5_367.txt"},
    {"path": C + "seed_d6_1109.txt",
     "sha256": "57cf1b4d244de1117ba5e1c46ac1ced2e839175d3ebd29dd2f623a719681e714",
     "role": "d=6 M=1109 staged record"},
    {"path": C + "seed_d7_3686.txt",
     "sha256": "a03c223141d149a98af5b91ca3cd2061d6bf6688b0fcc9c0dfd68a8175f80c9a",
     "role": "d=7 M=3686 staged record"},
    {"path": "data/d8_stage21_12143.txt (lead-staged from Stage21C1 record)",
     "sha256": "79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59",
     "role": "d=8 M=12143 staged record, materialized by ../p4-lead/materialize_d8_12143.py from research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json and ShannonC7/TandonDataLower.lean"},
    {"path": B + "WIT_STRIKE3_D7_FINAL_d7_sz3670.txt",
     "sha256": "d234f992f51a258f58b84408f372f3cb17beede88c3c9e2afe14439f0f8a3f91",
     "role": "d=7 WIT_STRIKE3 M=3670 raw big-endian base-7 integer encoding; copied to witnesses/sources/d7_WIT_STRIKE3_3670_integers.txt; decoded to staged coords file"},
    {"path": B + "WIT_STRIKE3_D8_FINAL_d8_sz12111.txt",
     "sha256": "eeda676803902887b43cfd345999ea29c731df10ff30d370a457a98c151537b9",
     "role": "d=8 WIT_STRIKE3 M=12111 raw big-endian base-7 integer encoding; copied to witnesses/sources/d8_WIT_STRIKE3_12111_integers.txt; decoded to staged coords file"},
    {"path": B + "c7_gpu_e8_master.cu",
     "sha256": "d9f02c80473d17b7f078dcb2163af574f555e79f9a192f6fb11aeba4cc97b334",
     "role": "GPU search source: make_prod7/make_prod8 build s5*49+best2 / s5*343+best3 seeds (max seed sizes 3670 and 12111); make_opt_d2()/make_opt_d3() generate the d2/d3 factors"},
    {"path": B + "track1d.log",
     "sha256": "382b44ce237c9f5813d49de33016f4656e41178f5f4c95f7b1b6949087eed197",
     "role": "search log: NUCLEATE-INIT max_sz=3670 (D7) and max_sz=12111 (D8) equal the 367x10 / 367x33 products; best never exceeded them in that run"},
    {"path": F + "CRYSTAL367_tid6_s1_15_s2_228.txt",
     "sha256": "7bc2025f386ebd972325bd6ba98da82c2ae685df5e237861e8e6ead1909b7598",
     "role": "d=5 367-crystal c367b; byte-identical to WIT_STRIKE2_D5_FINAL_d5_sz367.txt; this is the d5 factor of both WIT_STRIKE3 records"},
    {"path": B + "WIT_STRIKE2_D5_FINAL_d5_sz367.txt",
     "sha256": "7bc2025f386ebd972325bd6ba98da82c2ae685df5e237861e8e6ead1909b7598",
     "role": "WIT_STRIKE2 d5 result (= CRYSTAL367 c367b); copied to witnesses/sources/d5_WIT_STRIKE2_367_integers.txt"},
    {"path": B + "WIT_CAL5_d5_sz367.txt",
     "sha256": "03c60a0ff02fdabdd5928ab70ace35641212c69214617411d7fb028e5cbc3bb5",
     "role": "decodes to the same point set as stage12 seed_d5_367.txt (the staged d5 base seed), NOT the d5 factor used in WIT_STRIKE3"},
    {"path": B + "WIT_CAL4_d4_sz108.txt",
     "sha256": "42af5c953e850d230e31980048527f7f0c91f6204c55c765e63dca6d42eb3f62",
     "role": "d=4 M=108 WIT calibration witness (sanity reference for d4)"},
    {"path": F + "base_X.txt",
     "sha256": "26b839a637d32d4ad24371282bbc8591ecb9c71d8fd831e4f27d0f5a6e2a87a4",
     "role": "d=5 ref367 used as another product seed (not equal to stage12 seed or to the WIT_STRIKE3 factor)"},
    {"path": D + "d5_chiral_367_champion.json",
     "sha256": "35f80120c88c03f4ad1d399432f5a22004f6d391f30459fcdd371c36c6fd0271",
     "role": "d=5 alternative 367-champion (version checked: also different from the WIT_STRIKE3 d5 factor)"},
]


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_coords(path: Path, d: int) -> list[tuple[int, ...]]:
    """Parse a coordinate file (whitespace separated, '#' comments)."""
    pts = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != d:
            raise ValueError(f"{path}: expected arity {d}, got line {raw!r}")
        pts.append(tuple(int(x) for x in parts))
    return pts


def write_coords(path: Path, pts: list[tuple[int, ...]], header: str) -> None:
    rows = sorted(set(tuple(int(x) for x in p) for p in pts))
    path.write_text(header + "\n" + "\n".join(" ".join(map(str, p)) for p in rows) + "\n",
                    encoding="utf-8")


def decode_int_file(path: Path, d: int) -> list[tuple[int, ...]]:
    """Decode big-endian base-7 integer ids (last coordinate least significant)."""
    ids = [int(t) for t in path.read_text(encoding="utf-8").split()]
    out = []
    for t in ids:
        if t < 0 or t >= 7 ** d:
            raise ValueError(f"{path}: id {t} out of range for d={d}")
        v = [0] * d
        x = t
        for k in range(d - 1, -1, -1):
            v[k] = x % 7
            x //= 7
        out.append(tuple(v))
    return out


def factorize(n: int) -> dict[int, int]:
    f: dict[int, int] = {}
    x = n
    p = 2
    while p * p <= x:
        while x % p == 0:
            f[p] = f.get(p, 0) + 1
            x //= p
        p += 1 if p == 2 else 2
    if x > 1:
        f[x] = f.get(x, 0) + 1
    return f


# ---------------------------------------------------------------------------
# Exact zero-conflict verifier (bitmask / Python big-int arithmetic)
# ---------------------------------------------------------------------------
def verify_coords_file(path: Path, d: int) -> dict:
    """Exact zero-conflict verification of an explicit coordinate file.

    For each coordinate j and value a, B[j][a] is the bitmask of vertex indices
    whose j-th coordinate equals a.  For a vertex u the set of vertices equal
    or adjacent to u in every coordinate is exactly
        AND_j ( B[j][u_j-1] | B[j][u_j] | B[j][u_j+1] )
    so u is isolated in the conflict graph iff this mask contains only u.
    All operations are exact Python integer arithmetic.
    """
    raw_verts = []
    bad = []
    for lineno, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) != d:
            bad.append({"line": lineno, "reason": "wrong_arity", "raw": raw[:120]})
            continue
        try:
            v = tuple(int(x) for x in parts)
        except ValueError:
            bad.append({"line": lineno, "reason": "non_integer", "raw": raw[:120]})
            continue
        raw_verts.append((lineno, v))
    out_of_range = [{"line": ln, "v": list(v)} for ln, v in raw_verts
                    if any(x < 0 or x >= 7 for x in v)]
    good = [(ln, v) for ln, v in raw_verts if all(0 <= x < 7 for x in v)]
    seen: dict[tuple[int, ...], int] = {}
    duplicates = []
    uniq = []
    for ln, v in good:
        if v in seen:
            duplicates.append({"line": ln, "first_line": seen[v], "v": list(v)})
        else:
            seen[v] = ln
            uniq.append(v)
    M = len(uniq)
    B = [[0] * 7 for _ in range(d)]
    for i, v in enumerate(uniq):
        bit = 1 << i
        for j, a in enumerate(v):
            B[j][a] |= bit
    full = (1 << M) - 1
    total_conf = 0
    conflicts_first = []
    for i, u in enumerate(uniq):
        mask = full
        for j in range(d):
            x = u[j]
            mask &= B[j][(x - 1) % 7] | B[j][x] | B[j][(x + 1) % 7]
        mask &= ~(1 << i)
        c = mask.bit_count()
        if c:
            total_conf += c
            if len(conflicts_first) < 10:
                j = (mask & -mask).bit_length() - 1
                conflicts_first.append({
                    "u": list(u), "v": list(uniq[j]),
                    "diff_mod7": [(uniq[j][k] - u[k]) % 7 for k in range(d)],
                    "conflict_degree": c})
    conflicts_pairs = total_conf // 2
    ok = (not bad and not out_of_range and not duplicates
          and conflicts_pairs == 0 and M > 0)
    return {
        "d": d,
        "space_size": 7 ** d,
        "parsed_coordinate_lines": len(raw_verts),
        "unique_vertices_M": M,
        "duplicates_count": len(duplicates),
        "duplicates_first": duplicates[:10],
        "out_of_range_count": len(out_of_range),
        "out_of_range_first": out_of_range[:10],
        "wrong_arity_or_parse": bad[:10],
        "pairs_checked_C_M_2": M * (M - 1) // 2,
        "conflicting_pairs": conflicts_pairs,
        "conflicts_first": conflicts_first,
        "rate_M_to_1_over_d": (M ** (1.0 / d)) if M else 0.0,
        "pass_zero_conflicts_unique_in_range": bool(ok),
    }


def verify_in_memory_as_file(pts: list[tuple[int, ...]], d: int, path: Path,
                             header: str) -> dict:
    """Materialize pts into path (canonical sorted order) and verify the file."""
    write_coords(path, pts, header)
    res = verify_coords_file(path, d)
    res["sha256"] = sha256_file(path)
    return res


# ---------------------------------------------------------------------------
# Factorization test (pure Cartesian product w.r.t. some coordinate split)
# ---------------------------------------------------------------------------
def factorization_test(pts: list[tuple[int, ...]], d: int) -> dict:
    """Test every coordinate split C | comp(C), C( d, k), k<=d//2.

    S is a Cartesian product for split (C, comp) iff
    |proj_C(S)| * |proj_comp(S)| == |S| (since S is always a subset of the
    Cartesian product of its projections, equality of cardinalities gives
    equality of sets).  Testing all coordinate subsets covers all coordinate
    permutations.  Any coordinate-wise bijection (translation x -> x+t,
    dihedral map x -> +-x+t) commutes with projections and maps products to
    products, so it does not change the set of factorizing splits.
    """
    arr = np.asarray(pts, dtype=np.int64)
    M = int(arr.shape[0])
    tested = 0
    factorizing = []
    for k in range(1, d // 2 + 1):
        for C in combinations(range(d), k):
            tested += 1
            key_a = np.zeros(M, dtype=np.int64)
            for j in C:
                key_a = key_a * 7 + arr[:, j]
            n_a = int(np.unique(key_a).size)
            if M % n_a:
                continue
            comp = [j for j in range(d) if j not in C]
            key_b = np.zeros(M, dtype=np.int64)
            for j in comp:
                key_b = key_b * 7 + arr[:, j]
            n_b = int(np.unique(key_b).size)
            if n_a * n_b == M:
                factorizing.append({
                    "block_A_coords": list(C),
                    "block_B_coords": comp,
                    "size_A": n_a,
                    "size_B": n_b,
                })
    return {
        "d": d,
        "M": M,
        "n_splits_tested": tested,
        "factorizing_splits": factorizing,
        "is_pure_coordinate_product": bool(factorizing),
    }


# ---------------------------------------------------------------------------
# Group equivalence under D14 wr S_k (coordinate permutations, +-x+t per coord)
# ---------------------------------------------------------------------------
def dihedral_perm_equivalence(base: list[tuple[int, ...]],
                              target: list[tuple[int, ...]]) -> dict:
    """Search for a map target_j = s_j * base_{perm(j)} + t_j (s_j in {1,-1},
    t_j in Z7) carrying base exactly onto target.  This is the automorphism
    group D14 wr S_k of the strong power C7^{boxtimes k}.
    """
    k = len(base[0])
    tgt = set(target)
    if len(base) != len(tgt):
        return {"equivalent": False, "reason": "size_mismatch"}
    if k != len(target[0]):
        return {"equivalent": False, "reason": "dimension_mismatch"}

    def hist(pts, j):
        c = [0] * 7
        for p in pts:
            c[p[j]] += 1
        return c

    bh = [hist(base, j) for j in range(k)]
    th = [hist(target, j) for j in range(k)]
    cands = []
    for j in range(k):
        cj = []
        for i in range(k):
            for s in (1, 6):
                for t in range(7):
                    c = [0] * 7
                    for x in range(7):
                        c[(s * x + t) % 7] = bh[i][x]
                    if c == th[j]:
                        cj.append((i, s, t))
        cands.append(cj)
    found = [None]

    def bt(j, used, sol):
        if found[0] is not None:
            return
        if j == k:
            tr = {tuple((s * p[i] + t) % 7 for (i, s, t) in sol) for p in base}
            if tr == tgt:
                found[0] = tuple(sol)
            return
        for (i, s, t) in cands[j]:
            if i in used:
                continue
            used.add(i)
            sol.append((i, s, t))
            bt(j + 1, used, sol)
            sol.pop()
            used.remove(i)

    bt(0, set(), [])
    return {
        "equivalent": found[0] is not None,
        "mapping_target_coord_j_eq_s_times_base_coord_i_plus_t": found[0],
        "candidate_counts_per_target_coord": [len(c) for c in cands],
    }


# ---------------------------------------------------------------------------
# Product enumeration helpers
# ---------------------------------------------------------------------------
def integer_partitions_at_least_two_parts(d: int):
    """All partitions of d with at least two parts, non-increasing."""
    out = []

    def rec(rem, maxpart, prefix):
        if rem == 0:
            if len(prefix) >= 2:
                out.append(tuple(prefix))
            return
        for p in range(min(rem, maxpart), 0, -1):
            rec(rem - p, p, prefix + [p])

    rec(d, d, [])
    return out


def build_product(codes: list[list[tuple[int, ...]]]) -> list[tuple[int, ...]]:
    """Strong product I1 x I2 x ... : concatenate coordinates in block order."""
    pts = []
    for combo in it_product(*codes):
        pts.append(tuple(x for block in combo for x in block))
    return pts


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    result: dict = {}
    result["agent"] = "p4-w07"
    result["pod"] = "pod4_witness"
    result["subteam"] = "product_lift_provenance"
    result["assignment"] = ("Base-witness verification (d=1 M=3, d=2 M=10, d=3 M=33); "
                            "pure-product provenance tests for d=6,7,8 records; "
                            "exhaustive strong-product enumeration of verified codes at d=6,7,8")
    result["status"] = "computer-assisted (exact arithmetic)"
    result["verifier"] = {
        "name": "bitmask exact zero-conflict verifier (stdlib big ints)",
        "rule": "u,v in Z_7^d conflict iff for every coordinate j, (u_j-v_j) mod 7 in {0,1,6}; "
                "an independent set has zero conflicting pairs",
        "arithmetic": "exact Python integer arithmetic only (no floats in the conflict test)",
    }

    # ---------------- 1. Base witnesses ----------------
    base_specs = [
        ("d1", 1, "witnesses/base/seed_d1_3.txt",
         "constructed {0,2,4} in Z_7; classical alpha(C_7)=3"),
        ("d2", 2, "witnesses/base/seed_d2_10.txt",
         "decoded big-endian base-7 from stage4 seed_c7_d2_best.txt (sha256 326e5c34...); "
         "alternative stage36 formula [(7k)//10,(21k)//10 mod 7] also verified (10 pts, 0 conflicts)"),
        ("d3", 3, "witnesses/base/seed_d3_33.txt",
         "verbatim flux-lp copy seed_C7_d3_M33.txt (sha256 efd82d50...) extracted from Stage36 receipts; "
         "alpha(C7^boxtimes3)=33"),
        ("d4", 4, "witnesses/base/seed_d4_108.txt",
         "stage12 plan_a1_cont_md/seeds/seed_d4_108.txt (sha256 fe438f33...)"),
        ("d5", 5, "witnesses/base/seed_d5_367.txt",
         "stage12 plan_a1_cont_md/seeds/seed_d5_367.txt (sha256 d10f43a2...)"),
    ]
    base_codes: dict[str, list[tuple[int, ...]]] = {}
    base_verifications: dict[str, dict] = {}
    for name, d, rel, prov in base_specs:
        p = HERE / rel
        pts = load_coords(p, d)
        v = verify_coords_file(p, d)
        v["sha256"] = sha256_file(p)
        v["file"] = rel
        v["provenance"] = prov
        base_verifications[name] = v
        base_codes[d] = pts
    result["base_witnesses"] = base_verifications

    # Alternative d2 formula witness (stage36 load_c7_records line 525), verified.
    alt_d2 = [(int(7 * k // 10) % 7, int(21 * k // 10) % 7) for k in range(10)]
    tmp_alt = WIT / "factors" / "alt_d2_stage36_formula_10.txt"
    alt_v = verify_in_memory_as_file(
        alt_d2, 2, tmp_alt,
        "# alternative d=2 M=10 witness from stage36 formula c2[k]=((7k)//10%7,(21k)//10%7)")
    alt_v["same_set_as_base_d2"] = (set(alt_d2) == set(base_codes[2]))
    alt_v["dihedral_perm_equivalence_to_base_d2"] = dihedral_perm_equivalence(
        base_codes[2], alt_d2)
    result["base_witnesses"]["d2"]["alternative_stage36_formula_10pt"] = alt_v

    # ---------------- 2. Staged records ----------------
    record_specs = [
        ("d6_1109_seed12", 6, "witnesses/records/d6_1109_seed12.txt", 1109,
         "stage12 seed_d6_1109.txt (sha256 57cf1b4d...)"),
        ("d7_3686_seed12", 7, "witnesses/records/d7_3686_seed12.txt", 3686,
         "stage12 seed_d7_3686.txt (sha256 a03c2231...)"),
        ("d8_12143_stage21", 8, "witnesses/records/d8_12143_stage21.txt", 12143,
         "lead-staged Stage21C1 catalyst-lift record (sha256 79e5decb...); materialized from "
         "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json via "
         "../p4-lead/materialize_d8_12143.py"),
        ("d7_WIT_STRIKE3_3670_coords", 7, "witnesses/records/d7_WIT_STRIKE3_3670_coords.txt", 3670,
         "staged big-endian base-7 decoding of WIT_STRIKE3_D7_FINAL_d7_sz3670.txt"),
        ("d8_WIT_STRIKE3_12111_coords", 8, "witnesses/records/d8_WIT_STRIKE3_12111_coords.txt", 12111,
         "staged big-endian base-7 decoding of WIT_STRIKE3_D8_FINAL_d8_sz12111.txt"),
    ]
    record_pts: dict[str, list[tuple[int, ...]]] = {}
    record_ver: dict[str, dict] = {}
    for name, d, rel, expM, prov in record_specs:
        p = HERE / rel
        pts = load_coords(p, d)
        v = verify_coords_file(p, d)
        v["sha256"] = sha256_file(p)
        v["file"] = rel
        v["expected_M"] = expM
        v["M_matches_expected"] = (v["unique_vertices_M"] == expM)
        v["provenance"] = prov
        record_pts[name] = pts
        record_ver[name] = v
    result["staged_records"] = record_ver

    # ---------------- 3. Integer-encoding re-decode checks ----------------
    decode_checks = {}
    for label, raw_rel, coords_name, d in [
        ("d7_WIT_STRIKE3_3670", "witnesses/sources/d7_WIT_STRIKE3_3670_integers.txt",
         "d7_WIT_STRIKE3_3670_coords", 7),
        ("d8_WIT_STRIKE3_12111", "witnesses/sources/d8_WIT_STRIKE3_12111_integers.txt",
         "d8_WIT_STRIKE3_12111_coords", 8),
    ]:
        rawp = HERE / raw_rel
        dec = decode_int_file(rawp, d)
        coords = record_pts[coords_name]
        decode_checks[label] = {
            "raw_integer_file": raw_rel,
            "raw_integer_sha256": sha256_file(rawp),
            "decoded_count": len(dec),
            "decoded_unique": len(set(dec)),
            "equals_staged_coords_set": (set(dec) == set(coords)),
        }
    d5_raw = decode_int_file(HERE / "witnesses/sources/d5_WIT_STRIKE2_367_integers.txt", 5)
    decode_checks["d5_WIT_STRIKE2_367"] = {
        "raw_integer_file": "witnesses/sources/d5_WIT_STRIKE2_367_integers.txt",
        "raw_integer_sha256": sha256_file(HERE / "witnesses/sources/d5_WIT_STRIKE2_367_integers.txt"),
        "decoded_count": len(d5_raw),
        "decoded_unique": len(set(d5_raw)),
        "equals_base_seed_d5_set": (set(d5_raw) == set(base_codes[5])),
    }
    result["integer_decoding_checks"] = decode_checks

    # ---------------- 4. Factorization tests ----------------
    fact_targets = [
        ("d6_1109_seed12", 6, record_pts["d6_1109_seed12"]),
        ("d7_3686_seed12", 7, record_pts["d7_3686_seed12"]),
        ("d8_12143_stage21", 8, record_pts["d8_12143_stage21"]),
        ("d7_WIT_STRIKE3_3670_coords", 7, record_pts["d7_WIT_STRIKE3_3670_coords"]),
        ("d8_WIT_STRIKE3_12111_coords", 8, record_pts["d8_WIT_STRIKE3_12111_coords"]),
        ("base_d4_108", 4, base_codes[4]),
        ("base_d5_367", 5, base_codes[5]),
    ]
    fact_results = {}
    for name, d, pts in fact_targets:
        ft = factorization_test(pts, d)
        ft["cardinality_factorization"] = {str(p): e for p, e in factorize(len(pts)).items()}
        ft["is_prime_cardinality"] = (len(factorize(len(pts))) == 1 and list(factorize(len(pts)).values())[0] == 1)
        fact_results[name] = ft
    result["factorization_tests"] = fact_results

    # ---------------- 5. WIT_STRIKE3 factor extraction + provenance ----------------
    wit_factor_ids: dict[str, dict] = {}
    for name, d, dA, dB in [
        ("d7_WIT_STRIKE3_3670_coords", 7, 5, 2),
        ("d8_WIT_STRIKE3_12111_coords", 8, 5, 3),
    ]:
        pts = record_pts[name]
        ft = fact_results[name]
        total_blocks = len(ft["factorizing_splits"])
        entry: dict = {"name": name, "d": d, "M": len(pts),
                       "n_factorizing_splits": total_blocks,
                       "factorizing_splits": ft["factorizing_splits"]}
        if total_blocks == 1 and ft["factorizing_splits"][0]["size_A"] in (7 ** 0,):
            pass
        # Identify the 5-coordinate block A (size 367) and small block B (size 10 or 33).
        split = None
        for s in ft["factorizing_splits"]:
            blocks = [s["block_A_coords"], s["block_B_coords"]]
            # choose block whose projection has 367 points as d5 block
            for b in blocks:
                other = blocks[1] if b == blocks[0] else blocks[0]
                proj_b = {tuple(u[j] for j in b) for u in pts}
                proj_o = {tuple(u[j] for j in other) for u in pts}
                if len(proj_b) == 367 and b != other:
                    split = (list(b), list(other), sorted(proj_b), sorted(proj_o))
                    break
            if split:
                break
        if split is None:
            entry["error"] = "expected 367-point factor block not found"
            wit_factor_ids[name] = entry
            continue
        bA, bB, fA, fB = split
        entry["block_A_coords"] = bA
        entry["block_B_coords"] = bB
        entry["size_A"] = len(fA)
        entry["size_B"] = len(fB)
        entry["factor_A_d5_pts"] = [list(p) for p in fA]
        entry["factor_B_small_pts"] = [list(p) for p in fB]
        # write factor files + verify each independently
        fa_rel = f"witnesses/factors/{name}_factorA_d5_367.txt"
        fb_rel = f"witnesses/factors/{name}_factorB_d{len(bB)}_{len(fB)}.txt"
        fa_v = verify_in_memory_as_file(
            fA, len(bA), HERE / fa_rel,
            f"# factor A (d=5, M=367) extracted from {name}; coordinates {bA}")
        fb_v = verify_in_memory_as_file(
            fB, len(bB), HERE / fb_rel,
            f"# factor B (d={len(bB)}, M={len(fB)}) extracted from {name}; coordinates {bB}")
        fa_v["file"] = fa_rel
        fb_v["file"] = fb_rel
        entry["factor_A_verification"] = fa_v
        entry["factor_B_verification"] = fb_v
        # rebuild product and compare to the record exactly
        rebuilt = build_product([fA, fB])
        entry["product_reconstruction_equals_record_set"] = (set(rebuilt) == set(pts))
        entry["factor_A_equals_WIT_STRIKE2_d5_decoded"] = (set(fA) == set(d5_raw))
        entry["factor_A_equals_stage12_base_d5"] = (set(fA) == set(base_codes[5]))
        if len(bB) == 2:
            # d2 candidates: base d2 seed and stage36 formula
            entry["factor_B_equals_base_d2"] = (set(fB) == set(base_codes[2]))
            entry["factor_B_equals_stage36_formula_d2"] = (set(fB) == set(alt_d2))
            entry["factor_B_dihedral_perm_equiv_to_base_d2"] = dihedral_perm_equivalence(
                base_codes[2], fB)
            entry["factor_B_dihedral_perm_equiv_to_stage36_formula"] = dihedral_perm_equivalence(
                alt_d2, fB)
        if len(bB) == 3:
            entry["factor_B_equals_base_d3"] = (set(fB) == set(base_codes[3]))
            entry["factor_B_dihedral_perm_equiv_to_base_d3"] = dihedral_perm_equivalence(
                base_codes[3], fB)
        wit_factor_ids[name] = entry
    result["witstrike_factor_identification"] = wit_factor_ids

    # ---------------- 6. Exhaustive strong-product enumeration d=6,7,8 ----------------
    # Verified codes available at each dimension: d1..d5 base witnesses, plus the
    # verified d6 and d7 records used as factors in partitions [6,1], [7,1], [6,1,1].
    product_codes: dict[int, list[tuple[int, ...]]] = {
        1: base_codes[1], 2: base_codes[2], 3: base_codes[3],
        4: base_codes[4], 5: base_codes[5],
        6: record_pts["d6_1109_seed12"],
        7: record_pts["d7_3686_seed12"],
    }
    code_sizes = {d: len(v) for d, v in product_codes.items()}
    products_out: dict[str, list[dict]] = {}
    all_products_pass = True
    for d in (6, 7, 8):
        entries = []
        for part in integer_partitions_at_least_two_parts(d):
            sizes = [code_sizes[p] for p in part]
            expM = 1
            for s in sizes:
                expM *= s
            pts = build_product([product_codes[p] for p in part])
            fname = "product_d%d_p%s_M%d.txt" % (d, "_".join(map(str, part)), expM)
            rel = f"witnesses/products/{fname}"
            header = (f"# strong product of verified codes: parts {list(part)} -> sizes {sizes}; "
                      f"d={d} expected M={expM}")
            v = verify_in_memory_as_file(pts, d, HERE / rel, header)
            v["file"] = rel
            v["expected_M"] = expM
            v["M_matches_expected"] = (v["unique_vertices_M"] == expM)
            ok = bool(v["pass_zero_conflicts_unique_in_range"] and v["M_matches_expected"])
            all_products_pass = all_products_pass and ok
            entries.append({
                "partition_dims_nonincreasing": list(part),
                "base_code_dims": list(part),
                "factor_sizes": sizes,
                "expected_M": expM,
                "rate_M_to_1_over_d": (expM ** (1.0 / d)),
                "verification": v,
            })
        entries.sort(key=lambda e: (-e["expected_M"], e["partition_dims_nonincreasing"]))
        products_out[f"d{d}"] = entries
    result["products"] = products_out

    # ---------------- 7. Pure-product leaderboards and comparison table ----------------
    leaderboard = {}
    summary = []
    records_by_d = {
        6: {"name": "d6_1109_seed12", "M": 1109, "file": "witnesses/records/d6_1109_seed12.txt"},
        7: {"name": "d7_3686_seed12", "M": 3686, "file": "witnesses/records/d7_3686_seed12.txt"},
        8: {"name": "d8_12143_stage21", "M": 12143, "file": "witnesses/records/d8_12143_stage21.txt"},
    }
    for d in (6, 7, 8):
        entries = products_out[f"d{d}"]
        lb = [{"rank": i + 1,
               "partition_dims": e["partition_dims_nonincreasing"],
               "factor_sizes": e["factor_sizes"],
               "M": e["expected_M"],
               "rate": e["rate_M_to_1_over_d"],
               "file": e["verification"]["file"],
               "pass": e["verification"]["pass_zero_conflicts_unique_in_range"]}
              for i, e in enumerate(entries[:8])]
        leaderboard[f"d{d}"] = lb
        best = entries[0]
        rec = records_by_d[d]
        rec_ver = record_ver[rec["name"]]
        summary.append({
            "d": d,
            "n_products_enumerated": len(entries),
            "best_pure_product_M": best["expected_M"],
            "best_pure_product_partition_dims": best["partition_dims_nonincreasing"],
            "best_pure_product_factor_sizes": best["factor_sizes"],
            "best_pure_product_rate": best["rate_M_to_1_over_d"],
            "best_pure_product_file": best["verification"]["file"],
            "best_pure_product_pass": best["verification"]["pass_zero_conflicts_unique_in_range"],
            "verified_record_M": rec["M"],
            "verified_record_rate": rec_ver["rate_M_to_1_over_d"],
            "verified_record_pass": rec_ver["pass_zero_conflicts_unique_in_range"],
            "record_minus_best_pure_product": rec["M"] - best["expected_M"],
            "record_over_best_pure_product_ratio": rec["M"] / best["expected_M"],
            "record_gain_percent_over_best_pure_product": 100.0 * (rec["M"] / best["expected_M"] - 1.0),
        })
    result["pure_product_leaderboard_top8"] = leaderboard
    result["summary_table"] = summary

    # ---------------- 8. Factorial / non-product diagnostics for records ----------------
    diag = {}
    for name, M in [("d6_1109", 1109), ("d7_3686", 3686), ("d8_12143", 12143),
                    ("d7_WIT_3670", 3670), ("d8_WIT_12111", 12111)]:
        fac = factorize(M)
        isprime = (len(fac) == 1 and list(fac.values())[0] == 1)
        diag[name] = {
            "M": M,
            "factorization": {str(p): e for p, e in fac.items()},
            "is_prime": isprime,
            "nontrivial_product_possible_by_cardinality": (not isprime),
        }
    result["cardinality_diagnostics"] = diag

    # ---------------- 9. Global pass flags ----------------
    base_ok = all(v["pass_zero_conflicts_unique_in_range"] for k, v in base_verifications.items())
    rec_ok = all(v["pass_zero_conflicts_unique_in_range"] and v["M_matches_expected"]
                 for v in record_ver.values())
    # (For the d5 WIT_STRIKE2 decoding, equality with the stage12 base seed is
    #  informational -- it is False and documents that the two d5 codes differ.)
    decode_ok = all(v["equals_staged_coords_set"] for v in decode_checks.values()
                    if "equals_staged_coords_set" in v)
    all_ok = bool(base_ok and rec_ok and all_products_pass and decode_ok)
    result["all_verification_checks_pass"] = all_ok

    # ---------------- 10. Provenance JSON ----------------
    provenance = {
        "agent": "p4-w07",
        "pod": "pod4_witness",
        "generated_by": "p4-w07/script.py",
        "status": "computer-assisted (exact arithmetic)",
        "source_archive": SOURCE_ARCHIVE,
        "witness_files_sha256": [],
        "derived_files": {
            "factor_files": [v.get("factor_A_verification", {}).get("file")
                             for v in wit_factor_ids.values()]
                            + [v.get("factor_B_verification", {}).get("file")
                               for v in wit_factor_ids.values()],
            "product_files_dir": "witnesses/products/",
            "alternative_d2_factor_file": "witnesses/factors/alt_d2_stage36_formula_10.txt",
        },
        "notes": [
            "All independence checks use exact Python big-int bitmask arithmetic; no floating point in the conflict test.",
            "M^(1/d) rates are floating-point diagnostics only; they are not asymptotic bounds.",
            "The d=8 M=12143 record is a finite lower-bound witness only; no asymptotic upper bound is claimed.",
        ],
    }
    for rel in sorted(str(p.relative_to(HERE)) for p in WIT.rglob("*") if p.is_file()):
        fp = HERE / rel
        provenance["witness_files_sha256"].append({"file": rel, "sha256": sha256_file(fp),
                                                   "bytes": fp.stat().st_size})
    (HERE / "provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    result["provenance_file"] = "provenance.json"
    json.dump(result, sys.stdout, indent=2, sort_keys=True)
    sys.stdout.write("\n")
    return 0 if all_ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
