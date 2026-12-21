#!/usr/bin/env python3
"""Standalone exact verifier for all lq-p3-w05 witnesses.

Verifies:
  (A) every explicit discrete_z7 witness for linear subgroups:
      - structural validity (d, claimed_M, coordinate range, distinctness)
      - exact equality with the all-codewords enumeration of the stored generator
      - exact independence by the big-int coordinate-value bitmask method
      - a second independent exact check:
          * direct cyclic Chebyshev pairwise loop (numpy int64) for M <= 4000
          * exact block-lemma decomposition for larger structured witnesses:
            generator is block diagonal in independent blocks K5/K2; each block
            is verified by full 7^k enumeration; two distinct codewords differ
            in at least one block, hence at least one coordinate has cyclic
            distance >= 2.
  (B) the D=6 coset-union witness M=1029 by both bitmask and direct cyclic check.
  (C) the D=12 compact generator: rank 7, block-diagonal in verified independent
      blocks K5,K5,K2 -> exact block lemma, size 7^7=823543, dimension 12.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witnesses.py
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bmrst_core as C  # noqa: E402

T0 = time.time()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def direct_cyclic_numpy(points, d, m_max=4000):
    if len(points) > m_max:
        return None
    import numpy as np
    arr = np.array(points, dtype=np.int64)
    M = len(points)
    for i in range(M - 1):
        diff = arr[i + 1:] - arr[i]
        np.abs(diff, out=diff)
        alt = 7 - diff
        np.minimum(diff, alt, out=diff)
        bad = np.all(diff <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.argmax(bad))
            return False, (i, j)
    return True, None


def verify_linear_witness(path: Path):
    obj = json.loads(path.read_text())
    D = obj["d"]
    pts = [tuple(p) for p in obj["points"]]
    M = obj["claimed_M"]
    out = {"file": path.name, "witness_id": obj.get("witness_id"), "d": D, "claimed_M": M,
           "sha256": sha256_file(path), "kind": obj.get("kind")}
    errs = []
    if len(pts) != M:
        errs.append(f"len(points)={len(pts)} != claimed_M={M}")
    if len(set(pts)) != len(pts):
        errs.append("duplicate points")
    if any(len(p) != D for p in pts) or any(not (0 <= x <= 6) for p in pts for x in p):
        errs.append("coordinate domain violation")
    # generator reconstruction
    gpath = HERE / "generators" / f"generator-d{D}-k{len(C.code_for_D(D))}.json"
    g = json.loads(gpath.read_text())
    G = g["generator_matrix"]
    enum = [tuple(w) for w in C.all_codewords(G)]
    out["reconstructed_from_generator"] = (enum == pts)
    if not out["reconstructed_from_generator"]:
        errs.append("point list differs from all-codewords enumeration of generator")
    out["block_decomposition"] = g.get("decomposition")
    # method A: bitmask for M <= 20000
    if M <= 20000:
        ok_a, pa = C.check_points_bitmask(pts, D)
        out["bitmask_method"] = {"pass": ok_a, "first_conflict": pa}
        if not ok_a:
            errs.append(f"bitmask conflict {pa}")
    else:
        out["bitmask_method"] = {"pass": None, "skipped": "M>20000; use block lemma + generator equality"}
    # method B: direct cyclic pairwise for M <= 4000, else exact block lemma
    if M <= 4000:
        ok_b, pb = direct_cyclic_numpy(pts, D)
        out["direct_cyclic_method"] = {"pass": ok_b, "first_conflict": pb}
        if not ok_b:
            errs.append(f"direct cyclic conflict {pb}")
    # exact block lemma (always checked for linear witnesses)
    decomp = C.DECOMP[D]
    G_expected, D_expected = C.direct_sum_matrix(decomp)
    out["generator_is_block_diagonal"] = (G == G_expected and D == D_expected)
    blocks_ok = True
    for name, Gb in [("K5", C.K5), ("K2", C.K2)]:
        st = C.codeword_stats(Gb)
        blocks_ok = blocks_ok and st["independent"]
    out["block_lemma"] = {
        "pass": bool(out["generator_is_block_diagonal"] and blocks_ok),
        "argument": "distinct codewords differ in some independent block; a nonzero block "
                    "codeword has a coordinate in {2,3,4,5}, i.e. cyclic distance >= 2",
        "decomposition": decomp,
        "blocks_independent": blocks_ok,
    }
    if not out["block_lemma"]["pass"]:
        errs.append("block lemma failed")
    out["exact_pass"] = len(errs) == 0
    out["errors"] = errs
    return out


def verify_coset_union(path: Path):
    obj = json.loads(path.read_text())
    D = obj["d"]
    pts = [tuple(p) for p in obj["points"]]
    M = obj["claimed_M"]
    ok_dedup = len(set(pts)) == M == len(pts)
    ok_range = all(len(p) == D and all(0 <= x <= 6 for x in p) for p in pts)
    ok_a, pa = C.check_points_bitmask(pts, D)
    ok_b, pb = direct_cyclic_numpy(pts, D)
    out = {"file": path.name, "witness_id": obj.get("witness_id"), "d": D, "claimed_M": M,
           "sha256": sha256_file(path), "distinct_and_range": bool(ok_dedup and ok_range),
           "bitmask_method": {"pass": ok_a, "first_conflict": pa},
           "direct_cyclic_method": {"pass": ok_b, "first_conflict": pb},
           "exact_pass": bool(ok_dedup and ok_range and ok_a and ok_b)}
    return out


def verify_compact_generator(path: Path):
    obj = json.loads(path.read_text())
    D = obj["d"]
    G = obj["generator_matrix"]
    k = len(G)
    rk = C.rank_over_f7(G)
    Gexp, Dexp = C.direct_sum_matrix(C.DECOMP[D])
    blocks_ok = all(C.codeword_stats(Gb)["independent"] for Gb in (C.K5, C.K2))
    out = {"file": path.name, "witness_id": obj.get("witness_id"), "d": D, "claimed_M": obj["M"],
           "k": k, "rank_over_f7": rk, "sha256": sha256_file(path),
           "generator_equals_block_direct_sum": G == Gexp and D == Dexp,
           "blocks_independent": blocks_ok,
           "expected_size_7_pow_k": 7 ** k,
           "size_matches": 7 ** k == obj["M"],
           "block_lemma_exact_pass": bool(rk == k and blocks_ok and G == Gexp and D == Dexp
                                           and 7 ** k == obj["M"]),
           "note": "M=823543 not materialised; exact independence follows from the block lemma over "
                   "verified independent blocks K5,K5,K2 (dimensions 5+5+2=12, dims 3+3+1=7)."}
    return out


def main():
    files = sorted(HERE.glob("lq-p3-w05-*.json"))
    report = {"agent": "lq-p3-w05", "verified": [], "failures": []}
    for p in files:
        name = p.name
        if "compact_generator" in name:
            r = verify_compact_generator(p)
        elif "coset-union" in name:
            r = verify_coset_union(p)
        else:
            r = verify_linear_witness(p)
        report["verified"].append(r)
        passed = r.get("exact_pass", r.get("block_lemma_exact_pass", False))
        if not passed:
            report["failures"].append(name)
        print(f"{name}: pass={passed}", flush=True)
    # also verify generators
    report["generators"] = []
    for gp in sorted((HERE / "generators").glob("*.json")):
        g = json.loads(gp.read_text())
        st = C.codeword_stats(g["generator_matrix"])
        report["generators"].append({"file": gp.name, "d": g["d"], "k": g["k"],
                                     "sha256": sha256_file(gp),
                                     "exact_enumeration_independent": st["independent"]})
    report["all_pass"] = len(report["failures"]) == 0
    report["elapsed_seconds"] = round(time.time() - T0, 2)
    with open(HERE / "verification.json", "w") as f:
        json.dump(report, f, indent=1, sort_keys=True)
        f.write("\n")
    print("ALL PASS" if report["all_pass"] else "FAILURES: " + str(report["failures"]), flush=True)
    return 0 if report["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
