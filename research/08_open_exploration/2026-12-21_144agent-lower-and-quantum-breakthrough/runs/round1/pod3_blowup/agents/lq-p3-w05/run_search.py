#!/usr/bin/env python3
"""BMRST subgroup / linear-code / coset-union search (worker lq-p3-w05).

Writes:
  - generator JSONs for each maximal independent subgroup D=4..12
  - explicit discrete witness JSONs for sizes <= 200000 (D=4..11)
  - compact generator JSON for D=12 (size 823543 > 200000)
  - results.json with exact comparisons and all search logs

Run (pinned interpreter, no pycache):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error run_search.py
"""
from __future__ import annotations

import hashlib
import itertools
import json
import os
import random
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import bmrst_core as C  # noqa: E402

T0 = time.time()


def log(msg):
    print(f"[{time.time()-T0:7.2f}s] {msg}", flush=True)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def dump_json(path: Path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")


# ===========================================================================
# 1. Base blocks and maximal linear codes D=4..12
# ===========================================================================
def stage_blocks_and_codes():
    log("STAGE 1: base blocks + maximal linear subgroup codes D=4..12")
    out = {"base_blocks": {}, "codes": [], "k_upper_bound": []}

    for name, G, D, k in [("K2", C.K2, 2, 1), ("K5", C.K5, 5, 3)]:
        st = C.codeword_stats(G)
        assert st["independent"], (name, st)
        out["base_blocks"][name] = {
            "D": D, "k": k, "M": 7 ** k, "generator_matrix": G,
            "exact_enumeration": st,
            "beats_baseline": C.beats_baseline(7 ** k, D),
        }
        log(f"  {name}: D={D} k={k} M={7**k} min_linf={st['min_linf_nonzero']} independent={st['independent']}")

    # ---- upper bound k <= floor(log_7(vartheta(C7)^D)) ----
    gen_dir = HERE / "generators"
    gen_dir.mkdir(exist_ok=True)
    for D in range(4, 13):
        G = C.code_for_D(D)
        k = len(G)
        assert C.rank_over_f7(G) == k
        # exact independence by full enumeration of all 7^k codewords
        st = C.codeword_stats(G)
        assert st["independent"], (D, st)
        # exact vartheta upper bound floor(vartheta^D)
        vpow = C.VARTHEX_DEC ** D
        floor_v = int(vpow)  # truncation = floor for positive Decimal
        # max k with 7^k <= floor_v  (necessary by alpha <= vartheta^D)
        kmax = 0
        while 7 ** (kmax + 1) <= floor_v:
            kmax += 1
        assert k == kmax, (D, k, kmax, floor_v)
        M = 7 ** k
        beats = C.beats_baseline(M, D)
        root = C.root_decimal(M, D)
        out["k_upper_bound"].append({
            "d": D,
            "floor_vartheta_pow_d": floor_v,
            "vartheta_pow_d_fractional_part": str((vpow - floor_v).quantize(C.Decimal("0.000000000001"))),
            "k_max_by_vartheta": kmax,
            "k_achieved": k,
            "tight": k == kmax,
        })
        rec = {
            "d": D, "k": k, "M": M,
            "decomposition": C.DECOMP[D],
            "generator_matrix": G,
            "exact_enumeration": st,
            "root_decimal": str(root.quantize(C.Decimal("0.000000000000001"))),
            "exact_baseline_cmp": C.baseline_cmp(M, D),  # 1 if beats, -1 if below
            "beats_baseline": beats,
            "vs_vartheta": C.vs_vartheta(M, D),
        }
        out["codes"].append(rec)
        log(f"  D={D:2d} k={k} M={M:8d} root={root:.12f} beats={beats} "
            f"kmax={kmax} min_linf={st['min_linf_nonzero']}")

        # generator JSON
        dump_json(gen_dir / f"generator-d{D}-k{k}.json", {
            "kind": "linear_subgroup_generator",
            "agent": "lq-p3-w05",
            "d": D, "k": k, "M": M,
            "generator_matrix": G,
            "decomposition": C.DECOMP[D],
            "exact_enumeration": st,
        })
    return out


# ===========================================================================
# 2. Materialise witnesses (size <= 200000) and compact generator for D=12
# ===========================================================================
def stage_materialise():
    log("STAGE 2: materialise explicit witness JSONs + compact generator D=12")
    out = {"witnesses": [], "compact_generators": []}
    for D in range(4, 13):
        G = C.code_for_D(D)
        k = len(G)
        M = 7 ** k
        if M <= 200000:
            pts = [list(w) for w in C.all_codewords(G)]
            assert len(pts) == M
            assert len(set(map(tuple, pts))) == M
            obj = {
                "witness_id": f"lq-p3-w05-bmrst-linear-d{D}-M{M}-v1",
                "kind": "discrete_z7",
                "d": D,
                "claimed_M": M,
                "points": pts,
                "source": {
                    "pod": "pod3_blowup",
                    "agent": "lq-p3-w05",
                    "method": "BMRST-style F_7-linear subgroup: direct sum of independent blocks "
                              "K5(343 in d=5) and K2(7 in d=2); exact codeword enumeration",
                },
                "notes": f"F_7-linear subgroup of dimension {k} in Z_7^{D}; "
                         f"generator matrix in generators/generator-d{D}-k{k}.json",
            }
            fname = HERE / f"lq-p3-w05-discrete_z7-d{D}-M{M}-v1.json"
            dump_json(fname, obj)
            log(f"  wrote {fname.name}  size={fname.stat().st_size} bytes")
            out["witnesses"].append({
                "path": fname.name,
                "witness_id": obj["witness_id"],
                "sha256": sha256_file(fname),
                "d": D, "M": M, "kind": "discrete_z7",
                "representation": "explicit_points",
                "beats_baseline": C.beats_baseline(M, D),
                "bytes": fname.stat().st_size,
            })
        else:
            obj = {
                "witness_id": f"lq-p3-w05-bmrst-linear-d{D}-M{M}-v1",
                "kind": "compact_generator",
                "representation": "compact_generator",
                "d": D, "k": k, "M": M,
                "generator_matrix": G,
                "decomposition": C.DECOMP[D],
                "expansion": "all F_7-linear combinations sum_i c_i * row_i mod 7, "
                             "c in {0..6}^k in lexicographic order (all M points exactly once)",
                "source": {"pod": "pod3_blowup", "agent": "lq-p3-w05",
                           "method": "BMRST block product / direct sum generator"},
                "notes": "Not materialised: M=823543 > 200000. Use verify_witnesses.py for exact "
                         "block-lemma verification from the generator factors.",
            }
            fname = HERE / f"lq-p3-w05-compact_generator-d{D}-M{M}-v1.json"
            dump_json(fname, obj)
            log(f"  wrote {fname.name} (compact generator)")
            out["compact_generators"].append({
                "path": fname.name,
                "witness_id": obj["witness_id"],
                "sha256": sha256_file(fname),
                "d": D, "k": k, "M": M,
                "representation": "compact_generator",
                "beats_baseline": C.beats_baseline(M, D),
                "bytes": fname.stat().st_size,
            })
    return out


if __name__ == "__main__":
    res = {}
    res["stage1"] = stage_blocks_and_codes()
    res["stage2"] = stage_materialise()
    dump_json(HERE / "results_partial.json", res)
    log("DONE partial")
