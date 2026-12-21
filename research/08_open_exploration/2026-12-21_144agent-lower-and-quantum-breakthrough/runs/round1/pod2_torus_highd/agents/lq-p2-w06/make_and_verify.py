#!/usr/bin/env python3
"""lq-p2-w06: verify seed/lattice blocks, compute best product records for
d=11..14, emit compact product specs + one explicit small product witness.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_and_verify.py
"""
from __future__ import annotations

import itertools
import json
import shutil
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import w06_core as core  # noqa: E402

OUT = HERE / "outputs"
WORK = HERE / "work"
OUT.mkdir(exist_ok=True)
(WORK / "blocks").mkdir(parents=True, exist_ok=True)

AGENTS_DIR = HERE.parent


def dump(name, obj):
    p = OUT / name if not name.startswith("work/") else (HERE / name)
    p.parent.mkdir(parents=True, exist_ok=True)
    with open(p, "w") as f:
        json.dump(obj, f, indent=1, sort_keys=True)
        f.write("\n")
    return p


def harvest_blocks():
    """Copy same-pod verified lattice block witnesses into our dir (read-only
    source), recording provenance sha256, and verify them exactly."""
    res = {}
    sources = {
        "d3_M31": AGENTS_DIR / "lq-p2-w14" / "witness_d3_M31_cyclic.json",
        "d4_M105": AGENTS_DIR / "lq-p2-w14" / "witness_d4_M105_cyclic.json",
    }
    for name, src in sources.items():
        if not src.exists():
            res[name] = {"available": False, "source": str(src)}
            continue
        src_sha = core.sha256_file(src)
        dst = WORK / "blocks" / f"{name}.json"
        shutil.copyfile(src, dst)
        with open(dst) as f:
            obj = json.load(f)
        pts = [tuple(Fraction(x) for x in row) for row in obj["points"]]
        v = core.verify_torus_exact(pts, int(obj["d"]))
        res[name] = {
            "available": True,
            "source": str(src),
            "source_sha256": src_sha,
            "copied_to": str(dst.relative_to(HERE)),
            "copied_sha256": core.sha256_file(dst),
            "witness_id": obj.get("witness_id"),
            "d": int(obj["d"]),
            "M": int(obj["claimed_M"]),
            "verification": v,
        }
    return res


def main():
    t0 = time.time()
    seeds = {}
    for dim in (4, 5, 6, 7, 8):
        t = time.time()
        r = core.verify_seed_discrete(dim)
        r["seconds"] = round(time.time() - t, 3)
        seeds[dim] = r
        print(f"seed d={dim} M={r['M']} ok={r['verification'].get('ok')} "
              f"methods={r['methods']} t={r['seconds']}s", flush=True)
    dump("verify_seeds.json", {"seeds": seeds})

    # Direct exact torus check of the x/2 embedding on the smallest seeds
    # (d4 M=108, d5 M=367) via the shared tool verify_torus (Fraction only).
    embed_checks = {}
    for dim in (4, 5):
        pts = [(Fraction(x, 2) for x in row) for row in core.load_seed_points(dim)]
        pts = [tuple(p) for p in pts]
        t = time.time()
        v = core.verify_torus_exact(pts, dim)
        embed_checks[str(dim)] = {
            "M": len(pts),
            "torus_verification_by_tools_pod2_exact": v,
            "seconds": round(time.time() - t, 3),
        }
        print(f"embed d={dim} verify_torus ok={v.get('ok')} "
              f"min_sep={v.get('min_sep')} t={embed_checks[str(dim)]['seconds']}s",
              flush=True)
    # d3 lattice M=31 (harvested from same-pod w14) + d2 lattice M=10 (ours)
    harvested = harvest_blocks()
    for name, r in harvested.items():
        if r.get("available"):
            print(f"harvest {name}: d={r['d']} M={r['M']} ok={r['verification'].get('ok')} "
                  f"min_sep={r['verification'].get('min_sep')}", flush=True)

    d2pts = core.d2_lattice_M10_points()
    d2v = core.verify_torus_exact(d2pts, 2)
    d1pts = core.d1_lattice_M3_points()
    d1v = core.verify_torus_exact(d1pts, 1)
    print("d2 lattice M=10 ok=", d2v.get("ok"), "min_sep=", d2v.get("min_sep"))
    print("d1 lattice M=3  ok=", d1v.get("ok"), "min_sep=", d1v.get("min_sep"))
    embed_checks["d2_lattice_M10"] = {"M": 10, "verification": d2v}
    embed_checks["d1_lattice_M3"] = {"M": 3, "verification": d1v}
    dump("verify_blocks.json", {
        "harvested_from_same_pod_w14": harvested,
        "own_lattice_blocks": {"d2_M10": d2v, "d1_M3": d1v},
        "embedding_checks_via_tools_pod2_exact": embed_checks,
        "embedding_lemma": ("for a,b in {0..6}: cyc_{7/2}(a/2,b/2) = "
                            "cyc_7(a,b)/2, so discrete cyc>=2 implies torus cyc>=1"),
    })

    # ---------------- block registry ----------------
    # Overall best verified blocks per dimension.
    overall = {
        1: (3, "d1_lattice_M3"),
        2: (10, "d2_lattice_M10"),
        3: (31, "d3_cyclic_lattice_M31_w14"),
        4: (108, "seed_d4_M108"),
        5: (367, "seed_d5_M367"),
        6: (1118, "seed_d6_M1118"),
        7: (3686, "seed_d7_M3686"),
        8: (12143, "seed_d8_M12143"),
    }
    # Lattice-only block-diagonal registry (verified explicit lattice blocks).
    lattice_only = {
        1: (3, "d1_lattice_M3"),
        2: (10, "d2_lattice_M10"),
        3: (31, "d3_cyclic_lattice_M31_w14"),
        4: (105, "d4_cyclic_lattice_M105_w14"),
    }
    best_overall = core.catmull_dp({k: (v[0], v[1]) for k, v in overall.items()}, 14)
    best_lattice = core.catmull_dp({k: (v[0], v[1]) for k, v in lattice_only.items()}, 14)

    table_overall = {}
    for d in range(1, 15):
        M, dims = best_overall[d]
        table_overall[str(d)] = {
            "best_product_M": M,
            "factor_dims": dims,
            "factor_labels": [overall[L][1] for L in dims],
            "root_float": float(M) ** (1.0 / d),
            **({"bound": core.exact_bound_block(M, d)} if d in pe_thresholds() else {}),
        }
    table_lattice = {}
    for d in range(1, 15):
        M, dims = best_lattice[d]
        table_lattice[str(d)] = {
            "best_lattice_product_M": M,
            "factor_dims": dims,
            "factor_labels": [lattice_only[L][1] for L in dims],
            "root_float": float(M) ** (1.0 / d),
        }

    # Alternatives for d=11..14 (next-best decompositions) for honest gap view:
    # enumerate all integer partitions of d with parts in 1..8 and record top 5.
    alternatives = {}
    for d in range(11, 15):
        rows = []

        def rec(rem, start, cur):
            if rem == 0:
                M = 1
                for L in cur:
                    M *= overall[L][0]
                rows.append((M, list(cur)))
                return
            for L in range(start, min(8, rem) + 1):
                rec(rem - L, L, cur + [L])

        rec(d, 1, [])
        rows.sort(key=lambda x: (-x[0], len(x[1]), x[1]))
        uniq = []
        seen = set()
        for M, dims in rows:
            if M in seen:
                continue
            seen.add(M)
            uniq.append({
                "M": M,
                "factor_dims": dims,
                "root_float": float(M) ** (1.0 / d),
                "factor_Ms": [overall[L][0] for L in dims],
            })
            if len(uniq) >= 6:
                break
        alternatives[str(d)] = uniq

    best_products = {
        "baseline": str(core.BASELINE),
        "thresholds": {str(d): pe_thresholds()[d] for d in (11, 12, 13, 14)},
        "block_registry_overall": {
            str(k): {"M": v[0], "label": v[1]} for k, v in overall.items()},
        "block_registry_lattice_only": {
            str(k): {"M": v[0], "label": v[1]} for k, v in lattice_only.items()},
        "best_overall_d1_to_d14": table_overall,
        "best_lattice_only_d1_to_d14": table_lattice,
        "top_alternatives_d11_to_d14": alternatives,
        "verdict": {
            str(d): {
                **core.exact_bound_block(best_overall[d][0], d),
                "factors": best_overall[d][1],
                "beats_baseline": bool(Fraction(best_overall[d][0]) > core.BASELINE ** d),
            } for d in (11, 12, 13, 14)},
        "seconds": round(time.time() - t0, 2),
    }
    dump("best_products.json", best_products)
    for d in (11, 12, 13, 14):
        v = best_products["verdict"][str(d)]
        print(f"BEST d={d}: M={v['M']} factors={v['factors']} root={v['root_float']:.9f} "
              f"threshold={v['threshold']} gap={v['threshold_minus_M']} "
              f"({v['threshold_gap_ratio']:.6f} of threshold) beats_baseline={v['beats_baseline']}",
              flush=True)

    # ---------------- compact product specs d=11..14 ----------------
    for d in (11, 12, 13, 14):
        M, dims = best_overall[d]
        factors = []
        for L in dims:
            spec = core.SEED_SPECS[L]
            factors.append({
                "dim": L,
                "M": spec["M"],
                "kind": "discrete_z7_seed_embedded_x_over_2",
                "source_file": spec["file"],
                "sha256": core.sha256_file(core.seed_path(L)),
                "sha256_prefix_expected": spec["sha256_prefix"],
            })
        prodM = 1
        for f in factors:
            prodM *= f["M"]
        assert prodM == M and sum(f["dim"] for f in factors) == d
        spec_obj = {
            "witness_id": f"pod2-w06-product-d{d}-M{M}-v1",
            "kind": "continuous_torus_product",
            "d": d,
            "claimed_M": M,
            "coupling": "Cartesian direct product (coordinate concatenation)",
            "factors": factors,
            "embedding": "each discrete seed coordinate x in Z_7 maps to Fraction(x,2) in [0,7/2)",
            "expansion_order": ("itertools.product over factors in the listed order; "
                                "for each tuple concatenate each factor's embedded coordinates "
                                "in listed order (deterministic)"),
            "exact_argument": {
                "separation": ("two distinct product tuples differ in some factor j; that seed's "
                               "exact zero-conflict gives a coordinate a,b with cyc_7(a,b)>=2, whose "
                               "embedded images a/2,b/2 have cyc_{7/2}>=1; this coordinate survives "
                               "concatenation"),
                "cardinality": "prod factor M = claimed_M",
                "dimension": "sum factor dims = d",
                "blowup_theorem": "M points with pairwise cyclic L_inf >= 1 in (R/(7/2)Z)^d certify Theta(C7) >= M^(1/d)",
            },
            "source": {
                "pod": "pod2_torus_highd",
                "agent": "lq-p2-w06",
                "method": "direct product of exact seed torus packings (x/2 embedding)",
            },
            "bound": core.exact_bound_block(M, d),
            "notes": ("Best exact direct product obtainable from available verified blocks; "
                      "BELOW the certified-improvement threshold, so this is a benchmark/partial "
                      "record, not a certified improvement of the corridor."),
        }
        p = dump(f"product_spec_d{d}.json", spec_obj)
        print(f"wrote {p.name} sha256={core.sha256_file(p)}", flush=True)

    # ---------------- explicit small product witness d=7 M=3670 ----------------
    # factor 0: d2 lattice M=10 (explicit exact rational points)
    # factor 1: d5 seed M=367 mapped x -> x/2
    f0 = d2pts
    f1 = [tuple(Fraction(int(x), 2) for x in row) for row in core.load_seed_points(5)]
    Msmall = len(f0) * len(f1)
    assert Msmall == 3670 and len(f0) == 10 and len(f1) == 367
    t = time.time()
    pts_tokens = core.expand_product_points([f0, f1], limit=200_000)
    expand_seconds = round(time.time() - t, 3)
    assert len(pts_tokens) == Msmall
    pts_frac = [tuple(Fraction(x) for x in row) for row in pts_tokens]
    t = time.time()
    v_tool = core.verify_torus_exact(pts_frac, 7)
    tool_seconds = round(time.time() - t, 3)
    t = time.time()
    ok_int, min_sep_int, first_bad = core.torus_exact_min_sep_integer(pts_frac, 7)
    int_seconds = round(time.time() - t, 3)
    wsmall = {
        "witness_id": "pod2-w06-product-d7-M3670-v1",
        "kind": "continuous_torus",
        "d": 7,
        "claimed_M": Msmall,
        "points": pts_tokens,
        "source": {
            "pod": "pod2_torus_highd",
            "agent": "lq-p2-w06",
            "method": "explicit expansion of direct product: d2 lattice M=10 (R=<(1,3)> mod 10) x d5 seed M=367 (x->x/2)",
            "factors": [
                {"dim": 2, "M": 10, "kind": "cyclic_lattice_subgroup",
                 "R_generator": [1, 3], "modulus": 10,
                 "points_formula": "7*r/(2*10), r in {0,(1,3),(2,6),...,(9,7)} mod 10"},
                {"dim": 5, "M": 367, "kind": "discrete_z7_seed_embedded_x_over_2",
                 "source_file": "seeds/d5_M367.txt",
                 "sha256": core.sha256_file(core.seed_path(5))},
            ],
        },
        "notes": ("Explicit small product instance used to validate the exact product/"
                  "expansion/verification pipeline end-to-end with tools/pod2_exact.py "
                  "and checks/verify_lower_and_quantum.py --witness. NOT a record claim."),
    }
    psmall = dump("witness_product_d7_M3670.json", wsmall)
    small_sha = core.sha256_file(psmall)
    small_cert = {
        "witness": str(psmall.relative_to(HERE)),
        "sha256": small_sha,
        "d": 7,
        "M": Msmall,
        "expand_seconds": expand_seconds,
        "verify_torus_by_tools_pod2_exact": v_tool,
        "verify_torus_seconds": tool_seconds,
        "own_integer_exact": {"ok": ok_int, "min_sep": str(min_sep_int),
                              "first_bad_pair": first_bad, "seconds": int_seconds},
        "bound": core.exact_bound_block(Msmall, 7),
    }
    dump("verify_small_product_d7.json", small_cert)
    print(f"small product d7 M={Msmall} tools_ok={v_tool.get('ok')} "
          f"min_sep={v_tool.get('min_sep')} t_tool={tool_seconds}s t_int={int_seconds}s "
          f"sha256={small_sha}", flush=True)

    # record sha256 manifest of all generated outputs
    manifest = {}
    for p in sorted(list(OUT.glob("*.json")) + list(HERE.glob("product_spec_d*.json"))):
        manifest[str(p.relative_to(HERE))] = core.sha256_file(p)
    dump("sha256_manifest.json", manifest)
    print("done in", round(time.time() - t0, 2), "s", flush=True)


def pe_thresholds():
    import pod2_exact as pe
    return pe.THRESHOLDS


if __name__ == "__main__":
    main()
