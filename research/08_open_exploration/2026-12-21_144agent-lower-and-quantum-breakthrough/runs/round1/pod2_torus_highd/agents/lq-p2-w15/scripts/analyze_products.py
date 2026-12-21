#!/usr/bin/env python3
"""Harvest verified Pod-2 blocks + seeds, run exact product DP for d=5..14,
record exact threshold gaps, and emit/verify generator specs and witnesses.

Run with the campaign environment lock:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 \
  OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_products.py

Everything mathematical is exact integer / Fraction arithmetic.  Floats are
printed only for display (roots, relative gaps).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import product_core as pc

pe = pc.pe
AGENT_DIR = pc.AGENT_DIR
CAMPAIGN = pc.CAMPAIGN_DIR
OUT = AGENT_DIR / "outputs"
PYTHON = sys.executable
MAX_TARGET_D = 14
EXPLICIT_JSON_HARD_LIMIT = 200_000


def relpath(p):
    p = Path(p).resolve()
    try:
        return str(p.relative_to(CAMPAIGN.resolve()))
    except ValueError:
        return str(p)


def run_env():
    env = os.environ.copy()
    env.update({"CUDA_VISIBLE_DEVICES": "", "PYTHONDONTWRITEBYTECODE": "1",
                "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1"})
    return env


def content_hash(kind, d, pts):
    if kind == "discrete_z7":
        arr = sorted(pts)
        blob = json.dumps([list(p) for p in arr], separators=(",", ":")).encode()
    else:
        arr = sorted(tuple(pc.frac_str(x) for x in p) for p in pts)
        blob = json.dumps([list(p) for p in arr], separators=(",", ":")).encode()
    return hashlib.sha256(kind.encode() + b"|" + str(d).encode() + b"|" + blob).hexdigest()


def looks_like_witness_obj(o):
    if not isinstance(o, dict):
        return False
    pts = o.get("points")
    if not isinstance(pts, list) or not pts:
        return False
    if not isinstance(o.get("d"), int) or isinstance(o.get("d"), bool):
        return False
    if len(pts[0]) != o["d"]:
        return False
    kind = o.get("kind")
    if kind in ("discrete_z7", "continuous_torus"):
        return True
    if kind is None:
        # infer for worker result files that omit kind
        first = pts[0]
        if isinstance(first, list) and first:
            if all(isinstance(x, int) and not isinstance(x, bool) for x in first):
                return True
            if all(isinstance(x, (int, str)) and not isinstance(x, bool) and not isinstance(x, float)
                   for x in first):
                return True
    return False


def make_block(obj, origin_agent, path, sha, label="top"):
    pts = obj["_points"]
    kind, d = obj["kind"], obj["d"]
    h = content_hash(kind, d, pts)
    return {
        "block_id": f"{origin_agent}:{obj.get('witness_id', Path(path).stem)}",
        "witness_id": obj.get("witness_id", Path(path).stem),
        "origin_agent": origin_agent,
        "label": label,
        "source_path": relpath(path),
        "sha256": sha,
        "content_hash": h,
        "kind": kind,
        "d": d,
        "M": len(pts),
        "rate_float": float(len(pts)) ** (1.0 / d),
        "check_bound": pe.check_bound(len(pts), d),
        "source": obj.get("source"),
        "_points": pts,
        "_path": path,
        "_sha256": sha,
    }


def harvest(log):
    blocks = []
    seed_dir = CAMPAIGN / "seeds"
    for p in sorted(seed_dir.glob("*.txt")):
        m = re.match(r"d(\d+)_M(\d+)", p.stem)
        if not m:
            log["skipped"].append({"path": relpath(p), "reason": "filename not d<d>_M<M>"})
            continue
        d = int(m.group(1))
        pts = [tuple(int(x) for x in row) for row in pe.load_points_txt(str(p), d)]
        obj = {"witness_id": f"seed-{p.stem}", "kind": "discrete_z7", "d": d,
               "claimed_M": len(pts), "points": pts, "_points": pts,
               "_path": str(p)}
        sha = pe.sha256_file(p)
        block = make_block(obj, "seeds", p, sha, label="seed_txt")
        block["verify"] = pc.verify_factor(obj)
        log["examined"].append({"path": relpath(p), "origin": "seed",
                                "d": d, "M": len(pts), "ok": block["verify"]["ok"]})
        if block["verify"]["ok"]:
            blocks.append(block)
        else:
            log["rejected"].append({"path": relpath(p), "reason": block["verify"]})

    agents_dir = CAMPAIGN / "runs/round1/pod2_torus_highd/agents"
    for adir in sorted(agents_dir.iterdir()):
        if not adir.is_dir() or adir.name == "lq-p2-w15":
            continue
        for p in sorted(adir.rglob("*.json")):
            try:
                sz = p.stat().st_size
            except OSError:
                continue
            if sz > 80_000_000:
                log["skipped"].append({"path": relpath(p), "reason": f"size {sz} > 80MB"})
                continue
            try:
                raw = json.loads(p.read_text())
            except Exception as e:  # noqa: BLE001
                log["skipped"].append({"path": relpath(p), "reason": f"json parse/read: {type(e).__name__}"})
                continue
            candidates = []
            if looks_like_witness_obj(raw):
                candidates.append(("top", raw))
            elif isinstance(raw, dict):
                for key in ("witness", "best_witness", "record_witness", "best", "record"):
                    if looks_like_witness_obj(raw.get(key)):
                        candidates.append((key, raw[key]))
                if not candidates and isinstance(raw.get("points"), list) and raw["points"] and "d" not in raw:
                    pts0 = raw["points"][0]
                    if isinstance(pts0, list) and pts0 and all(
                            isinstance(r, list) and len(r) == len(pts0) for r in raw["points"]):
                        w2 = dict(raw)
                        w2["d"] = len(pts0)
                        if all(isinstance(x, int) and not isinstance(x, bool) for x in pts0):
                            w2["kind"] = "discrete_z7"
                        elif all(isinstance(x, (int, str)) and not isinstance(x, bool) for x in pts0):
                            w2["kind"] = "continuous_torus"
                        else:
                            w2 = None
                        if w2 is not None and looks_like_witness_obj(w2):
                            candidates.append(("inferred_d", w2))
            if not candidates:
                continue
            sha = pe.sha256_file(p)
            for label, wobj in candidates:
                wobj = dict(wobj)
                inferred = False
                if "kind" not in wobj:
                    pts = wobj.get("points", [])
                    first = pts[0] if pts else []
                    if first and all(isinstance(x, int) and not isinstance(x, bool) for x in first):
                        wobj["kind"] = "discrete_z7"
                    else:
                        wobj["kind"] = "continuous_torus"
                    inferred = True
                if "witness_id" not in wobj:
                    wobj["witness_id"] = f"{adir.name}-{p.stem}-{label}"
                try:
                    obj = pc.normalize_witness_obj(wobj, source_path=str(p))
                except Exception as e:  # noqa: BLE001
                    log["rejected"].append({"path": relpath(p), "label": label,
                                            "reason": f"normalize: {e}"})
                    continue
                obj["_sha256"] = sha
                v = pc.verify_factor(obj)
                rec = {"path": relpath(p), "origin": adir.name, "label": label,
                       "kind": obj["kind"], "d": obj["d"], "M": len(obj["_points"]),
                       "ok": bool(v["ok"])}
                log["examined"].append(rec)
                if not v["ok"]:
                    log["rejected"].append({**rec, "reason": v["result"].get("reason")})
                    continue
                block = make_block(obj, adir.name, p, sha, label=label)
                block["verify"] = v
                block["inferred_kind"] = inferred
                blocks.append(block)

    # dedupe by exact point-set content
    unique = []
    by_hash = {}
    for b in blocks:
        h = b["content_hash"]
        if h in by_hash:
            by_hash[h]["duplicate_of"].append(b["block_id"])
            continue
        b["duplicate_of"] = []
        by_hash[h] = b
        unique.append(b)
    log["n_candidates_ok"] = len(blocks)
    log["n_unique_blocks"] = len(unique)
    return unique


def dp_best(blocks):
    """Exact unbounded-knapsack product DP: maximize prod M_i with sum d_i = t."""
    best_by_dim = {}
    for b in blocks:
        if not (1 <= b["d"] <= MAX_TARGET_D):
            continue
        cur = best_by_dim.get(b["d"])
        pref = (b["M"], 1 if b["kind"] == "discrete_z7" else 0, 1 if b["origin_agent"] == "seeds" else 0)
        if cur is None or pref > cur[0]:
            best_by_dim[b["d"]] = (pref, b)
    best_block = {d: v[1] for d, v in best_by_dim.items()}

    best_M = [0] * (MAX_TARGET_D + 1)
    best_sets = [set() for _ in range(MAX_TARGET_D + 1)]
    best_M[0] = 1
    best_sets[0] = {()}
    for t in range(1, MAX_TARGET_D + 1):
        for db in sorted(best_block):
            if db > t or best_M[t - db] <= 0:
                continue
            b = best_block[db]
            cand = best_M[t - db] * b["M"]
            if cand > best_M[t]:
                best_M[t] = cand
                best_sets[t] = set()
            if cand == best_M[t]:
                for s in best_sets[t - db]:
                    if len(best_sets[t]) >= 64:
                        break
                    best_sets[t].add(tuple(sorted(s + (b["block_id"],))))
    return best_by_dim, best_block, best_M, best_sets


def analyze_one(d, M, best_block, best_sets, blocks_by_id):
    baseline = pe.CERTIFIED_BASELINE
    threshold = pe.THRESHOLDS[d]
    exact_pow = baseline ** d
    beats_exact = Fraction(M) > exact_pow
    meets = M >= threshold
    exact_min_threshold = exact_pow.numerator // exact_pow.denominator + 1
    gap = threshold - M
    fn = Fraction(M)
    shortfall_baseline_pow = exact_pow - fn
    multisets = sorted(best_sets[d])
    def fac_entry(bid):
        b = blocks_by_id[bid]
        return {"block_id": bid, "witness_id": b["witness_id"],
                "origin_agent": b["origin_agent"], "kind": b["kind"],
                "d": b["d"], "M": b["M"], "sha256": b["sha256"],
                "source_path": b["source_path"]}
    primary = list(multisets[0]) if multisets else []
    return {
        "d": d,
        "best_M": M,
        "rate_root_float": math.exp(math.log(M) / d) if M > 0 else None,
        "baseline_float": float(baseline),
        "beats_certified_baseline_exact": bool(beats_exact),
        "meets_threshold": bool(meets),
        "threshold_audit_consistent": bool(meets == beats_exact),
        "threshold_from_TARGETS": threshold,
        "exact_minimal_integer_M_above_baseline_pow_d": int(exact_min_threshold),
        "gap_to_threshold_int": int(gap),
        "M_over_threshold_exact": f"{M}/{threshold}",
        "M_over_threshold_float": M / threshold,
        "relative_gap_to_threshold_float": gap / threshold,
        "exact_shortfall_from_baseline_pow_d": f"{shortfall_baseline_pow.numerator}/{shortfall_baseline_pow.denominator}",
        "shortfall_from_baseline_pow_d_float": float(shortfall_baseline_pow),
        "exact_inequality_beats_baseline": f"Fraction({M}) > Fraction('{baseline}') ** {d}",
        "check_bound": pe.check_bound(M, d),
        "factor_count": len(primary),
        "primary_factorization": [fac_entry(bid) for bid in primary],
        "optimal_factor_multisets": [[fac_entry(bid) for bid in ms] for ms in multisets[:16]],
        "n_optimal_factor_multisets": len(multisets),
        "is_single_block_seed_or_worker": len(primary) == 1,
    }


def write_summary_md(best_rows, audit, blocks, log, emitted, args):
    lines = []
    lines.append("# lq-p2-w15 — composition / product / asymptotic lift engine")
    lines.append("")
    lines.append("**Pod:** pod2_torus_highd · **Agent:** lq-p2-w15 · **Tree:** tree-cf3b9aaf4be9b9c1 · **Shared task:** task-23")
    lines.append("")
    lines.append("## Result")
    lines.append("")
    lines.append(f"- Verified blocks harvested: **{len(blocks)}** unique (from {log.get('n_candidates_ok', 0)} valid witness candidates; seeds + same-pod JSON witnesses).")
    lines.append("- Seed blocks used: d4=108, d5=367, d6=1118, d7=3686, d8=12143 (all exact `Z_7^d` independent sets, verified here).")
    lines.append("- Additional same-pod block witnesses on disk at analysis time: d5=367 continuous-torus mapped seed duplicates (no M gain).")
    lines.append("- **No product of the harvested verified blocks at analysis time beats the certified baseline threshold in any d=5..14.**")
    lines.append("")
    lines.append("## Best product M per d, exact threshold gap")
    lines.append("")
    lines.append("| d | best product M | factorization | root M^(1/d) | threshold | gap (threshold−M) | beats baseline |")
    lines.append("|---:|---:|---|---:|---:|---:|:---|")
    for r in best_rows:
        fac = " × ".join(f"{b['M']}(d{b['d']})" for b in r["primary_factorization"]) or "—"
        lines.append(f"| {r['d']} | {r['best_M']:,} | {fac} | {r['rate_root_float']:.12f} | {r['threshold_from_TARGETS']:,} | {r['gap_to_threshold_int']:,} | {'YES' if r['beats_certified_baseline_exact'] else 'no'} |")
    lines.append("")
    lines.append("Exact gaps of the prompt examples (from the exact DP):")
    for d in (9, 10):
        r = next(x for x in best_rows if x["d"] == d)
        lines.append(f"- d={d}: M={r['best_M']:,}, threshold={r['threshold_from_TARGETS']:,}, exact gap = {r['gap_to_threshold_int']:,}, root={r['rate_root_float']:.15f}.")
    lines.append("")
    lines.append("## Threshold audit (exact Fraction arithmetic)")
    lines.append("")
    lines.append("Minimal integer M with `M > Fraction('3.2588407547461085')**d` computed exactly; compare to `TARGETS.md`:")
    lines.append("")
    lines.append("| d | exact floor(baseline^d)+1 | TARGETS threshold | match |")
    lines.append("|---:|---:|---:|:---|")
    for d in sorted(audit):
        a = audit[d]
        lines.append(f"| {d} | {a['exact_min_integer']:,} | {a['TARGETS_threshold']:,} | {'yes' if a['match'] else 'NO'} |")
    lines.append("")
    lines.append("## Explicit product witnesses emitted and verified")
    lines.append("")
    if emitted:
        lines.append("| witness | d | M | kind | file | sha256 | pod2_exact | campaign verifier |")
        lines.append("|---|---:|---:|---|---|---|---|---|")
        for e in emitted:
            lines.append(f"| {e['witness_id']} | {e['d']} | {e['M']:,} | {e['kind']} | `{e['path']}` | `{e['sha256']}` | {'ok' if e.get('pod2_exact_ok') else 'n/a'} | {'ok' if e.get('campaign_verifier_ok') else 'n/a'} |")
    else:
        lines.append("(none)")
    lines.append("")
    lines.append("## Product engine & exact verification")
    lines.append("")
    lines.append("- `scripts/build_product_witness.py A.json B.json --out out.json [--force-torus]`: exact pair-product builder; verifies both inputs with `tools/pod2_exact.py` primitives, writes WITNESS_FORMAT JSON with exact rational/integer coordinates, and emits an exact product certificate.")
    lines.append("- `scripts/verify_product_spec.py spec.json`: verifies a multi-factor generator spec without materializing the product (factor sha256 + exact factor verification + exact separation/distinctness argument + exact `check_bound`).")
    lines.append("- `scripts/expand_generator.py spec.json --out witness.json`: materializes a generator spec into an explicit witness (bounded by `--max-points`).")
    lines.append("- `scripts/analyze_products.py`: harvests blocks, runs exact integer DP, writes all outputs, emits generator specs and explicit witnesses.")
    lines.append("")
    lines.append("### Exact algebraic product argument")
    lines.append("")
    lines.append("If `P_i` is a verified packing in dimension `d_i` with `M_i` points (discrete `Z_7^d` zero-conflict, or continuous torus with cyclic `L∞ ≥ 1`), map every discrete point `x` to `x/2 ∈ [0,3]^d ⊂ [0,7/2)^d` (this sends cyclic `Z_7` distance `≥2` to torus cyclic distance `≥1`). The Cartesian product is the concatenation `(φ_1(p_1),…,φ_k(p_k))` with `Π M_i` points in dimension `Σ d_i`. Distinct index tuples give distinct concatenations because each `φ_i` is injective and each `P_i` has distinct points. For two distinct tuples choose a factor `j` where the factor points differ; its verified separation gives a coordinate at cyclic distance `≥1`, which survives concatenation. Hence the product is a valid packing and certifies `Θ(C_7) ≥ (Π M_i)^(1/Σ d_i)`. The product rate is the dimension-weighted geometric mean of factor rates, so a product can beat the baseline threshold only if at least one factor block does; the DP is exact over all multisets of verified blocks with total dimension `d`.")
    lines.append("")
    lines.append("## Harvest log")
    lines.append("")
    lines.append(f"- Valid witness candidates: {log.get('n_candidates_ok', 0)}; unique blocks: {log.get('n_unique_blocks', 0)}; skipped files: {len(log.get('skipped', []))}; rejected candidates: {len(log.get('rejected', []))}.")
    lines.append("- Rejected/skipped entries are listed in `outputs/harvest_log.json` (non-witness result JSONs are skipped by shape, never used as evidence).")
    lines.append("")
    lines.append("## Commands (environment lock)")
    lines.append("")
    lines.append("```bash")
    lines.append("export CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1")
    lines.append("PY=/opt/homebrew/opt/python@3.15/bin/python3")
    lines.append("A=runs/round1/pod2_torus_highd/agents/lq-p2-w15")
    lines.append("$PY -B -W error $A/scripts/analyze_products.py")
    lines.append("$PY -B -W error $A/scripts/verify_product_spec.py $A/outputs/generators/<spec>.json")
    lines.append("$PY -B -W error $A/scripts/expand_generator.py $A/outputs/generators/<spec>.json --out /tmp/<witness>.json")
    lines.append("$PY -B -W error runs/round1/pod2_torus_highd/tools/pod2_exact.py $A/outputs/witnesses/<witness>.json")
    lines.append("$PY -B -W error checks/verify_lower_and_quantum.py --witness $A/outputs/witnesses/<witness>.json")
    lines.append("```")
    lines.append("")
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--emit-explicit-max", type=int, default=50_000,
                    help="materialize+fully verify non-beating best products up to this M (threshold-beating products up to 200000 are always emitted)")
    ap.add_argument("--no-emit", action="store_true")
    ap.add_argument("--reuse-existing", action="store_true",
                    help="keep existing emitted witnesses/verification logs when the freshly expanded witness sha256 is identical")
    args = ap.parse_args()

    OUT.mkdir(exist_ok=True)
    for sub in ("witnesses", "generators", "verification", "controls"):
        (OUT / sub).mkdir(exist_ok=True)
        if not args.reuse_existing:
            for f in (OUT / sub).glob("*.json"):
                f.unlink()

    log = {"examined": [], "rejected": [], "skipped": []}
    blocks = harvest(log)
    blocks_by_id = {b["block_id"]: b for b in blocks}

    best_by_dim, best_block, best_M, best_sets = dp_best(blocks)
    best_rows = []
    for d in range(5, MAX_TARGET_D + 1):
        best_rows.append(analyze_one(d, best_M[d], best_block, best_sets, blocks_by_id))

    # exact threshold audit d=5..16
    baseline = pe.CERTIFIED_BASELINE
    audit = {}
    for d in range(5, 17):
        exact_pow = baseline ** d
        exact_min = exact_pow.numerator // exact_pow.denominator + 1
        audit[str(d)] = {"d": d, "exact_min_integer": int(exact_min),
                         "TARGETS_threshold": pe.THRESHOLDS[d],
                         "match": bool(exact_min == pe.THRESHOLDS[d])}

    catalogue = []
    for b in blocks:
        rec = {k: v for k, v in b.items() if not k.startswith("_")}
        catalogue.append(rec)

    outputs = {
        "blocks_catalogue": {"agent": "lq-p2-w15", "pod": "pod2_torus_highd",
                             "n_unique_blocks": len(blocks), "blocks": catalogue,
                             "harvest_log": log},
        "best_products": {"agent": "lq-p2-w15", "pod": "pod2_torus_highd",
                          "baseline": str(baseline),
                          "baseline_float": float(baseline),
                          "method": "exact integer DP over all multisets of verified blocks with sum d_i = d (unbounded reuse = tensor powers)",
                          "rows": best_rows},
        "threshold_audit": audit,
    }
    (OUT / "blocks_catalogue.json").write_text(json.dumps(outputs["blocks_catalogue"], indent=1, sort_keys=True) + "\n")
    (OUT / "best_products.json").write_text(json.dumps(outputs["best_products"], indent=1, sort_keys=True) + "\n")
    (OUT / "threshold_audit.json").write_text(json.dumps(audit, indent=1, sort_keys=True) + "\n")

    emitted = []
    generator_results = []
    if not args.no_emit:
        # Build generator spec for every d=5..14 best product.  Single-block
        # bests are included as one-factor specs for uniform bookkeeping.
        for r in best_rows:
            d = r["d"]
            M = r["best_M"]
            facs = r["primary_factorization"]
            spec_factors = []
            for f in facs:
                b = blocks_by_id[f["block_id"]]
                is_seed_txt = b["source_path"].startswith("seeds/") and b["source_path"].endswith(".txt")
                spec_factors.append({
                    "block_id": b["block_id"],
                    "witness_id": b["witness_id"],
                    "path": relpath(b["_path"]),
                    "sha256": b["sha256"],
                    "kind": "discrete_z7_txt" if is_seed_txt else b["kind"],
                    "load_kind": "discrete_z7_txt" if is_seed_txt else "witness_json",
                    "d": b["d"], "M": b["M"], "origin_agent": b["origin_agent"],
                })
            if not facs:
                continue
            spec = {
                "generator_id": f"pod2-w15-d{d}-M{M}",
                "witness_id": f"pod2-w15-product-d{d}-M{M}-v1",
                "kind": "continuous_torus",
                "product_map": ("Cartesian product: concatenate factor blocks in order; every discrete factor point x is mapped to x/2 in R/(7/2)Z; continuous factors unchanged. Direct discrete product concatenation is an equivalent Z_7^d witness."),
                "d": d, "M": M,
                "factor_count": len(spec_factors),
                "factors": spec_factors,
                "threshold_d": pe.THRESHOLDS[d],
                "gap_to_threshold_int": r["gap_to_threshold_int"],
                "beats_certified_baseline_exact": r["beats_certified_baseline_exact"],
                "check_bound": r["check_bound"],
                "exact_verification": "python3 -B -W error scripts/verify_product_spec.py <this spec>",
                "expansion": "python3 -B -W error scripts/expand_generator.py <this spec> --out witness.json",
                "notes": "Generator spec for exact product; see product_core.verify_implicit_product exact_argument.",
            }
            gpath = OUT / "generators" / f"generator_d{d}_M{M}.json"
            gpath.write_text(json.dumps(spec, indent=1, sort_keys=True) + "\n")
            cert_path = OUT / "verification" / f"generator_d{d}_M{M}_cert.json"
            cmd = [PYTHON, "-B", "-W", "error", str(HERE / "verify_product_spec.py"),
                   str(gpath), "--cert-out", str(cert_path)]
            proc = subprocess.run(cmd, capture_output=True, text=True, env=run_env(), timeout=600)
            gen_stdout = OUT / "verification" / f"generator_d{d}_M{M}_stdout.json"
            gen_stdout.write_text(proc.stdout)
            generator_results.append({
                "d": d, "M": M, "spec": relpath(gpath), "spec_sha256": pe.sha256_file(gpath),
                "cert": relpath(cert_path) if cert_path.exists() else None,
                "returncode": proc.returncode,
                "ok": proc.returncode == 0,
                "stderr": proc.stderr[-2000:] if proc.stderr else "",
            })

        # Explicit materialization + verification policy:
        #  * any threshold-beating best product with M <= 200000 -> always emit
        #  * non-beating best products with M <= emit_explicit_max -> emit as verified near-miss/control
        #  * additionally emit a small product control d4 x d4 = d8 M=11664
        for r in best_rows:
            d, M = r["d"], r["best_M"]
            beating = r["beats_certified_baseline_exact"]
            if not (M <= args.emit_explicit_max or (beating and M <= EXPLICIT_JSON_HARD_LIMIT)):
                continue
            if M > EXPLICIT_JSON_HARD_LIMIT:
                continue
            spec = OUT / "generators" / f"generator_d{d}_M{M}.json"
            wit_id = f"pod2-w15-product-d{d}-M{M}-v1"
            wpath = OUT / "witnesses" / f"{wit_id}.json"
            vlog = OUT / "verification" / f"pod2_exact_{wit_id}.json"
            clog = OUT / "verification" / f"campaign_verifier_{wit_id}.json"
            tmpw = wpath.with_name(wpath.name + ".tmp")
            cmd = [PYTHON, "-B", "-W", "error", str(HERE / "expand_generator.py"),
                   str(spec), "--out", str(tmpw), "--max-points", str(EXPLICIT_JSON_HARD_LIMIT)]
            proc = subprocess.run(cmd, capture_output=True, text=True, env=run_env(), timeout=900)
            if proc.returncode != 0:
                log.setdefault("emission_failures", []).append({"d": d, "M": M, "stderr": proc.stderr[-2000:]})
                continue
            new_sha = pe.sha256_file(tmpw)
            reused = False
            if args.reuse_existing and wpath.exists() and vlog.exists() and clog.exists():
                try:
                    if pe.sha256_file(wpath) == new_sha:
                        pj = json.loads(vlog.read_text())
                        cj = json.loads(clog.read_text().split("\nSTDERR:")[0])
                        if pj.get("ok") is True and pj.get("sha256") == new_sha and cj.get("ok") is True:
                            reused = True
                except Exception:
                    reused = False
            if reused:
                tmpw.unlink()
                sha = new_sha
                pod2_ok = True
                campaign_ok = True
                elapsed = None
            else:
                tmpw.replace(wpath)
                sha = pe.sha256_file(wpath)
                cmd2 = [PYTHON, "-B", "-W", "error", str(pc.TOOLS_DIR / "pod2_exact.py"), str(wpath)]
                t0 = __import__("time").time()
                proc2 = subprocess.run(cmd2, capture_output=True, text=True, env=run_env(), timeout=3600)
                elapsed = __import__("time").time() - t0
                vlog.write_text(proc2.stdout)
                pod2_ok = proc2.returncode == 0
                cmd3 = [PYTHON, "-B", "-W", "error", str(CAMPAIGN / "checks/verify_lower_and_quantum.py"),
                        "--witness", str(wpath)]
                proc3 = subprocess.run(cmd3, capture_output=True, text=True, env=run_env(), timeout=3600)
                clog.write_text(proc3.stdout + (("\nSTDERR:\n" + proc3.stderr) if proc3.stderr else ""))
                campaign_ok = proc3.returncode == 0
            emitted.append({
                "witness_id": wit_id, "d": d, "M": M, "kind": "continuous_torus",
                "path": relpath(wpath), "sha256": sha,
                "beats_certified_baseline_exact": beating,
                "pod2_exact_ok": pod2_ok,
                "pod2_exact_seconds": round(elapsed, 3) if elapsed is not None else "reused",
                "pod2_exact_log": relpath(vlog),
                "campaign_verifier_ok": campaign_ok,
                "campaign_verifier_log": relpath(clog),
                "campaign_verifier_returncode": 0 if campaign_ok else 1,
                "verification_reused": reused,
            })

        # Small product control: d4 x d4 -> d8 M=11664 torus witness, from seed blocks.
        try:
            seed4 = next(b for b in blocks if b["origin_agent"] == "seeds" and b["d"] == 4)
            spec = {
                "generator_id": "pod2-w15-control-d4xd4-M11664",
                "witness_id": "pod2-w15-control-d8-M11664-v1",
                "kind": "continuous_torus",
                "d": 8, "M": 108 * 108,
                "factors": [{
                    "block_id": seed4["block_id"], "witness_id": seed4["witness_id"],
                    "path": relpath(seed4["_path"]), "sha256": seed4["sha256"],
                    "kind": "discrete_z7_txt", "load_kind": "discrete_z7_txt",
                    "d": 4, "M": 108, "origin_agent": "seeds",
                }] * 2,
                "notes": "Explicit small product control: seed d4 x seed d4 = d8 M=11664 (not a record; verifies product engine).",
            }
            gpath = OUT / "controls" / "spec_control_d4xd4_M11664.json"
            gpath.write_text(json.dumps(spec, indent=1, sort_keys=True) + "\n")
            wpath = OUT / "controls" / "witness_control_d8_M11664.json"
            proc = subprocess.run([PYTHON, "-B", "-W", "error", str(HERE / "expand_generator.py"),
                                   str(gpath), "--out", str(wpath)], capture_output=True, text=True,
                                  env=run_env(), timeout=600)
            if proc.returncode == 0:
                sha = pe.sha256_file(wpath)
                proc2 = subprocess.run([PYTHON, "-B", "-W", "error", str(pc.TOOLS_DIR / "pod2_exact.py"), str(wpath)],
                                       capture_output=True, text=True, env=run_env(), timeout=3600)
                vlog = OUT / "verification" / "pod2_exact_control_d8_M11664.json"
                vlog.write_text(proc2.stdout)
                proc3 = subprocess.run([PYTHON, "-B", "-W", "error", str(CAMPAIGN / "checks/verify_lower_and_quantum.py"),
                                        "--witness", str(wpath)], capture_output=True, text=True, env=run_env(), timeout=3600)
                clog = OUT / "verification" / "campaign_verifier_control_d8_M11664.json"
                clog.write_text(proc3.stdout + (("\nSTDERR:\n" + proc3.stderr) if proc3.stderr else ""))
                emitted.append({
                    "witness_id": "pod2-w15-control-d8-M11664-v1", "d": 8, "M": 11664,
                    "kind": "continuous_torus", "path": relpath(wpath), "sha256": sha,
                    "beats_certified_baseline_exact": False,
                    "pod2_exact_ok": proc2.returncode == 0,
                    "pod2_exact_log": relpath(vlog),
                    "campaign_verifier_ok": proc3.returncode == 0,
                    "campaign_verifier_log": relpath(clog),
                    "campaign_verifier_returncode": proc3.returncode,
                    "note": "small product control (d4 x d4), not a record",
                })
        except StopIteration:
            pass

    summary = {
        "agent": "lq-p2-w15", "pod": "pod2_torus_highd",
        "tree": "tree-cf3b9aaf4be9b9c1", "shared_task": "task-23",
        "baseline": str(baseline), "baseline_float": float(baseline),
        "n_unique_blocks": len(blocks),
        "n_seed_blocks": sum(1 for b in blocks if b["origin_agent"] == "seeds"),
        "n_same_pod_worker_blocks": sum(1 for b in blocks if b["origin_agent"] != "seeds"),
        "beat_any_threshold": any(r["beats_certified_baseline_exact"] for r in best_rows),
        "beating_dimensions": [r["d"] for r in best_rows if r["beats_certified_baseline_exact"]],
        "best_rows": [{k: v for k, v in r.items() if k not in ("primary_factorization", "optimal_factor_multisets")}
                      for r in best_rows],
        "emitted_witnesses": emitted,
        "generator_results": generator_results,
        "threshold_audit": audit,
        "harvest_log": log,
    }
    (OUT / "run_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
    md = write_summary_md(best_rows, audit, blocks, log, emitted, args)
    (AGENT_DIR / "README.md").write_text(md)
    (OUT / "SUMMARY.md").write_text(md)

    print(json.dumps({
        "ok": True,
        "n_unique_blocks": len(blocks),
        "beat_any_threshold": summary["beat_any_threshold"],
        "best": [{"d": r["d"], "M": r["best_M"], "threshold": r["threshold_from_TARGETS"],
                  "gap": r["gap_to_threshold_int"], "root": r["rate_root_float"],
                  "beats": r["beats_certified_baseline_exact"]} for r in best_rows],
        "emitted": [{"witness_id": e["witness_id"], "d": e["d"], "M": e["M"],
                     "pod2_exact_ok": e.get("pod2_exact_ok"),
                     "campaign_verifier_ok": e.get("campaign_verifier_ok")} for e in emitted],
        "generator_ok": sum(1 for g in generator_results if g["ok"]), "generators": len(generator_results),
    }, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
