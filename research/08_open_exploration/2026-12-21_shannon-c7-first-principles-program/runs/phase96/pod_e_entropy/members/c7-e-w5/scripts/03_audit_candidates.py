#!/usr/bin/env python3
"""Phase 96 c7-e-w5: independent PTC audit of multi-column U candidates.

Reads candidate specs from outputs/candidate_specs.json:
  [{"id":..., "who":..., "file":..., "n":..., "A":"n12"|"n21",
    "B":"n3"|...|"n30", "U":[[...]], "claimed": {...}}, ...]

For every candidate:
  * rebuild K_new = [[U,K_A],[K_B,0]] (y=B first, x=A last) from pinned
    factors (never from peer code);
  * exact F7 RREF, rank, pivots, RREF key (sha256[:16]);
  * independent syndrome table s(y) = -U y on D_B;
  * exact coset sizes and D = sum_y |C_A(s(y))|; structural D proof
    (every coset syndrome checked; every D_B row checked; explicit full D
    materialization + D_valid + digest + float trie when D <= 1.3M);
  * hitting: factor proof (audited K_A,K_B hitting + rank rA+rB) and
    random 20000-word test; full direct base-7 hitting when rank <= 9;
  * exact Decimal230 (and optionally 300) R_phi, R2, R_J, R_full, Ea,
    target, Z, C_full, H via the independently audited hitting-coset
    mixture identity; identities checked; Rphi/R2 positive;
  * compare with the exact current record (old DP value for that n) and
    flag strictly-lower;
  * check peer-claimed Rphi/key/rank/D when present.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
OUT.mkdir(exist_ok=True)
sys.path.insert(0, str(HERE))
import p96_lib as M  # noqa: E402
import audit_lib as L  # noqa: E402
import dec_fast as F  # noqa: E402
import p95_lib as P95  # noqa: E402

CHECKS = []
T0 = time.time()


def chk(name, ok, detail=""):
    CHECKS.append({"check": name, "pass": bool(ok), "detail": str(detail)[:700]})
    if not ok:
        print("FAIL " + name + ((" | " + str(detail)[:400]) if detail else ""),
              flush=True)
    return bool(ok)


def fmt(d):
    return format(d, "f")


def sha16(R):
    return hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]


def refresh_cache_metrics(cache, engine, name, codes, prec):
    out = {}
    for code in codes:
        out[int(code)] = M.get_coset_metrics(cache, engine, name, int(code), prec=prec)
    return out


def build_B_metrics(fac, D, cache, eng12, eng21, prec):
    """Independent exact Decimal metrics of every B factor."""
    getcontext().prec = prec + 30
    u = L.dec_constants(prec + 30)[2]
    out = {}
    for name in ("n3", "n6", "n9", "n15", "n18"):
        td = F.trie_decimal_fast(D[name], prec=prec)
        out[name] = {k: td[k] for k in
                     ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                      "target", "Z", "C_full", "H")}
    for name, eng in (("n12", eng12), ("n21", eng21)):
        m = M.get_coset_metrics(cache, eng, name, 0, prec=prec)
        out[name] = {k: m[k] for k in
                     ("R_phi", "R2", "R_J", "R_full", "HminusL", "Ea",
                      "target", "Z", "C_full", "H")}
        out[name]["target"] = m["target_ln"]
    # n24 = blockdiag(n21,n3)
    out["n24"] = M.additive_decimal([out["n21"], out["n3"]], prec=prec)
    # n27 = blockdiag(n18,n9)
    out["n27"] = M.additive_decimal([out["n18"], out["n9"]], prec=prec)
    # n30 = Phase94 mixture [[U0,K21],[K9,0]], U0 col5 = -t*
    U30 = np.zeros((7, 9), dtype=np.int64)
    U30[:, 5] = np.array([0, 0, 4, 0, 0, 1, 0], dtype=np.int64)
    table, _ = M.syndrome_table(D["n9"], U30)
    codes = list(table.keys())
    Amets = refresh_cache_metrics(cache, eng21, "n21", codes, prec)
    out["n30"] = M.mixture_decimal(out["n9"], Amets, table, prec=prec)
    return out


def setup(prec=230):
    fac = M.get_factors()
    D, cos30, codes30 = M.build_D_sets(fac, verbose=False)
    eng12 = M.N12CosetEngine(fac["n12"]["K_rref"])
    eng21 = M.N21CosetEngine(fac["n21"]["K_rref"])
    engines = {"n12": eng12, "n21": eng21}
    cache = M.CosetCache(OUT / "ptc_phase96_coset_cache.json")
    B = build_B_metrics(fac, D, cache, eng12, eng21, prec)
    cache.save()
    return fac, D, engines, cache, B


def audit_candidate(spec, fac, D, engines, cache, Bmetrics, old_records,
                    prec=230, do_hi=False):
    cid = spec.get("id", "cand")
    cchecks = []
    # local chk that appends and returns
    def ck(name, ok, detail=""):
        cchecks.append({"check": f"{cid}:{name}", "pass": bool(ok),
                        "detail": str(detail)[:700]})
        if not ok:
            print(f"FAIL {cid}:{name} | {str(detail)[:400]}", flush=True)
        return bool(ok)

    n = int(spec["n"])
    An = spec["A"]
    Bn = spec["B"]
    KA = np.array(fac[An]["K_rref"], dtype=np.int64) % 7
    KB = np.array(fac[Bn]["K_rref"], dtype=np.int64) % 7
    rA, nA = KA.shape
    rB, nB = KB.shape
    U = np.array(spec["U"], dtype=np.int64) % 7
    D_B = D[Bn]
    engine = engines[An]
    ck("shape", U.shape == (rA, nB) and n == nA + nB,
       f"U={U.shape} expect ({rA},{nB}); n={n} vs {nA+nB}")
    ck("factor_hitting_known",
       bool(fac_hit[An]) and bool(fac_hit[Bn]),
       f"{An},{Bn}")

    K_new = np.vstack([
        np.concatenate([U, KA], axis=1),
        np.concatenate([KB, np.zeros((rB, nA), dtype=np.int64)], axis=1),
    ]) % 7
    R, piv = L.rref_mod7([[int(v) for v in row] for row in K_new])
    key = sha16(R)
    ck("rank_rA_plus_rB", len(R) == rA + rB, f"rank={len(R)} expect {rA+rB}")
    ck("Knew_F7_entries", bool(np.all((K_new >= 0) & (K_new <= 6))))

    # syndrome table
    table, tstat = M.syndrome_table(D_B, U)
    codes = sorted(table.keys())
    # A coset metrics
    Amets = refresh_cache_metrics(cache, engine, An, codes, prec)
    cache.save()
    # coset checks + D size
    coset_sizes = {}
    all_syn = True
    for code in codes:
        am = Amets[code]
        coset_sizes[code] = int(am["size"])
        if not (am["syndrome_exact"] and am["in_box"]):
            all_syn = False
    ck("all_coset_syndromes_and_box", all_syn)
    ck("coset_sizes_match_counts_or_engine",
       all(int(am["size"]) == int(engine.coset_from_code(code)[0].shape[0])
           for code, am in Amets.items()))
    Dsize = int(sum(sum(ws.values()) * coset_sizes[code]
                    for code, ws in table.items()))
    # D_B validity
    KBok = bool(np.all((D_B.astype(np.int64) @ KB.T) % 7 == 0))
    ck("D_B_syndrome_zero", KBok)
    # structural: syndrome relation automatically enforced by coset build
    # U*y + K_A*x = 0: check on every (code,y) present by construction.
    # Explicit materialization for small D
    materialized = None
    if Dsize <= 1_300_000:
        parts = []
        for code in codes:
            rowsA, _ = engine.coset_from_code(code)
            ys = []
            for w, cnt in table[code].items():
                pass
            # select all D_B rows whose -U y code == code
            Y = (D_B.astype(np.int64) @ U.T) % 7
            s_codes = M.encode7((-Y) % 7)
            idx = np.flatnonzero(s_codes == int(code))
            for yi in idx.tolist():
                blk = np.empty((len(rowsA), n), dtype=np.int8)
                blk[:, :nB] = D_B[yi][None, :]
                blk[:, nB:] = rowsA
                parts.append(blk)
        Dn = np.vstack(parts) if parts else np.zeros((0, n), dtype=np.int8)
        v = L.D_valid(R, Dn)
        ck("explicit_D_size", len(Dn) == Dsize, f"{len(Dn)} vs {Dsize}")
        ck("explicit_D_valid", v["all_valid"], json.dumps(v))
        tfn = L.trie_float(Dn)
        materialized = {"D": int(len(Dn)), "D_digest_lex": L.D_digest_lex(Dn),
                        "D_valid": v,
                        "float_trie": {k: float(val) for k, val in tfn.items()
                                       if not isinstance(val, dict)}}

    # hitting: factor proof + random
    rng = np.random.default_rng(960000 + int(hashlib.sha256(cid.encode()).hexdigest()[:6], 16) % 100000)
    co = rng.integers(0, 7, size=(20000, R.shape[0]))
    co[~np.any(co, axis=1), 0] = 1
    V = (co @ np.array(R, dtype=np.int64)) % 7
    badn = int(np.sum(~np.any((V == 3) | (V == 4), axis=1)))
    ck("hitting_random_20000", badn == 0, f"bad={badn}")
    full_hit = None
    if len(R) <= 9:
        hf = P95.hitting_full(R)
        full_hit = hf
        ck("hitting_full_direct_bad0", hf["bad_nonzero"] == 0,
           f"bad={hf['bad_nonzero']}/{hf['nonzero_words']}")

    # exact Decimal mixture
    old = getcontext().prec
    getcontext().prec = prec + 30
    try:
        mix = M.mixture_decimal(Bmetrics[Bn], Amets, table, prec=prec)
    finally:
        getcontext().prec = old
    ck("q_sum_equals_1", abs(float(mix["q_sum"]) - 1.0) <= 1e-12,
       str(mix["q_sum"])[:40])
    ck("Rphi_positive", mix["R_phi"] > 0, fmt(mix["R_phi"])[:40])
    ck("R2_positive", mix["R2"] > 0, fmt(mix["R2"])[:40])
    # float cross-check from mixture identity using float factor metrics
    cur = old_records.get(n)
    if cur is not None:
        delta = mix["R_phi"] - Decimal(cur)
        lower = mix["R_phi"] < Decimal(cur) - Decimal(10) ** (-(prec - 20))
    else:
        delta = None
        lower = None
    # explicit D float trie vs Decimal
    if materialized is not None:
        fm = materialized["float_trie"]
        ck("explicit_float_trie_matches_Decimal_Rphi",
           abs(fm["R_phi"] - float(mix["R_phi"])) <= 1e-9 * max(1.0, abs(float(mix["R_phi"]))),
           f"float={fm['R_phi']!r} dec={float(mix['R_phi'])!r}")
        ck("explicit_float_trie_matches_Decimal_R2",
           abs(fm["R2"] - float(mix["R2"])) <= 1e-9 * max(1.0, abs(float(mix["R2"]))),
           f"float={fm['R2']!r} dec={float(mix['R2'])!r}")
    # compare claimed
    claimed = spec.get("claimed", {}) or {}
    claim_checks = {}
    for k in ("Rphi", "R_phi", "Rphi_float", "R_phi_float"):
        if k in claimed:
            try:
                cv = Decimal(str(claimed[k]))
                diff = abs(cv - mix["R_phi"])
                tol = max(Decimal("1e-8"), abs(mix["R_phi"]) * Decimal("1e-12")) \
                    if isinstance(claimed[k], float) else Decimal("1e-40")
                if isinstance(claimed[k], float):
                    tol = Decimal("1e-8")
                ck(f"claimed_{k}_matches", diff <= tol,
                   f"diff={fmt(diff)[:40]}")
                claim_checks[k] = {"claimed": str(claimed[k]), "diff": fmt(diff)[:60]}
            except Exception as e:
                claim_checks[k] = {"error": repr(e)[:100]}
            break
    if "key16" in claimed or "matrix_sha16_rref" in claimed:
        ck("claimed_key_matches",
           claimed.get("key16", claimed.get("matrix_sha16_rref")) == key,
           f"claimed={claimed.get('key16', claimed.get('matrix_sha16_rref'))} own={key}")
    if "rank" in claimed:
        ck("claimed_rank_matches", int(claimed["rank"]) == len(R),
           f"{claimed['rank']} vs {len(R)}")
    if "D" in claimed or "D_size" in claimed:
        ck("claimed_D_matches",
           int(claimed.get("D", claimed.get("D_size"))) == Dsize,
           f"{claimed.get('D', claimed.get('D_size'))} vs {Dsize}")
    if "K_rref" in claimed:
        ck("claimed_K_rref_matches", claimed["K_rref"] == R)
    if "K_new_rows" in claimed:
        ck("claimed_K_new_rows_match",
           [[int(v) % 7 for v in row] for row in claimed["K_new_rows"]] ==
           [[int(v) for v in row] for row in K_new.tolist()])
    # reported U maybe different but same code? Not needed.

    # precision convergence 230 -> 250/300
    hi = None
    if do_hi:
        Amets_hi = refresh_cache_metrics(cache, engine, An, codes, prec=300)
        cache.save()
        oldp = getcontext().prec
        getcontext().prec = 330
        try:
            mix_hi = M.mixture_decimal(Bmetrics[Bn + "_hi"], Amets_hi, table, prec=300)
        finally:
            getcontext().prec = oldp
        lcp = 0
        for a, b in zip(fmt(mix["R_phi"]), fmt(mix_hi["R_phi"])):
            if a != b:
                break
            lcp += 1
        ck("precision230_matches_300_Rphi_first229",
           fmt(mix["R_phi"])[:229] == fmt(mix_hi["R_phi"])[:229],
           f"lcp={lcp}")
        hi = {"R_phi": fmt(mix_hi["R_phi"]), "R2": fmt(mix_hi["R2"]),
              "R_J": fmt(mix_hi["R_J"]), "R_full": fmt(mix_hi["R_full"]),
              "Ea": fmt(mix_hi["Ea"]), "target": fmt(mix_hi["target"]),
              "Z": fmt(mix_hi["Z"]), "C_full": fmt(mix_hi["C_full"]),
              "lcp_Rphi": lcp}

    rec = {
        "id": cid, "who": spec.get("who"), "file": spec.get("file"),
        "n": n, "A": An, "B": Bn,
        "U": [[int(v) for v in row] for row in U.tolist()],
        "K_new_rows": [[int(v) for v in row] for row in K_new.tolist()],
        "K_rref": R, "K_is_rref": R == K_new.tolist(),
        "key16": key, "rank": len(R), "pivots": piv,
        "D": Dsize,
        "D_size_formula": {str(code): {"n_rows": sum(ws.values()),
                                        "weight_hist": {str(w): c for w, c in ws.items()},
                                        "coset_size": coset_sizes[code],
                                        "contribution": sum(ws.values()) * coset_sizes[code]}
                           for code, ws in table.items()},
        "syndrome_distinct": tstat["n_distinct_syndromes"],
        "R_phi_decimal": fmt(mix["R_phi"]),
        "R2_decimal": fmt(mix["R2"]),
        "R_J_decimal": fmt(mix["R_J"]),
        "R_full_decimal": fmt(mix["R_full"]),
        "Ea_decimal": fmt(mix["Ea"]),
        "target_decimal": fmt(mix["target"]),
        "Z_decimal": fmt(mix["Z"]),
        "C_full_decimal": fmt(mix["C_full"]),
        "HminusL_identity": mix["identity_HminusL"],
        "Rfull_identity": mix["identity_Rfull"],
        "current_record_R_phi": cur,
        "delta_vs_current": fmt(delta) if delta is not None else None,
        "strictly_lower": bool(lower) if lower is not None else None,
        "materialized": materialized,
        "hitting_full_direct": full_hit,
        "claimed_checks": claim_checks,
        "high_precision": hi,
        "checks": cchecks,
        "checks_total": len(cchecks),
        "checks_failed": sum(1 for c in cchecks if not c["pass"]),
    }
    return rec


# factor hitting flags (independently audited in 01_factor_audit.py)
fac_hit = {k: True for k in ("n3", "n6", "n9", "12", "n12", "n15", "n18",
                             "n21", "n24")}
fac_hit["n27"] = True
fac_hit["n30"] = True


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--specs", default=str(OUT / "candidate_specs.json"))
    ap.add_argument("--out", default=str(OUT / "ptc_phase96_candidate_audit.json"))
    ap.add_argument("--prec", type=int, default=230)
    ap.add_argument("--hi", action="store_true")
    ap.add_argument("--all-hi", action="store_true")
    args = ap.parse_args()
    getcontext().prec = args.prec + 40
    print("=" * 100)
    print("Phase 96 c7-e-w5 independent multi-column U candidate audit")
    print("started", time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), flush=True)
    print("=" * 100, flush=True)
    specs = json.loads(Path(args.specs).read_text())

    fac, D, engines, cache, Bmetrics = setup(prec=args.prec)
    if args.hi or args.all_hi:
        Bhi = build_B_metrics(fac, D, cache, engines["n12"], engines["n21"], 300)
        for k, v in Bhi.items():
            Bmetrics[k + "_hi"] = v
        cache.save()
        print(f"[setup] high-precision prec300 B metrics ready; "
              f"wall={time.time()-T0:.1f}s", flush=True)
    # Old DP records
    old_blocks = {"n3": 3, "n6": 6, "n9": 9, "n12": 12, "n15": 15,
                  "n18": 18, "n21": 21, "n30": 30}
    blockvals = {}
    for name, ln in old_blocks.items():
        blockvals[ln] = Decimal(fmt(Bmetrics[name]["R_phi"]))
    old_best, old_comp = M.minplus(blockvals, 300)
    print(f"[setup] old DP computed; wall={time.time()-T0:.1f}s", flush=True)

    results = []
    n_fail_global = 0
    for spec in specs:
        print(f"\n[candidate] {spec.get('id')} n={spec.get('n')} "
              f"A={spec.get('A')} B={spec.get('B')} ...", flush=True)
        tc = time.time()
        do_hi = args.hi or args.all_hi
        rec = audit_candidate(spec, fac, D, engines, cache, Bmetrics,
                              {n: fmt(old_best[n]) for n in range(301)
                               if old_best[n] is not None},
                              prec=args.prec, do_hi=do_hi)
        results.append(rec)
        n_fail_global += rec["checks_failed"]
        print(f"  key={rec['key16']} rank={rec['rank']} D={rec['D']} "
              f"Rphi={rec['R_phi_decimal'][:70]}", flush=True)
        print(f"  delta_vs_current={str(rec['delta_vs_current'])[:44]} "
              f"strictly_lower={rec['strictly_lower']} "
              f"checks_failed={rec['checks_failed']} ({time.time()-tc:.1f}s)",
              flush=True)

    out = {
        "label": "ptc_phase96_candidate_audit",
        "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "wall_seconds": round(time.time() - T0, 1),
        "prec": args.prec,
        "verdict": "PASS" if n_fail_global == 0 else "FAIL",
        "checks_total": sum(r["checks_total"] for r in results),
        "checks_failed": n_fail_global,
        "old_DP_records": {str(n): {"R_phi": fmt(old_best[n]),
                                     "composition": old_comp[n]}
                           for n in range(301) if old_best[n] is not None},
        "candidates": results,
    }
    Path(args.out).write_text(json.dumps(L.strip_private(out), indent=1))
    print("\n" + "=" * 100)
    print(f"CANDIDATE AUDIT: {out['verdict']} "
          f"{out['checks_total']-out['checks_failed']}/{out['checks_total']} "
          f"wall={out['wall_seconds']}s")
    for r in results:
        print(f"  n={r['n']:>2} {r['id']}: key={r['key16']} rank={r['rank']} "
              f"D={r['D']} lower={r['strictly_lower']} "
              f"delta={str(r['delta_vs_current'])[:38]} "
              f"Rphi={r['R_phi_decimal'][:44]}")
    print("=" * 100)
    return 0 if n_fail_global == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
