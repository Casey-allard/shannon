#!/usr/bin/env python3
"""Phase 93 c7-e-w5: poll peer outputs for factor candidates that imply an
n27 improvement:
  * 18-column rank-6 matrices (n18 factor candidates): n27 = n18' (+) n9;
  * 9-column rank-3 matrices (n9 factor candidates): n27 = n18 (+) n9'.
For each distinct RREF: rank/pivots, exact exhaustive factor hitting, D via
MITM splits, D validity, float trie; if the factor R_phi is strictly lower
than its audited baseline (float screen 1e-9), build the derived n27 =
blockdiag(factor', other baseline factor), build its Cartesian D27, run full
float trie, and direct Decimal120 trie; classify vs the n27 baseline record.
Any derived strictly-lower n27 RREF is saved as
outputs/ptc_phase93_derived_n27_<key>.json for the deep audit script.
"""
from __future__ import annotations

import hashlib
import json
import re
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "outputs"
MEMBERS = ROOT.parent
POD = MEMBERS.parent
sys.path.insert(0, str(HERE))
import audit_lib as L  # noqa: E402
import p93_lib as P93  # noqa: E402
import numpy as np  # noqa: E402

PEERS = ["c7-e-w1", "c7-e-w2", "c7-e-w3", "c7-pod-e"]


def mat_of(x, ncols):
    if not (isinstance(x, list) and len(x) >= 1 and all(isinstance(r, list) for r in x)):
        return None
    if 1 <= len(x) <= 14 and all(len(r) == ncols for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            return [[int(v) for v in r] for r in x]
    if len(x) == ncols and 1 <= len(x[0]) <= 14 and all(len(r) == len(x[0]) for r in x):
        if all(isinstance(v, int) and not isinstance(v, bool) and 0 <= v <= 6
               for r in x for v in r):
            r = len(x[0])
            return [[int(x[c][j]) for c in range(ncols)] for j in range(r)]
    return None


def walk(x, path, found18, found9):
    if isinstance(x, dict):
        for k, v in x.items():
            for ncols, acc in ((18, found18), (9, found9)):
                m = None
                if isinstance(v, list):
                    m = mat_of(v, ncols)
                elif isinstance(v, str) and v.lstrip().startswith("[["):
                    try:
                        mv = json.loads(v)
                    except Exception:
                        mv = None
                    if isinstance(mv, list):
                        m = mat_of(mv, ncols)
                if m is not None:
                    acc.append((path + "." + str(k), m))
        for k, v in x.items():
            walk(v, f"{path}.{k}" if path else str(k), found18, found9)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            walk(v, f"{path}.{i}" if path else str(i), found18, found9)


def scan_peer_matrices():
    found18, found9 = [], []
    files = []
    for who in PEERS:
        d = MEMBERS / who
        if not d.exists():
            continue
        for p in sorted(d.rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or p.name == ".DS_Store":
                continue
            if p.suffix not in (".json", ".md", ".log", ".txt", ".out", ".jsonl"):
                continue
            rel = str(p.relative_to(POD))
            files.append(rel)
            if p.suffix == ".json":
                try:
                    obj = json.loads(p.read_text())
                except Exception:
                    continue
                f18, f9 = [], []
                walk(obj, "", f18, f9)
                found18 += [{"who": who, "file": rel, "locator": loc, "K": K}
                            for loc, K in f18]
                found9 += [{"who": who, "file": rel, "locator": loc, "K": K}
                           for loc, K in f9]
                continue
            if p.suffix == ".jsonl":
                try:
                    objs = [json.loads(ln) for ln in p.read_text().splitlines() if ln.strip()]
                except Exception:
                    continue
                for j, obj in enumerate(objs):
                    f18, f9 = [], []
                    walk(obj, f"line{j}", f18, f9)
                    found18 += [{"who": who, "file": rel, "locator": loc, "K": K}
                                for loc, K in f18]
                    found9 += [{"who": who, "file": rel, "locator": loc, "K": K}
                               for loc, K in f9]
                continue
            try:
                txt = p.read_text(errors="replace")
            except Exception:
                continue
            for m in re.finditer(r"\[\[\s*-?[0-9][0-9,\s\[\]]*\]\]", txt):
                try:
                    v = json.loads(m.group(0))
                except Exception:
                    continue
                for ncols, acc in ((18, found18), (9, found9)):
                    mm = mat_of(v, ncols)
                    if mm is not None:
                        acc.append({"who": who, "file": rel,
                                    "locator": f"text_regex@{m.start()}", "K": mm})
    return files, found18, found9


def audit_factor_cand(K, ncols, baseline_dec, base_r, other_r, other_dec_other,
                      other_K_rref, other_D, other_piv, factor_name):
    """Audit rank-r factor candidate and (if lower) derived n27 code."""
    K = [[int(v) % L.P for v in r] for r in K]
    R, piv = L.rref_mod7(K)
    rtarget = 6 if ncols == 18 else 3
    rec = {"ncols": ncols, "K_rref": R, "rank": len(R), "pivots": piv,
           "is_rref": R == K, "candidate_eligible": len(R) == rtarget}
    if len(R) != rtarget:
        return rec, None
    h = L.hitting_brute(R)
    rec["hitting"] = {k: h[k] for k in ("bad_nonzero", "nonzero_words",
                                        "total_words", "hitting_ok")}
    rec["hitting_ok"] = h["hitting_ok"]
    Ds = {}
    splits = [9, 8, 10] if ncols == 18 else [4, 5, 3]
    for sp in splits:
        Ds[sp] = L.build_D_mitm(R, split_left=sp)
    D = Ds[splits[0]]
    rec["D_size_mitm"] = {str(k): int(len(v)) for k, v in Ds.items()}
    rec["D_splits_set_equal"] = all(L.D_sets_equal(D, v) for v in Ds.values())
    rec["D"] = int(len(D))
    rec["D_digest_lex"] = L.D_digest_lex(D)
    rec["D_valid"] = L.D_valid(R, D)
    tf = L.trie_float(D)
    rec["float"] = {k: float(v) for k, v in tf.items()}
    rec["delta_float_vs_baseline_factor"] = tf["R_phi"] - base_r
    rec["strictly_lower_factor_float"] = bool(tf["R_phi"] < base_r - 1e-9)
    derived = None
    if rec["strictly_lower_factor_float"] and rec.get("hitting_ok"):
        # Decimal120 factor audit
        td = L.trie_decimal(D, prec=120)
        rec["decimal120_R_phi"] = L.dec_to_str(td["R_phi"])
        rec["decimal120_R2"] = L.dec_to_str(td["R2"])
        r_float = tf["R_phi"]
        # build derived n27 = blockdiag(factor, other)
        if ncols == 18:
            K27 = L.blockdiag([R, other_K_rref])
            exp_piv = list(piv) + [18 + p for p in other_piv]
            D27a, D27b = D, other_D
        else:
            K27 = L.blockdiag([other_K_rref, R])
            exp_piv = list(other_piv) + [18 + p for p in piv]
            D27a, D27b = other_D, D
        R27, piv27 = L.rref_mod7(K27)
        drec = {"derived_from": factor_name,
                "factor_RREF_key": hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16],
                "K_rref": K27, "is_rref": R27 == K27, "rank": len(R27),
                "pivots": piv27, "expected_pivots": exp_piv,
                "D": int(len(D27a) * len(D27b)),
                "hitting": "factor theorem: both factor blocks fully hitting -> derived n27 fully hitting",
                "factor_hitting_ok": bool(h["hitting_ok"])}
        D27 = np.empty((len(D27a) * len(D27b), 27), dtype=np.int8)
        D27[:, :18] = np.repeat(D27a, len(D27b), axis=0)
        D27[:, 18:] = np.tile(D27b, (len(D27a), 1))
        K27n = np.array(K27, dtype=np.int64)
        drec["D_syndrome_zero"] = bool(np.all((D27.astype(np.int64) @ K27n.T) % L.P == 0))
        drec["D_in_box"] = bool(np.all((D27 >= -1) & (D27 <= 1)))
        drec["D_digest_lex"] = L.D_digest_lex(D27)
        drec["D_weight_hist"] = L.weight_hist(D27)
        tfd = L.trie_float(D27)
        drec["float"] = {k: float(v) for k, v in tfd.items()}
        tdd = L.trie_decimal(D27, prec=120)
        drec["decimal120_R_phi"] = L.dec_to_str(tdd["R_phi"])
        drec["decimal120_R2"] = L.dec_to_str(tdd["R2"])
        drec["decimal_relation"] = ("STRICTLY_LOWER" if tdd["R_phi"] < baseline_dec
                                    else ("exact_tie_baseline"
                                          if abs(tdd["R_phi"] - baseline_dec) < Decimal(10) ** (-110)
                                          else "higher"))
        # cross-check additive prediction factor dec + other dec (other at 180 -> use Decimal)
        drec["additive_prediction_factor_dec120_plus_other_dec180"] = L.dec_to_str(
            td["R_phi"] + other_dec_other["R_phi"])
        drec["additive_vs_direct_residual"] = L.dec_to_str(
            abs(tdd["R_phi"] - (td["R_phi"] + other_dec_other["R_phi"])))
        drec["matrix_sha16_rref"] = hashlib.sha256(json.dumps(R27).encode()).hexdigest()[:16]
        drec["saved_file"] = None
        if drec["decimal_relation"] == "STRICTLY_LOWER":
            fn = OUT / f"ptc_phase93_derived_n27_{drec['matrix_sha16_rref']}.json"
            fn.write_text(json.dumps({"K": K27, "K_rref": R27, "pivots": piv27,
                                      "D": drec["D"], "derived_from": factor_name,
                                      "factor_K_rref": R,
                                      "decimal120_R_phi": drec["decimal120_R_phi"],
                                      "decimal120_R2": drec["decimal120_R2"]}, indent=1))
            drec["saved_file"] = str(fn.relative_to(ROOT))
        derived = drec
    return rec, derived


def main():
    getcontext().prec = 200
    tag = time.strftime("%H%M%S")
    t0 = time.time()
    base = json.loads((OUT / "ptc_phase93_baseline_audit.json").read_text())
    base_dec = Decimal(base["baseline"]["additive_decimal180"]["R_phi"])
    base_f = float(base["baseline"]["trie_float"]["R_phi"]) if "trie_float" in base["baseline"] else float(base["baseline"]["float_trie"]["R_phi"])
    fac = json.loads((OUT / "ptc_phase93_factor_decimals.json").read_text())
    n18b = {k: Decimal(v) for k, v in fac["n18"]["decimal180"].items()}
    n9b = {k: Decimal(v) for k, v in fac["n9"]["decimal180"].items()}
    K18 = P93.K18_D2069_ROWS
    K9 = P93.K9_KORDER_ROWS
    D18 = L.build_D_mitm(K18, split_left=9)
    D9 = L.build_D_mitm(K9, split_left=4)
    r18f = float(n18b["R_phi"])
    r9f = float(n9b["R_phi"])
    # baseline factor RREF keys
    k18key = hashlib.sha256(json.dumps(K18).encode()).hexdigest()[:16]
    k9key = hashlib.sha256(json.dumps(K9).encode()).hexdigest()[:16]
    files, found18, found9 = scan_peer_matrices()
    print(f"factor poll {tag}: {len(files)} peer text/json files, "
          f"{len(found18)} 18-col occurrences, {len(found9)} 9-col occurrences", flush=True)
    out = {"label": "ptc_phase93_factor_candidates_audit", "tag": tag,
           "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "peer_files": files, "n_18col_occurrences": len(found18),
           "n_9col_occurrences": len(found9)}
    for ncols, found, base_key, base_f, base_dec_f, other_K, other_piv, other_D, other_dec_other, rtarget in [
        (18, found18, k18key, r18f, float(n18b["R_phi"]), K9, [0, 2, 4], D9, n9b, 6),
        (9, found9, k9key, r9f, float(n9b["R_phi"]), K18, [0, 1, 2, 3, 5, 9], D18, n18b, 3),
    ]:
        groups = {}
        for item in found:
            R, piv = L.rref_mod7(item["K"])
            key = hashlib.sha256(json.dumps(R).encode()).hexdigest()[:16]
            g = groups.setdefault(key, {"key": key, "K_rref": R, "rank": len(R),
                                        "pivots": piv, "prov": []})
            g["prov"].append({"who": item["who"], "file": item["file"],
                              "locator": item["locator"]})
        print(f"ncols={ncols}: {len(groups)} distinct RREFs, ranks "
              f"{sorted(set(g['rank'] for g in groups.values()))}", flush=True)
        items, derived_all = [], {}
        n_lower_factor = 0
        for key, g in groups.items():
            R = g["K_rref"]
            if g["rank"] != rtarget:
                items.append({"matrix_sha16_rref": key, "rank": g["rank"],
                              "pivots": g["pivots"], "candidate_eligible": False,
                              "n_prov": len(g["prov"]), "prov": g["prov"][:4]})
                continue
            if key == base_key:
                rec = {"candidate_eligible": True, "rank": rtarget, "pivots": g["pivots"],
                       "K_rref": R, "same_as_baseline_factor": True,
                       "float": {"R_phi": base_f}, "D": int(len(
                           D18 if ncols == 18 else D9)),
                       "D_valid": {"all_valid": True},
                       "hitting_ok": True,
                       "delta_float_vs_baseline_factor": 0.0,
                       "strictly_lower_factor_float": False}
                derived = None
                print(f"  n{ncols} baseline RREF found ({key})", flush=True)
            else:
                if ncols == 18:
                    rec, derived = audit_factor_cand(R, 18, base_dec,
                                                     base_f, None, n9b, K9, D9,
                                                     [0, 2, 4], "n18")
                else:
                    rec, derived = audit_factor_cand(R, 9, base_dec,
                                                     base_f, None, n18b, K18, D18,
                                                     [0, 1, 2, 3, 5, 9], "n9")
                if rec.get("strictly_lower_factor_float"):
                    n_lower_factor += 1
                print(f"  n{ncols} cand {key}: piv={g['pivots']} D={rec.get('D')} "
                      f"floatR={rec.get('float',{}).get('R_phi')!r} "
                      f"delta={rec.get('delta_float_vs_baseline_factor')!r} "
                      f"lower_factor={rec.get('strictly_lower_factor_float')} "
                      f"derived={derived.get('decimal_relation') if derived else None}",
                      flush=True)
            it = {"matrix_sha16_rref": key, "rank": rtarget, "pivots": g["pivots"],
                  "candidate_eligible": True, "n_prov": len(g["prov"]),
                  "prov": g["prov"][:5],
                  "same_as_baseline_factor": key == base_key,
                  "D": rec.get("D"),
                  "hitting_ok": rec.get("hitting_ok"),
                  "D_valid": (rec.get("D_valid") or {}).get("all_valid"),
                  "float_R_phi": (rec.get("float") or {}).get("R_phi"),
                  "delta_float_vs_baseline_factor": rec.get("delta_float_vs_baseline_factor"),
                  "strictly_lower_factor_float": rec.get("strictly_lower_factor_float"),
                  "decimal120_R_phi": rec.get("decimal120_R_phi"),
                  "derived_relation": derived.get("decimal_relation") if derived else None,
                  "derived_key": derived.get("matrix_sha16_rref") if derived else None}
            items.append(it)
            if derived:
                derived_all[key] = derived
        items.sort(key=lambda e: (e.get("float_R_phi") is None, e.get("float_R_phi")))
        out[f"n{ncols}_distinct_rrefs"] = len(groups)
        out[f"n{ncols}_strictly_lower_factor_float"] = n_lower_factor
        out[f"n{ncols}_inventory"] = items
        out[f"n{ncols}_derived_n27"] = derived_all
        for it in items[:8]:
            print("   ", it.get("matrix_sha16_rref"), "rank", it["rank"], "piv", it["pivots"],
                  "D", it.get("D"), "floatR", it.get("float_R_phi"),
                  "dbase", it.get("delta_float_vs_baseline_factor"),
                  "lower", it.get("strictly_lower_factor_float"),
                  "derived", it.get("derived_relation"), flush=True)
    out["wall_seconds"] = round(time.time() - t0, 1)
    (OUT / "ptc_phase93_factor_candidates_audit.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    (OUT / f"ptc_phase93_factor_poll_{tag}.json").write_text(
        json.dumps(L.strip_private(out), indent=1))
    print(f"factor poll done wall {out['wall_seconds']}s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
