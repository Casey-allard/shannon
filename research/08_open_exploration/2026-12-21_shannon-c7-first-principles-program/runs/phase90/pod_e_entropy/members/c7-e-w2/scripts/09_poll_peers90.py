#!/usr/bin/env python3
"""p90-w2: poll all peer outputs under phase90/pod_e_entropy/members for any
n9 candidate RREF/state and independently evaluate it with the w2 library.

Recursively scans every peer JSON (excluding this member's own directory by
default), extracts 3x9 RREF matrices / 9-column canonical states / 9-vector
column-code lists, dedups by RREF key, checks rank3 and hitting bad0/342,
computes D and float R_phi (plus Decimal80 for near-band/lower candidates),
and reports any candidate strictly below the K_ORDER baseline.  Also collects
numeric/string R_phi claims from peer JSON for a sanity min.
"""
from __future__ import annotations
import argparse, json, sys, time
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import n9_lib89 as L

ROOT = HERE.parent            # .../members/c7-e-w2
MEMBERS = ROOT.parent         # .../members
BASE_KEY = tuple(tuple(int(x) for x in r) for r in L.K9)


def is_matrix(v):
    return (isinstance(v, list) and len(v) == 3 and
            all(isinstance(r, list) and len(r) == 9 and
                all(isinstance(x, int) and 0 <= x < 7 for x in r) for r in v))


def is_cols_list(v):
    return (isinstance(v, list) and len(v) == 9 and
            all(isinstance(x, int) and 0 <= x <= 343 for x in v))


def extract(obj, path, out):
    if isinstance(obj, dict):
        for k, v in obj.items():
            lk = str(k).lower()
            if lk in ("rref", "key", "best_key", "best_rref", "k", "rref_key",
                      "best_k", "rref_candidate", "best_rref_key"):
                if is_matrix(v):
                    out["keys"].append((path + "/" + str(k), v))
                elif is_cols_list(v):
                    out["states"].append((path + "/" + str(k), v))
            elif lk in ("state", "best_state", "canonical_state", "cols",
                        "best_cols", "col_codes", "best_cols_canon"):
                if is_cols_list(v) and not is_matrix(v):
                    out["states"].append((path + "/" + str(k), v))
                elif is_matrix(v):
                    out["keys"].append((path + "/" + str(k), v))
            elif (("rphi" in lk.replace("_", "") or "r_phi" in lk)
                  and not any(t in lk for t in ("delta", "diff", "vs", "margin",
                                                "threshold", "count", "record"))
                  and not any(t in path.lower() for t in
                              ("delta", "diff", "vs", "margin", "threshold",
                               "/detail/", "/checks/"))):
                if isinstance(v, (int, float)) and not isinstance(v, bool):
                    out["claims"].append((float(v), path + "/" + str(k)))
                elif isinstance(v, str):
                    try:
                        out["claims"].append((float(v), path + "/" + str(k)))
                    except Exception:
                        pass
            extract(v, path + "/" + str(k), out)
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            extract(v, path + f"/{i}", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE.parent / "outputs" / "09_peer_poll.json"))
    ap.add_argument("--include-self", action="store_true")
    args = ap.parse_args()
    t0 = time.time()
    files = sorted(MEMBERS.rglob("*.json"))
    files = [f for f in files if (args.include_self or str(ROOT) not in str(f))]
    files = [f for f in files if f.stat().st_size < 5_000_000]
    base_eval = L.eval_cols(tuple(int(x) for x in L.canon_state(L.mat_to_cols(L.K9))))
    RB = base_eval["R_phi"]
    extracted = {"keys": [], "states": [], "claims": []}
    n_ok = 0
    for f in files:
        try:
            d = json.loads(f.read_text())
        except Exception:
            continue
        n_ok += 1
        extract(d, f.relative_to(MEMBERS).as_posix(), extracted)

    # Build unique candidate RREF keys
    cands = {}
    n_invalid_state = 0
    for src, m in extracted["keys"]:
        key = tuple(tuple(int(x) % 7 for x in r) for r in m)
        cands.setdefault(key, []).append(src)
    for src, st in extracted["states"]:
        try:
            cols = tuple(int(L.CANON[int(x)]) for x in st)
            key, piv = L.rref_key_from_cols(cols)
            if key is None or len(piv) < 3:
                n_invalid_state += 1
                continue
            cands.setdefault(key, []).append(src)
        except Exception:
            n_invalid_state += 1

    rows = []
    n_rank3 = n_hit_ok = 0
    n_lower = 0
    lower = []
    for key, srcs in cands.items():
        A, piv = L.rref_mod7(key)
        is_rref = [[int(x) for x in r] for r in A] == [list(r) for r in key]
        cols = L.mat_to_cols(key)
        cc = tuple(int(L.CANON[c]) for c in cols)
        bad = L.cols_hit_count(cc)
        rank_ok = len(piv) == 3
        if not rank_ok:
            continue
        n_rank3 += 1
        # hitting condition on possibly non-RREF matrix: direct check on original
        if bad != 0:
            rows.append({"key": [list(r) for r in key], "src": srcs[:3],
                         "rank3": True, "bad": int(bad), "is_rref": is_rref})
            continue
        n_hit_ok += 1
        D, wt = L.D_from_rref(key)
        r = L.trie_stats(D, wt)
        rec = {"key": [list(r) for r in key], "src": srcs[:4], "n_src": len(srcs),
               "rank3": True, "bad": 0, "is_rref": bool(is_rref),
               "R_phi": r["R_phi"], "D": int(r["D_size"]),
               "R2": r["R2"], "R_J": r["R_J"], "R_full": r["R_full"],
               "state": [int(x) for x in cc]}
        if r["R_phi"] < RB - 1e-11:
            n_lower += 1
            dd = L.trie_decimal(D, wt, prec=80)
            db = L.trie_decimal(*L.D_from_rref(BASE_KEY), prec=80)
            rec["R_phi_decimal80"] = L.dec_str(dd["R_phi"], 80)
            rec["delta_vs_baseline_decimal80"] = str(dd["R_phi"] - db["R_phi"])
            lower.append(rec)
        rows.append(rec)
    rows.sort(key=lambda x: x.get("R_phi", 9))
    lower.sort(key=lambda x: x["R_phi"])
    claims = sorted(extracted["claims"])
    claim_lower = [c for c in claims if c[0] < RB - 1e-12]
    out = {
        "label": "p90-w2 independent peer poll",
        "seconds": round(time.time() - t0, 2),
        "peer_files_scanned": len(files),
        "peer_files_parsed": n_ok,
        "raw_keys_seen": len(extracted["keys"]),
        "raw_states_seen": len(extracted["states"]),
        "invalid_states": n_invalid_state,
        "unique_keys": len(cands),
        "rank3_keys": n_rank3,
        "hitting_keys": n_hit_ok,
        "baseline_R_phi": RB,
        "n_strictly_lower": n_lower,
        "lower_candidates": lower[:20],
        "near_band_top10": rows[:10],
        "claims_numeric": len(claims),
        "claims_min": claims[0][0] if claims else None,
        "claims_below_baseline": len(claim_lower),
        "claims_below_baseline_sample": claim_lower[:10],
    }
    Path(args.out).write_text(json.dumps(out, indent=1))
    print(json.dumps({k: v for k, v in out.items() if k not in
                      ("near_band_top10", "lower_candidates", "claims_below_baseline_sample")},
                     indent=1))
    for r in rows[:5]:
        print("TOP", r.get("R_phi"), "D", r.get("D"), r.get("src", [])[:2])
    if lower:
        print("LOWER CANDIDATES FOUND:", len(lower))
        print(json.dumps(lower[:3], indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
