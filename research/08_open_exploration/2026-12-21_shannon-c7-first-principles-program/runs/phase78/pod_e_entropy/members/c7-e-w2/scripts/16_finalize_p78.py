#!/usr/bin/env python3
"""16_finalize_p78.py -- aggregate all wave results, exact audits, validations
and write outputs/final_summary.json, submission.json and README.md.
No claim of global optimality; R_phi record holds unless exact audit finds a
strict Decimal160 improvement."""
from __future__ import annotations
import ast, glob, json, re, sys, time
from pathlib import Path
HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M

def load(fn):
    p = Path(fn)
    if not p.is_absolute(): p = OUT / fn
    if not p.exists(): return None
    with open(p) as f: return json.load(f)

def add_counts(dst, src):
    for k, v in (src or {}).items():
        if isinstance(v, (int, float)): dst[k] = dst.get(k, 0) + v

STRUCT_LOGS = ["anneal1.log", "colsa1.log", "g_anneal1.log", "g_colord1.log", "g_colord2.log",
               "g_colord_peer.log", "g_anneal_peer.log", "colsa_peer.log", "g_anneal3.log", "g_colord3.log"]
ORDER_LOGS = ["o_ils.log", "o_evo.log", "o_wide.log", "o_ils2.log", "o_wide_peer.log"]

def main():
    base_v = load("01_baseline_verification.json")
    base_val = load("01_validation_baseline_D7721.json")
    tie_val = load("02_validation_own_tie_K9.json")
    peer_val = load("02_validation_peer_R2better.json")
    exact = load("exact_audit.json")
    ws = load("worker_summary.json")
    order_aud = load("order_neighborhood_audit_D7721.json")
    order_aud_peer = load("order_neighborhood_audit_peerR2.json")
    single = load("single_sweep_results.json")
    poll = load("peer_poll/poll_status.json")

    struct = {}; order = {}; specials = {}
    for fn in STRUCT_LOGS:
        p = OUT / "logs" / fn
        if not p.exists(): continue
        txt = p.read_text(errors="ignore")
        ms = re.findall(r"counts (\{[^{}]*\})", txt)
        if ms:
            try: add_counts(struct, ast.literal_eval(ms[-1]))
            except Exception: pass
    for fn in ORDER_LOGS:
        p = OUT / "logs" / fn
        if not p.exists(): continue
        txt = p.read_text(errors="ignore")
        ms = re.findall(r"counts (\{[^{}]*\})", txt)
        got = False
        if ms:
            try:
                c = ast.literal_eval(ms[-1]); add_counts(order, c); got = True
            except Exception: pass
        if not got:
            me = re.findall(r"evals (\d+)", txt)
            if me: order["order_evals"] = order.get("order_evals", 0) + int(me[-1])
    # specials from JSON summaries
    for fn in sorted(glob.glob(str(OUT / "sweep13_*.json"))):
        with open(fn) as f: o = json.load(f)
        add_counts(specials.setdefault("sweep13", {}), o.get("counts"))
    for fn in sorted(glob.glob(str(OUT / "colfull_*.json"))):
        if "colfull_shard_" in fn: continue
        with open(fn) as f: o = json.load(f)
        add_counts(specials.setdefault("colfull09", {}), o.get("counts"))
    for fn in sorted(glob.glob(str(OUT / "colfull_shard_*.json"))):
        with open(fn) as f: o = json.load(f)
        add_counts(specials.setdefault("colfull_shard", {}), o.get("counts"))
    if single is not None:
        add_counts(specials.setdefault("single_sweep08", {}), single.get("counts"))
    # order_evals from state files for order workers (o_*) as cross-check
    order_states = {}
    for fn in ["order_w2_o_evo.json", "order_w2_o_ils.json", "state_ils2_w2_o_ils2.json",
               "state_wide_w2_o_wide.json", "state_wide_w2_o_wide_peer.json"]:
        o = load("states/" + fn)
        if o: add_counts(order_states, o.get("counts"))

    def cnt(sec, *keys):
        return {k: sec.get(k, 0) for k in keys}
    counts_summary = {
        "structural_workers_10": struct,
        "order_only_workers": order,
        "order_only_states_crosscheck": order_states,
        "exact_sweep13_shear_single": specials.get("sweep13", {}),
        "colfull09": specials.get("colfull09", {}),
        "colfull_shard": specials.get("colfull_shard", {}),
        "single_sweep08_partial": specials.get("single_sweep08", {}),
        "peer_poll": {"n_exact_evaluated": (poll or {}).get("n_exact_evaluated"),
                      "evals": (poll or {}).get("evals"), "best_peer_R_phi": (poll or {}).get("best_peer_R_phi")},
        "order_audit_neighbours": {"D7721": (order_aud or {}).get("n_neighbours"),
                                   "peerR2": (order_aud_peer or {}).get("n_neighbours")},
    }
    # exact audit classification
    groups = (exact or {}).get("groups", [])
    cls = {}
    for g in groups:
        cls[g["status"]] = cls.get(g["status"], 0) + 1
    strict = [g for g in groups if g["status"] == "STRICT_RPHI_LOWER"]
    r2low = [g for g in groups if g["status"] == "RPHI_TIE_R2_LOWER"]
    ties = [g for g in groups if g["status"] == "EXACT_TIE_RPHI_R2"]
    r2high = [g for g in groups if g["status"] == "RPHI_TIE_R2_HIGHER"]
    worse = [g for g in groups if g["status"] == "WORSE_RPHI"]
    best_strict = strict[0] if strict else None
    # colfull shard coverage
    cov = {}
    for fn in sorted(glob.glob(str(OUT / "colfull_shard_*.json"))):
        with open(fn) as f: o = json.load(f)
        for col, d in o.get("coverage", {}).items():
            c = cov.setdefault(col, {"tested": 0, "total": d["total"], "complete": False, "shards": []})
            c["tested"] += d["tested"]; c["shards"].append({"tag": o["tag"], "shard": d["shard"],
                                                              "tested": d["tested"], "shard_total": d["shard_total"],
                                                              "complete_shard": d["complete_shard"]})
    for fn in sorted(glob.glob(str(OUT / "colfull_w2_cf_*.json"))):
        with open(fn) as f: o = json.load(f)
        for col, d in o.get("coverage", {}).items():
            c = cov.setdefault(col, {"tested": 0, "total": d["total"], "complete": False, "shards": []})
            c["tested"] += d["tested"]; c["shards"].append({"tag": o["tag"], "shard": "0/1",
                                                              "tested": d["tested"], "shard_total": d["total"],
                                                              "complete_shard": d["complete"]})
    for col, c in cov.items():
        c["complete"] = bool(c["tested"] >= c["total"])
        c["tested_unique_estimate"] = min(c["tested"], c["total"])
    # write final_summary
    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p78-w2", "phase": 78, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "baseline_verification": {"verify_38_checks_pass": base_v.get("n_pass"), "verify_n_checks": base_v.get("n_checks"),
                                  "verify_all_pass": base_v.get("all_pass"),
                                  "validator_31_checks_pass": base_val.get("n_pass"), "validator_n_checks": base_val.get("n_checks"),
                                  "validator_all_pass": base_val.get("all_pass")},
        "record_holds": len(strict) == 0,
        "n_strict_Rphi_improvements": len(strict),
        "best_strict_improvement": best_strict,
        "exact_audit": {"precision": (exact or {}).get("precision"), "n_near_records": (exact or {}).get("n_near_records"),
                        "n_unique_D": (exact or {}).get("n_unique_D"), "class_counts": cls,
                        "n_strict": len(strict), "n_exact_Rphi_R2_ties": len(ties),
                        "n_Rphi_tie_R2_lower": len(r2low), "n_Rphi_tie_R2_higher": len(r2high), "n_worse": len(worse),
                        "baseline_R_phi_dec70": (exact or {}).get("baseline_R_phi_dec70"),
                        "baseline_R2_dec70": (exact or {}).get("baseline_R2_dec70"),
                        "r2_lower_groups": [{"D_key": g["D_key"], "floats": g["floats"], "records": g["records"],
                                              "delta_R2_dec": g["delta_R2_dec"], "R2_dec70": g["R2_dec70"],
                                              "pivots": g["pivots"], "srcs": g["srcs"]} for g in r2low]},
        "tie_validations": {"own_tie_K9": {"all_pass": (tie_val or {}).get("all_pass"), "n_pass": (tie_val or {}).get("n_pass"),
                                            "n_checks": (tie_val or {}).get("n_checks"),
                                            "note": "float R_phi .9468978101681191 is summation-order only; Decimal160 exact tie with baseline in R_phi and R2; different D set"},
                              "peer_R2better_order": {"all_pass": (peer_val or {}).get("all_pass"), "n_pass": (peer_val or {}).get("n_pass"),
                                                       "n_checks": (peer_val or {}).get("n_checks"),
                                                       "R_phi": (peer_val or {}).get("R_phi"), "R2": (peer_val or {}).get("R2"),
                                                       "R_J": (peer_val or {}).get("R_J"), "R_full": (peer_val or {}).get("R_full"),
                                                       "D": (peer_val or {}).get("D"), "pivots": (peer_val or {}).get("pivots"),
                                                       "note": "peer pod_s_spectral w2 alternate order; R_phi exact tie, R2 lower by .000356448986880877, R_J higher .0015883446; not an R_phi record"}},
        "order_audits": {"D7721_wide820_improving": (order_aud or {}).get("improving_count"),
                          "D7721_strict_local_optimum_1e-13": (order_aud or {}).get("strict_local_optimum_wide_1e-13"),
                          "peerR2_wide820_improving": (order_aud_peer or {}).get("improving_count")},
        "colfull_w2_coverage": cov,
        "counts": counts_summary,
        "corridor": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 (unchanged)",
        "caveats": ["finite stochastic search under heavy shared-machine load; not a global optimality or all-n proof",
                    "R_phi remains positive .9468978101681209; no R_phi <= 0",
                    "many different D sets are exact ties in R_phi and R2 at Decimal160 precision; float ~1e-15 differences are summation-order noise, not records",
                    "colfull remains partial for large columns (0,20,1,14,19,...); small columns 12,4,9,15,8,13,7,10,2,18 complete if shards finished"],
    }
    with open(OUT / "final_summary.json", "w") as f: json.dump(summary, f, indent=1)
    # submission.json
    sub = {
        "member": "c7-pod-e/p78-w2", "phase": 78, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3", "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": "completed finite deep structural/order/gauge search + independent exact validation; no strict R_phi improvement found; NOT a global-optimality/all-n proof; corridor unchanged",
        "baseline_verified": {
            "label": "CURRENT n21 D7721 RREF (PHASE78_BRIEF): R_phi .9468978101681209, rank7, pivots [0,1,2,3,4,7,11], bad0/823542",
            "verification_file": "outputs/01_baseline_verification.json", "checks": "38/38 PASS",
            "validation_file": "outputs/01_validation_baseline_D7721.json", "validation_checks": "31/31 PASS",
            "D": 7721, "hitting_bad": 0, "R_phi": 0.9468978101681209, "R2": 0.6035790071966929,
            "R_J": 0.4161688672918826, "R_full": -0.46817531913866617,
            "decimal80_R_phi": "0.9468978101681192084840799038566473868923996867782800273216202237524624",
            "decimal80_R2": "0.6035790071966915026059550303387601813681540874876171683895709524225976"},
        "record_holds": len(strict) == 0,
        "best": {
            "record_R_phi": 0.9468978101681209, "record_file": "outputs/00_baseline_D7721.json",
            "note": "No strict improvement over D7721 in R_phi found by any worker/wave/peer. The float-best '.9468978101681191' seen in queue/history is an EXACT Decimal160 tie of R_phi and R2 (different D set, same |D|=7721 and weight histogram); not a new record.",
            "own_tie_code_K9": {"file": "outputs/00_tie_best_overall.json", "validation": "outputs/02_validation_own_tie_K9.json",
                                 "validation_checks": "31/31 PASS", "float_R_phi": 0.9468978101681191,
                                 "exact_R_phi_dec70": (exact or {}).get("baseline_R_phi_dec70"),
                                 "exact_R2_dec70": (exact or {}).get("baseline_R2_dec70"),
                                 "delta_vs_baseline": "0 at Decimal160 (tie); independent D set"},
            "peer_R2_better_order": {"file": "outputs/00_peer_order_candidate_R2.json",
                                      "validation": "outputs/02_validation_peer_R2better.json", "validation_checks": "31/31 PASS",
                                      "source": "peer pod_s_spectral w2_order_edits alternate order (pivots [0,1,2,3,4,7,9])",
                                      "R_phi": (peer_val or {}).get("R_phi"), "R2": (peer_val or {}).get("R2"),
                                      "R2_delta_vs_baseline": "-0.000356448986880877",
                                      "R_J": (peer_val or {}).get("R_J"), "R_full": (peer_val or {}).get("R_full"),
                                      "D": (peer_val or {}).get("D"), "pivots": (peer_val or {}).get("pivots"),
                                      "status": "R_phi exact tie (not a record); secondary R2 genuinely lower; R_J higher tradeoff"}},
        "exact_audit": summary["exact_audit"],
        "order_audits": summary["order_audits"],
        "colfull_w2_coverage": cov,
        "counts": counts_summary,
        "deliverables": ["README.md", "submission.json", "scripts/", "outputs/"],
        "caveats": summary["caveats"],
    }
    with open(MEMBER / "submission.json", "w") as f: json.dump(sub, f, indent=1)
    # README
    rows = "\n".join("[" + ", ".join(str(int(x)) for x in r) + "]" for r in M.ORDERED_BASELINE.tolist())
    cov_md = "\n".join(f"| {col} | {min(c['tested'], c['total'])} | {c['total']} | {'yes' if c['complete'] else 'no'} |" for col, c in sorted(cov.items(), key=lambda kv: int(kv[0])))
    readme = f"""# c7-pod-e/p78-w2 -- Phase 78 independent deep structural/order/gauge search from D7721

**Member:** `c7-pod-e/p78-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase78/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed finite multi-wave structural column-SAX/colfull/single-entry+shear exact sweep/random-gauge lifts/anneal/evolution/order search and independent exact validation. NOT a global-optimality/all-n proof; corridor unchanged.

## Headline

- **D7721 baseline independently verified exactly:** `01_baseline_verification.json` **38/38 PASS** and `01_validation_baseline_D7721.json` **31/31 PASS**: rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542**, `D = 7721`, `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
- **NO strict improvement over D7721 `R_phi = 0.9468978101681209` was found. Record holds. No `R_phi <= 0`.**
- **Exact Decimal160 audit** of all near-baseline records (`outputs/exact_audit.json`): {len(groups)} distinct kernel D sets (all `|D|=7721`, same weight histogram) across {summary['exact_audit']['n_near_records']} near-baseline records. Classification: **strict R_phi lower = {len(strict)}**, **exact R_phi+R2 ties = {len(ties)}**, **R_phi tie + R2 lower = {len(r2low)}**, R_phi tie + R2 higher = {len(r2high)}, worse = {len(worse)}. The float `.9468978101681191` appearing as "best" in queues is **summation-order noise** (baseline `.9468978101681209`); Decimal160 shows exact equality to all 155 printed digits for the tie codes.
- **Own wave1 structural tie code K9** (`outputs/00_tie_best_overall.json`; found by `anneal1`/also by peer colfull; one-entry change row4 col9 5->2): independently validated **31/31 PASS** (`02_validation_own_tie_K9.json`). Different D set from baseline (2069 common, 11304 symmetric difference), same `|D|=7721`, same weight histogram, **exact Decimal160 tie in R_phi and R2** — not an R_phi record.
- **Peer alternate-order candidate (pod_s_spectral w2) independently validated 31/31 PASS** (`02_validation_peer_R2better.json`; `outputs/00_peer_order_candidate_R2.json`, pivots [0,1,2,3,4,7,9]): `R_phi = 0.9468978101681209` **exact tie**, `R2 = 0.6032225582098114` **lower by 0.000356448986880877** (genuine secondary R2 improvement), `R_J = 0.4177572119258315` higher by .0015883 (tradeoff), `R_full = -0.46817531913866617` same, `D = 7721`, bad 0. Not an R_phi record.
- **Wide order-neighborhood audit**: 820 neighbours (210 swaps + 420 insertions + 190 reversals) around D7721 identity order — **0 improving** under 1e-13; around peer R2 candidate — **0 improving**. Both strict local optima under the wide 820-neighbourhood.
- Note on peer w3's `03_shear.json`: its `all_checks_ok=False` D-transport bug produced spurious low values (e.g. shear [0,2,1] reported D 6341/R_phi .9098); our independent exact evaluation gives true D 7885/R_phi 1.004479 (worse). No genuine lower from those candidates.

## Exact record rows (D7721 baseline, unchanged record)

```
{rows}
```

| quantity | value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,7,11]` |
| hitting | staged 0; independent brute 0 / 823542 |
| D | 7721 |
| `R_phi` | `0.9468978101681209` (Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624`) |
| `R2` | `0.6035790071966929` (Decimal80 `0.6035790071966915026059550303387601813681540874876171683895709524225976`) |
| `R_J` / `R_full` | `0.4161688672918826` / `-0.46817531913866617` |
| Z / E_a / target / C_full | `7.832192218161073` / `7.4952505068511135` / `4.4136727443008965` / `0.019341592981391726` |

## Search executed (3 waves; all finite, checkpointed under `outputs/states/`, `outputs/queue/`, `outputs/history/`)

- **Wave1 (200 s, 15 workers)**: order ILS/evo (02_order_mix), wide order audit + ILS2 (13_deep_order on D7721), random-gauge colorder SA x2 and random-gauge wide-polish anneal with big kicks (03_search_p78g), colsa + anneal (03_search_p77), single-entry+shear sweep (08), colfull exhaustive for small cols (12,4,9,15,8,13,7 complete; 10 partial) and partial big cols 1/14/19, peer poll (372 peer matrices exact-evaluated).
- **Wave2 (140 s, 12 workers)**: exact shear sweep shards, exact single-entry sweep, colfull shards for cols 0/20, colfull for 10/2/18, and random-gauge colorder/anneal/colsa + wide order seeded from the peer R2-better alternate-order candidate.
- **Wave3 (120 s, 10 workers)**: completion of exact shear/single sweeps, colfull completion for cols 2,18 and remainder of 10, plus two continuation gauge/anneal workers from D7721.
- **Collector / exact audit**: `07_collect_best.py` (float best only; K9 tie), `12_exact_audit.py` at Decimal160 (distinguishes ties from strict improvements), `15_order_neighborhood_audit_p78.py`.

### Counts (aggregated from logs/states/JSON summaries; see `outputs/final_summary.json`)
- Structural workers (10 logs; proposals/feasible_evals/order_evals/chains/etc.): `{json.dumps(struct)}`
- Order-only workers: `{json.dumps(order)}` (state cross-check `{json.dumps(order_states)}`)
- Exact shear/single sweep (sweep13): `{json.dumps(specials.get('sweep13', {}))}`
- Colfull (09): `{json.dumps(specials.get('colfull09', {}))}`
- Colfull shards (14): `{json.dumps(specials.get('colfull_shard', {}))}`
- Single sweep 08 (partial, wave1): `{json.dumps(specials.get('single_sweep08', {}))}`
- Peer poll: `{json.dumps(counts_summary['peer_poll'])}`

### Colfull coverage (our w2 shards; only cols with a shard/summary present)

| col | tested | total | complete |
|---|---:|---:|---|
{cov_md}

Large columns 1, 14, 19 remain partial (~310/33613 each); cols 0,20 partial; cols 3,5,6,11,16,17 not exhausted. Cols 12,4,9,15,8,13,7,10,2,18 are complete subject to shard completion in `final_summary.json` (col10 tested count 403 includes 12 duplicate evals across overlapping runs; unique coverage is 391).

## Reproduction

```bash
cd runs/phase78/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p77.py                    # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_baseline_D7721.json --out outputs/01_validation_baseline_D7721.json --allow-equal --expected-d 7721   # 31/31 PASS
bash scripts/40_run_wave1_p78.sh 200
bash scripts/41_run_wave2_p78.sh 140
bash scripts/42_run_wave3_p78.sh 120
$PY -B -W error scripts/07_collect_best.py --filter 0.9470
$PY -B -W error scripts/12_exact_audit.py --prec 160
$PY -B -W error scripts/16_finalize_p78.py
```

## Caveats

- Finite stochastic search under heavy shared-machine load (load average ~50); no global optimality or all-n claim.
- `R_phi` remains positive (`0.9468978101681209`); no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
- Multiple structurally distinct D sets are exact ties in R_phi/R2 at Decimal160; float64 comparison at ~1e-13/1e-15 is summation-order noise and must not be reported as a record.
- Peer w3's apparent shear improvements were due to its own failed D-transport check (`all_checks_ok=False`); independent exact evaluation refutes them.
- R2-better alternate order is a peer (pod_s w2) candidate, independently validated here; R_J is worse (higher), so not Pareto-dominating in all metrics and not an R_phi record.
"""
    (MEMBER / "README.md").write_text(readme)
    print("FINAL record_holds", len(strict) == 0, "groups", len(groups), "cls", cls)
    print("counts struct", struct)
    print("counts order", order)
    print("specials", {k: v for k, v in specials.items()})
    print("wrote", OUT / "final_summary.json", MEMBER / "submission.json", MEMBER / "README.md")
    return 0

if __name__ == "__main__":
    sys.exit(main())
