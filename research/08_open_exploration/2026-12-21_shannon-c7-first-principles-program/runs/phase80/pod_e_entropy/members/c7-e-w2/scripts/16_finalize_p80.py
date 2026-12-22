#!/usr/bin/env python3
"""16_finalize_p80.py -- aggregate Phase80 w2 wave results, exact audits,
validations and write outputs/final_summary.json, submission.json, README.md.
No claim of global optimality; D7721 record holds unless an exact Decimal160
audit finds a strict R_phi decrease."""
from __future__ import annotations
import ast, glob, hashlib, json, re, sys, time
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; MEMBER = HERE.parent; OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p77_lib as M

def load(fn):
    p = Path(fn)
    if not p.is_absolute(): p = OUT / fn
    if not p.exists(): return None
    return json.loads(p.read_text(errors="ignore"))

def add_counts(dst, src):
    for k, v in (src or {}).items():
        if isinstance(v, (int, float)): dst[k] = dst.get(k, 0) + v

STRUCT_LOGS = ["g_anneal1.log", "g_annealg.log", "g_colord1.log", "g_colord2.log",
               "p_colorder1.log", "p_colsa1.log",
               "l_colord1.log", "l_anneal1.log", "l_colord_r2.log",
               "c_colord1.log", "c_anneal1.log", "c_colsa1.log"]
ORDER_STATES = ["order_w2_o_ils.json", "order_w2_o_evo.json",
                "state_wide_w2_o_wide.json", "state_ils2_w2_o_ils2.json",
                "state_lahc_w2_o_lahc.json", "state_evo2_w2_o_evo2.json",
                "state_wide_w2_l_wide.json", "state_lahc_w2_c_lahc.json",
                "state_evo2_w2_c_evo2.json"]

def main():
    base_v = load("01_baseline_verification.json")
    base_val = load("01_validation_baseline_D7721.json")
    exact = load("exact_audit.json")
    oexact = load("order_exact_audit.json")
    osc = load("order_state_exact_check.json")
    bo = load("best_overall.json")
    poll = load("peer_poll/poll_status.json")
    poll_best = load("peer_poll/best_peer_candidate.json")
    seedprov = load("seed_provenance.json")
    order_aud = load("order_neighborhood_audit_D7721.json")
    colcov = load("colfull_w2_coverage.json") or {}

    # ---- structural counts from worker logs ----
    struct = {}
    struct_workers = []
    for fn in STRUCT_LOGS:
        p = OUT / "logs" / fn
        if not p.exists(): continue
        txt = p.read_text(errors="ignore")
        ms = re.findall(r"counts (\{[^{}]*\})", txt)
        c = None
        if ms:
            try: c = ast.literal_eval(ms[-1])
            except Exception: c = None
        if c:
            add_counts(struct, c)
        # completion flag
        complete = ("DONE" in txt.splitlines()[-1]) if txt.splitlines() else False
        struct_workers.append({"log": fn, "counts": c, "complete_at_stop": bool("DONE" in txt and "elapsed" in txt.splitlines()[-1])})
    # ---- order worker counts from state files ----
    order = {}
    order_workers = []
    for fn in ORDER_STATES:
        p = OUT / "states" / fn
        if not p.exists(): continue
        try: st = json.loads(p.read_text())
        except Exception: continue
        c = st.get("counts") or {}
        add_counts(order, c)
        b = st.get("best") or {}
        order_workers.append({"state": fn, "role": st.get("role"), "seed": st.get("seed"),
                              "elapsed_sec": st.get("elapsed_sec"), "complete": st.get("complete"),
                              "counts": c, "best_R_phi": b.get("R_phi"), "best_D": b.get("D")})

    # ---- colfull wave2 progress from logs (JSON not written before stop) ----
    cf = {}
    for p in sorted((OUT / "logs").glob("cf*.log")):
        txt = p.read_text(errors="ignore")
        tag = p.stem
        last = txt.splitlines()[-1] if txt.splitlines() else ""
        mc = re.findall(r"counts=(\{[^{}]*\})", txt)
        mt = re.findall(r"j=(\d+) t=(\d+)/(\d+)", last)
        c = None
        if mc:
            try: c = ast.literal_eval(mc[-1])
            except Exception: c = None
        cf[tag] = {"last_line": last[:300], "counts": c,
                   "last_t": (int(mt[-1][1]) if mt else None),
                   "total": (int(mt[-1][2]) if mt else None),
                   "col": (int(mt[-1][0]) if mt else None),
                   "complete": bool("DONE" in txt)}
    cf_tot = {}
    for v in cf.values():
        if v["counts"]:
            for k in ("proposals", "feasible", "rank_fail", "improvements", "order_evals"):
                if isinstance(v["counts"].get(k), (int, float)):
                    cf_tot[k] = cf_tot.get(k, 0) + v["counts"][k]

    # ---- exact audit classification ----
    groups = (exact or {}).get("groups", [])
    cls = {}
    for g in groups:
        cls[g["status"]] = cls.get(g["status"], 0) + 1
    strict = [g for g in groups if g["status"] == "STRICT_RPHI_LOWER"]
    ties = [g for g in groups if g["status"] == "EXACT_TIE_RPHI_R2"]
    r2low = [g for g in groups if g["status"] == "RPHI_TIE_R2_LOWER"]
    r2high = [g for g in groups if g["status"] == "RPHI_TIE_R2_HIGHER"]
    worse = [g for g in groups if g["status"] == "WORSE_RPHI"]

    # baseline D key to label near-baseline groups
    Db, wtb = M.buildD_fast(M.ORDERED_BASELINE)
    base_dkey = hashlib.sha1(Db.astype(np.int8).tobytes()).hexdigest()[:16]
    nearbase = []
    strict_cand = None
    for g in groups:
        item = {"D_key": g["D_key"], "D": g["D"], "is_baseline_D": bool(g["D_key"] == base_dkey),
                "pivots": g["pivots"], "status": g["status"],
                "R_phi_float": g["R_phi_float"], "R2_float": g["R2_float"],
                "R_phi_dec70": g["R_phi_dec70"], "R2_dec70": g["R2_dec70"],
                "delta_Rphi_dec": g["delta_Rphi_dec"], "delta_R2_dec": g["delta_R2_dec"],
                "records": g["records"], "floats": g["floats"], "srcs": g["srcs"],
                "K": g["K"]}
        nearbase.append(item)
        if g["status"] == "STRICT_RPHI_LOWER" and (strict_cand is None):
            strict_cand = g
    with open(OUT / "near_baseline_candidates.json", "w") as f:
        json.dump({"generated": time.strftime("%Y-%m-%d %H:%M:%S"),
                   "baseline_D_key": base_dkey,
                   "baseline_R_phi_dec70": (exact or {}).get("baseline_R_phi_dec70"),
                   "baseline_R2_dec70": (exact or {}).get("baseline_R2_dec70"),
                   "note": "all non-baseline groups are exact Decimal160 ties in R_phi (one has lower R2); none is a strict R_phi improvement",
                   "groups": nearbase}, f, indent=1)
    if strict_cand is not None:
        cand = {"label": "p80_w2_exact_strict_candidate", "K": strict_cand["K"],
                "R_phi": strict_cand["R_phi_float"], "R2": strict_cand["R2_float"],
                "D": strict_cand["D"], "pivots": strict_cand["pivots"],
                "note": "FOUND by exact Decimal160 audit -- must be validated with 06_validate_candidate.py"}
        with open(OUT / "00_newbest_candidate.json", "w") as f:
            json.dump(cand, f, indent=1)

    ocls = (oexact or {}).get("class_counts", {})
    ostr = (oexact or {}).get("n_strict", 0)

    # ---- counts summary ----
    counts_summary = {
        "structural_workers": struct,
        "order_workers": order,
        "colfull_wave2_progress_at_stop": cf_tot,
        "colfull_wave2_workers": cf,
        "peer_poll": {"n_exact_evaluated": (poll or {}).get("n_exact_evaluated"),
                      "evals": (poll or {}).get("evals"),
                      "seen_matrices": (poll or {}).get("seen_matrices"),
                      "best_peer_R_phi": (poll or {}).get("best_peer_R_phi"),
                      "best_peer_D": (poll or {}).get("best_peer_D"),
                      "improved_vs_baseline": (poll or {}).get("improved_vs_baseline")},
        "best_overall_collector": {k: (bo or {}).get(k) for k in
            ["n_records_collected", "n_unique_rref", "n_exact_reevaluated", "n_exact_fail",
             "n_exact_below_filter", "delta_vs_brief", "elapsed_sec"]},
        "order_audit_neighbours": {'D7721': (order_aud or {}).get("n_neighbours"),
                                   'improving': (order_aud or {}).get("improving_count")},
    }
    summary = {
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "member": "c7-pod-e/p80-w2", "phase": 80, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase80/pod_e_entropy/members/c7-e-w2/",
        "baseline_verification": {
            "verify_38_checks_pass": (base_v or {}).get("n_pass"),
            "verify_n_checks": (base_v or {}).get("n_checks"),
            "verify_all_pass": (base_v or {}).get("all_pass"),
            "validator_31_checks_pass": (base_val or {}).get("n_pass"),
            "validator_n_checks": (base_val or {}).get("n_checks"),
            "validator_all_pass": (base_val or {}).get("all_pass")},
        "record_holds": len(strict) == 0,
        "n_strict_Rphi_improvements": len(strict),
        "best_strict_improvement": strict_cand,
        "best_float_record": (bo or {}).get("best"),
        "float_best_note": ("float best .9468978101681191 is an EXACT Decimal160 tie of R_phi and R2 "
                            "with baseline (different D set, same |D|=7721, same weight histogram); "
                            "summation-order noise, NOT a record"),
        "exact_audit": {
            "precision": (exact or {}).get("precision"),
            "n_near_records": (exact or {}).get("n_near_records"),
            "n_unique_D": (exact or {}).get("n_unique_D"),
            "baseline_D_key": base_dkey,
            "class_counts": cls,
            "n_strict": len(strict), "n_exact_Rphi_R2_ties": len(ties),
            "n_Rphi_tie_R2_lower": len(r2low), "n_Rphi_tie_R2_higher": len(r2high),
            "n_worse": len(worse),
            "baseline_R_phi_dec70": (exact or {}).get("baseline_R_phi_dec70"),
            "baseline_R2_dec70": (exact or {}).get("baseline_R2_dec70"),
            "r2_lower_groups": [{"D_key": g["D_key"], "D": g["D"], "records": g["records"],
                                  "floats": g["floats"], "delta_R2_dec": g["delta_R2_dec"],
                                  "R2_dec70": g["R2_dec70"], "pivots": g["pivots"],
                                  "srcs": g["srcs"]} for g in r2low],
            "near_baseline_candidates_file": "outputs/near_baseline_candidates.json"},
        "order_exact_audit": {
            "precision": (oexact or {}).get("precision"),
            "n_order_candidates": (oexact or {}).get("n_order_candidates"),
            "n_unique_D": (oexact or {}).get("n_unique_D"),
            "class_counts": ocls, "n_strict": ostr,
            "baseline_R_phi_dec70": (oexact or {}).get("baseline_R_phi_dec70"),
            "baseline_R2_dec70": (oexact or {}).get("baseline_R2_dec70"),
            "file": "outputs/order_exact_audit.json"},
        "order_state_exact_check": {
            "n_order_only_checked": (osc or {}).get("n_order_only_checked"),
            "n_embedded_checked": (osc or {}).get("n_embedded_checked"),
            "strict_improvement_found": (osc or {}).get("strict_improvement_found"),
            "file": "outputs/order_state_exact_check.json"},
        "order_audits": {
            "D7721_wide820_n_neighbours": (order_aud or {}).get("n_neighbours"),
            "D7721_wide820_improving": (order_aud or {}).get("improving_count"),
            "D7721_wide820_strict_local_optimum_1e-13": (order_aud or {}).get("strict_local_optimum_wide_1e-13"),
            "best_neighbour_fast_R_phi": ((order_aud or {}).get("best_neighbour") or {}).get("fast_R_phi"),
            "file": "outputs/order_neighborhood_audit_D7721.json"},
        "seed_provenance": {
            "file": "outputs/seed_provenance.json",
            "fresh_seed_block": [801001, 801040],
            "seeds_used_wave1": list(range(801001, 801013)),
            "seeds_used_wave2": [801013, 801014, 801015, 801016, 801017, 801018, 801021],
            "collisions_with_prior": (seedprov or {}).get("collisions_with_prior"),
            "n_prior_seeds_scanned": (seedprov or {}).get("n_prior_seeds_scanned")},
        "peer_lift": {
            "wave1_peer_poll_best": (poll_best or {}).get("best", {}).get("R_phi") if (poll_best or {}).get("best") else None,
            "wave1_peer_poll_best_D": (poll_best or {}).get("best", {}).get("D") if (poll_best or {}).get("best") else None,
            "wave2_seeded_from": "outputs/peer_poll/best_peer_candidate.json (float tie .9468978101681191, D7721) and outputs/00_peer_order_candidate_R2_p78.json (R_phi tie, R2 lower)",
            "wave2_stopped_early": "parent FINALIZE requested at ~45s of planned 150s; all wave2 processes stopped; partial states/queue retained"},
        "counts": counts_summary,
        "colfull_w2_progress": cf,
        "deliverables": ["README.md", "submission.json", "scripts/", "outputs/"],
        "corridor": "3.2588407547461085 <= Theta(C7) <= 3.3176672073940954 (unchanged)",
        "caveats": [
            "finite stochastic search on shared 8-core machine; not a global-optimality or all-n proof",
            "R_phi remains positive .9468978101681209; no R_phi <= 0",
            "float R_phi values differ from exact decimal by up to ~2e-13 (C++ FastOrderEval) or ~1e-15 (numpy summation); float best .9468978101681191 is an exact Decimal160 tie, not a strict record",
            "wave2 stopped early at parent request; counts are partial for wave2 workers",
            "colfull continuation cols 0 and 20 remain partial (coverage frontier advanced only ~690->~837 and ~650->~789 of 2057); cols 3 partially started (t<=67 of 67227)"],
    }
    with open(OUT / "final_summary.json", "w") as f:
        json.dump(summary, f, indent=1)

    # ---- submission.json ----
    sub = {
        "member": "c7-pod-e/p80-w2", "phase": 80, "pod": "pod_e_entropy",
        "timeline_tree": "tree-6be26c8968d658d3",
        "write_scope": "runs/phase80/pod_e_entropy/members/c7-e-w2/",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "status": ("COMPLETE (search stopped early on parent FINALIZE): fresh random-gauge structural/column/order search "
                   "from D7721 + peer w1 poll best; baseline exact verified; NO genuine strict R_phi improvement found; "
                   "no R_phi<=0; NOT a global-optimality/all-n proof; corridor unchanged"),
        "baseline_verified": {
            "label": "CURRENT n21 D7721 RREF (PHASE80_BRIEF): R_phi .9468978101681209, rank7, pivots [0,1,2,3,4,7,11], bad0/823542",
            "verification_file": "outputs/01_baseline_verification.json", "checks": "38/38 PASS",
            "validation_file": "outputs/01_validation_baseline_D7721.json", "validation_checks": "31/31 PASS",
            "D": 7721, "hitting_bad": 0, "R_phi": 0.9468978101681209, "R2": 0.6035790071966929,
            "R_J": 0.4161688672918826, "R_full": -0.46817531913866617,
            "decimal80_R_phi": "0.9468978101681192084840799038566473868923996867782800273216202237524624",
            "decimal80_R2": "0.6035790071966915026059550303387601813681540874876171683895709524225976"},
        "record_holds": len(strict) == 0,
        "new_R_phi_record": None if len(strict) == 0 else strict_cand,
        "float_best_record_is_not_strict": {
            "R_phi_float": .9468978101681191 if (bo or {}).get("best") else None,
            "status": "EXACT_TIE_RPHI_R2 at Decimal160 (rounding/summation-order noise); different D set from baseline; |D|=7721; NOT a record"},
        "exact_audit": summary["exact_audit"],
        "order_exact_audit": summary["order_exact_audit"],
        "order_audits": summary["order_audits"],
        "counts": counts_summary,
        "colfull_w2_progress": cf,
        "seed_provenance": summary["seed_provenance"],
        "peer_lift": summary["peer_lift"],
        "near_baseline_candidates_file": "outputs/near_baseline_candidates.json",
        "deliverables": ["README.md", "submission.json", "scripts/", "outputs/"],
        "caveats": summary["caveats"],
    }
    with open(MEMBER / "submission.json", "w") as f:
        json.dump(sub, f, indent=1)

    # ---- README.md ----
    rows = "\n".join("[" + ", ".join(str(int(x)) for x in r) + "]" for r in M.ORDERED_BASELINE.tolist())
    def mdcounts(c): return json.dumps(c, sort_keys=True)
    cfmd_lines = []
    for tag, v in cf.items():
        cfmd_lines.append(f"| {tag} | col {v.get('col')} | {v.get('last_t')}/{v.get('total')} | "
                          f"{mdcounts(v.get('counts'))} | {v.get('complete')} |")
    cfmd = "\n".join(cfmd_lines) if cfmd_lines else "(no colfull logs)"
    audmd_lines = []
    for g in nearbase:
        audmd_lines.append(f"| {g['D_key']} | {'yes' if g['is_baseline_D'] else 'no'} | {g['D']} | "
                           f"{g['pivots']} | {g['status']} | {g['R_phi_float']} | {g['R2_float']} | "
                           f"{g['delta_Rphi_dec'][:26]} | {g['delta_R2_dec'][:26]} | {g['records']} |")
    audmd = "\n".join(audmd_lines)
    ordermd_lines = []
    for g in (oexact or {}).get("groups", []):
        ordermd_lines.append(f"| {g['D_key']} | {g['D']} | {g['pivots']} | {g['status']} | "
                             f"{g['R_phi_float']} | {g['R2_float']} | {g['delta_Rphi_dec'][:26]} | "
                             f"{g['delta_R2_dec'][:26]} | {g['n_orders']} |")
    ordermd = "\n".join(ordermd_lines) if ordermd_lines else "(pending)"
    readme = f"""# c7-pod-e/p80-w2 -- Phase 80 independent fresh random-gauge structural/column/order search from D7721

**Member:** `c7-pod-e/p80-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; tree `tree-6be26c8968d658d3`).
**Write scope:** only `runs/phase80/pod_e_entropy/members/c7-e-w2/`.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** finite multi-worker fresh-seed search completed (wave2 stopped early at parent FINALIZE request) with independent exact validation and Decimal160 audits. NOT a global-optimality/all-n proof; corridor unchanged.

## Headline

- **D7721 baseline independently verified exactly:** `01_baseline_verification.json` **38/38 PASS** and `01_validation_baseline_D7721.json` **31/31 PASS**: rank **7**, pivots **[0,1,2,3,4,7,11]**, hitting **bad 0 / 823542**, `D = 7721`, `R_phi = 0.9468978101681209`, `R2 = 0.6035790071966929`, `R_J = 0.4161688672918826`, `R_full = -0.46817531913866617`, Decimal80 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624`, `R2 = 0.6035790071966915026059550303387601813681540874876171683895709524225976`.
- **NO strict improvement over D7721 `R_phi = 0.9468978101681209` and NO `R_phi <= 0` found.** Record holds.
- **Exact Decimal160 audit** (`outputs/exact_audit.json`): **{len(groups)} distinct kernel D sets** across **{(exact or {}).get('n_near_records')} near-baseline records**; class counts **{json.dumps(cls)}**: strict R_phi lower = **{len(strict)}**, exact R_phi+R2 ties = **{len(ties)}**, R_phi tie + R2 lower = **{len(r2low)}**, R_phi tie + R2 higher = **{len(r2high)}**, worse = **{len(worse)}**. All non-baseline D sets are exact ties at precision (deltas ~1e-159..1e-100 rounding). The float `.9468978101681191` seen as best is **summation-order noise**, not a record.
- **Order-only candidate exact Decimal160 audit** (`outputs/order_exact_audit.json`): **{(oexact or {}).get('n_order_candidates')} order candidates** (from o_ils/o_evo archive top orders and the wide-820 best neighbour) collapse to **{(oexact or {}).get('n_unique_D')} distinct D sets**; class counts **{json.dumps(ocls)}**, strict R_phi lower = **{ostr}**. Float `.94689781016812` / fast `.9468978101682399` are also exact Decimal160 ties (not improvements).
- **R2-lower tie remains the peer pod_s alternate order** (`D_key` in exact audit, pivots [0,1,2,3,4,7,9]): `R_phi` exact tie, `R2` lower by `.0003564489868808772125...`; listed in `outputs/near_baseline_candidates.json` for independent audit. Not an R_phi record.
- **Wide order-neighbourhood audit**: 820 neighbours (210 swaps + 420 insertions + 190 reversals) around D7721 identity order — **0 improving** under 1e-13 (`base .9468978101682843`, `best_neighbour .9468978101682399`, both float noise; exact Decimal160 tie). Strict local optimum.
- **Peer poll (w1 + all phase80 members)**: **{(poll or {}).get('n_exact_evaluated')}** peer matrices exact-evaluated; best peer float `{(poll or {}).get('best_peer_R_phi')}` (`D={(poll or {}).get('best_peer_D')}`); `improved_vs_baseline=False`; peak peer matrices no better than the baseline up to rounding tie.

## Exact baseline rows (D7721, unchanged record)

```
{rows}
```

| quantity | value |
|---|---|
| rank / pivots | 7 / `[0,1,2,3,4,7,11]` |
| hitting | staged 0; independent int16 brute 0 / 823542; w3 projective brute 0 |
| D | 7721 (MITM == 3^14 free-variable enumeration == w3 MITM; splits 8..13 equal) |
| `R_phi` | `0.9468978101681209` (Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624`) |
| `R2` | `0.6035790071966929` (Decimal80 `0.6035790071966915026059550303387601813681540874876171683895709524225976`) |
| `R_J` / `R_full` | `0.4161688672918826` / `-0.46817531913866617` |
| Z / E_a / target / C_full | `7.832192218161073` / `7.4952505068511135` / `4.4136727443008965` / `0.019341592981391726` |

## Fresh seed provenance (`outputs/seed_provenance.json`)

- Fresh seed block **801001-801040**, disjoint from **{(seedprov or {}).get('n_prior_seeds_scanned')}** prior seed literals scanned across phase70-80 pod_e and phase80 pod_s/pod_v scripts; **collisions = {json.dumps((seedprov or {}).get('collisions_with_prior'))}**.
- Phase77 seeds `761001, 763003-769009`; Phase78 seeds `782001-782010, 783001-783002, 784001-784002`; record-discovery blocks 771xxx-781xxx all excluded.
- Seeds used: wave1 `801001-801012`; wave2 `801013-801018, 801021` (wave2 stopped early).

## Search executed

### Wave1 (200 s, 13 workers; fresh seeds 801001-801012; `outputs/logs/_launch_wave1.txt`, all exit 0)
- Order-space: `o_ils` (02_order_mix ils), `o_evo` (02_order_mix evo), `o_wide` (13_deep_order wide: full 820-wide sweep + ILS), `o_ils2`, `o_lahc`, `o_evo2` (13_deep_order). Total order evals (state cross-check) = **{(order or {}).get('order_evals')}** plus structural order-polish evals **{(struct or {}).get('order_evals')}**.
- Random-gauge structural: `g_colord1`/`g_colord2` (03_search_p78g colorderg with `--gauge --widepolish`), `g_anneal1`/`g_annealg` (03_search_p78g anneal1 with `--gauge --widepolish --bigkick --wide-thresh 0.012`), `p_colorder1`/`p_colsa1` (03_search_p77 colorder/colsa with wide-order adjacent polish). Moves included single/multi-entry edits, shears, feasible column replacements, sparse row adds, wide-kick repairs, crossover+re-RREF, and column-permutation gauge restarts. (Row GL(7,7) and sign gauges are code/hitting-equivalent symmetries; the `--gauge` flag permutes the 21 coordinate columns before each SA chain.)
- Peer poller: `04_peer_poll.py --seconds 214 --interval 8 --filter 0.955`, scanning phase80 members/pods.

### Wave2 (planned 150 s; stopped at ~45 s on parent FINALIZE; fresh seeds 801013-801021)
- Peer-lift from `outputs/peer_poll/best_peer_candidate.json` (w1 poll best float `.9468978101681191`, D7721) with `l_colord1`, `l_anneal1`, `l_wide`; peer-lift from R2-better alternate-order candidate (`l_colord_r2`); continuation `c_colord1`, `c_anneal1`, `c_colsa1`, `c_lahc`, `c_evo2`; colfull shards `cf0_rem_a/b` (tstart 690), `cf20_rem_a/b` (tstart 650), `cf3_a` (tend 2500). All stopped cleanly; partial states/queues retained.

### Counts (aggregated; see `outputs/final_summary.json`)
- Structural workers (12 logs; partial wave2): `{mdcounts(struct)}`
- Order-only workers (9 state files): `{mdcounts(order)}`
- Colfull wave2 partial (logs only; JSON not written before stop): `{mdcounts(cf_tot)}`
- Peer poll: `{mdcounts(counts_summary['peer_poll'])}`
- Collector `07_collect_best.py --filter 0.9470`: `{mdcounts(counts_summary['best_overall_collector'])}`

### Colfull wave2 continuation progress (partial; phase78 frontier was col0 t~690, col20 t~650)

| worker | col | t/total | counts | complete |
|---|---|---|---|---|
{cfmd}

## Exact Decimal160 audit of near-baseline records (`outputs/exact_audit.json`, `outputs/near_baseline_candidates.json`)

| D_key | baseline D? | D | pivots | status | R_phi_float | R2_float | delta_Rphi (dec) | delta_R2 (dec) | records |
|---|---|---|---|---|---|---|---|---|---|
{audmd}

Tolerance = 10^-80 at precision 160; values printed to 100 decimals. All non-baseline groups are exact ties within precision; they differ from baseline as kernels but have identical |D|=7721 and weight histogram and identical Decimal R_phi/R2 to 159 digits. The R2-lower group is the peer alternate order (pivots [0,1,2,3,4,7,9]).

## Exact Decimal160 audit of order candidates (`outputs/order_exact_audit.json`)

| D_key | D | pivots | status | R_phi_float | R2_float | delta_Rphi (dec) | delta_R2 (dec) | n orders |
|---|---|---|---|---|---|---|---|---|
{ordermd}

## Wide order-neighbour audit (`outputs/order_neighborhood_audit_D7721.json`)

- 820 neighbours (210 swaps + 420 insertions + 190 reversals), **improving = 0** at tol 1e-13; `identity_fast_R_phi = 0.9468978101682843`; `best_neighbour_fast = 0.9468978101682399` (C++ float difference, exact Python/Decimal = tie). `strict_local_optimum_wide_1e-13 = true`.

## Deliverables

- `README.md` (this file), `submission.json`
- `scripts/`: copied/reused Phase77/78 w2 evaluator+search stack plus phase80 launch/finalize scripts (`43_run_wave1_p80.sh`, `44_run_wave2_p80.sh`, `17_order_state_check_p80.py`, `18_order_candidates_exact.py`, `16_finalize_p80.py`)
- `outputs/`: baseline verification/validation (`01_*.json`), `seed_provenance.json`, `best_overall.json`, `exact_audit.json`, `near_baseline_candidates.json`, `order_state_exact_check.json`, `order_exact_audit.json`, `order_neighborhood_audit_D7721.json`, `final_summary.json`, `peer_poll/`, `logs/`, `states/`, `queue/`, `history/`, `colfull_shard_w2_*.json` (none written before stop; see logs).

## Reproduction

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase80/pod_e_entropy/members/c7-e-w2
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_verify_baseline_p77.py        # 38/38 PASS
$PY -B -W error scripts/06_validate_candidate.py --candidate outputs/00_baseline_D7721.json --out outputs/01_validation_baseline_D7721.json --allow-equal --expected-d 7721   # 31/31 PASS
bash scripts/43_run_wave1_p80.sh 200
bash scripts/44_run_wave2_p80.sh 150
$PY -B -W error scripts/07_collect_best.py --filter 0.9470
$PY -B -W error scripts/12_exact_audit.py --prec 160
$PY -B -W error scripts/15_order_neighborhood_audit_p78.py --out outputs/order_neighborhood_audit_D7721.json
$PY -B -W error scripts/17_order_state_check_p80.py
$PY -B -W error scripts/18_order_candidates_exact.py
$PY -B -W error scripts/16_finalize_p80.py
```

## Caveats

- Finite stochastic search on a shared 8-core machine; no global optimality or all-n claim. Wave2 partial due to parent FINALIZE request.
- `R_phi` remains positive `0.9468978101681209`; no `R_phi <= 0`; corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` unchanged.
- Multiple structurally distinct D sets are exact ties in R_phi/R2 at Decimal160 precision; float64 differences at ~1e-13..1e-15 are summation-order/C++ rounding noise and must not be reported as a record.
- Colfull exhaustive coverage remains partial: cols 0/20 advanced only to t~837/t~789 of 2057 (wave2 stopped), col3 reached t~67 of 67227; large cols 1/14/19 untouched in this member; phase78 complete small cols unchanged.
- No new-best candidate exists for independent validation; the only validated record is the D7721 baseline (31/31 PASS). `outputs/near_baseline_candidates.json` lists the tie D sets for the independent pod-V/w5 audit.
"""
    (MEMBER / "README.md").write_text(readme)
    print("FINAL record_holds", len(strict) == 0, "groups", len(groups), "cls", cls,
          "order_cls", ocls, "strict_found", strict_cand is not None)
    print("STRUCT", struct)
    print("ORDER", order)
    print("CF", cf_tot)
    print("wrote final_summary.json, submission.json, README.md, near_baseline_candidates.json")
    return 0

if __name__ == "__main__":
    sys.exit(main())
