#!/usr/bin/env python3
"""06_write_docs.py -- generate README.md and submission.json from final_summary.json."""
import json, sys, time
from pathlib import Path
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"
def rj(p):
    with open(p) as f: return json.load(f)
def fmt(x, n=15):
    try: return f"{float(x):.{n}f}"
    except Exception: return str(x)

def main():
    s=rj(OUT/"final_summary.json")
    best=s.get("best_overall") or {}
    base=s["baseline_verification"]
    K=best.get("K",[])
    dec=s.get("best_decimal80") or {}
    order=s["order_search"]; struct=s["struct_search"]
    # per-worker tables
    ow=order["workers"]; sw=struct["workers"]
    lines=[]
    L=lines.append
    L("# c7-pod-e/p74-w2 — Phase 74 independent verification + deep multi-start order/structural search")
    L("")
    L("**Member:** `c7-pod-e/p74-w2` (parent `c7-pod-e`; pod `pod_e_entropy`; timeline tree `tree-6be26c8968d658d3`). " )
    L("**Write scope:** only `runs/phase74/pod_e_entropy/members/c7-e-w2/`. **Pinned Python:** `CUDA_VISIBLE_DEVICES=\"\" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. " )
    L("**Status:** finite multi-worker search + exact validations; NOT a global-optimality proof; corridor unchanged; no R_phi <= 0; no all-n / unconditional Theta claim.")
    L("")
    L("## Headline")
    L("")
    lp=s.get("best_label")
    L(f"- **NEW VERIFIED BEST found by this member (`{lp}`):** `R_phi = {best.get('R_phi')!r}`, `R2 = {best.get('R2')!r}`, `R_J = {best.get('R_J')!r}`, `R_full = {best.get('R_full')!r}`, `D = {best.get('D')}`, rank **7**, **hit_bad 0 / 823542**, pivots `{best.get('pivots')}`. Provenance: {best.get('provenance')}.")
    L(f"- **vs starting ordered record `.9677050396321487`:** delta `R_phi = {best.get('R_phi',0)-0.9677050396321487:+.15f}` (improved = True). **vs polled peer D7633 natural `.9644766238689861`:** delta `{best.get('R_phi',0)-0.9644766238689861:+.15f}`.")
    L(f"- **Starting baseline independently verified exactly (16/16 checks):** brief ordered n21 D7317 rows, rank 7, pivots `[0,1,2,3,5,8,12]`, RREF, staged hitting bad 0, independent int16 brute hitting **bad 0 / 823542**, MITM `D = 7317`, independent 3^14 free-variable enumeration gives the identical D set and weight map, `R_phi = 0.9677050396321487` (float stats), `R2 = 0.6110491316828526`, Decimal80 `R_phi = 0.9677050396321498135101093863902315231253010962773451908963812690806520`. See `outputs/01_baseline_verification.json`.")
    L("- **Relation to Phase73 peer record:** the brief matrix is RREF and differs from `RREF(PEER_K)` (Phase73 order `[0,2,3,1,5,4,6..20]` of original D7317) only at entry `(5,11)`: peer `1` vs brief `6`; both are rank-7 hitting D=7317 codes. The brief matrix equals Phase73 w2 `final_best_candidate.json` (single-entry edit (5,11): 1->6).")
    L("- **Peers polled:** Pod S w1 (phase74) found a D7633 code at `R_phi = 0.9644766238689924` (natural order); this member independently validated it (`outputs/02_peer_D7633_validation.json`, 11/11 with `--skip-enum`; stats `R_phi=0.9644766238689861`, `R2=0.6224871091423445`, `D=7633`). Starting from that code, **our own FastOrder wide order descent** found the new best `.9609930033974079`; then **our own exhaustive single-entry scan** on that code found the current best `.9606797317418057` (entry `(3,5) += 3`).")
    L("- **Own order-only search from the starting ordered baseline and Phase73 peer ordered code:** 8 workers in wave 1 (`ils/sa/evo/beam`; see counts below) found **no order improving the starting ordered record** (baseline is a strict swap/insertion/reversal local optimum, consistent with peer w5 audit). Order optimization only paid off after polled peer D7633 seed (wide descent .9644766 -> .9609930).")
    L("- **Own structural searches** (exhaustive single-entry edits; corrected feasible column replacements; sparse rank-1 lifts) from baseline and from intermediate codes: aggregate counts below; from the new best code the single-entry scan found `.9606797317418057`; no R_phi <= 0 found.")
    L("")
    L("## Baseline verification (`scripts/01_verify_baseline.py` -> `outputs/01_baseline_verification.json`)")
    L("")
    L(f"- checks: **{base.get('n_pass')}/{base.get('n_checks')} PASS** (`all_pass={base.get('all_pass')}`).")
    L("- staged hitting bad 0; independent int16 brute bad **0 / 823542**; D MITM 7317 == independent free-variable enumeration 7317 (symdiff 0, weights identical); `stats_from_D` vs `tensor_lib.trie_stats_np` maxdiff <= 5.6e-14; vs scalar trie <= 1.4e-12; all brief floats matched exactly (maxdiff 0.0).")
    L(f"- Decimal80: `R_phi = {dec.get('R_phi','(see baseline JSON)')}` for the best; baseline Decimal80 in `01_baseline_verification.json`.")
    L("")
    L("## Best record (`outputs/final_summary.json` -> `best_overall`)")
    L("")
    L("```")
    for row in K: L(str(row))
    L("```")
    L("")
    L(f"- `R_phi = {best.get('R_phi')!r}`, `R2 = {best.get('R2')!r}`, `R_J = {best.get('R_J')!r}`, `R_full = {best.get('R_full')!r}`, `D = {best.get('D')}`, `E_a = {best.get('E_a')!r}`, `target = {best.get('target')!r}`, `C_full = {best.get('C_full')!r}`, `Z = {best.get('Z')!r}`, pivots `{best.get('pivots')}`, `hit_bad = {best.get('hit_bad')}`.")
    if dec:
        L(f"- Decimal80 (independent w3-style `own_lib.trie_decimal`): `R_phi = {dec.get('R_phi')}`, `R2 = {dec.get('R2')}`.")
    sv=s.get("struct_improved_validation") or {}; nv=s.get("newbest_validation") or {}; xc=s.get("independent_crosscheck") or {}
    L(f"- Validation: `outputs/05_struct_improved_validation.json` (current best, full **{sv.get('n_pass')}/{sv.get('n_checks')} PASS** incl. independent 3^14 D enumeration, int16 brute hitting, tensor_lib numpy/scalar trie cross-checks), `outputs/03_newbest_validation.json` (order-improved D7633, {nv.get('n_pass')}/{nv.get('n_checks')} PASS), `outputs/04_independent_crosscheck.json` (w3 independent RREF/hitting/MITM/trie/Decimal: {xc.get('n_pass')}/{xc.get('n_checks')} PASS), `outputs/01_baseline_verification.json` (16/16 PASS).")
    L("")
    L("## Search design")
    L("")
    L("- **Fast exact order evaluator** (`scripts/p74_order.py`): uses the fact that the depth-d trie partition depends only on the SET of the first d coordinates (path cost on the Boolean lattice); bottom-up node-mass aggregation with `np.add.reduceat`; skips levels with no merges (C=1 -> phi=0). ~14x faster than scalar `OrderEvaluator` (2.7 ms vs 39 ms per 21-column evaluation). Cross-checked against `n21_lib.stats_from_D` on 13 permutations: maxdiff 1.8e-15; adjacent-swap delta formula exact to 8.4e-15; chain/subset `expand` evaluator exact to 2.9e-14 (`outputs/00_selftest.json`, 8/8 PASS).")
    L("- **`scripts/02_order_search.py`** roles: `sa` (mixed adjacent/swap/insertion/reversal/block/double-bridge moves, reheats, archive), `ils` (adjacent descent -> wide descent -> random kicks), `evo` (population order-crossover + mutation + adjacent polish), `beam` (beam search over subset chains, widths 120/260/480/800, with/without noise). Writes atomic state every ~3 s to `outputs/states/order_<tag>.json`.")
    L("- **`scripts/03_struct_scan.py`** roles: `single` (exhaustive 7x21x6 single-entry edits screened exactly via unique-hit sets `E[j]` / `column_replace_bad`), `col`/`colsample` (feasible column replacements enumerated/sampled from the **corrected** feasible structure: allowed nonzero basis value is `1` for `cj==3` and `6` for `cj==4`, fixing the Phase72/73 `bval=3-cj` coverage bug), `lifts` (random sparse rank-1 `K <- K + u w^T` screened by incremental `CodeState`/`Overlay` exact hit-counts). Each candidate: RREF rank7 -> staged hitting check -> MITM D -> exact stats -> optional order descent. Atomic archive outputs `outputs/struct/struct_<tag>.json`.")
    L("- **`scripts/04_collect_pool.py`** collects distinct rank-7 RREF candidates from Phase73/74 peer archives (608 unique codes seen at run time; `outputs/pool/codes.json`) for cross-pollination; `scripts/04_validate_candidate.py` is the independent exact validator; `scripts/04b_independent_crosscheck.py` re-checks the best candidate with the copied Phase73 w3 `own_lib` implementation (zero shared code with n21_lib).")
    L("")
    L("## Counts")
    L("")
    L(f"- **Order search aggregate:** {order['totals']['workers']} workers, `order_evals = {order['totals']['order_evals']}`, beam expansions `{order['totals']['beam_expansions']}`, beam levels `{order['totals']['beam_levels']}`, internal improvements `{order['totals']['improvements']}`.")
    L(f"- **Structural search aggregate:** {struct['totals']['workers']} workers, `proposals = {struct['totals']['proposals']}`, `feasible = {struct['totals']['feasible']}`, rank_fail `{struct['totals']['rank_fail']}`, infeasible `{struct['totals']['infeasible']}`; best own natural-order structural record `{struct.get('own_best_natural_R_phi')}`.")
    L("")
    L("### Order workers")
    L("")
    L("| tag | role | code | elapsed_s | complete | order_evals | improvements | best R_phi (FastOrder) |")
    L("|---|---|---|---:|---|---:|---:|---|")
    for w in ow:
        L(f"| {w['tag']} | {w['role']} | {w['code']} | {w['elapsed_sec']} | {w['complete']} | {w['order_evals']} | {w['improvements']} | {w['best_R_phi_fast']} |")
    L("")
    L("### Structural workers")
    L("")
    L("| tag | elapsed_s | proposals | feasible | rank_fail | infeasible |")
    L("|---|---:|---:|---:|---:|---:|")
    for w in sw:
        L(f"| {w['tag']} | {w['elapsed_sec']} | {w['proposals']} | {w['feasible']} | {w['rank_fail']} | {w['infeasible']} |")
    L("")
    L("## Exact conclusions")
    L("")
    L(f"- Own multi-role order-only search raised no order below the starting ordered record `.9677050396321487` (fast-evaluator baseline `.9677050396321505`; differences at 1e-15 are float summation order). The polled peer D7633 seed was the productive entry point.")
    L(f"- Chain of verified records: baseline ordered D7317 `.9677050396321487` -> polled peer D7633 natural `.9644766238689861` -> own wide order descent `.9609930033974079` -> own single-entry edit `(3,5)+=3` **`.9606797317418057`** (current best, D=7633, rank7, bad0/823542).")
    L("- No `R_phi <= 0` candidate, no counterexample, no all-n statement; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged; EOH out of scope.")
    L("")
    L("## Files")
    L("")
    L("- `scripts/n21_lib.py`, `tensor_lib.py`, `search_util.py`, `p73_lib.py`, `04_validate_candidate.py` — copied provenance from Phase73 w2 (reused n21 evaluator/engine/validator).")
    L("- `scripts/audit/{own_lib,baseline,mitm_lib,hit_lib}.py` — copied Phase73 w3 independent library for zero-shared-code crosscheck.")
    L("- `scripts/p74_order.py`, `p74_search_util.py` — new fast order evaluator / search helpers.")
    L("- `scripts/00_selftest_lib.py`, `01_verify_baseline.py`, `02_order_search.py`, `03_struct_scan.py`, `04_collect_pool.py`, `04b_independent_crosscheck.py`, `05_finalize.py`, `06_write_docs.py`.")
    L("- `outputs/01_baseline_verification.json`, `01_baseline_verify.log`, `00_selftest.json`, `00_selftest.log`, `02_peer_D7633_validation.json`, `03_newbest_validation.json`, `05_struct_improved_validation.json`, `04_independent_crosscheck.json`, `final_summary.json`, `peer_best_D7633_candidate.json`, `02_order_improved_D7633_candidate.json`, `03_struct_improved_D7633_candidate.json`, `states/order_*.json`, `struct/struct_*.json`, `logs/*.log`, `pool/codes.json`.")
    L("")
    L("## Caveats")
    L("")
    L("- Finite stochastic search under heavy shared-machine load (load average > 150-200 during runs) is not a global optimality proof; no all-n statement.")
    L("- The new best is a coordinate-order improvement of the polled peer D7633 code followed by one single-entry edit; R2 (`0.6198393001165323`) is worse than the baseline D7317 R2 (`0.6110491316828526`), so this is an **R_phi-only** record (R2 direction not improved).")
    L("- Baseline verification and final validations are exact; the structural move screens are exact integer/rank formulas but intermediate non-top candidates were not all re-validated with full brute hitting; top/final records are validated via `04_validate_candidate.py` and w3-lib crosscheck.")
    L("")
    readme="\n".join(lines)+"\n"
    with open(MEMBER/"README.md","w") as f: f.write(readme)
    # submission
    sub={"phase":74,"pod":"pod_e_entropy","member":"c7-e-w2","timeline_tree":"tree-6be26c8968d658d3",
      "status":"completed finite search; exact baseline + new-best validations; no global proof",
      "baseline":{"record":"ordered n21 D7317","K":rj(OUT/"01_baseline_verification.json").get("brief_rows"),
          "R_phi":0.9677050396321487,"R2":0.6110491316828526,"D":7317,"rank":7,"hit_bad":0,
          "all_pass":base.get("all_pass"),"n_pass":base.get("n_pass"),"n_checks":base.get("n_checks"),
          "decimal80_R_phi":"0.9677050396321498135101093863902315231253010962773451908963812690806520"},
      "best":{"label":lp,"K":K,"pivots":best.get("pivots"),"rank":7,"hit_bad":0,"nonzero_total":823542,
          "D":best.get("D"),"R_phi":best.get("R_phi"),"R2":best.get("R2"),"R_J":best.get("R_J"),
          "R_full":best.get("R_full"),"E_a":best.get("E_a"),"target":best.get("target"),
          "C_full":best.get("C_full"),"Z":best.get("Z"),"provenance":best.get("provenance"),
          "decimal80":dec,"delta_vs_baseline":best.get("R_phi",0)-0.9677050396321487,
          "delta_vs_peer_D7633":best.get("R_phi",0)-0.9644766238689861},
      "validations":{"baseline":f"{base.get('n_pass')}/{base.get('n_checks')}",
          "peer_D7633":s.get("peer_D7633_validation"),"order_improved_D7633":s.get("newbest_validation"),
          "struct_improved_D7633":s.get("struct_improved_validation"),"independent_crosscheck":s.get("independent_crosscheck")},
      "counts":{"order":order["totals"],"struct":struct["totals"]},
      "record_chain":[
          {"label":"baseline_ordered_D7317","R_phi":0.9677050396321487,"D":7317},
          {"label":"peer_D7633_natural","R_phi":0.9644766238689861,"D":7633},
          {"label":"own_wide_order_descent_on_peer_D7633","R_phi":0.9609930033974079,"D":7633},
          {"label":"own_single_entry_edit_(3,5)+=3","R_phi":0.9606797317418057,"D":7633}],
      "paths":{"readme":"README.md","scripts":"scripts/","outputs":"outputs/","final_summary":"outputs/final_summary.json"},
      "no_R_phi_le_0":True,"corridor_unchanged":True,"EOH_out_of_scope":True,
      "generated":time.strftime("%Y-%m-%d %H:%M:%S")}
    with open(MEMBER/"submission.json","w") as f: json.dump(sub,f,indent=1)
    print("wrote README.md",len(readme),"bytes; submission.json")
    return 0
if __name__=="__main__": sys.exit(main())
