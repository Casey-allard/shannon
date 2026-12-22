#!/usr/bin/env python3
r"""05_write_docs.py -- generate README.md and submission.json from
outputs/final_summary.json + outputs/04_candidate_validation.json.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
MEMBER = HERE.parent
OUT = MEMBER / "outputs"
sys.path.insert(0, str(HERE))
import p73_lib as P  # noqa: E402


def main():
    summ = P.read_json(OUT / "final_summary.json")
    val = P.read_json(OUT / "04_candidate_validation.json") or {}
    best = summ["best"]
    srch = summ["search"]
    roles = srch["roles"]
    agg = srch["aggregate_counts"]
    bv = summ.get("baseline_verification") or {}
    rows = best["K"]

    # role table
    rtab = []
    for r in roles:
        if "role" not in r:
            continue
        c = r.get("counts", {})
        rtab.append("| {role} | {seed} | {sb} | {el} | {comp} | {prop} | {feas} | {order} | {arch} | {bestp} | {D} |".format(
            role=r["role"], seed=r["seed"], sb=r["seconds_budget"], el=r["elapsed_sec"],
            comp=r["complete"], prop=c.get("proposals", c.get("order_evals", 0)),
            feas=c.get("feasible_evals", 0), order=c.get("order_evals", 0),
            arch=r["archive_len"], bestp=r["best_R_phi"], D=r["best_D"]))
    total_budget = sum(float(r.get("elapsed_sec") or 0) for r in roles if "role" in r)

    agg_lines = ", ".join(f"`{k}={v}`" for k, v in sorted(agg.items()))

    readme = f"""# c7-pod-e/p73-w2 — Phase 73: independent exact D7317 verification + incremental codeword-state deep search

**Member:** `c7-pod-e/p73-w2` (parent `c7-pod-e`; tree `tree-6be26c8968d658d3`).
**Write scope:** only this member directory. **Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
**Status:** completed multi-worker search under an urgent parent finalize request; finite stochastic search, not a global-optimality proof; corridor unchanged.

## Headline

- **Baseline independently verified exactly (`outputs/01_baseline_verification.json`, 26/26 checks):** n21 D7317, rank **7**, pivots **[0,1,2,3,4,8,12]**, staged hitting **bad 0**, independent int16 brute **bad 0 / 823542**, exact MITM D **= 7317**, independent free-variable enumeration over all 3^14 = 4,782,969 tuples gives the *identical* D set and weight map (symdiff 0), `R_phi = 0.9694505041325705`, `R2 = 0.6109684990837678`, `R_J = 0.44879245656571154`, `R_full = -0.41908259929044833`, `E_a = 7.405797397545261`, `target = 4.360997153261568`, `C_full = 0.01941101570975692`, `Z = 7.832192218161074`. All brief floats match within 1e-9 (R_phi exact at the lower brief endpoint).
- **Peer ordered record independently re-verified:** Phase73 Pod S w1's `K_peer = K_base[:, [0,2,3,1,5,4,6,...,20]]` gives rank 7, hitting bad 0, D = 7317, `R_phi = 0.9677050396321514` (their reported `.967705039632162` differs by float summation order), `R2 = 0.6110491316828552`; used as the main `peer best` seed (polled alongside Phase73 Pod E w1 states).
- **Deep search executed:** {len([r for r in roles if 'role' in r])} worker roles, 75 s budget each, wall ~90 s total. Five workers completed at the deadline; the `order` worker overran its deadline inside an exhaustive order-descent loop and was terminated at 01:14:10 (last checkpoint 61 s, 1892 order evals). Aggregate: **1683 proposals, 1203 feasible exact evaluations, 1892 order evaluations, 550 colfull candidates tested, 54 repair attempts (0 succeeded), 44 peer records imported**. **Best record after search = `{best['R_phi']!r}`** (`D = {best['D']}`, rank 7, hitting bad 0/823542, pivots `{best['pivots']}`), which is the peer-ordered D7317 coordinate permutation (tie with Pod S w1 `.967705039632162` within 1.3e-14). **Our own structural moves found no code below the peer ordered record and no `R_phi <= 0`.**
  - vs brief baseline `.9694505041325705`: delta `{summ['delta_R_phi_vs_baseline']:.12e}` (improved over baseline = {summ['improved_over_baseline']}, achieved by using the peer's coordinate order as seed).
  - vs Pod S w1 ordered peer `.967705039632162`: delta `{summ['delta_R_phi_vs_peer_ordered']:.12e}` (strictly improved beyond peer = {summ['improved_over_peer_ordered']}, i.e. float tie).
  - **No `R_phi <= 0` candidate, no negative R2, no counterexample.**
- **Final exact validation:** `scripts/04_validate_candidate.py` on `outputs/final_best_candidate.json`: **{val.get('n_pass')}/{val.get('n_checks')} checks pass, all_pass={val.get('all_pass')}** (independent int16 brute hitting, 10+11 MITM D vs independent 3^14 free-variable enumeration, tensor_lib numpy/scalar trie cross-checks; see `outputs/04_candidate_validation.json`).

## Baseline verification (`scripts/01_verify_baseline.py` -> `outputs/01_baseline_verification.json`)

| check | result |
|---|---|
| input shape / RREF rank / pivots / canonical RREF | 7x21, rank 7, [0,1,2,3,4,8,12], input canonical RREF (diff 0), pivot identity block |
| staged hitting bad | 0 |
| independent int16 brute hitting | bad **0** / nonzero total **823542** |
| D via 10+11 MITM | **7317** (contains zero weight-0 vector) |
| D via independent 3^14 free-variable enumeration | **7317**, set symdiff **0**, weight map identical |
| stats: n21_lib.stats_from_D vs tensor_lib.trie_stats_np | max diff 5.684e-14 (tol 1e-10) |
| stats vs tensor_lib.trie_stats_ref (scalar trie) | max diff <= 1.4e-12 (tol 1e-10) |
| brief float range checks (R_phi,R2,RJ,Rfull,Ea,target,Cfull,Z) | all PASS |

## Search design (`scripts/02_search.py`, `scripts/p73_lib.py`, unit tests `scripts/00_selftest_lib.py` 32/32)

- **Incremental exact codeword-state engine** (independent of Phase72 w1's `near_bad_sets` recomputation): `CodeState` maintains `V[a,j] = (aK)_j mod 7` for all **823542** nonzero `a in F7^7` plus per-codeword hit counts `total[a] = #{{j: V[a,j] in {{3,4}}}}`. Hitting iff no `total[a]==0`. Updates:
  - column replacement `col_j <- col_j + v`: only column j changes, `V[:,j] += CO@v mod 7`;
  - general **rank-1 lift** `K <- K + u w^T` (sparse `w`): only columns in supp(w) change via `(CO@u) w_c`;
  - this covers single-entry edits, row sparse adds, column shears, arbitrary column replacements and sparse rank-1 lifts.
  - `Overlay` screens multi-step column walks and wide rank-1/lift moves lazily (~`5-40 ms` each) and pays full `buildD`+prefix-trie stats only when a candidate is hitting. Unit tests compare every overlay against a fresh `CodeState` recomputation and against `n21_lib.near_bad_sets` / `stats_from_D` (all 32 PASS).
- **Roles (all 75 s budget, checkpoint every ~5 s to `outputs/states/state_<role>.json`; every feasible evaluation appended to `outputs/queue/<role>.jsonl`; each role polls peer/own states):**

| role | seed | budget_s | elapsed_s | complete | proposals/order_evals | feasible_evals | order_evals | archive | best R_phi | best D |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|---:|
{chr(10).join(rtab)}

- **colsa_a / colsa_b**: simulated-annealing chains of hitting-preserving single-column replacements sampled from the exact feasible structure `{{v : a.v in {{0,3-cj(a)}} for all a in E_j}}`, plus 2-3-step multi-column walks, column shears and sparse rank-1 lifts; restarts from peer/base/archive seeds; temperatures 0.002-0.06.
- **anneal**: mixed single/double entry edits, row sparse adds, random rank-1 lifts, feasible column replacements, plus near-feasible greedy repair (`repairs`/`repair_ok`/`repair_failed` counts in the state files).
- **order**: exhaustive all-210-swap greedy descent + all insertion/reversal neighborhoods, iterated local search kicks and SA order chains on peer-ordered D7317, base D7317 and archived codes (full exact `OrderEvaluator` on the signed kernel D; matches `stats_from_D` to 1e-12 on identity and random permutations).
- **colfull_a / colfull_b**: enumeration + exact evaluation of single-column replacements from the inherited `search_util.feasible_structure` solution family on the peer-ordered code (columns requested: colfull_a 0,9,8,10,16; colfull_b 3,11,15,14). Progress in the 75 s budget: colfull_a tested 271/342 nontrivial solutions of column 0 (best R_phi 0.99317); colfull_b tested column 3 (0, `r=7` only v=0), column 11 48/48, column 15 48/48, column 14 183/342 (best 1.02305); remaining columns not reached. No improvement.
- **Inherited coverage bug (found independently by Phase73 peer c7-e-w1):** the Phase72 w1 `search_util.feasible_structure` used `bval = 3-cj` for every near-bad row, which for `cj==3` allowed only `a.v=0` instead of `{{0,1}}` and for `cj==4` only `a.v=0` instead of `{{0,6}}`. Therefore `estruct`/`sample_feasible_column` and the colfull enumeration explore only a **restricted subset** of feasible column replacements (e.g. D7317 column 0's true solution count is larger than the 343 reported under the buggy structure). Validity is unaffected: every accepted candidate was exactly screened by the incremental `total==0` hit-count invariant and new bests were re-checked with `L.hitting_bad`; final validation is independent. Counts above are for the restricted family.
- **Peer polling** (`p73_lib.poll_peer_records`): reads Phase73 `c7-e-w1/outputs/states/state_*.json` & outputs, and Pod S w1/w2 outputs; every unseen 7x21 matrix is re-evaluated strictly (RREF rank 7 + staged hitting + MITM D + stats) before import; new-best candidates additionally checked with `L.hitting_bad`.

## Search counts

- Aggregate over roles: {agg_lines}
- Merged distinct records (states+queue): **{srch['merged_distinct_records']}**, queue lines read: **{srch['queue_lines_read']}**; all_workers_complete = **{srch['all_workers_complete']}**.
- Full per-role counts are in `outputs/final_search_table.json` and `outputs/final_counts.txt`.

## Best record (`outputs/final_best_candidate.json`)

`R_phi = {best['R_phi']!r}`, `R2 = {best['R2']!r}`, `R_J = {best['R_J']!r}`, `R_full = {best['R_full']!r}`, `D = {best['D']}`, `Z = {best['Z']!r}`, `E_a = {best['E_a']!r}`, `target = {best['target']!r}`, `C_full = {best['C_full']!r}`; pivots `{best['pivots']}`; rank 7; hitting bad 0 / 823542.

```
{chr(10).join(str(r) for r in rows)}
```

## Exact candidate validation (`scripts/04_validate_candidate.py` -> `outputs/04_candidate_validation.json`)

{val.get('n_pass')}/{val.get('n_checks')} checks pass (`all_pass={val.get('all_pass')}`), including: shape 7x21, RREF rank 7, pivots, staged hitting bad 0, independent int16 brute hitting bad 0 of 823542, MITM D == independent 3^14 free-variable enumeration sets and weights, stats fast == tensor_lib numpy == scalar trie (<1e-10), improves over baseline, not worse than peer ordered record. Timings: `{json.dumps(val.get('timings', {}))}`.

## Files

- `scripts/n21_lib.py`, `scripts/tensor_lib.py`, `scripts/search_util.py` — copied provenance from Phase72 w1 (reused n21 evaluator/stats/feasible-column structures).
- `scripts/p73_lib.py` — incremental CodeState/Overlay engine, OrderEvaluator, peer polling, state/archive helpers.
- `scripts/00_selftest_lib.py` — 32/32 cross-checks of incremental engine vs fresh recomputation and n21_lib.
- `scripts/01_verify_baseline.py` — exact D7317 baseline verification (26/26 PASS).
- `scripts/02_search.py` — multi-role search (colsa/anneal/order/colfull).
- `scripts/03_finalize.py` — merge states/queues, exact recompute top candidates, write final outputs.
- `scripts/04_validate_candidate.py` — independent exact candidate validation.
- `scripts/05_write_docs.py` — generates this README and `submission.json`.
- `outputs/01_baseline_verification.json`, `outputs/01_baseline_verify.log`, `outputs/04_candidate_validation.json`, `outputs/final_summary.json`, `outputs/final_best_candidate.json`, `outputs/archive_top.json`, `outputs/final_search_table.json`, `outputs/final_counts.txt`, `outputs/states/state_*.json`, `outputs/logs/*.log`, `outputs/queue/*.jsonl`.

## Caveats

- Finite stochastic search (75 s per worker under heavy shared-machine load) is **not** a proof of global optimality and gives no all-n statement; the corridor `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged. No `R_phi <= 0`, no negative R2.
- `R_phi` remains the sole live positive entropy relaxation. Peer ordered record `.96770503963215` is a pure coordinate permutation of the same D7317 code and is independently re-verified here; the task's starting baseline `.9694505041325705` is verified exact.
- Our own search's `colsa`/`anneal`/`colfull` move families inherit the Phase72 w1 `feasible_structure` coverage bug (subset of feasible column replacements); this run is a valid but restricted exploration. No own structural record below the peer ordered D7317 was found in these budgets.
- `order` worker: exhaustive all-210-swap + insertion greedy descent on PEER ordered D7317 found **no improving swap/insertion** (confirms Pod S w1's local optimum at `.9677050396321505`); descent from BASE natural order reproduced the peer order `[0,2,3,1,5,4,6,...]` at `.9677050396321505`. ILS/SA escapes after that did not complete before termination.
"""
    (MEMBER / "README.md").write_text(readme)

    submission = {
        "member": "c7-pod-e/p73-w2", "phase": 73,
        "parent": "c7-pod-e",
        "tree_id": "tree-6be26c8968d658d3",
        "plan_owner": "session-3b6fb96d-2f6f-4999-950e-e571dcf31be5",
        "parent_session": "81372b86-6149-46dd-814f-1647af38ce10",
        "status": "completed_urgent_finalize_5of6_complete_order_interrupted",
        "completed": time.strftime("%Y-%m-%d %H:%M:%S"),
        "baseline_verification": {
            "all_pass": bv.get("all_pass"), "n_pass": bv.get("n_pass"),
            "n_checks": bv.get("n_checks"), "D": 7317, "rank": 7,
            "pivots": [0, 1, 2, 3, 4, 8, 12], "hit_bad": 0,
            "nonzero_total": 823542,
            "stats": bv.get("stats"),
            "file": "outputs/01_baseline_verification.json",
        },
        "peer_ordered_seed": {
            "source": "Phase73 Pod S w1 (c7-pod-s/c7-s-w1)",
            "K_peer_is_base_cols_permuted_by": P.PEER_ORDER,
            "R_phi_reported": P.PEER_RPHI,
            "R_phi_recomputed_here": 0.9677050396321514,
            "R2_recomputed_here": 0.6110491316828552,
            "D": 7317, "rank": 7, "hit_bad": 0,
        },
        "search": {
            "roles": roles,
            "aggregate_counts": agg,
            "workers": srch["workers"],
            "all_workers_complete": srch["all_workers_complete"],
            "merged_distinct_records": srch["merged_distinct_records"],
            "queue_lines_read": srch["queue_lines_read"],
            "wall_budget_seconds_per_worker": 75,
        },
        "best": {
            "R_phi": best["R_phi"], "R2": best["R2"], "R_J": best["R_J"],
            "R_full": best["R_full"], "D": best["D"], "Z": best["Z"],
            "E_a": best["E_a"], "target": best["target"],
            "C_full": best["C_full"], "pivots": best["pivots"],
            "rank": 7, "hit_bad": 0, "nonzero_total": 823542,
            "delta_R_phi_vs_baseline": summ["delta_R_phi_vs_baseline"],
            "delta_R_phi_vs_peer_ordered": summ["delta_R_phi_vs_peer_ordered"],
            "improved_over_baseline": summ["improved_over_baseline"],
            "improved_over_peer_ordered": summ["improved_over_peer_ordered"],
            "R_phi_le_0": bool(best["R_phi"] <= 0),
            "R2_negative": bool(best["R2"] < 0),
            "rows": best["K"],
        },
        "validation": {
            "all_pass": val.get("all_pass"), "n_pass": val.get("n_pass"),
            "n_checks": val.get("n_checks"),
            "file": "outputs/04_candidate_validation.json",
        },
        "outputs": ["README.md", "submission.json", "scripts/", "outputs/"],
        "methodology_finding": "Inherited Phase72 w1 search_util.feasible_structure has a coverage bug (uniform bval=3-cj instead of per-row allowed sets {0,1} for cj=3 and {0,6} for cj=4), independently reported by Phase73 c7-e-w1; our colsa/anneal/colfull therefore explored a restricted subset of feasible column replacements. Candidate validity was enforced exactly by the incremental hit-count invariant and independent final validation.",
        "complete_workers": "5/6 (order worker overran deadline inside exhaustive descent and was terminated at ~90 s; last checkpoint 61 s / 1892 order evals)",
        "caveats": [
            "Finite stochastic search, not a proof of global optimality; no all-n claim; corridor unchanged.",
            "No R_phi<=0 candidate and no negative R2 found.",
            "Pod S w1 ordered peer record .967705039632162 (pure coordinate permutation of D7317) independently re-verified; .9694505041325705 baseline verified exact.",
        ],
    }
    P.save_json(MEMBER / "submission.json", submission)
    print("wrote README.md and submission.json")


if __name__ == "__main__":
    main()
