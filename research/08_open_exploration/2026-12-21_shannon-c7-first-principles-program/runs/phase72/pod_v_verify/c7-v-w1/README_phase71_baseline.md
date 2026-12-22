# c7-v-w1 — Phase-71 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 71 (goal round 70), timeline solve-phase71, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase71/pod_v_verify/c7-v-w1/; phase0–70 read-only. Pinned env as assigned. Baseline docs README_phase70_baseline.md, submission_phase70_baseline.md; phase70 hash baseline outputs/phase70_hashes_baseline.json.

## Answer — NO genuine lower n18 candidate captured; D2069 `.8201487036600299` remains best

Own full evaluator on canonical RREF n18 D2069: **rank6,pivots[0,1,2,3,5,9],hitting bad0/117648,D2069,Z5.83694656835274,Ea6.359843424194515,target3.7450739710074648,Cfull.034083583811130296, Rphi `.8201487036600299`, R2 `.5210083565049763` >0, RJ `.3715502260713559`, Rfull `−.3661345472349433`.** Matches brief final within e−14. **No captured phase71 search candidate is genuinely below it; no Rphi≤0.** No new n18 propagation reported; n21 `.9726393666136914` and n24 `1.1169961080013708` Phase70 records remain unchanged.

### Worker audit / rounding / seed notes
- **PodS w1:** D2069-seeded partial main chain3/24 props650,valid277,unique276,91.58s; best reported `.8201487036600725` / validated `.8201487036600317` — slightly **HIGH** vs own `.8201487036600299` (rounding, not lower); `lower_found False`,Rphi≤0 found false. Earlier duplicate copies stopped; b/c killed before first checkpoint. Final D2069 is first seed; old D1689/D1353/D1617/D1683/D1681 only extra diversity seeds, not stale-only warm start.
- **PodS w2:** correct D2069 but fast φ-grid **HIGH +3.16e−12**: baseline `.8201487036631887`,R2 `.5210083565050319`,D2069 rank6 hitbad0; **not lower** than exact `.8201487036600299`. Order1922 unique evals (153 swaps+300 perms+1500 anneal) best identity high; single edits432 rank432/hitting205 best tie high;two-entry58 rank58/12 hit best D2027 `.836258>`;row replacements30/1 hit best1.0458>;sign flip col0 invariant; no lower.
- **PodS w3:** baseline exact;60 mutations28 valid none lower; best distinct examples D2033 `.865387>`; sign orbit; no lower claim.
- **PodS w4:** independent evolution D2069 **506 tested/506 valid/488 unique/165.41s**; best_Rphi baseline `.8201487036600299` delta0,below False,Rphi≤0 False; bestR2 `.255644` D1689 (not lower Rphi); no lower.
- **PodS w5:** final semi-audit pass True/no lower; no independent full recompute at wrap; stale risk cleared.
- **PodE w2:** running multi-role states w0/w1/w2/w3/w6/w8/w9/w18 **all best baseline `.8201487036600299` D2069,piv[0,1,2,3,5,9]** at latest poll wall~261–279s,incomplete; no lower yet. Monitor until budget stops.
- **PodE w1:** `best_known.json` baseline `.8201487036600299` D2069; recompute−reported8.9e−16; baseline verifications, no lower captured. old_D1689_best_known kept separate, not best.
- **PodE w3:** D2069 baseline numerics correct; guidance `all_checks_ok False` among 23 bookkeeping checks (one or more guidance bookkeeping failed; numerical baseline only, not used as proof). **PodE w5:** candidate audit of w2 best = baseline Decimal `.82014870366002817…`, matches; no new candidate. **PodV w3:** receipts captured no lower and stale-seed risk cleared; w4 at wrap pending per v-w3, later w4 output above confirms no lower.
- No overflow/raw-key-order/pivotal mismatch in D2069 witness; canonical identity order used. Higher rounding values are not lower records.

## Verdict/carried
Finite partial stochastic searches (some incomplete) **not global proof/no all-n positivity/no Θ**; no Rphi≤0/no below n9 `.429682791149`/no negative-R2 new record. R2 positivity dead finite; Rphi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records: n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, n21 `.9726393666136914`, n24 `1.1169961080013708`.

## Receipts
outputs/selftest_phase71.json,outputs/phase71_claim_audit.json,outputs/deepsearch_phase71_audit.json,outputs/own_baseline_phase71.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
