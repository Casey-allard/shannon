# Phase 91 — Pod E — member c7-e-w2 (independent n27 baseline audit + fast exact evaluator + F1/F2 mixing & n18 structural/order search)

Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
All work under `runs/phase91/pod_e_entropy/members/c7-e-w2/`. Corridor unchanged; no global proof; EOH out of scope.

## HEADLINE — no strictly lower n27 candidate; no R_phi <= 0; baseline remains best

Current `K27 = blockdiag(K18 D2069, K9 K_ORDER D47)` is independently verified exact
(29/29 checks PASS; `outputs/01_verify_baseline.json`):

* rank 9, RREF equals input, pivots `[0,1,2,3,5,9,18,20,22]`;
* `D18=2069`, `D9=47`, `D27=97243`; full n27 D was independently built by exact
  meet-in-the-middle (`3^13/3^14` ternary halves) and equals `D18 x D9` as a set;
  D digest (lexicographic rows+1) `35dff0d76adae190...`;
* hitting: factor rank6 scan bad 0/117648, rank3 scan bad 0/342, full rank9 scan
  bad 0/40,353,606;
* float additive R_phi = `.8201487036600277 + .4189652872167111 = 1.239113990876739...`
  (float64 summation noise ~1e-13 vs decimal);
* Decimal R_phi prefix over brief length matches digit-for-digit
  `1.239113990876739144262741841359932888204363689366666142068295646474993591692664289029043718730903476340323221`,
  full Decimal180 continues `...466891811088800612...`; R2 `.6637649222973229... > 0`;
* 24 random interleavings: max |R_phi - R_phi18 - R_phi9| = 1.54e-12 (additive-neutral).

## Completed deep searches (fresh seeds new91xxxx)

| search | seeds | proposals / evals | result |
|---|---|---|---|
| F1 exhaustive single-column W-mixing (all 18 A cols x 171 w mod ±) | 910001 | 3078 exact n27 evals | 0 below, 0 ties, 0 near-band; best delta +0.018515 (j=9, w=[1,6,3], D=97243) |
| n18 pair sampling (two-column feasible replacements) | 910101..910104 | 41,040 proposals / 33,828 exact n18 evals | 0 below; 3 exact float ties; best baseline .8201487036600277 |
| n18 order SA/ILS | 910501..910502 | 28,715 evals / 12,410 accepted / 12 restarts | 0 below; identity optimal found |
| F1 multi-column random W mixing | 910701..910702 | 259 evals | 0 below; best baseline |
| F2 random B-block U mixing | 910711..910712 | 150 evals | 0 below; best baseline |

Totals: 3,487 exact n27 candidate evals + 62,543 n18 candidate/order evals = 66,030 exact evals;
zero strictly-below-baseline candidates; R_phi <= 0 not found; R2 stayed positive.

Families F1 (`K'=[[K18,0],[W,K9]]`, W 3x18) and F2 (`K'=[[K18,U],[0,K9]]`, U 6x9) keep
rank 9 and hitting by theorem (B covers c_W!=0 / A covers c_U!=0); D is rebuilt exactly
via `D' = {(dA,dB): dA in D18, K9 dB = W dA}` (F1) and `{(dA,dB): dB in D9, K18 dA = -U dB}` (F2).
All observed F1/F2 mixing candidates were strictly worse than baseline.

## Propagation

No strictly lower candidate -> no propagation triggered. n48/n51/n57/n60 unchanged.
Any positive n27 delta would lower n48/n57 by delta; n51 would need n27_new < 1.2133724344;
n18 delta>0 lowers n27,n48,n57.

## Deliverables / scripts

* `scripts/lib91.py`: exact F7 toolkit (RREF, RREF-enum D, MITM D, float trie metrics,
  exact full hitting scan, exact Decimal trie, baseline factors).
* `scripts/mix91.py`: F1/F2 exact evaluators; `scripts/dec91.py`: fast Decimal trie.
* `scripts/01_verify_baseline.py`, `02_f1_exhaustive_single.py`, `03_n18_search.py`
  (pairs/SA modes), `04_order_sa18.py`, `05_mixing_search.py` (f1multi/f2sample/mixA/mixB),
  `06_validate_candidate.py` (any new best validator), `07_factor_probes.py`
  (exhaustive factor scalings/shears + GL gauge restarts), `08_finalize.py`.
* `outputs/`: baseline verification JSON/log, F1 all-results JSON, n18 pair/order worker
  JSONs + summaries, mixing worker JSONs + summaries, `08_final_summary.json`.
* `submission.json` machine-readable summary.

## Honest limitations

Finite/local stochastic search only; no global optimality proof and no all-n proof.
F1 single-column mixing is exhaustive over that named 3078-candidate family; multi-column
F1/F2 are sampled; n18 pair sampling is random from baseline feasibility pools (not
exhaustive over all pairs); n18 order SA not exhaustive. `mixA`/`mixB` deeper sampling,
n18 SA, and `07_factor_probes.py` were prepared/smoke-tested but not run to budget after
parent FINALIZE instruction. No new best candidate exists here, so no new-best
validation/propagation was required. R_phi remains positive; EOH out of scope.
