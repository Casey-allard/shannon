# c7-v-w1 — Phase-73 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 73 (goal round 72), timeline solve-phase73, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase73/pod_v_verify/c7-v-w1/; phase0–72 read-only. Pinned env as assigned. Baseline docs README_phase72_baseline.md, submission_phase72_baseline.md; phase72 hash baseline outputs/phase72_hashes_baseline.json.

## Answer — NEW n21 order record: own full exact `R_phi .9677050396321585` (D7317)

Source PodS w1 `outputs/01_order_hillclimb.json`; candidate is a coordinate permutation of the current non-product D7317 code, **ordered K = K_original[:, best_order]** with `best_order=[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` (inverse gives .9729, not reported; forward matches). Exact ordered K/full receipts in `outputs/own_w1_order_hillclimb_latest.json`, `outputs/deepsearch_phase73_audit.json`.

- **Own full evaluator (RREF/independent MITM box D/full trie/brute chunked all nonzero): rank7, pivots `[0,1,2,3,5,8,12]`, hitting bad0/823542, D7317, Z7.832192218161072, Ea7.405797397545262, target4.360997153261568, Cfull.019411015709756927, R_phi `.9677050396321585`, R2 `.6110491316828472` >0, R_J `.4487898937189323`, R_full `−.4190825992904488`.**
- Reported PodS w1 `.9677050396323876` (own differs2.3e−13), PodS w5 independent `.9677050396321647` (diff6e−15), lead independent `.9677050396324391` (diff2.8e−13) — all same physical code/rounding. **Use authoritative own full value above.**
- **Beats current D7317 identity-order baseline own `.9694505041325776` by `.0017454645004191`; positive far above n9 `.429682791149` by `.538022248483`; no R_phi≤0.** **Tradeoff:** R2 slightly higher (regresses) vs baseline `.6109684990837616` (+`.000080632599`, still positive); R_J improves slightly (lower) vs `.4487924565640391`; R_full unchanged. Order changes trie metrics only; rank/D/weights/hitting invariant. Not a truncated-kernel bug—full MITM D7317 and hist confirmed; brute all823542 bad0.
- Steps: identity `.9694505041328032` → swap(4,5) `.9689125033622359` → reorder `.9689124896512205` → final order `.9677050396323876`. Intermediate swap45 `.968912503362` superseded.

### Baseline own validation (current D7317 identity order)
Rank7,pivots[0,1,2,3,4,8,12],hitting bad0/823542,D7317,Z7.832192218161072,Ea7.405797397545262,target4.360997153261568,Cfull.019411015709756927,R_phi `.9694505041325776`,R2 `.6109684990837616`>0,RJ `.4487924565640391`,Rfull `−.4190825992904488`; weight hist `{0:1,3:2,4:6,5:14,6:18,7:44,8:72,9:134,10:254,11:360,12:532,13:718,14:894,15:1186,16:1326,17:1026,18:526,19:172,20:30,21:2}` matches brief; brief R2/RJ differ at e−12/e−13 rounding. Old product `.9726393666136914` superseded. n24 remains `1.1169961080013708` D22759.

## Worker audit / rounding / seeds
- **PodS w1:** order hillclimb found final `.9677050396323876`; own full validates `.9677050396321585`; forward-order semantics confirmed. No further anneal state/lower beyond order hillclimb captured at snapshot.
- **PodS w2:** correct full-kernel D7317; intermediate swap45 `.9689125033626755` (superseded); order329 unique evals/local samples none below its record; **fast baseline `.9694505041316699` is ~9e−13 LOWER than own `.969450504132578` due φ rounding artifact, NOT genuine lower**; no full-kernel bug this phase. Report baseline `.9694505041316699` vs own differs ~e−12; use own.
- **PodS w3:** D7317 non-product probe, ranks/Iq diagnostics, baseline only; no lower candidate.
- **PodS w4:** partial evolution 90 tested/valid, best baseline high rounding `.9694505041328032` (+2.26e−13), no lower; swap45 validation historic/superseded.
- **PodS w5:** independent best-order verification rank7,D7317,perm matches Kbase columns order, `.9677050396321647`,EC/hist match own; intermediate swap record also verified.
- **PodV w2:** verified intermediate swap45 K only (historical, superseded by final order hillclimb); **PodV w4/w5:** bestorder audits present; lead independent full MITM confirmed final. **PodE:** no genuine search candidate outputs captured at snapshot; baseline audits/peer collections only. No other lower candidate.
- No stale old-product `.972639`/`.98433`/D1689/D2101/n15D563 seed in new witness; current D7317 used. Pivots depend on raw vs ordered/RREF: original baseline `[0,1,2,3,4,8,12]`; ordered K RREF `[0,1,2,3,5,8,12]`; w5 printed K_rows reorder rows but same rowspace. No int64/overflow/truncated-kernel issue.

## Verdict/carried
Finite order optimization **not global proof/no all-n positivity/no Θ**; no Rphi≤0; R2 positivity already dead finite; actual new record R2 positive sole live relaxation Rphi actual positive unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, **n21 `.9677050396321585` D7317 rank7**, n24 `1.1169961080013708`.

## Receipts
outputs/selftest_phase73.json,outputs/phase73_claim_audit.json,outputs/deepsearch_phase73_audit.json,outputs/own_baseline_n21_D7317.json,outputs/own_w1_order_hillclimb_latest.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
