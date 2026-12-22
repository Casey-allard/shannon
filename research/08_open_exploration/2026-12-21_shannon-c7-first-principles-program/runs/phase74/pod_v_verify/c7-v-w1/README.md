# c7-v-w1 — Phase-74 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 74 (goal round 73), timeline solve-phase74, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase74/pod_v_verify/c7-v-w1/; phase0–73 read-only. Pinned env as assigned. Baseline docs README_phase73_baseline.md, submission_phase73_baseline.md; phase73 hash baseline outputs/phase73_hashes_baseline.json.

## Answer — NEWEST n21 RECORD: own full exact `R_phi .9644766238689915` (D7633)

PodS w1 variant b chain0 step155 improved current ordered D7317 record; source `final_candidate.json`/`summary.json`, K rows identical to w5 independent candidate and w4 clean audit. Own full RREF/independent MITM/complete trie/brute chunked all nonzero:
- **rank7, pivots [0,1,2,3,4,5,12], hitting bad0/823542, D7633, Z7.832192218161072, Ea7.53948830528583, target4.439722729560324, Cfull.019340056435314574, R_phi `.9644766238689915`, R2 `.622487109142333` >0, RJ `.4363896940486276`, R_full `−.4941458586608447`.**
- Reported: w1 summary `.9644766238689924` (own diff9e−16), w4 clean `.9644766238689995` (diff8e−15), w5 latest verification `.9644766238689968` (diff5e−15), w5 independent candidates `.9644766238692446` (diff2.5e−13). Same code/rounding; own authoritative.
- **Beats current ordered D7317 baseline own `.9677050396321585` by `.003228415763167`; far positive above n9 `.429682791149` by `.534793832720`; no R_phi≤0.** **Tradeoff:** R2 regresses upward vs baseline `.6110491316828464` (+~.011438, still positive); RJ improves lower `.436389` vs `.448790`; R_full improves more negative `.494146` vs `.419083`. Full MITM D7633 and hist confirmed—no truncated-kernel issue.
- Weight hist `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:364,12:566,13:790,14:1052,15:1342,16:1310,17:948,18:504,19:170,20:34,21:4}`; full K/EC in `outputs/own_w5_D7633_9644766.json`, `outputs/deepsearch_phase74_audit.json`.

### Superseded valid earlier candidate
- PodS w1 variant b chain0 **step80** `.9650877001556184` (reported `.9650877001559088`; w4 clean `.9650877001556246`; w5 independent `.9650877001556246`), D7633,rank7,piv[0,1,2,3,4,5,12],hitbad0/823542,Z7.832192218161072,Ea7.539485984017253,target4.43972136265206,Cfull.019340037063971794,R2 `.6225928984440445`>0,RJ `.4362713956349671`,Rfull `−.4941434901343822`. Beat old baseline by `.002617339477`; **superseded by step155 `.9644766238689915`**. Own receipt `outputs/own_w5_D7633_9650877.json`.

### Current ordered baseline own exact (D7317)
Brief K rows sign-equivalent (row5 col11=6) to w1 ordered K. Own full: **rank7,piv[0,1,2,3,5,8,12],hitbad0/823542,D7317,Z7.832192218161072,Ea7.405797397545262,target4.360997153261568,Cfull.019411015709756927,R_phi `.9677050396321585`,R2 `.6110491316828464`>0,RJ `.44878989371892963`,Rfull `−.4190825992904488`**, hist matches brief. Old targets superseded: ordered identity-order `.9694505`, swap45 `.9689125`, old product `.9726394`, old `.984332`, D1689/D2101/n15D563 irrelevant.

## Worker audit
- **PodS w1:** final summary `.9644766238689924`,D7633,R2 .6224871091423347,RJ .4363896940487839,Rfull−.4941458586608447; provenance variant b chain0 step155; first improved step80 `.9650877`, second step155 `.9644766`; improvement_vs_input `.0032284157631697`; final K matches own. No further lower in w1 outputs.
- **PodS w2:** deeper order on current ordered D7317 baseline; exhaustive210 swaps (211 unique evals20.9s) identity local optimum;30 random perms+100-swap anneal (339 unique33.4s) no improvement; baseline fast `.9677050396350264` differs e−12 high; does not verify w1 external candidate; no lower beyond w1. Edits/shears not run.
- **PodS w3:** ordered probe baseline/structure only, no new candidate. **PodS w4:** initial independent search baseline best, later clean audits `.9650877001556246` and newest `.9644766238689995` match own within e−14. **PodS w5:** latest D7633 verification `.9644766238689968`, D7633,rank7,hitbad0/823542 matches own; independent candidates file contains both step80 and step155; older D7633 `.9650877` superseded. **PodV w4/w5:** clean audit/w5 candidates agree own. **PodE:** snapshot only baseline audit/peer poll outputs; no genuine PodE search candidate/lower.
- No raw key/order/pivot/int64/rounding/stale-target issues in new candidate; D full MITM not subset bug. Report spread only e−13 rounding. R2 positivity already dead finite; actual new candidates R2 positive.

## Verdict/carried
Finite stochastic search/order evolution **not global proof/no all-n positivity/no Θ**; no Rphi≤0; Rphi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, **n21 `.9644766238689915` D7633 rank7**, n24 `1.1169961080013708` D22759 unchanged.

## Receipts
outputs/selftest_phase74.json,outputs/phase74_claim_audit.json,outputs/deepsearch_phase74_audit.json,outputs/own_baseline_ordered_phase74.json,outputs/own_w5_D7633_9650877.json,outputs/own_w5_D7633_9644766.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
