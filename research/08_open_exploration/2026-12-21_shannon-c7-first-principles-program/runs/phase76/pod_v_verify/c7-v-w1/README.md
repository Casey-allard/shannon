# c7-v-w1 — Phase-76 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 76 (goal round 75), timeline solve-phase76, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase76/pod_v_verify/c7-v-w1/; phase0–75 read-only. Pinned env as assigned. Baseline docs README_phase75_baseline.md, submission_phase75_baseline.md; phase75 hash baseline outputs/phase75_hashes_baseline.json.

## Answer — NO genuine lower n21 candidate; current D7633 baseline stands; no Rphi≤0

Own full RREF/MITM/complete trie/brute all nonzero on canonical current n21 structural K:
**rank7, pivots [0,1,2,3,4,5,13], hitting bad0/823542, D7633, Z7.832192218161072, Ea7.539485984017253, target4.43972136265206, Cfull.019340037063971794, R_phi `.9606797317418119`, R2 `.6198393001165208`>0, RJ `.43623425453919396`, R_full `−.4941434901343822`**; weight hist `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,20:40,21:2}` matches structural brief (sum7633). Reported range `.9606797317418048–.7420659` is e−13 rounding spread; own authoritative. **No captured search candidate genuinely below it; no Rphi≤0.** Current n24 record `1.113170394695473` D22899 from Phase75 unchanged (no valid new n21 lower → no new propagation).

### Worker audit / rounding flags
- **PodS w1:** three anneal states best `.9606797317420623` high rounding vs own `.7418119`; main wall59.38s props357 valid163; b wall120.14s props568; c wall126.07s props568; validation `.9606797317418145` high +2.6e−15 vs own; `below_current_D7633_baseline False`, no lower. States partial/incomplete at wrap.
- **PodS w2:** full-MITM order/edit search. **Fast base `.9606797317417337` is ~7.8e−14 LOWER than own `.7418119` due φ rounding artifact—NOT genuine lower.** All210 swaps (211 unique,11.8s) identity local optimum delta0;50 random perms+120 anneal (375 unique,22s) no improvement;385 single free-column edits rankok385,hitting202 best tie baseline; `no_Rphi_below_target True`, `no_Rphi_nonpositive True`. Best R2 `.394870311` at perm swap(6,20) has Rphi1.018> and best RJ `.264261` same perm—tradeoffs only, not Rphi lower.
- **PodS w3:** D7633 baseline probe/ranks/Iq/sign stabilizer only; no lower candidate.
- **PodS w4:** independent partial75 full-MITM evals/25 valid mutations,80 attempts, best reported `.9606797317420623` high rounding. **Flag:** its `genuine_below_baseline True` delta+2.57e−13 is only relative to its own high-rounding base `.7420623`; own `.7418119` is lower, so NOT a genuine lower record. BestR2 `.559566` D7797 has Rphi1.06361>; not lower.
- **PodS w5:** final semi-audit pass True; no lower; no full independent recompute at wrap.
- **PodV w2/w3:** receipts/baseline; w2 verified w4 bestR2 tradeoff not lower; w3 captured no lower.
- **PodE w1/w2:** only baseline verification/seed/current best baseline outputs (`seed_D7633` Rphi `.9606797317418057` within rounding), no search lower candidate. **PodE w3:** baseline verify only. **PodE w5:** PTC baseline audit + Decimal precision check only; no candidate. **No other PodE/PodS genuine lower candidate captured.**
- No stale target: valid searches use current D7633 (not ordered D7317 `.967705`, old `.969450`, swap45 `.968912`, old product `.972639`, `.984332`, D1689/D2101/n15D563). No D subset bug: w2/w4 full MITM, own full MITM D7633/hist/brute all823542. No raw-key/order/pivot/int64 overflow; reported spread only e−13 rounding. R2 positivity dead finite; actual current/candidates R2 positive.

## Verdict/carried
Finite partial stochastic searches **not global proof/no all-n positivity/no Θ**; no Rphi≤0; Rphi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, n21 `.9606797317418119` D7633, n24 `1.113170394695473` D22899.

## Receipts
outputs/selftest_phase76.json,outputs/phase76_claim_audit.json,outputs/deepsearch_phase76_audit.json,outputs/own_baseline_D7633_phase76.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
