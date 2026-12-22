# Pod E — Phase 72 brief (goal round71; timeline solve-phase72, team board full): deep multi-start anneal/evolution on current n21 .972639366614 D6207 (rank7) and n24 1.116996108001 D22759 (rank8); seek lower Rphi or ≤0; verify candidates

Write ONLY under `runs/phase72/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## Current records (Phase70 solved; verified w1 PASS28/28, w3 207/207, w5 overall_pass True)

n18 D2069 baseline canonical RREF rows `[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]]` (rank6,pivots[0,1,2,3,5,9],bad0/117648,D2069,Rphi .8201487036600299).
**n21 = n18⊕line(1,2,3)**: block_diag(K18, [1,2,3]); rank7,pivots[0,1,2,3,5,9,18],D6207,hitting bad0/823542,Rphi .9726393666136968,R2 .6022595675936300,RJ .4528014371602049,Rfull−.2848833361462852,H−L2.0582424475931655,Ea7.1240913873057004,target4.1951110180131739,Cfull .0200359387223896,Z7.8321922181610724.
**n24 = n18⊕K6min** (K6min rows [[1,0,3,4,6,2],[0,1,0,3,2,0]]): block_diag(K18,K6min); rank8,pivots[0,1,2,3,5,9,18,19],D22759,hitting bad0/5764800,Rphi1.1169961080014525,R2 .6929631464546269,RJ .5174412455217761,Rfull−.3179634361563171,H−L2.3522770829636181,Ea8.1302349818002639,target4.7875913568376651,Cfull .0114515759524865,Z10.5094734419566045.
Both positive above n9 .429682791149. Records exact K rows in phase70 w1 outputs if needed; verify baseline.

## Task

Deep multi-start annealing/evolution/wide neighborhoods/order on rank7 hitting K≤F7^21 (from n21 D6207) and rank8 hitting K≤F7^24 (from n24 D22759). Reuse phase70 w1 tensor scripts/phase71 n18 search framework; implement/leverage fast exact Rphi evaluator for n21/n24 (rank7/8 hitting brute823542/5764800 can be vectorized; D-trie full product; maybe search only rank-preserving hitting-safe moves: column shears/swaps/order edits/signs are always/usually hitting-safe; generator single/multi edits,row replacement/crossover+re-RREF, wide-kick repairs, random restarts; check hitting). Note current records are products; general non-product mutations may improve; also product-factor lifts could update if new n18/n15 records appear (peer poll). Substantial completed multi-worker budgets (several min), checkpoint/archive; seek below .9726393666136968 (n21) or below1.1169961080014525 (n24) or Rphi≤0. Exact validate any new best rank7/8,hitting bad0,D,Rphi/R2; independent PTC audit. No global proof; corridor unchanged.

## Deliverables

Root PHASE72_RESULTS.md/json,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,brief; members README.md,submission.json,scripts/,outputs/. w1 n21 deep search, w2 n24 deep search/independent, w3 baseline/theory verify, w5 PTC audit.
