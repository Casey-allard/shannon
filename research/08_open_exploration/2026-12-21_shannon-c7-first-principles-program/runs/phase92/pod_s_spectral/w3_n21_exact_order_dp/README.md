# Pod S / W3 Phase 92 — n21 D7721 exact-order DP setup + exhaustive local/sampled order search

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase92, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase92/pod_s_spectral/w3_n21_exact_order_dp/` only |
| status | phase-92 partial/in progress: baseline exact; **2540 exact full-D heuristic order evals (210 swaps+420 insertions+210 reversals+200 random+1500 SA moves) found NO lower Rphi**; exact 2^21 Held-Karp C++ DP compiled/launched with OpenMP-replaced std::thread; collision masks2,002,367 of2,097,152; cost phase did not complete before prompt wrap; halted to remove compiled binary; only collision-count/first stage completed; no exact global optimum certificate yet |

## 0. Baseline

K21 witness rows from Phase91 w1 factor audit; n21_lib full MITM D7721 hit823542 bad0; full trie:
D7721,Z7.832192218161073,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726,**Rphi.9468978101681191**,**R2.6035790071966929**,**RJ.4161688672918826**,Rfull−.46817531913866617; gap.343318802971426; per.045090372865; b* margin.8947814065939035; Iq20.770826894880322,ratio21.935658390838. Rphi≥R2 strict; no Rphi≤0 candidate.

## 1. Exact Held-Karp recurrence (implemented/attempted)

For order π, cost transition inc(S,j) for prefix subset S and next coordinate j = computed by grouping all7721 D rows by pattern on S (weights u^wt normalized): masses g_m; child digit masses a0,a1,a6; C_g=(a0²+a1²+a6²)/g²; incφ=Σ g φ(C_g), incR2=Σg(−lnC_g), incRJ=−ln(ΣgC_g). Then:
dp[0]=0; dp[S∪{j}]=min(dp[S]+incφ(S,j)); Rphi*=dp[all]−target; R2/RJ analog. 2^21=2,097,152 subsets; transitions21·2^20=22,020,096. Memory dp arrays tiny; transition increments require grouping.

**Complexity obstruction:** D7721 prefix-pattern counts by |S| sampled: k1=3,k2=9,k3~19,k4~70,k5~214,k6~518,k7~1157,k8~2500,k9~3300,k10~4800,k11~5000,k12~5300,k13~6000,k14~6500,k15~7000,k16~7200,k17~7600,k18~7600,k19+=7721; estimated total prefix-block evaluations across all subsets **≈7.84×10^9**. Naive Python/W3 exact DP not feasible; C++ exact DP based on Phase90/w1 n18 implementation compiled, with:
* collision masks (subsets where some D row pair agrees on all S) computed via downward closure of row-pair equality masks: **2,002,367 of2,097,152** collision subsets; only these require nonzero inc; cost arrays 3×N×21 doubles (~1.06GB).
* threaded (std::thread, 8 threads; Apple clang lacks OpenMP) cost loop; compiled binary outputs/order_dp21 (must be deleted before wrap per hygiene).
* runtime not completed at doc save; check outputs/order_dp21.stderr / outputs/n21_dp_phi.json etc. If those files appear complete, they supersede heuristic-only statement. No exact result claimed until completed and validated.

## 2. Heuristic order search (all exact full-D stats; 2540 evals)

* **210 single coordinate swaps:** no lower Rphi; best tie baseline .9468978101681191 at swap9_10 (and ties); min R2 across swaps .3445814008313324 at some swap (R2 lower at Rphi cost; best Rphi remains base).
* **420 ordered single-coordinate insertions (move one coord to another position):** no lower Rphi; best tie baseline at ins9_10; min R2 .4558397421714133.
* **210 segment reversals:** no lower Rphi; best tie baseline at rev9_10; min R2 .4685452713925988.
* **200 random full permutations:** no lower; best random Rphi1.1072642690951948 >base; min R2 .5245448666122714.
* **1500 random swap/insertion hillclimb moves from identity:** accepted0 improvements; best stays baseline; no lower.
* Every tested full D/rank/Z/Rfull invariant; Rphi/R2/RJ vary by order only. Identity order remains best among all2540 sampled neighbors; R2/RJ can be reduced significantly by order (e.g swap minR2 .344581 vs base .603579) at Rphi cost.
* These 2540 full evals + exact recurrence setup do not prove global optimality; full 2^21 C++ exact DP is the only certificate path.

## 3. Bounds / guidance

* Baseline Rphi>0,R2>0,RJ>0,Rfull−.468; b* margin .894781406594>0; Iq ratio21.935658390838; no Rphi≤0; Rphi≥R2 strict gap.343318802971.
* No theorem/no evidence/no all-n proof; no finite-only Θ claim; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
* If exact DP min equals baseline: identity is global Rphi optimum over all21! orders; no new record/propagation. If min strictly lower by Δ>0: new K21/order need full validation; M-containing additive records lower: n21−Δ; n30=M+C1.3658630973848302−Δ; n48=M+N+C2.186011801045−Δ; n51=M²+C2.312760907553−Δ; n57=M²+B2.581280576387225−Δ; n60=M²+N2.713944323996268−Δ; n42=M²1.893795620336−2Δ; n45=M²+L2.04628628329−2Δ; n54=M²+n12−2Δ; any k copies M lowers kΔ; n27=N+C unaffected by n21 alone. No exact min yet; heuristic none lower.

## 4. Files

* `scripts/01_n21_order_partial.py` → `outputs/01_n21_order_partial.json` (+log): baseline, exact recurrence definition/pattern counts, heuristic records/summary, exact_completed=false at time.
* `scripts/00_dump_n21D.py` → `outputs/n21_D_p.txt`; `scripts/order_dp21.cpp` → `outputs/order_dp21` (compiled; delete before wrap) → outputs/order_dp21.stderr/stdout, outputs/n21_dp_*.json when complete.
* Pinned env used. No git/installs/pycache/other-pod writes.

## 5. Verdict (current)

**Verified:** baseline D7721 full stats; heuristic exhaustive neighbor sets/no lower in2540 full evals; exact DP recurrence/cost complexity/collision masks; C++ compiled/launched. **Exact global min pending** at README save; no exact certificate/ties count yet. **Limits:** exact full2^21 maybe long; sampled random/SA finite not proof; no Rphi≤0/all-n; no finite-only Θ; corridor unchanged.
