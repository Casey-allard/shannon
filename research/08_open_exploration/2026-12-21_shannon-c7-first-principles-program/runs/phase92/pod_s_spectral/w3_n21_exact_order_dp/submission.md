# W3 Phase-92 submission to `c7-pod-s` (exact DP pending; heuristic no lower)

**Worker:** `c7-s-w3` (timeline solve-phase92, tree-6be26c8968d658d3). **Scope:** only `runs/phase92/pod_s_spectral/w3_n21_exact_order_dp/`. No git/installs/pycache/outside writes; compiled binary to remove before wrap. Pinned Python used.

## Baseline
n21 D7721 hit823542 bad0; Rphi.9468978101681191,R2.6035790071966929,RJ.4161688672918826,Rfull−.46817531913866617,Ea7.4952505068511135,target4.4136727443008965,Cfull.019341592981391726; margin.8947814065939035;Iq20.770826894880322,ratio21.935658390838; gap.345? computed .343318802971426.

## Exact Held-Karp setup
Recurrence dp[S∪{j}]=min(dp[S]+incφ(S,j)), inc from full D7721 grouping by prefix pattern S; 2^21=2,097,152 subsets;22,020,096 transitions. Sampled prefix-pattern counts; estimated total prefix-block evaluations **≈7.84e9**; Python exact not feasible. C++ implementation adapted from Phase90/w1 n18 order_dp.cpp with std::thread (Apple clang no OpenMP), cost arrays3×N×21 doubles ~1.06GB. Collision masks via pair equality+downward closure: **2,002,367 of2,097,152**. Compiled outputs/order_dp21 and launched8 threads; cost/DP phase did not complete before prompt wrap; halted to remove binary; no exact min/tie count. Check outputs/order_dp21.stderr and outputs/n21_dp_*.json; do not claim exact until complete/validated. Binary must be removed before wrap.

## Heuristic full-D order evals:2540, NO LOWER Rphi
- 210 swaps: none lower; best tie baseline at swap9_10; minR2 .3445814008313324 at some swap (R2 lower at Rphi cost).
- 420 ordered insertions: none lower; best tie baseline ins9_10; minR2 .4558397421714133.
- 210 segment reversals: none lower; best tie baseline rev9_10; minR2 .4685452713925988.
- 200 random full perms: best Rphi1.1072642690951948>base;minR2.5245448666122714.
- 1500 random swap/insertion hillclimb moves: accepted0;best baseline.
Identity remains best among all2540 sampled; full stats exact; Rfull/D invariant; no lower candidate.

## Bounds/guidance
Rphi≥R2 strict gap.343318802971;margin.894781406594>0;Iq ratio21.935658390838;no Rphi≤0;no theorem/no evidence/no all-n/no finite-only Θ;corridor`3.2588407547461085<Theta(C7)<=3.3176672073940954`.
If exact DP min=baseline: identity global optimum over all21! orders; if lower by Δ: new K21/order require full validation; M-containing records propagate: n21−Δ;n30 M+C1.3658630973848302−Δ;n48 M+N+C2.186011801045−Δ;n51 M²+C2.312760907553−Δ;n57 M²+B2.581280576387225−Δ;n60 M²+N2.713944323996268−Δ;n42 M²−2Δ;n45 M²+L−2Δ;n54 M²+n12−2Δ; any k copies M lowers kΔ; n27=N+C unaffected by n21 alone. No exact min yet; heuristic none lower.

## Files
scripts/01_n21_order_partial.py→outputs/01_n21_order_partial.json/log;scripts/00_dump_n21D.py→outputs/n21_D_p.txt;scripts/order_dp21.cpp→outputs/order_dp21 (delete before wrap); outputs/order_dp21.stderr/stdout; README/submission.

## Verdict
Verified baseline,2540 exact full-D local/random/SA evals no lower, exact recurrence/collision complexity, C++ compiled/launched. **Exact global min pending** at doc time; no certificate yet. Limits finite heuristic not proof; no Rphi≤0/all-n; no finite-only Θ.
