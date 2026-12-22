# Pod E — Phase 92 brief (goal round91; timeline solve-phase92, team board full): EXACT subset DP over coordinate orders for CURRENT n21 D7721 D-set (2^21 subsets, 21 transitions) using prefix-set cost if valid, or best exact equivalent. Seek order with Rphi lower than .9468978101681192; if found propagate n30,n48,n51,n57,n60 and periodic families. If 2^21 too heavy, derive optimized C++/DP. Deliver PHASE92_RESULTS.

Write ONLY under `runs/phase92/pod_e_entropy/` (workers members/<name>/). Pinned Python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Corridor unchanged; no unconditional Theta; EOH out of scope.

## CURRENT n21 D7721 record (Phase77; verified)

K21 canonical RREF rows (rank7,pivots[0,1,2,3,4,7,11],n=21,hitting bad0/823542,D7721):
`[[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]]`
Decimal Rphi **0.94689781016811920848407990385664738689239968677828002732162022375246240552089736375890386750241387223362468166858027971389032610141557753502405732584** (float~.9468978101681209); R2 .603579007196691502605955030338760181368…>0, RJ .4161688672918792786…, Rfull −.46817531913866795098…; D7721 weight hist maybe known, D digest n21? use w5/phase outputs. Rphi positive, D-weight trie. Current identity order is baseline .94689781016811920848; alt R2-only tied order with piv[0,1,2,3,4,7,9] had R2 .6032225582098106 but equal Rphi.

## Exact order DP formulation (validate prefix-set cost before trusting)

Order theory: fixed signed kernel D with probability p(d)=u^{wt(d)}/Z. For coordinate prefix set S and next coordinate j∉S, partition D into blocks by values on S; child masses cm_c,c∈{-1,0,1}; parent mass gm; ratio=cm/gm; C=Σ_c (cm_c/gm)^2; cost_phi(S,j)=Σ_blocks gm * φ(C), where φ(C)=? as in phase86 exact DP own_lib `phi_vec(C)= -(C-1/7)*log?` derive exactly by matching direct full-order evaluator; cost_R2(S,j)=Σ gm * (−ln C); cost_RJ(S,j)=−ln(Σ gm·C). R_phi(order)=Σ_i cost_phi(S_i,j_i) − target; min over all n! orders is shortest path on Boolean lattice 2^n states, n·2^(n−1) transitions. Phase86 exact DP script reference: `runs/phase86/pod_e_entropy/members/c7-e-w3/scripts/04_order_exact_86.py` (n12,D153) + own_lib.phi_vec; phase81 w3 `02_order_dp.py`; phase81 w2/w3/w1 C++ order evaluators `order_eval.cpp`,`03_order_search.cpp` etc. Verify cost decomposition exactly for a few permutations against full direct trie evaluator before DP.

For n=21: 2^21=2,097,152 masks; transitions21·2^20=22,020,096. Naive Python impossible; derive optimized C++/parallel DP. Ideas: encode each D row as ternary key in uint64 (3^21<2^34) and compute group masses for every mask efficiently (incremental/Gray-code partition, hash/sort, bitsets uint64 over rows, radix/ternary projection). Need exact optimum or best exact equivalent; if full 2^21 cost table too heavy, seek exact A*/branch-bound with admissible lower bound, meet-in-middle, or other exact proof; clearly distinguish exact complete vs heuristic/bounded. Run full budget on compute. Check cpu cores/RAM.

## Propagation if lower n21 by Δ=.94689781016811920848−Rphi_new>0 (check automatically)

- n30=n21⊕n9 current1.3658630973848301868890538556431993969503… → lowers by Δ.
- n48=n21⊕n27 current2.1860118010448583527468217452165802750968… → lowers by Δ.
- n51=n21²⊕n9 current2.312760907552949395373133759499846783842755… → lowers by 2Δ.
- n57=n21²⊕n15 current2.581280576387224736359533788862168234480593… → lowers by 2Δ.
- n60=n21²⊕n18 current2.713944323996266582825927697286675651931207… → lowers by 2Δ.
- n42=n21² current1.893795620336238416968159807713… → lowers by2Δ; n39=n21⊕n18=1.76704651382814737… lowers byΔ; n36=n21⊕n15=1.6343827662191055… lowers byΔ; n33=n21⊕n12=1.505986090457734414… lowers byΔ; n24? current n24 independent. Periodic families n21^{⊕k}⊕base lower by kΔ; report all affected known records/product families (n21^k, n21^k⊕n9/n15/n18/n12,etc) and new exact values.
If no lower order found, report baseline remains optimal if exact proved, or best heuristic/bounds honestly. Deliver root PHASE92_RESULTS.md/json,BRIEF,BLOCKER,LEDGER,ROSTER,POD_REPORT; members README/submission/scripts/outputs. w1 optimized exact DP/C++ primary; w2 independent exact DP/algorithm verification; w3 theory/prefix validity/direct evaluator/small n validation/cost table sanity/bounds/propagation; w5 PTC audit.
