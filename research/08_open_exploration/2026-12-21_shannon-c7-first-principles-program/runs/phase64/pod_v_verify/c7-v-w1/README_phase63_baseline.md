# c7-v-w1 — Phase-63 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 63 (goal round 62), shared task-250, tree tree-6be26c8968d658d3. Write scope only runs/phase63/pod_v_verify/c7-v-w1/; phase0–62 read-only. Pinned env as assigned. Baseline docs README_phase62_baseline.md, submission_phase62_baseline.md; phase62 hash baseline outputs/phase62_hashes_baseline.json.

## Answer — NEW tensor-product records (own full-trie products)

Own from-scratch factors/kernels and **full sequential-trie evaluation on the Cartesian D product** (not only additive shortcut) verified:
- **n15 = n12 D153 ⊕ n3 L=(1,2,3):** rank5, **D459**, brute hitting bad0/16806, **R_phi `.7115789432432664`**, R2 `.41531757806761815`, R_J `.3330457785412815`, R_full `−.06315346920155118`. Beats old n15 `.7217439711627711` by **`.0101650279195`**.
- **n18 = n12 D153 ⊕ n6 Rphi-min:** **rank6** (NOT7; K6min rank2), **D1683**, brute hitting bad0/117648, **R_phi `.8559356846309738`**, R2 `.506021156928528`, R_J `.3976855869025768`, R_full `−.09623356921165716`. Beats old n18 `.8593655822982713` by **`.0034298976673`**.
- **n21 = n12 D153 ⊕ n9 C1:** rank7, **D6273**, structural hitting all nonzero823542, **R_phi `.9887710714387499`**, R2 `.5955178546304403`, R_J `.4544241405895475`, R_full `−.19154912281076086`. Beats old n21 `.9989360993582503` by **`.0101650279195`**.
- **n24 best tested:** n12² rank8, **D23409**, structural hitting all nonzero5764800, **R_phi `1.1181765605792249`**, R2 `.6681327339579015`, R_J `.5035891349066084`, R_full `−.28880936058040696`.
  - n15×n9: rank8,D18819,R_phi `1.1412617343923905`,R2 `.6767690657190739`,R_J `.535675351679779`,R_full `−.11029791172210768`.
  - n18×n6: **rank8 (NOT10)**,D18513,R_phi `1.1527830889723116`,R2 `.6779759468780346`,R_J `.5435766063533247`,R_full `−.048062458133109054`.
  - n6⁴: **rank8 (NOT12)**,D14641,R_phi `1.1873896173654162`,R2 `.6878191597982077`,R_J `.5835640778006796`,R_full `.19268444431418796`.

**All new values positive and ABOVE n9 `.429682791149`; no R_phi≤0, no below-n9, no counterexample; no global/all-n positivity or Θ proof.** R_phi actual tested positive unproved. Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114).

## Factors (own independent)
- **n12 D153:** rows `[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`,rank4,piv[0,1,2,3],hitting bad0/2400,D153; R_phi `.5590882802896151`,R2 `.33406636697896497`,R_J `.2517945674526265`,R_full `−.14440468029020348`,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838934.
- **n3 line L=(1,2,3):** rank1,piv[0],D3,hitting bad0/6; R_phi `.1524906629536505`,R2=R_J=R_full `.08125121108865302`,Z1.341830377654359,Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362.
- **n6 Rphi-min — rank2, NOT rank3:** canonical rows `[[1,0,3,4,6,2],[0,1,0,3,2,0]]`,rank2,piv[0,1],D11,hitting bad0/48; R_phi `.29684740434135803`,R2 `.17195478994956348`,R_J `.14589101945006488`,R_full `.04817111107854677`,Z1.8005087623960396,Ea1.7703915576058784,target1.0425173858302763,Cfull.33598508935985066,EC `[.5567064338431001,.5918465348337798,.9247949246536157,1,1,1]`. Alternate PodS w1 rows `[[0,0,0,1,2,3],[3,1,2,0,0,1]]` are a different rank2 rowspace (RREF `[[1,5,3,0,0,5],[0,0,0,1,2,3]]`,piv[0,3]), also D11,hitting bad0/48, with identical metrics/EC; product n18 using either gives same recorded values within e−14. Brief predicted `.296847404346`/rank3 was rounded/incorrect; exact `.296847404341358`.
- **n9 C1:** rows `[[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`,rank3,piv[0,1,6],D41,hitting bad0/342; R_phi `.42968279114913055`,R2 `.26145148765148174`,R_J `.20262957313767171`,R_full `−.047144442520557606`,Z2.4159773526158603,Ea2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208.

## Additivity / D / hitting / rounding
Own full sequential trie on Cartesian D product: D products 459/1683/6273/23409/18819/18513/14641 match D_A·D_B. Additivity differences R_phi≤~2.7e−14,R2≤~5.8e−14,R_full≤~1.2e−15,R_J≤1.4e−12 (floating summation). C_full multiplicative,R_full additive. Target/Ea additive. Factors all-nonzero hitting brute bad0 (n12 2400,n3 6,n6 48,n9 342); n15 brute16806 bad0; n18 brute117648 bad0; n21/n24 structural theorem: any nonzero product coefficient tuple has a nonzero factor codeword, which hits (has coordinate3 or4) by factor brute checks, hence every nonzero product codeword hits.

Brief predicted `.711578943244/.855935684636/.988771071439`; own exact `.7115789432432664/.8559356846309738/.9887710714387499` (differences few e−12 from rounded n6/inputs). Use exact trie values. Worker outputs (Ew5 PASS4, PodS w1/w4,w2,Ew4) match own; PodS w2 2401 n15 shears best s0 baseline,80 n18 twists best base, order swaps/interleave no R_phi lower; alternative n6 factors worse. PodS w5 early audit passfalse no outputs then; superseded.

## Carried
New n15 .7115789432432664(D459,rank5),n18 .855935684630974(D1683,rank6),n21 .98877107143875(D6273,rank7),n24 best n12²1.118176560579225(D23409,rank8) records; old n15 .7217439711627711,n18 .8593655822982713,n21 .99893609935825 superseded; n12 D153 R_phi .5590882802896151 R2 .334066366978965 positive; n24 alternatives above. Finite n positivity only, not all-n proof; R_phi≤0 none. n9 .429682791149,n6 .296847404341358,n3 .15249066295365; most-neg finite n12 R2 D149 `−.098152577055`/R_phi+.643255619926; D173 `−.091859078475`/R_phi+.626351; R2 positivity refuted finite n12; R_phi actual tested positive unproved.

## Receipts
outputs/selftest_phase63.json,outputs/phase63_claim_audit.json,outputs/tensor_phase63_audit.json,outputs/own_tensor_phase63.json,outputs/own_hitting_phase63.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
