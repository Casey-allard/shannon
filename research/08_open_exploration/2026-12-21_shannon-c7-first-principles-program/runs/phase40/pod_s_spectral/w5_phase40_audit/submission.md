# w5_phase40_audit — Phase 40 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-189** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; new Gs/hitting recompute semi-audited.

## Deliverables
`README.md`, `submission.md`, outputs `phase40_baselines.json`, `verify_phase40_audit.json`.

## Known baselines
Phase39 general greedy G: D9533,Ea8.334282935661,target4.907747566648,C.018688330382717,RJ.786685063193153,R2=1.082317860028503,Rφ1.594580738672507,Rfull−.927891573025350,rank7,GDᵀ=0; full823542 hitting from w1/lead; H−L=2.058242447593166. n21 direct best D4719 R2=.050201623217962,Rφ1.171275675179,RJ−.015467806188,Rfull.099518007026; shear best R2=.121268174000908,Rφ1.157844119309,D4563; n9 R2=.006290758767.

## Pending
No Phase40 w1/w2/w4/w3 outputs present; additional Gs/optimized orders/candidates unaudited. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (Phase40 outputs)
- w1 trialA seed20261240 residual0/hit true14cols,130.89s; metrics/D pending/running, unaudited.
- **w4 second G seed20261240:** residual0,D8609,Ea8.181779370661,target4.817943919975,C.018522979670,**RJ.794299507409,R2=1.0352919622439192,Rphi1.5555065450925474,Rfull−.8292007465719813**; w4 reports exact hitting all823542 checked; w5 did not independently re-enumerate/recompute. R2/Rphi huge positive, no drop/negative.
- **w2 Phase39 G swaps:**210 swaps/211 evals; best R2=.8406751346764949 perm[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],Rphi1.413064037334,RJ.595472121730,Rfull−.927891573025; bestRphi1.395717411613,R2.858278099553,RJ.611601165630. Still >>direct n21 .050201623/n9 .006290759; no drop/negative.
- w3 cover-strategy qualitative; no impossibility proof.
- Semi-audit pass true/audit_complete true; no finite-only Θ claim.

## w1 new covers now available — verified from saved D
- **trialA:** seed20261240,pool20000,residual0/hit true,14 cols,D7151,rank7,GDᵀ=0; independent D-trie **Ea7.686570575840,target4.526333978660,C.0192059700703,RJ.700780356273,R2=.931881780508,Rφ1.408874933921,Rfull−.573799871539** matches w1.
- **trialB:** seed20261241,pool30000,residual0/hit true,D9143,rank7,GDᵀ=0; independent **Ea8.340031605354,target4.911132743264,C.0188808764875,RJ.767604327509,R2=1.041647418551,Rφ1.517134308954,Rfull−.941527048048**.
- w1 reports full hitting823542 bad0; w5 verified rank,D,GDᵀ and recomputed stats, not full enumeration. Both improve Phase39/w4 second G but are huge positive, far above n21 direct/n9; no drop/R2/Rφ≤0; Rfull negative allowed; H−L2.058242447593>0. trialC killed.
