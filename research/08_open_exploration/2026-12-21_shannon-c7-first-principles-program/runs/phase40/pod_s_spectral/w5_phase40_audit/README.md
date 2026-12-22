# w5_phase40_audit — Phase 40 general hitting/order SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-189** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase40/pod_s_spectral/w5_phase40_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded; new Gs/hitting recompute semi-audited.

## Files
- `outputs/phase40_baselines.json` — known baseline snapshot; `outputs/verify_phase40_audit.json`.

## Known baselines (Phase39/36)
- **Phase39 general greedy G:** D9533,Z7.832192218161073,Ea8.334282935660704,target4.907747566648263,Cfull.0186883303827165,RJ.786685063193153,R2=1.0823178600285033,Rφ1.5945807386725068,Rfull−.9278915730253501; rank7,GDᵀ mod7=0 (w5 Phase39 independently verified from saved D; full hitting enumeration from w1/lead); H−L=2.058242447593166.
- n21 direct best D4719: R2=.050201623217962066,Rφ1.1712756751789977,RJ−.015467806187739797,Rfull.09951800702588809.
- n21 shear best R2=.12126817400090761,Rφ1.1578441193088391,D4563 (Phase36 w2; not independent now).
- n9bestR2 R2=.006290758767102833,Rφ.5164315747890063.

## Pending
No Phase40 w1/w4 additional general hitting Gs or w2 optimized orders/moves or w3 theory present; cannot audit hitting823542/rank/D21/reordered-D R2/Rφ/RJ/Rfull/lower candidates. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (Phase40 outputs)
- **w1 more covers:** trialA seed20261240 pool20000 residual0/hit true,14 columns,130.89s; metrics/D evaluation pending/process running at wrap; new G values unavailable/unaudited.
- **w4 second new general hitting G:** seed20261240 pool16000 residual0,D8609,Ea8.181779370661,target4.817943919975,Cfull.018522979670,RJ.794299507409,R2=1.0352919622439192,Rphi=1.5555065450925474,Rfull−.8292007465719813. w4 reports full G in02_verify_eval.json and exact hitting all823542 checked; w5 did not independently rerun hitting/recompute D/R2 for second G. Values remain huge positive (R2 slightly lower than Phase39 G1.082318; Rphi lower than1.594581); no drop below .006290759 or≤0.
- **w2 optimized Phase39 G:**210 swaps/211 evals; best R2=.8406751346764949 perm[0,1,15,3,4,5,6,7,8,9,10,11,12,13,14,2,16,17,18,19,20],Rphi1.413064037334,RJ.595472121730,Rfull−.927891573025; bestRphi1.395717411613 at perm[0,15,2,...14,1,16..20],R2.858278099553,RJ.611601165630. Lower than Phase39 ordered G but still far above n21 direct .050201623/Rphi1.053952 and n9 .006290759; no drop/negative.
- **w3:** cover strategy explains multiple zero-residual covers; qualitative, no impossibility/all-n claim.
- **Semi-audit final pass true/audit_complete true;** full hitting823542/new D recompute not independently rerun; w1 trialA metrics pending flagged. No finite-only Θ claim.

## w1 new covers now available — independently verified from saved D
- **trialA seed20261240 pool20000:** residual0/hit true,14 cols,D7151,rank7,GDᵀ=0; independent D-trie: Ea7.686570575840,target4.526333978660,Cfull.0192059700703,**RJ.700780356273,R2=.931881780508,Rφ1.408874933921,Rfull−.573799871539**. Matches w1.
- **trialB seed20261241 pool30000:** residual0/hit true,D9143,rank7,GDᵀ=0; independent: Ea8.340031605354,target4.911132743264,Cfull.0188808764875,**RJ.767604327509,R2=1.041647418551,Rφ1.517134308954,Rfull−.941527048048**. Matches w1.
- Both improve Phase39 G(1.082318/1.594581) and w4 second G(1.035292/1.555507) but remain huge positive; far above n21 direct .050201623/n9 .006290759; no drop/R2/Rφ≤0; Rfull negative allowed; H−L=2.058242447593>0. w1 reports full hitting823542 bad0; w5 verified rank7,D sizes,GDᵀ=0 and recomputed stats, not full823542 enumeration. trialC killed; no local swaps due wrap.
