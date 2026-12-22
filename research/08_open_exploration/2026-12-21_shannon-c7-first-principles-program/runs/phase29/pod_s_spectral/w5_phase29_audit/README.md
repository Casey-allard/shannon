# w5_phase29_audit — Phase 29 final audit (n12 products, order scan, w2/w4)

**Worker:** `c7-s-w5` · **task-156** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase29/pod_s_spectral/w5_phase29_audit/`.
**Status:** re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancies empty.

## Files
- `scripts/phase29_audit.py` — independent D-trie evaluator at n6/n9/n12; `outputs/phase29_audit.json`.
- `outputs/phase29_audit.log`, `outputs/verify_phase29_audit.json`.

## Independently verified n12 values
D-trie; H−L=8ln7−12lnθ=1.1761385414818104. All n12 K dim4: 2400 nonzero, 0 hitting failures, uniform K⊥ size7^8 exact P12.
- leadK⊕leadK D169: R2=.380506946052,Rφ=.657640101119,RJ=.211297533799,Rfull=−.130694001636.
- **K*⊕K* D121:** base R2=.061494215950,Rφ=.656389156946,RJ=−.040796239919,Rfull=+.096342222157,C=.112885980272,target=2.085034771661.
- leadK⊕K* D143: R2=.221000581001,Rφ=.657014629032,RJ=.085250646940,Rfull=−.017175889740.
- n9 bestR2⊕line D117: R2=.087541969856,Rφ=.668922237743,RJ=.060428640989,Rfull=.084426995957.
- n9 bestRphi⊕line D123: R2=.342702698740,Rφ=.582173454103.

## w1 order-scan minima independently recomputed
Using w1 K* basis convention [0,2,3,1,1,0],[1,5,3,2,0,2]:
- **K*⊕K* min R2 order [6,9,7,0,8,3,4,5,2,11,10,1]:** independent **R2=.043910864451** (matches w1), RJ=.005354763912,Rφ=.654844100390,Rfull=.096342222157; D121,bad0,Ea=3.540783115212,target=2.085034771661,C=.112885980272. This is global lowest R2 across all n12 results.
- **K*⊕K* min Rφ order:** independent **Rφ=.639585159641** (matches w1 .63958515964097); R2=.192990484878,RJ=.077958298649,Rfull=.096342222157.
- w1 also reports lead⊕lead R2 min .119450131034, K*⊕lead/lead⊕K* .081680497742, n9 R2 .08754197, n9 Rphi R2 .189927572688; all R2/Rφ positive; R_J negative K*⊕K* base; Rfull negative lead⊕lead/mixed. No nonpositive R2/Rφ.

## w2 shear audit
8725 sampled of 588245 possible (5 keys×117649). Reported/minima R2/Rφ attained at u=0 split; no shear lowered below split; best R2=.087541969856,Rφ=.582173454092,RJ min=.034997508545. Independent w2 witnesses: bestR2 rows D117,R2=.087541969856,Rφ=.668922237742,RJ=.060428640989,bad0; RJ witness rows D149,RJ=.034997508545,R2=.103283139438,Rφ=.682171337526,bad0; matches w2 min. Sampling not exhaustive; no nonpositive among sampled/witnesses.

## w4 broad search audit
5559 tested, negative_count0. **best_Rφ rows [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]]**, perm[0,1,8,6,9,10,5,3,2,4,11,7]: independently **2400 nonzero,0 hitting bad,D141,Z3.241831803465,C=.111068502502,Ea=3.812281431596,target=2.244909977707,RJ=.272202479484,R2=.348599872351,Rφ=.573899143626,Rfull=−.047301849339**. Matches w4; lowest Rφ among all n12 results. w4 best searched R2=.0899069 (above baseline .08754197 and K*⊕K* order-min .043910864); w4 summary omitted K*⊕K* so its best_R2 not global min. No R2/Rφ≤0 in 5559 tested.

## Conclusion
All independently verified R2/Rφ positive: global lowest R2=.043910864451 (K*⊕K* order-min); lowest Rφ=.573899143626 (w4 best Rφ). R_J can be negative (K*⊕K* base −.040796); R_full can be negative (lead⊕lead −.130694, mixed −.017176, w4 bestRφ −.047302). No nonpositive R2/Rφ candidate; w2 sampling/w4 search not exhaustive. Float64 finite sums; hitting exact; no interval/rational cert; no finite-only Θ claim.
