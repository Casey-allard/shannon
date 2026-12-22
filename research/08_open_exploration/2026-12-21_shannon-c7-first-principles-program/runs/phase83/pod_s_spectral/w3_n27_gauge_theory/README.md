# Pod S / W3 Phase 83 — gauge theory + full-kernel probes on CURRENT n27 D84931 (n21 D7721⊕n6)

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase83, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase83/pod_s_spectral/w3_n27_gauge_theory/` only |
| status | phase-83 partial frozen on parent stop; baseline D84931 reproduced; rowGL1/sign1 exact ties; perm2 order raises; non± scale0/4 valid; replace n6 1/6 valid (worse), n21 0/6 valid, shears completed0–4:3/5 valid best1.3806 worse; **no lower Rphi**; b* margin1.191346924111; no Rphi≤0; no all-n proof |

## 0. Baseline/structure (full kernel D product)

K27=Phase79 w1 n27_new rows; canonical RREF pivots **[0,1,2,3,4,7,11,21,24]**, free cols [5,6,8,9,10,12,13,14,15,16,17,18,19,20,22,23,25,26] (18 free; RREF degrees9×18=**162**); rank9; hitting theorem nonzero7^9−1=40,353,606 bad0 (base full chunked check pass4.2s). Sign stabilizer exact **4** (n21 ±I ×n6 ±I) ⇒ orbit2^27/4=**33,554,432**.
MI cuts k|27−k: k=21 natural rA7,rB2 ⇒ **MI(21|6)=0 product**; k=24 rA8,rB2 MI1ln7; k=3 (3,9)3ln7; k=6(5,9)5ln7;k=9(6,9)6ln7;k=12(7,9)7ln7;k=15(7,8)6ln7;k=18(7,5)3ln7. Only natural21|6 product; k=24 positive1ln7.
Full D direct D21×D6=**84931**, Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.00649848684621476; **Rphi1.2437452145094783** (task1.2437452145094772 diff~1e−15),R2.7755337971462559 (task.7755337971460774 diff~2e−13),RJ.562059886741948 (task.5620598867441311 diff~2e−12),Rfull−.42000420806011984; **gap.468211417363222**; per-symbol .046064637574425; **b* margin1.191346924111219>0**; **Iq26.923880834530397**,ratio**21.647424665789714**.
Full MITM rebuild generic rank9 n27 split13+14; generic hitting chunked early-reject over all40,353,606 coefficient vectors (valid candidates checked full40M).

## 1. Gauge classification/results

* **rowGL9 exact gauge:** 1 random invertible A full MITM+full40M hitting: D84931,Rphi1.2437452145094792,R2.7755337971462568,Rfull−.42000420806011896,hit_pass True,10.36s — exact tie, no lower.
* **column sign±1 exact gauge:** 1 random sign full MITM+full40M: D84931,Rphi1.2437452145094783,R2.7755337971462568,hitpass True,7.42s — exact tie.
* **column permutations order-only:** 2 random full perms Rphi1.932927282 and1.6631302 >base; D/rank/hitting/target/Ea/Cfull/Rfull invariant; Rphi/R2/RJ order-dependent (R2/RJ not captured in partial log for perms).
* **non± column scalings invalid:** 4/4 fail hitting pass (col14×4,col10×3,col17×3,col12×4); only ±1 preserve hitting generally.
* **structural columns:** replace n6-block cols21–26: 6 trials, **1 hit-pass** (col24) Rphi1.636879256539,R2 1.102760898416,7.55s; 5 fail. Replace n21 cols0–20: 6 trials, **0 hit-pass** all fail. Shears K[:,j]+=cK[:,k], trials0–4 completed: **3 hit-pass/2 fail**:
  * dst26,src12,c6: Rphi1.380584146915,R2.818723556854,6.07s;
  * dst14,src20,c3: Rphi1.560233257376,R2 1.022313794581,5.70s;
  * dst14,src0,c1: Rphi1.471768470996,R2.904698815515,9.22s;
  * invalid dst7/src14/c5 (1.64s),dst9/src18/c5(2.13s).
  All valid structural candidates were worse Rphi than base1.243745214509; **no lower Rphi**.
* **Freeze note:** stopped during shear5 on parent instruction. Completed counts: rowGL1,sign1,perm2,scales4,replace_n6 6,replace_n21 6,shears0–4(5). First3 valid structural candidates pass rate: n6 1/6, n211/6? actually0/6, shears3/5. D for valid structural candidates not captured in console log before freeze (only Rphi/R2/sec); rowGL/sign D84931 confirmed.

## 2. Guidance/bounds

* Only structural moves outside rowGL/sign/permutation can alter D/code to lower Rphi; random gauge rowGL/sign exact ties; random permutations raise Rphi strongly.
* Hitting remains main obstruction: non± scalings0/4; n21 column replacements0/6; n6 replacements1/6; shears3/5 in completed sample. Full40M hitting ~4.2s valid, early rejects0.1–2s; full D MITM+stats ~6–10s valid.
* No structural valid candidate lower; best valid structural Rphi1.380584 (shear0) >base; n6 replacement1.63688; shear trial1/3 worse; no R2/RJ lower than base among captured valid structural? captured R2 all ≥.8187>base .7755, so no R2 lower either.
* Candidate directions: structured shears between n21 and n6-block columns, multi-column edits preserving hitting, nonproduct twists; improve n21 M D7721 best per-symbol .045090373 or n6 F per .049474567 (n6 weakest partner); natural product MI0; alternative k=24 cut MI1ln7. Hitting full check needed; D build cost.
* Bounds: Rphi≥R2 strict gap.468211417363; no Rphi≤0 candidate; below n9 .429682791149 needs **.814062423360 (~65.4%)** cut; no theorem/no evidence; no all-n proof; no finite-only Θ; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 3. Files

* `scripts/01_n27_gauge.py` — full evaluator/probes (partial run; frozen per parent stop).
* `outputs/01_n27_gauge.json` — parsed partial completed probes + summary; D for valid structural not captured; rowGL/sign D84931.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.
