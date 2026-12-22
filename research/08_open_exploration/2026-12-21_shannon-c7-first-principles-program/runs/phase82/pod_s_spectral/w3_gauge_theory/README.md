# Pod S / W3 Phase 82 — gauge theory + random-gauge/structural probes on CURRENT n24 D23163

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase82, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| write scope | `runs/phase82/pod_s_spectral/w3_gauge_theory/` only |
| status | phase-82 complete; full-kernel baseline D23163 reproduced; rowGL3/sign2 gauges exact Rphi ties; non± scalings invalid; random column perms raise Rphi; single-column replacements/shears: line2/10 valid,n211/10,shears5/10, none lower Rphi (best shear1.107304); no lower found; b* margin1.047266532894; no Rphi≤0; no all-n proof |

## 0. Baseline / invariants (full kernel, direct D product)

K24 current = n21(D7721) 7 rows padded3 zeros + row[0^21|1,2,3]; canonical pivots[0,1,2,3,4,7,11,21],free16,degrees128; rank8; hitting5764800 bad0; sign stabilizer4/orbit4194304; natural MI(21|3)=0 product, other cuts positive (Phase80). Full D direct product D21×D3=**23163**; full lexsort trie:
D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838;**Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121;gap.414558254836425;per.045807853880.**
**b* margin=1.047266532893792>0; Iq=23.91857551061478, ratio21.756254586422.** Rphi≥R2 strict; no Rphi≤0 candidate; n24 below n9 .429682791149 needs **.669705681972 (~60.9%)** cut; no theorem/no evidence; no all-n proof.

## 1. Gauge classification

A rowspace/code K is defined by its generator rowspace; metrics depend on D(K)={d∈{0,±1}^24:Kd^T=0}, weights, and coordinate order.
* **Left row GL8 (F7 invertible A, K→AK): exact gauge.** Same rowspace, hitting set, D, weights; hitting5764800/D23163/Rphi/R2/RJ/Rfull unchanged. Verified 3 random invertible A full MITM: D23163 all; Rphi1.0993884731217696–.1217713,R2.6848302182853443–.3450,RJ.4974200783805314–.5376,Rfull−.386924108050013–.0121 (differences ~e−15 numerical); no lower. RowGL does not change geometry.
* **Column sign flips ±1 (K diag(ε) or d_i→ε_i d_i): exact gauge for hitting and metrics.** {3,4} maps to {3,4} under −1; D rows sign-flipped coordinatewise, wt/order-conditionals same; Rphi/R2/RJ/Rfull invariant. Verified 2 random sign vectors full MITM: D23163, Rphi1.0993884731217696/.1217687,R2.6848302182853452; no lower.
* **Column permutations: order-only gauge for D/rank/hitting but NOT Rphi/R2/RJ.** D rows permuted, wt same; target/Ea/Cfull/Rfull invariant; Rphi/R2/RJ order-dependent. Two random full permutations full trie: Rphi1.619383670102 (R2 1.085346162804,RJ.824057149310) and1.537474722587 (R2 1.025895713596,RJ.777570744694), both >base; hitting preserved by permutation theorem. Factor-order-preserving interleavings are exact invariant; arbitrary reorder raises Rphi strongly.
* **Nonzero column scalings a∈F7*\{±1}: NOT hitting gauge.** {3,4} scaled by a=2,3,4,5 maps to sets not containing {3,4} generally. 4 random single-column non± scalings all invalid: col14×3 bad6; col7×5 bad46; col4×4 bad116; col23×2 bad2. Only ±1 preserve hitting universally. Thus arbitrary F7* column scaling is structural, not gauge; hitting constraints restrict.
* **Column replacements / shears: structural moves changing D/code/hitting.** Random single-column replacements and adding c×another column generally change D and may violate hitting; valid subsets large/bad varying; none lower Rphi below base in sample.
* **Order vs gauge summary:** rowGL8 / sign±1 = exact metric gauge; column permutation = order gauge (Rphi/R2/RJ change, D/rank/hitting/Rfull/target/Ea/Cfull invariant); non± scaling, column replacement, column shear = structural (D changes if hitting-valid; hitting often breaks).

## 2. Probes (small sample, full MITM D rebuild+hitting5764800)

All full kernel (generic rank8 hitting all5,764,800 coeffs; generic 12+12 MITM D; full trie); runtime total16.8s including row/sign/perm/scaling/replace/shears.
* **rowGL (3 trials):** 3/3 valid D23163; Rphi best/base tie1.0993884731217713; none lower.
* **sign gauge (2):**2/2 valid D23163; exact tie; none lower.
* **random column permutations (2):** Rphi1.61938367,1.53747472 >base; D23163/Rfull invariant; none lower.
* **non± scalings (4):**0/4 hitting-valid; bad counts6,46,116,2.
* **replace line-block columns21–23 (10):** **2 valid,8 invalid** (hit rate20%); valid:
  * col21,D35021,Rphi1.507285563930,R2.965064435272,RJ.695509496948,Rfull−.912629305012;
  * col21,D29817,Rphi1.335470809213,R2.779676546651,RJ.569003735434,Rfull−.825473861711; both worse Rphi.
* **replace n21 columns0–20 (10):** **1 valid,9 invalid** (10%); valid col16,D33849,Rphi1.535272132974,R2 1.017567190906,RJ.733593945324,Rfull−.741877449926; worse.
* **column shears K[:,j]+=cK[:,k] (10):** **5 valid,5 invalid** (50%); valid:
  * dst21,src9,c3,D24273,Rphi1.323870305895,R2.811653563009,RJ.605395484732,Rfull−.446591032825;
  * dst3,src22,c6,D27171,Rphi**1.107303851049** (closest),R2.694234427500,RJ.478584290208,Rfull−.533929121208;
  * dst7,src12,c5,D24375,Rphi1.223923085507,R2.781320715892;
  * dst21,src17,c1,D28473,Rphi1.204331456202,R2**.647358183214**,RJ**.440550310599**,Rfull−.621932876050 — R2 and RJ lower than base while Rphi higher; R2/RJ trade;
  * dst11,src20,c4,D25545,Rphi1.360910167114,R2.869249604280.
  * **No shear lowers Rphi in 10 trials.**

## 3. Guidance / what can lower

* **Only structural moves outside rowGL/sign/permutation gauges can lower Rphi.** RowGL/sign are exact invariance; permutations/order change Rphi/R2/RJ but random far permutations raise Rphi; interleavings preserving internal order invariant.
* Hitting is the main filter: random line replacement20% valid, n21 col10%, shears50%, non± scalings0/4. Full hitting5764800 needed per candidate; full D MITM fast enough (~16.8s total sample).
* Current baseline is a strong structured product; random structural edits mostly raise Rphi. Closest shear dst3/src22/c6 achieved1.107304 (+.007915 above base) with D+4008 and R2 slightly higher; shear dst21/src17/c1 lowers R2/RJ markedly but raises Rphi; useful only for R2/RJ-targeted order/trade.
* Candidate directions: structured shears between n21 and line-block coordinates, multi-column edits that preserve hitting, nonproduct twists/coupling, and improving n21 M (D7721, best per-symbol .045090373) so n24=M⊕L3 improves additively; line partner L3 all hitting F7^3 lines equal, weakest per .050830221; product MI natural0 but other cuts positive.
* Order: random full reorder raises Rphi; targeted block9↔11/n21 internal order can preserve Rphi and lower R2 (Phase81 n33; n24 all276 single swaps tie at best) — R2-oriented only, not Rphi.
* Bounds/track Rphi≥R2 strict gap.414558255; b* margin1.047266533 positive; Iq ratio21.756254586; no Rphi≤0/all-n; no finite-only Θ.

## 4. Files

* `scripts/01_gauge.py` → `outputs/01_gauge.json` — baseline full stats; full rank8 hitting/MITM D; rowGL/sign/perm/scaling/replacement/shear probes; summary; timings.
* Pinned run: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache/other-pod writes.

## 5. Verdict / gaps

**Verified/computed:** baseline D23163,Z10.509473441956604,Ea8.259498469962313,target4.863709791306613,Cfull.011369900944571838,Rphi1.0993884731217713,R2.6848302182853461,RJ.4974200783805376,Rfull−.3869241080500121,gap.414558254836425,per.045807853880,b* margin1.047266532894,Iq23.91857551061478,ratio21.756254586422. **Gauge:** rowGL3+sign2 exact ties D23163/no lower; perm2 order-only raise Rphi; non± scaling0/4 valid. **Structural sample:** line replacement2/10 valid (best1.335471 >base), n21 replacement1/10 valid (1.535272), shears5/10 valid (best Rphi1.107304 >base; shear trial6 lowers R2 .647358/RJ .440550 at Rphi1.204331). **No lower Rphi found (27 full-kernel structural/gauge full evals plus order probes).** **Limits:** small random samples only; no exhaustive structural/search; no lower candidate; no Rphi≤0/all-n; no finite-only Θ claim; corridor unchanged \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\).
