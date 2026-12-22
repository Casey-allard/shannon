# Phase 88 — c7-e-w3: verification of n9 K4d73 / lower order-optimized candidate, feasibility/order/probes, n30 propagation

**Status: COMPLETE. All checks PASS: 316/316** (01 baseline 103; 02 guidance/probes 78; 03 order K4d73 12; 04 propagation K4d73 70; 05 order-optimized candidate + n30 53).
Finite, exact-at-stated-scope verification only — **no global proof, no all-n proof, no unconditional Theta; corridor unchanged.**
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Headline result (final, after peer lower candidate arrived)
1. **K4d73 D41 baseline independently verified** (`[[1,0,0,5,5,4,4,0,4],[0,1,0,0,0,2,0,0,3],[0,0,1,0,4,4,0,5,2]]`): RREF rank **3**, pivots **[0,1,2]**, hitting **bad 0 / 342**, **D=41**, R_phi Decimal180 = **0.42702612995651815651159562035543824959627220119363333280537210421679943030226182713199595116589108872945361492302966589775223118242564673726610787677307142782066162810232358655023** (agrees with brief/w5 token at 178/179 digits, |diff| 3e-179; last-digit rounding only). `R2=0.2494375174796327912335…`, `R_J=0.199091953892800177985…`, `R_full=-0.026879713024961853198…`.
2. **Peer-reported lower n9 candidate independently verified exact.** Order-optimized **K_opt = `[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]`** (= w1 identity K column-permuted by [0,2,1,3,4,5,6,7,8]), rank **3**, pivots **[0,2,4]**, hitting **bad 0 / 342**, hit hist `{1:66,2:106,3:98,4:54,5:14,6:4}`, **D=47** (weight hist `{0:1,3:2,4:2,5:4,6:10,7:18,8:10}`, sum 300, digest rows `d1e649…9306`, repr `1c7b2f…f039`):
   - **R_phi = 0.41896528721671097840497395178655201005795595458711909462184703694481325104524139372951832353579216955681596434226662676959149535073306948925580878889804910655234450446612974907174**
   - R2 = 0.14275656579235101056348020822945218637147010737115517555309836347325802583918947121133679476586716715751056280580966744173416367215049176123216119003462506726354024919993079850624
   - R_J = 0.08720945371309407824752307426214122569302102601634981363349970356554360803197585754307978037833605612986766900792714516285027871074271003417166288292435970042691783292570601615404
   - R_full = -0.12452324283567854874150146583391627070394218978633699386346655358377553655165314441975371202467933128653038583547340986936018559402548193431195523559752117946460715375916328362259
   - Exact order DP over all 9!: **identity natural order is a global R_phi optimum**, 120 optimal orders, explicit 9! enumeration min/count agree; DP opt cost 2.2109563940723604. R2/RJ optimal orders `[0,1,7,3,2,4,5,6,8]` / `[0,1,3,7,2,4,5,6,8]` have worse R_phi (.442604…/.459376…); they give R2 .0328537687 / RJ **−0.0359758599** or RJ −.0404577260, not R_phi lowering.
   - w1 identity K exact natural R_phi = **0.4246734368029618857167716610699824225850…**; its DP optimum order is exactly [0,2,1,3,4,5,6,7,8], giving the same optimum .41896528721671097840… (120 optimal orders).
3. **n30 reference update verified exactly.** `n30 = n21 D7721 ⊕ K_opt`: rank **10**, pivots **[0,1,2,3,4,7,11,21,23,25]**, **D=7721·47=362887**, hit all **282,475,248** nonzero words (direct-sum theorem + 100k random full-word sample; not materialized), D weight hist = factor convolution, full-product float trie additive.
   - **R_phi(n30) = 1.36586309738483018688905385564319939695035564136539912194346726069727565656613875748842219103820604179044064601084690648348182145214864702427986612145687896172727852499302774113331** (matches parent expected 1.3658630973848301869… to <1e-18; R2 .74633557298904251317…, RJ .50337832100497335687…, Rfull −.59269856197434649972…, Ea 10.5383900937803133…, target 6.2056638511565477…).
   - Improves Phase87 n30 record (n21 ⊕ K4d73, Rphi 1.37392394012463736499…, D316561) by **Δ = 0.008060842739807178106621668568886239538…**; improves old n30 = n15² (1.37496991210197263878…) by **0.0091068147171424518937…**.
   - Further n9 threshold: any new valid n9 strictly improves this n30 iff **R_phi9_new < 0.418965287216710978404973951786…** (= K_opt); improvement Δ = R_phi9_new_current − R_phi9_new. Formula: blockdiag(K21,K9_new), rank10, piv [0,1,2,3,4,7,11] ∪ (21+piv9_new), D = 7721·D9_new, additive metrics, Z/C_full multiplicative, hitting all 7^10−1 words.
   - n9² = .837930574433… > n18 .820148703660…; n9³ = 1.256895861650… > n27 1.243745214509…; n15⊕n9 = 1.106450243268… > n24 1.099388473121…; thresholds .41007435183…/.41458173817…/.41190351707… all still below .418965, so only n30 improves.

## Files
- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` (own Phase67–87 lineage, no w1/w2/w5 Phase88 code imported); `baseline_data_9.py`; `00_explore_9.py`; `01_verify_baseline_9.py`; `02_guidance_9.py`; `03_order_exact_9.py`; `04_propagation_9.py`; `05_verify_order_optimized_9.py`; `06_build_submission_9.py`; `run_all.sh`.
- `outputs/`: `00_explore.json`, `00_summary.json`, `01_verify_baseline.json`, `critical_words.json`, `02_guidance.json`, `03_order_exact.json`, `04_propagation.json`, `05_order_optimized_candidate.json`, logs.
- `submission.json`. Fresh seeds used here: 880031/880033/880035/880036/880051/880052 (prior Phase87 used 8700xx).

## 1. K4d73 D41 baseline (103/103)
- canonical RREF, rank 3, pivots [0,1,2], free cols [3..8], nullspace dim 6; K sha256 `4d73b4b942934bd8089b2f119322073637ac9727009c128adad3e4bfd1efdcfa` (brief key prefix `4d73b4b942934bd8`).
- hitting: bad 0/342 by three full enumerations + projective-line analysis; rank-3 line theorem (all 57 lines cover 3 value classes) re-derives hit hist `{1:60,2:106,3:108,4:56,5:10,6:2}`, min1/max6/sum882, hits by coord [98]×9.
- critical single-hit words **60**, by col `[12,2,8,10,6,2,16,2,2]`, 3/4 split 30/30, E_j ranks `[3,1,2,3,2,1,3,1,1]`.
- D=41 by MITM (4,5),(5,4),(3,6),(6,3), second vectorized MITM, syndrome-DP histogram and full 3^9 scan; weight hist `{0:1,3:2,4:4,5:4,6:6,7:14,8:8,9:2}`, weight sum 258, negation-closed, kernel-exact. D sha (sorted rows text) `a72b984c…0f82`; repr-sorted `19f2e112…1219`.
- **Digest attribution caveat:** brief token `Dsha25639e46b27…` is the **w2 alternate minimizer's** D digest (`[[1,0,0,5,3,0,5,6,1],[0,1,0,0,0,0,0,5,3],[0,0,1,0,0,5,3,1,4]]`, different rowspace/D41), not the brief's K4d73 representative. Both w2-alt and w1-alt were re-checked: rank3, bad0, D41, identical exact Decimal180 metrics (<1e-170). Documentation mismatch only.
- Decimal80/120/160/180 converged (diffs 1e-76/1e-116/1e-156); Rphi>R2>RJ>0>Rfull; H−L=lnZ; trie nodes [3,9,27,41,41,41,41,41,41] (first injective index 3); Ephi/EL positive levels 0–3, zero 4–8.

## 2. Rank-3 feasibility formula + small probes around K4d73 (78/78)
For `K'[:,j]=K[:,j]+v`, only critical words E_j can lose the unique hit:
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`. With B=RREF(E_j), `U=E_j[:,piv]`, y=Bv: `a·v=u·y`, constraints `u·y∈{0,1}` (c=3) or `{0,6}` (c=4); hence **#feasible v = |Y_j|·7^{3−r_j}** of 343; all feasible replacements keep rank 3. Validated against all 9·343=3087 vectors and all 342 words.
| col | m_j | r_j | \|Y_j\| | feasible v | kernel dim |
|---|---:|---:|---:|---:|---:|
| 0 | 12 | 3 | 4 | 4 | 0 |
| 1 | 2 | 1 | 2 | 98 | 2 |
| 2 | 8 | 2 | 2 | 14 | 1 |
| 3 | 10 | 3 | 4 | 4 | 0 |
| 4 | 6 | 2 | 2 | 14 | 1 |
| 5 | 2 | 1 | 2 | 98 | 2 |
| 6 | 16 | 3 | 2 | 2 | 0 |
| 7 | 2 | 1 | 2 | 98 | 2 |
| 8 | 2 | 1 | 2 | 98 | 2 |
| **total** | **60** | | | **430** | |
- gauge: 36 row shears + 3 row swaps + 20 random GL(3,7) trials preserve rowspace/D/metrics; all 512 ±1 sign patterns are exact gauge (D sign-relabelled, bad0, max metric diff 6.7e-16); all 36 non-sign scalings break hitting with bad=m_j (2..16).
- single-entry edits: 162 total, **65 feasible**, all rank3, predicted=brute for all. Column shears: 486 total, **195 feasible** (9 diagonal sign flips a=5 + 186 off-diagonal), predicted=brute for all; 108 random general replacements predicted=brute, 11 feasible.
- **Exhaustive single-column replacements:** 3087 screened, **430 feasible hitting**, all rank 3, evaluated exactly; **0 strictly below** K4d73 (float 1e-12 or converged Decimal180), **26 exact-to-180-digit ties** (|ΔRphi|≤2e-179): 9 baseline columns, 9 single-column sign flips, 8 further D41 rowspaces (col1 [0,1,3],[0,6,4]; col4 [2,0,4],[5,0,3]; col5 [3,5,0],[4,2,0]; col8 [3,4,1],[4,3,6]). D of feasible candidates ranges **33–51** (`{33:20,35:26,37:2,39:48,41:112,43:180,45:2,47:6,49:12,51:22}`), not monotone in R_phi.
- order landscape 218 orders (natural/reversed/8 cyclic/8 adjacent swaps/200 random seed 880036): **0 below natural**; adjacent swaps 00-01 +6.35e-6, 01-02 +.007904, 02-03 +.051658, 03-04 +.018763, 04-05..07-08 = 0; reversed +.114120; cyclic all positive; random min +4.4e-16 (tie), mean +.138561, max +.296483.

## 3. Exact order DP / all 9! for K4d73 (12/12)
Subset DP over the Boolean lattice (512 states, 2304 transitions) + explicit evaluation of all 9!=362,880 orders: **identity order is a global R_phi optimum**; DP opt cost 2.1092677013138688 = target + baseline R_phi; **756 optimal orders** (explicit count = DP count), lex smallest identity. R2/RJ optimum order `[0,6,2,3,1,4,5,7,8]` gives R2 .030409570810, RJ .018244264899, **R_phi .494252483114 (worse)**. Hence no coordinate order (or column permutation of K) lowers R_phi below .427026129956518…

## 4. n30 propagation before the lower candidate (04, 70/70)
Verified n21 D7721 factor (rank7, piv [0,1,2,3,4,7,11], bad0/823542, D7721, SHA pinned, Decimal180 agrees prior Decimal100/160), n15 D563 factor (rank5, piv [0,1,2,5,9], bad0/16806, Decimal180 agrees prior Decimal160), and n9 K4d73. Then n30 = n21 D7721 ⊕ K4d73 was exact: rank10, piv [0,1,2,3,4,7,11,21,22,23], D316561, hitting all 282,475,248 words, additive Decimal180 R_phi = **1.37392394012463736499567552421208563648867188797191336012699232796926183582315919089089981866830496096307829659160994561164255728384122427229016520933190128299559564862922157861180** (brief token agrees to 177 chars, |diff| 4.1e-177; the last digits are Decimal180 rounding differences in the brief/w5 assembly). It beat old n30=n15² (1.37496991210197263878…) by .001045971977335273787…, with previous threshold Rphi9 < .4270261299565181565…. **Superseded by §5.**

## 5. Lower order-optimized candidate and n30 update (05, 53/53)
See Headline for K_opt/w1 identity metrics, order DP, and n30. Verified: K_opt = K_w1[:, [0,2,1,3,4,5,6,7,8]]; both RREF rank3 bad0/342 with same hit hist; D=47 by four MITMs + full 3^9 scan; D(w1) = coordinate-relabel of D(opt); Decimal80/120/160/180 convergence and identities; DP + explicit all 9! for both representations (identity of K_opt optimal, 120 optimal orders; w1 identity gap +.005708149586250766; w1 optimal order the reported [0,2,1,3,4,5,6,7,8]); n30 D=362887, rank10, piv as above, weight hist convolution, hitting theorem + 100k sample, full-product float trie additive, exact Decimal additive; deltas and other products recorded in `outputs/05_order_optimized_candidate.json`.

## Honest limitations
All statements are finite/exact-at-stated-scope verifications and candidate checks. The global optimum over all rank-3 hitting n9 codes (RREF space 343^6) is **not** proved; order DP is exhaustive only for coordinate orders of each fixed D; no R_phi≤0 candidate found; no all-n proof; no unconditional Theta; corridor unchanged; EOH out of scope.

## Reproduce
```
cd scripts
for s in 00_explore_9.py 01_verify_baseline_9.py 02_guidance_9.py 03_order_exact_9.py 04_propagation_9.py 05_verify_order_optimized_9.py 06_build_submission_9.py; do
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$s" || exit 1
done
# or: sh run_all.sh  (~25 s)
```
