# Pod S / W3 Phase 96 — multi-column / rank1 F2 U coset mixing for n24, n45, n48; VALIDATED STRICT LOWER candidates

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (timeline solve-phase96, tree-6be26c8968d658d3; parent `c7-pod-s`) |
| scope | `runs/phase96/pod_s_spectral/w3_n24_n45_n48_multicol_U/` only |
| status | **VALIDATED — all three candidates strict lower Rphi**; earlier validation run had a coset-MITM left-index bug and was invalid; **fixed, rerun, internally consistent**; n24 direct D stats match coset formula diff0.0; n45/n48 full EC via exact coset breakdown; Decimal120 exact; ranks8/15/16; D sizes exact; triangular hitting theorem bad0 |

## 0. Baseline inputs / construction

* Full n21 coset spectrum Phase94 PodE w1: R21coset(0)=.9468978101681191 (Z=7.832192218161073), R21coset(±t*)=.946302473908208 at ±t*, t*=(0,0,3,0,0,6,0); full arrays R21_spec/R2/RJ/Rfull/Ea loaded read-only. Coset sizes: t=0 →7721; ±t*→7517 each; Z equal7.83219221816107 (confirmed by direct MITM retrieval; official Phase94 component files agree).
* F2 B-first `K_new=[[U,K_A],[K_B,0]]`, A=K21 rank7. Rank1 targeting t*: `U=t*⊗w`, w∈F7^{nB}; then Uy=t* ℓ(y); for w single coordinate ℓ∈{0,±1}, Uy∈{0,±t*}. General exact F2 formula (Z21 constant):
  `Rphi(U)=R_Bbase + Σ_{y∈D_B} p_B(y) R21coset(-Uy)`; full EC = B base EC_lowlevels concatenated with p_B-weighted A coset EC levels; Ea additive; target; Cfull=p0²C0+p+²C_*+p−²C_*; Z=Z_B(p0Z0+p+Z_*+p−Z_*).
* Rank1 search: n24 exhaustive all w on D3 (343) → w=[1,0,0]; n45 random400 + all single-coordinate + coordinate descent on D24 col w → w=e_col10; n48 random250 + singles/descent on D27 → w=e_col16. Search time4.77s. Full spectra of R21/R21_R2/R21_RJ/R21_Rfull/E21 used.

## 1. VALIDATED strict-lower candidates

### n24 — w=[1,0,0], U7×3 col0=t*
* K rows saved in `outputs/02_validation.json`; rank **8**, pivots[0,1,3,4,5,6,7,14].
* Coset breakdown: y∈D3: y=0→t0 coset7721; y=(1,1,6)/(6,6,1)→t∓t* cosets7517 each. **D=22,755**; direct D rows rebuilt in memory; direct stats vs combined **diff0.0**.
* Full trie: **Rphi=1.0992368116137712** (Decimal120 `1.099236811613770282729227409438451878214052738885...`), R2=.6917763957124308, RJ=.4987793032702239, Rfull−.4339722721912871, Ea8.392437538270013, target4.941992637477815, Cfull.01102025467482141, Z10.509473441956604.
* Current old n24 exact=R21(0)+R3=.1.0993884731217695325... ⇒ **delta=+.00015166150799924978897 lower**; Decimal exact delta string in JSON. **CONFIRMED NEW n24 RECORD.**

### n45 — w=e_col10 of B=n24, U7×24 col10=t*
* Partner B=current n24=M21⊕L3 rank8 D23163; A=K21 rank7. K rows explicit saved; rank **15**, pivots[0,1,2,3,4,7,10,11,21,24,25,26,27,28,35].
* Coset breakdown: D24 rows y products; y10 categories counts [6207,8478,8478] (rows digit10=0,1,6); D=6207*7721+2*8478*7517=**175,382,499** exact.
* Full EC/stat combine exact: **Rphi=2.0459904883887** (Decimal120 `2.045990488388698881737000077151825020981509334824...`), R2=1.3019567886890577, RJ=.9187658202591571, Rfull−4.306335111654128, Ea16.014028335782626, target9.430062454550331, Cfull.005953789669688589, Z82.31221610906297.
* Old n45 exact=2R21(0)+R3=2.04628628328988874100... ⇒ **delta=+.00029579490118985926528 lower**. Also beats Phase96 w2 additive n42new+L3=2.0459904883888079 by ≈1.090e−13. **CONFIRMED NEW n45 RECORD.**

### n48 — w=e_col16 of B=n27, U7×27 col16=t*
* Partner B=current n27=n18 D2069⊕n9Kopt D47 rank9 D97243; A=K21 rank7. K rows explicit saved; rank **16**, pivots[0,1,2,3,5,9,16,18,20,22,27,28,29,30,31,38].
* Coset breakdown: D27 rows y products D18×D9; y16 categories counts [26085,35579,35579] (rows digit16=0,1,6); D=26085*7721+2*35579*7517=**736,296,971** exact.
* Full EC/stat combine exact: **Rphi=2.18571600614367** (Decimal120 `2.185716006143668493481541833662387360393226843619...`), R2=1.280891492701036, RJ=.8801054216632949, Rfull−4.97969039821063, Ea17.15751287694403, target10.103417741106833, Cfull.005953789669688589, Z110.44903202719118.
* Comparisons: **Phase95 refreshed current n48=new n30+n18=2.18578192322747821997... ⇒ delta=+.00006591708380972648775 lower**; old n48=2.1860118010448586 lower by=.00029579490119. Also beats Phase96 w2 additive n39new+n9=2.1857160061468227 by ≈3.154e−12. **CONFIRMED NEW n48 RECORD.**

## 2. Hitting / rank / D / exactness

* **Ranks confirmed 8/15/16** by explicit K construction and RREF.
* **Hitting bad0 by triangular block theorem:** nonzero coefficient split (α∈F7^7 top, β∈F7^{rB} bottom) of K_new=[[U,K21],[K_B,0]] gives codeword (βK_B+αU, αK21). If α≠0, second block αK21 is nonzero hitting codeword (K21 bad0); if α=0,β≠0, first block βK_B hits (K_B is D3 line / current n24 / current n27, all factor-theorem hitting bad0; D3 line bad0, n24/n27 hit0). Thus hitting bad0 over all7^rank−1 nonzero coefficients for rank8 (5,764,800), rank15,rank16.
* **D exactness:** n24 full D rows direct 22,755 with stats diff0.0; n45/n48 exact coset breakdown (sum counts×coset sizes) and exact coset formula; D arrays too large (175M/736M rows) so cosine-breakdown+full EC/Decimal used, per prompt allowance.
* **Coset sanity after fix:** retrieved cosets sizes7517,7517; Z all7.832192218161073/.074/.073; Rphi .9468978101681191/.9463024739082169/.9463024739082178 matching official Phase94 w1 exact component files. (First validation run was INVALID due to using sorted-left-index oL[rep] rather than original left index rep; bug identified/fixed, all outputs above are rerun consistent.)
* **Decimal120 exact:** official Phase94 w1 exact R21 coset Rphi strings + n30_lib decimal_stats_D(D3 signed) + exact u^wt category p weights; formulas; values and exact deltas saved in JSON. Float vs Decimal agrees ≤~1e−15.

## 3. Propagation / guidance

* **New n24** Rphi1.09923681161377028..., Δ24=.00015166150799924979; **new n45**2.04599048838869888..., Δ45=.00029579490118985927 vs old; **new n48**2.18571600614366849..., Δ48=+.00006591708380972649 vs refreshed Phase95 n48 (and Δ=.00029579490119 vs old).
* Any additive record containing old n24/n45/n48 can replace by new factor lowering by Δ per copy; w2 Phase96 already propagated new n42/n39 to n45/n48/n51; our direct n45/n48 are tiny (1e−13/3e−12) below w2 additive values, so use direct validated values; n51 refreshed n30new+n21/ w2 additive n42new+n9 need recompute from whichever lower factor; n30 Phase94 record unchanged (only n21,n9 factors, no n24/n45/n48). Other records without these factors unaffected. Higher records e.g n48+n24 etc propagate additive per copy; no full global DP claim.
* No Rphi≤0; no theorem/no evidence/no all-n proof; no finite-only Θ claim; corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.

## 4. Files

* `scripts/01_search_multicol.py` → `outputs/01_rank1_search.json` (+log): rank1 search candidates/coverage.
* `scripts/02_validate_candidates.py` → `outputs/02_validation.json` (+log): explicit K rows, pivots, D sizes, cosets, full EC arrays, float stats, Decimal exact, comparisons, propagation.
* Pinned python `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no git/installs/pycache/outside writes.

## 5. Verdict

**CONFIRMED** strict lower Rphi n24,n45,n48 via validated rank1 multi-column F2 U mixes using full n21 coset spectrum; rank/D/Z/hitting triangular theorem/full EC/Decimal120 consistent. n24 direct D check diff0.0. Earlier invalid validation corrected. **n24 new=1.099236811613770...; n45 new=2.045990488388698...; n48 new=2.185716006143668...**; propagation additive as above. Limits: rank1 U restricted/targeted t*; random/local search not exhaustive general U; no Rphi≤0/all-n; no finite-only Θ.
