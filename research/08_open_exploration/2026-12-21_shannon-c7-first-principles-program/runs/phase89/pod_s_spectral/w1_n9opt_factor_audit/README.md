# Phase 89 / Pod S / worker `c7-s-w1` — independent audit of n9 Kopt and supporting factors

**Write scope:** only `runs/phase89/pod_s_spectral/w1_n9opt_factor_audit/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes. Full-kernel MITM/direct D rebuild; no D-slicing.

## Bottom line — headline Kopt verified; flag nonunique tie and w1 field-labeling caveat

- **PHASE88_RESULTS headline Kopt A** `[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]` independently verified with full-kernel MITM split4+5 D rebuild, full hitting342, rank3:
  - **D=47**, rank3,piv[0,2,4], hitting nonzero342 **bad0**, Z=2.4159773526158603, D weight hist `[1,0,0,2,2,4,10,18,10,0]`.
  - **R_phi=.41896528721671067** (advertised .4189652872167109784; diff −3.3e−16); **R2=.1427565657923504** (adv .143? exact advertised .1427565657923510106; diff −6.1e−16); **R_J=.08720945371309363** (adv .08720945371309407825; diff −4.4e−16); **R_full=−.1245232428356784**; **E_a=3.0431395869292013**; **target=1.7919911068556507**; **C_full=.18872433680952672**; EC length9 in `01_factor_audit.json` (first5 .5267142899587692,.731330621720319,.5598965418128148,.7656521106667508,.9247949246536158; rest1.0).
- **w1 `order_optimized_K` B** `[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]` **also independently reproduces ALL advertised headline metrics** (Rphi .41896528721671067,R2 .1427565657923504,RJ .08720945371309363,Rfull same,D47,Z hist same; EC identical to A within0.0).
- **Equivalence check:** exhaustive over all9!=362880 column permutations: **A and B are NOT coordinate-equivalent** (B_to_A found false; C_to_A false; tested362880 each). C is coordinate-equivalent to B (perm [0,2,1,3,4,5,6,7,8], swapping cols1,2) — true. So **two coordinate-inequivalent n9 candidates tie at the advertised R_phi/D/R2/RJ/Rfull/Ea/target/Cfull float values**; headline A is nonetheless valid (not a mismatch in its numbers), and B is also a valid tie witness.
- **Identity/ordering caveat:** C=`[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]` = B permuted to identity order; verified **Rphi=.4246734368029619,R2=.14209591345567207,RJ=.09119397710387012,Rfull same,D47**. This exactly matches PHASE88_RESULTS `identity_Rphi=.4246734368...` and w1 `06_validate_newbest_gsC_latest.json` top-level metrics `.42467343680296...` whose **K_rref=C**; however that file's `order_optimized_K` field is B which itself gives `.41896528721671`. Thus w1 validation file's top-level Rphi describes its **identity K_rref C**, while its listed `order_optimized_K` B gives the advertised optimized `.418965...`; this is a field/labeling caveat, not a failure of the headline A. `06_validate_order1.json` has K_rref A and metrics .418965 matching headline. All rows/EC/digests saved in `01_factor_audit.json`; permutation results `02_coordinate_equivalence.json`.

## 1. Supporting factors (full-kernel, independent)

| factor | rank | D | full hitting | Z | Rphi | R2 | R_full | advertised diffs |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | ---: | :--- |
| n21 current D7721 |7|7721| full823542 **bad0** |7.832192218161073|.9468978101681351|.6035790071966884|−.4681753191386666|Rphi−1.6e−14,R2+2.9e−15,Rfull−4e−16 vs .9468978101681191/.6035790071966929/−.46817531913866617|
| n18new D2069 |6|2069| full117648 **bad0** |5.836946568352741|.8201487036600725|.5210083565050341|−.36613454723494376|Rphi−2.5e−14,R2+3e−15,Rfull−2e−15 vs adv|
| n12 current D153 |4|153| full2400 **bad0** |3.241831803464918|.5590882802896218|.3340663669789743|−.14440468029020392|Rphi−4.4e−15,R2+4e−15,Rfull−4e−15 vs adv|

- Rows verified from source: n21 current rows from Phase77/79/80; n18new rows from Phase79 w2 `01_lifts.json` factors.n18new.K_rows; n12 rows from Phase86 witness. Full rows, EC length n, D weight hist and `D_sha256_sorted` digests saved in `01_factor_audit.json` for all factors and A/B/C. All values match advertised within floating rounding; no mismatch in factor metrics.

## 2. Method / timing

- n9: full-kernel MITM split4+5 (D4=81,D5=243 -> F7^3 codes343), full hit342, fast_stats_m3; direct D weight hist; total D weight sum Z2.4159773526158603. n21 MITM10+11 full D7721/hit823542 + p36 stats; n18 MITM9+9 D2069/hit117648 + fast stats; n12 MITM6+6 D153/hit2400 + fast stats. Total audit1.63s; equivalence search ~9.2s for three target checks (all9! each).
- n9 A/B/C D sets all D47, same weight hist; A/B EC identical; C EC differs (ordering).
- No Rphi≤0; no finite-only `Theta(C7)` claim. This is an audit phase, no search/new record claim beyond verification of A/B/C.

## Files/reproduce

- `scripts/fast_stats_m3.py`, `n9_search_lib.py`, `n21_lib.py`, `n12_search_lib.py`, `n18_lib.py`, `01_factor_audit.py`, `02_coordinate_equivalence.py`.
- `outputs/01_factor_audit.json`, `02_coordinate_equivalence.json`, `summary.json`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
