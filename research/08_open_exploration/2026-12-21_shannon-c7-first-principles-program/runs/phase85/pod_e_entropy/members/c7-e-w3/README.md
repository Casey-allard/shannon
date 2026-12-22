# Phase 85 Pod E `c7-e-w3` — independent n15 D563 baseline verification, rank-5 hitting feasibility, guidance, exact probes, and n30/n36 propagation validation

**Member:** `c7-e-w3` (pod `pod_e_entropy`). **Writes only under**
`runs/phase85/pod_e_entropy/members/c7-e-w3/`.
**Verdict:** baseline n15 D563 **PASSES 102/102** checks; feasibility/guidance
**55/55**; exact probes **30/30**; n30/n36 propagation formulas and baselines
**53/53** = **240/240 checks PASS**. No probe lies strictly below the exact
baseline; baseline-only. Corridor unchanged;
`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
No global proof; w3 claims no new record and no `R_phi <= 0`.

Pinned interpreter:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Run `scripts/run_all.sh` from this member directory (or run scripts 01, 02,
03, 05, 04 in that order). Total ~55 s (05 dominates: ~47 s).

## 1. Baseline n15 D563 independently verified (script 01, 102/102, 2.9 s)

K15 parsed from `PHASE85_BRIEF.md` equals the hard-coded pin; shape 5x15,
entries in F7, **canonical RREF, rank 5, pivots `[0,1,2,5,9]`**, nullspace dim 10,
free columns `[3,4,6,7,8,10,11,12,13,14]`.
`K_sha256 = 58b27fa9138f551e2d9820a380c06c1384e445e0db67e9f314694be0c4492578`.

* **Hitting:** **bad 0 over all 7^5-1 = 16,806 nonzero codewords** by three
  independent enumerations (own direct `coeffs @ K`, chunked `hit_lib` scan,
  and 2+3 coefficient half-split broadcast); histograms and per-coordinate
  sums agree; projective-line check over all 2,801 lines passes
  (`lines_missing_a_class=0`, formula=brute=0).
  * hit histogram `{1:194, 2:1586, 3:3396, 4:4410, 5:3866, 6:2258, 7:852,
    8:206, 9:34, 10:4}`; hit min 1, max 10; sum 72,030; every coordinate has
    4,802 = 2*7^4 hits by linearity.
  * **194 critical (single-hit) words**; unique-hit coordinate counts
    `{0:12, 1:6, 2:20, 3:6, 4:14, 5:10, 6:36, 7:4, 8:16, 9:2, 10:8, 11:18,
    12:2, 13:38, 14:2}`. Every critical word reconstructed with exactly one
    hit at recorded coordinate and value 3 or 4; coefficients unique/nonzero.
* **D = 563:** `D = K^perp ∩ {0,±1}^15` by MITM splits (7,8),(8,7),(6,9),
  (9,6),(5,10),(10,5) — all equal the same 563-row set — plus a second
  vectorized MITM, exact syndrome-DP weight histogram, and a **full 3^15
  scan** (~1.6 s) equal to MITM. Kernel-exact, duplicate-free,
  negation-closed, contains 0.
  * weight histogram `{0:1, 3:2, 4:4, 5:10, 6:12, 7:28, 8:44, 9:70, 10:98,
    11:100, 12:106, 13:66, 14:20, 15:2}` (sum 563).
  * `D_sha256_sorted_rows = 085acc8962116dce9e1af0218c1e64152abcae3db8f27782e8bd3bacca67b9b9`.
* **Exact Decimal (converged Decimal80/120/160; 80-vs-160 diffs <1e-76,
  120-vs-160 <1e-116):**

```
R_phi  = 0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918
R2     = 0.425035448063414337260328637328015121714577637144884584261381624186529865648360385529837602174483567851377972542570044414790412251392852545651279497505269298672
R_J    = 0.307963841574792483308590246202762457975574201092090236852401287069681610151651498099363478840617183027375413351379654122959914005006912010294797376818688680497
R_full = -0.274974975057751357858569838289702767674224139143260380611154200354192656433141396151215740082313425482746686913731903402896897057440858643975229758091691266854
HminusL= 1.470173176852260955331571096856954939167357347720770536912222568895420865700529861737592592662758581949647659711118758587816247186185200752756007077702443992709
Ea     = 5.228641366336081022341873439834360877782651263125633396149439169861969190766155329969803153110606578808969335059207477490246016266109805899046440054364981266988
target = 3.078951379573974130073499597318112577900310322434727923450917783383908393818343469957621804845313686097851072552717102115124760428906995244333020072629026090800
Z      = 4.349988393135241806969373579320332023797820535391972504994636872777217393127730711008538102933507399080388760683349566711478779149140383351770638867239841249429
C_full = 0.06056873733902424470440612074937088156937638855256789758238356670316808964443352556763327765576968205018766270616332974843507032508663404960138798850968340997367
```

* Brief Decimal token matches all **66/66** leading digits; absolute residual
  `2.45e-67` (the brief prints `…993026` with ellipsis).
* Brief float pins match Decimal160 to <=~2.3e-15; our float sequential trie is
  `R_phi 0.6874849560509868`, `R2 0.4250354480634142`,
  `R_J 0.30796384157478807`, `R_full -0.27497497505775126`.
* Independent Phase67 w1 Decimal60 witness agrees to <=~5e-59 across all keys.
* Proven bounds verified: `R_phi >= R2 >= R_J >= 0`, `R_full < 0`,
  `R_phi < HminusL = ln Z`, all R-metrics `>= -target`,
  `R_phi > n9 0.429682791149`, `R_phi <= 15 ln7 - target`, identities
  `R_phi+target = sum Ephi_levels`, `R2+target = sum EL_levels`.
* Natural-order trie nodes `[3,9,27,81,117,351,545,563,563,...,563]`:
  first injective level **7**; `Ephi=EL=EH=0` for levels 8..14.

## 2. Rank-5 hitting feasibility & guidance (script 02, 55/55, 0.9 s)

**Derivation (exact for a hitting parent).** Changing only column `j`,
`K'[:,j]=K[:,j]+v` (`v∈F7^5`), can only remove hits at `j`; a word with >=2
baseline hits keeps one outside `j`, and there are no baseline bad words. Only
the critical words `a∈E_j` (unique hit at `j`, value `c_j=aK_j∈{3,4}`) matter:
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`.
(New value 0 is counted bad, so rank-drop zero words are included; hence every
feasible replacement keeps rank 5, and any `v∈ker(B)` is feasible.)
With `B=RREF(E_j)` (`r_j x 5`), `U=E_j[:,piv]`, `y=Bv`, `a=u^T B`:
`a·v=u·y`, constraints `u·y∈{0,bval}`, `bval=1` if `c=3` else `6`; therefore
`#feasible v = |Y_j| · 7^{5-r_j}` of `7^5 = 16,807`, where
`Y_j={y∈F7^{r_j}: U y satisfies all constraints}`.
Verified for every column by **direct enumeration of all 7^5 values of v**
from the critical-word formula (equal to `|Y_j|·7^{5-r_j}` for all 15
columns; total feasible v = **17,762 / 252,105**).

| col | m_j | r_j | \|Y_j\| | feasible v | frac |
|---:|---:|---:|---:|---:|---:|
|0|12|3|4|196|1.166e-2|
|1|6|2|2|686|4.082e-2|
|2|20|5|4|4|2.380e-4|
|3|6|2|2|686|4.082e-2|
|4|14|3|2|98|5.831e-3|
|5|10|4|8|56|3.332e-3|
|6|36|5|4|4|2.380e-4|
|7|4|2|4|1,372|8.163e-2|
|8|16|4|6|42|2.499e-3|
|9|2|1|2|4,802|2.857e-1|
|10|8|3|4|196|1.166e-2|
|11|18|4|2|14|8.330e-4|
|12|2|1|2|4,802|2.857e-1|
|13|38|5|2|2|1.190e-4|
|14|2|1|2|4,802|2.857e-1|

Most flexible columns: 9, 12, 14 (4,802 each, r=1). Most rigid: col 13 (2),
cols 2/6 (4), col 11 (14).

**Symmetries / gauge.**
* All **120** elementary row shears + all **10** row swaps re-RREF to K;
  5 random GL(5,7) mixing matrices give identical rowspace, D set, metrics
  (`<1e-12`). Search spends nothing on row gauge.
* **±1 column sign flips are exact gauge:** all 15 single flips + 5 random
  multi-flip patterns give `D(K')=s⊙D(K)`, metrics invariant (`<1e-12`), bad0.
* **All 60 single-column scalings** λ∈{2,3,4,5} break hitting: brute bad = m_j
  exactly (min 2, max 38); rank stays 5.

**Single-entry RREF edits (450 = 5×15×6).** All 450 rank 5. Predicted bad =
full 16,806-word brute bad for **all 450**. **199 feasible**
(feasible by col `{0:13,1:19,2:2,3:19,4:13,5:9,6:1,7:19,8:7,9:25,10:14,
11:7,12:25,13:1,14:25}`). In script 03: **13 are exact sign-gauge ties** and
**186 nontrivial, 0 improving**; nontrivial R_phi range ~`0.695840…` to worse.
`D` among the 199 hitting neighbors ranges **451…603** and is not monotone in
R_phi.

**Column shears `K[:,j]+=a K[:,k]` (15×15×6=1350).** Predicted bad = full
16,806-word brute bad for **all 1350**. **596 feasible** = **15 diagonal**
sign flips (`k=j,a=5`) + **581 off-diagonal**. Infeasible 754. In script 03:
**36 feasible shears are exact sign-gauge ties** = 15 diagonal sign flips +
**21 off-diagonal shears** whose RREF equals a coordinate sign flip of K;
**560 nontrivial, 0 improving**; `D` ranges **451…635**.

**Order landscape (fresh seed 850036, 130 orders).** Natural order
`R_phi 0.6874849560509868`; **0 orders beat it**. The 7 adjacent swaps
touching the first 7 coordinates are worse; the 7 swaps entirely inside the
already-injective suffix positions 7..14 are exact ties. All 14 nontrivial
cyclic rotations worse (worst shift 8: `R_phi 1.1317413559369798`);
reversed `+0.35603649197837317`; 100 fresh random perms all worse (min delta
`+0.09958986844806894`, mean `+0.31311842889088315`).
Order is not a symmetry; polish newly found bases only.

## 3. Exact probes (script 03, 30/30, 3.4 s)

All **810** structural probes evaluated with exact RREF/rank, exact MITM D
(split 7+8, kernel-checked), float trie metrics, and sign-gauge detection:
* **All 199 feasible single-entry edits:** rank5 all; D 451…603. 13 sign-gauge
  ties; **186 nontrivial, 0 improving**. Best nontrivial
  `(i=3,j=9,t=5, v=5)`: D **571**, `R_phi 0.6958404486897201`,
  `R2 0.43816641203159756`, `R_J 0.3146777907445837`,
  `R_full -0.298546451850056` (`ΔR_phi=+0.008355492638733`). Best R2
  `(1,9,5)` D555 `R2 0.39969839297006615` (`R_phi 0.771765…`); best R_full
  `(1,5,1)` D603 `R_full -0.40290869950900543` (`R_phi 0.897773…`); both have
  worse R_phi.
* **All 596 feasible shears:** rank5 all; D 451…635. 36 gauge ties;
  **560 nontrivial, 0 improving**. Best nontrivial `(j=9,k=5,a=5)` = same
  RREF as single-edit `(3,9,5)` above, D571; best R2 `(9,3,1)` D451
  `R2 0.32256456489584684`; best R_full `(7,11,5)` D633
  `R_full -0.43103676398116786`; both have worse R_phi (`0.766516…` /
  `0.803502…`).
* **15 general feasible column replacements** (deterministic samples from
  exact `Y_j` sets, fresh seed 850041): rank5 all, pred_bad0 all; **5 are
  gauge ties** (D563); 10 nontrivial all worse. Best nontrivial
  `(j=2, v=[0,0,5,1,0])`: D **589**, `R_phi 0.7234480808965187`,
  `R2 0.4658510408127139` (`ΔR_phi=+0.0359631248455319`).
* **Fresh full-word brute validation samples:** best single edit, best shear,
  best general replacement re-evaluated from scratch over all 16,806 words →
  bad 0, rank 5, D split(6,9) kernel-exact (571/571/589). Six infeasible random
  replacements predicted bad 2,2,2,2,2,2 → brute bad exactly 2 each, rank5.
* **Decimal checks (6 probes):** exact Decimal80 shows both gauge ties
  (`gauge_tie_single_entry`, `gauge_tie_diagonal_shear`) agree with baseline
  Decimal160 to <1e-75 (tie); best nontrivial single edit, best nontrivial
  shear, second-best single edit, and best general replacement are all
  **strictly worse** in exact Decimal (`ΔR_phi = +0.008355492638732262…` for
  the first three, `+0.035963124845530872…` for general replacement). No probe
  below baseline. No `R_phi<=0`, no R2<0.
* **Verdict:** baseline-only; w3 finds **0** strictly better exact-verified
  candidates among 810 probes. The 13 single-edit + 36 shear + 5 general gauge
  ties are exact sym ties, not records.

## 4. n30 = n15² and n36 = n21 D7721 ⊕ n15 propagation (script 05, 53/53, 46.6 s)

**No new n15 record was found by w3**, so these are validated conditional
formulas and unchanged current baselines; **n45 = n24 ⊕ n21 does not use n15
and is not touched**.

* **n21 D7721 factor verified:** K21 parsed from `PHASE80_BRIEF.md` equals pin;
  canonical RREF rank7, pivots `[0,1,2,3,4,7,11]`; hitting bad0 over all
  823,542 nonzero words by two enumerations; D=7721 by own MITM split(10,11)
  + second vectorized MITM + weight hist + SHA-256
  `b10ed89769212d799aeff11932a51638076c7913df69577f6423092a2f6ad05c`;
  float and Decimal80/120/160 metrics; prior Decimal100 agrees within
  ~3.6e-96; Decimal160 `R_phi = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797`,
  `R2 = 0.60357900719669150260595503033876018136815408748761716838957095242259764640638063583740462624281988478345040506939417704912089065`.
* **n30 = n15² baseline:** `K30=blockdiag(K15,K15)` is RREF rank10, pivots
  `[0,1,2,5,9,15,16,17,20,24]`; `D30 = D15×D15 = 563² = 316,969` rows,
  two independent Cartesian constructions equal, duplicate-free, kernel-exact,
  negation-closed, weight histogram = convolution of D15 weights.
  **Hitting:** all `7^10−1 = 282,475,248` nonzero words hit bad0 **by the
  exact direct-sum theorem plus block-exact counting** (each nonzero block
  factor hits; count = 7^10−1) **and** 100,000 deterministic random full
  30-words bad0. The 282M words are NOT materialized individually.
  * Full D30 product float trie matches additive formulas to max ~4.7e-12
    (roundoff); EC/Ephi levels concatenate.
  * **Exact Decimal160 additive baseline:**
    `R_phi = 1.374969912101972638782747962297746921391588197063…`
    (`= 2*R_phi15`, carried float pin `1.3749699121019736`, float from exact
    Decimal160 `1.3749699121019727`); `R2 = 0.8500708961268286745…`;
    `R_J = 0.6159276831495849666…`; `R_full = -0.5499499501155027157…`;
    `Ea = 10.4572827326721620446…`; `target = 6.1579027591479482601…`;
    `Z = 18.9223990204113230301…`; `C_full = 0.00366857194284370974…`.
* **n36 = n21 D7721 ⊕ n15 baseline:** `K36=blockdiag(K21,K15)` is RREF
  rank12, pivots `[0,1,2,3,4,7,11,21,22,23,26,30]`;
  `D36 = D21×D15 = 7721*563 = 4,346,923` rows, two Cartesian constructions
  equal, duplicate-free, kernel-exact, negation-closed, weight histogram =
  convolution of factor weights. **Hitting:** all
  `7^12−1 = 13,841,287,200` nonzero words hit bad0 **by the exact direct-sum
  theorem + block-exact counting** (n21 block hits all 823,542 nonzero, n15
  block all 16,806 nonzero) **and** 100,000 deterministic random full
  36-words bad0. The 13.8B words are NOT enumerated.
  * Full D36 product float trie matches additive formulas to max ~3.5e-11
    (expected float summation roundoff over 4.35M rows); EC levels concatenate.
  * **Exact Decimal160 additive baseline:**
    `R_phi = 1.634382766219105527875453885005520847588193785310…`
    (`= R_phi21+R_phi15`, to float `1.6343827662191055`, exactly the brief
    carried baseline; prior own w5 float evaluator `1.6343827662191206`
    differs by ~1.5e-14 float roundoff);
    `R2 = 1.0286144552601058398…`; `R_J = 0.7241327088666717619…`;
    `R_full = -0.7431502941964193088…`; `Ea = 12.7238918731871942416…`;
    `target = 7.4926241238748714036…`; `Z = 34.0699452418048202716…`;
    `C_full = 0.00117149586500823136…`.
    Old additive ref `1.6402974073200598`; gain `0.005914641100954299`.
* **Conditional formulas (if a genuinely lower valid n15 were found;
  Δ = R_phi15_baseline − R_phi15_new > 0):**
  * `n30 = blockdiag(K15_new,K15_new)`: rank10, `D = D15_new²`,
    `R_phi = 2*R_phi15_new = baseline − 2Δ`; R2/RJ/Rfull/HminusL/Ea/target
    double; `Z = Z15_new²`, `C_full = C15_new²`; hitting all 7^10−1 by
    direct-sum theorem. Current n30 record IS n15², so any Δ>0 improves it.
  * `n36 = blockdiag(K21_D7721,K15_new)`: rank12, `D = 7721*D15_new`,
    `R_phi = R_phi21_baseline + R_phi15_new = baseline − Δ`; additive metrics
    add factor values; `Z`, `C_full` multiply factor values; hitting all
    7^12−1 by direct-sum theorem. Current n36 record IS n21⊕n15, so any Δ>0
    improves it. R2 baseline remains positive (`1.02861445526…`).
  * `n45 = n24 ⊕ n21` explicitly does NOT use n15; do NOT propagate there.

## 5. Files
* `submission.json`, `outputs/00_summary.json` — machine-readable summary.
* `scripts/01_verify_baseline_85.py` → `outputs/01_verify_baseline.json`,
  `outputs/01_verify_baseline.log`, `outputs/critical_words.json`.
* `scripts/02_feasibility_guidance_85.py` → `outputs/02_guidance.json`,
  `outputs/02_guidance.log`.
* `scripts/03_probes_85.py` → `outputs/03_probes.json`,
  `outputs/03_probes.log` (full compact rows for all 810 probes and Decimal
  checks).
* `scripts/05_propagation_85.py` → `outputs/05_propagation.json`,
  `outputs/05_propagation.log`.
* `scripts/01..05`, `scripts/own_lib.py`, `hit_lib.py`, `mitm_lib.py`,
  `neighbor_lib.py` — own from-scratch library (Phase-83/84 lineage; no peer
  Phase-85 code imported); `baseline_data_85.py` — pinned rows/pins;
  `04_build_submission_85.py` — assembles summary/submission; `run_all.sh`.

**Caveats:** finite verification/guidance/probes only; no global/all-n proof;
no claim that n15 D563 is globally optimal or that no other structural move
can improve it. Probe sample is exhaustive only for single-entry RREF edits
and column shears, plus deterministic general column replacement samples; no
stochastic search is claimed here (w1/w2 run search). n30/n36 hitting counts
are exact by the direct-sum theorem and block counting plus random full-word
samples, not by 282M/13.8B individual matrix evaluations. No `R_phi<=0` and
no negative R2 at baseline. Corridor unchanged; EOH out of scope.
Seeds: 850031, 850033, 850035, 850036, 850041, 850042, 850051 (fresh 85xxxx
block, distinct from prior phases).
