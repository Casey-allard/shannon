# Phase 86 Pod E `c7-e-w3` — independent n12 D153 baseline verification, rank-4 hitting feasibility, guidance, exact order DP, probes, and n33 propagation validation

**Member:** `c7-e-w3` (pod `pod_e_entropy`). **Writes only under**
`runs/phase86/pod_e_entropy/members/c7-e-w3/`.
**Verdict:** baseline n12 D153 **PASSES 108/108** checks; feasibility/guidance
**53/53**; feasible-vector classification **41/41**; exact probes **28/28**;
exact order DP **17/17**; n33 propagation formulas/baseline **43/43** =
**290/290 checks PASS**. No probe lies strictly below the exact baseline
R_phi; baseline holds. Corridor unchanged;
`3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
No global proof; w3 claims no new record, no `R_phi <= 0`, no negative R2.
(The fresh deep SA / ILS / random-gauge searches are w1/w2; this member only
independently verifies, derives guidance, runs exact small probes, validates
the order-DP claim, and validates the n33 propagation baseline.)

Pinned interpreter:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
Run `scripts/run_all.sh` from this member directory. Total ~15 s (05 dominates:
~12 s, almost all n21 Decimal). Fresh seeds: `860031` (random GL),
`860033` (shear samples), `860035` (random replacements), `860036` (order
landscape), `860041` (general replacement probes), `860042` (decimal selection),
`860051` (propagation word samples). No prior-phase seed reused for random
search.

## 1. Baseline n12 D153 independently verified (script 01, 108/108, 0.4 s)

K12 parsed from `PHASE86_BRIEF.md` equals the hard-coded pin; shape 4x12,
entries in F7, **canonical RREF, rank 4, pivots `[0,1,2,3]`**, nullspace dim 8,
free columns `[4,5,6,7,8,9,10,11]`.

```
K12 = [[1,0,0,0,2,2,0,0,0,3,0,0],
       [0,1,0,0,0,0,2,5,4,0,0,4],
       [0,0,1,0,0,0,4,0,5,0,0,0],
       [0,0,0,1,0,4,6,5,6,0,2,0]]
K_sha256 = ad596ec79e013ec060b7b9e59874da8693ab77ea1fa6da392b089acebebd099f
```

* **Hitting:** **bad 0 over all 7^4-1 = 2,400 nonzero codewords** by three
  independent enumerations: own direct `coeffs @ K`, chunked `hit_lib` scan,
  and 2+2 coefficient half-split broadcast; histograms and per-coordinate
  sums agree; projective-line check over all 400 lines passes
  (`lines_missing_a_class=0`, formula=brute=0).
  * hit histogram `{1:142, 2:438, 3:692, 4:652, 5:346, 6:110, 7:20}`;
    hit min 1, max 7, sum 8,232; every coordinate has
    **686 = 2*7^3** hits by linearity.
  * **142 critical (single-hit) words**; unique-hit coordinate counts
    `{0:18, 1:8, 2:2, 3:10, 4:32, 5:16, 6:2, 7:2, 8:2, 9:34, 10:10, 11:6}`
    (values 3:71, 4:71). Every critical word reconstructed with exactly one
    hit at the recorded coordinate and value 3 or 4; coefficients unique and
    nonzero. Stored in `outputs/critical_words.json`.
* **D = 153:** `D = K^perp ∩ {0,±1}^12` by MITM splits (6,6),(5,7),(7,5),
  (4,8),(8,4),(3,9),(9,3) — all equal the same 153-row set — plus a second
  vectorized MITM, exact syndrome-DP weight histogram, and a **full 3^12
  scan** (531,441 vectors) equal to MITM. Kernel-exact, duplicate-free,
  negation-closed, contains 0.
  * weight histogram `{0:1, 3:2, 4:4, 5:8, 6:8, 7:20, 8:30, 9:32, 10:32,
    11:14, 12:2}` (sum 153).
  * `D_sha256_sorted_rows = 4bdbcfec8fdde67084e723ea4949a31357cf44476c3a8542f4d06adcc58af70d`.
* **Exact Decimal (converged Decimal80/120/160; 80-vs-160 diffs <1e-76,
  120-vs-160 <1e-116):**

```
R_phi  = 0.559088280289615205663072590188940904292717382151822745416283411446101368182433957127978878894782628513093546614807928571228725158210417298958728600019116093025
R2     = 0.334066366978965084828095065346015914409521362274986382485806866764185022175850082056033869470732869626346440416196379124986719174382945537111263551210614489986
R_J    = 0.251794567452647570041634318103863894010816005524718623369635308453843059984943287188065528842495776040299667910332822659018327657192204324342268599650345283422
R_full = -0.144404680290203882185296097222076819700675965628619798787723684166541654657437971203722799822910457771632566152700581540680047648628181123835778064003377649881
HminusL= 1.176138541481808764265256877485563951333885878176616429529778055116336692560423889390074074130206865559718127768895006870252997748948160602204805662161955194161
Ea     = 4.029036883450887633830705052672430147220808873052307695151609878574340701658878755493587868512116757398782076536454165881556820258389512617127858711301908885024
target = 2.372549157898806814555366787367824610071129318417654109270127978386558540363224091384023038987329353099827230707895375675383908113904225404216248528352265955080
Z      = 3.241831803464917607854822594353183732350978658331827305980591552789345934227889396310879558476419104032477145542356137709263191792367632514474367446071263516855
C_full = 0.1077281367683893904074248906132270682783713125827829011153645588547604890886242047806947557966359876792235316046549291469487316516657160025541957572551439515554
```

* Brief Decimal token matches all **31/31** printed digits; absolute residual
  `4.09e-32` (brief prints `…901889` with ellipsis).
* **Independent Phase81 c7-e-w3 Decimal102 witness agrees to ~1e-101 on all 9
  keys** (max absdiff `1.70e-101` for R_phi).
* **Brief float pins (float-evaluator artifacts, NOT exact):** brief R_phi
  record `.5590882802896151` matches binary64 of Decimal160
  (`.5590882802896152`) to `1.11e-16`; the high evaluator `.5590882802896195`
  differs by `4.33e-15`; brief R2 `.3340663669789712` differs from
  Decimal160-rounded `.3340663669789651` by `6.11e-15`; brief R_J
  `.25179456745263584` differs by `1.17e-14`; brief R_full
  `-.14440468029020392` differs by `5.55e-17`. All lie within `1.2e-14` of
  converged Decimal. Exact comparisons in this work use Decimal160.
  Our float sequential trie gives R_phi `0.559088280289616`,
  R2 `0.3340663669789654`, R_J `0.2517945674526465`, R_full
  `-0.14440468029020392` (within `~1.1e-15` of Decimal160).
* Proven bounds verified (Decimal): `R_phi >= R2 >= R_J >= 0`,
  `R_full < 0`, `R_phi < HminusL = ln Z`, all R-metrics `>= -target`,
  `R_phi > n9 0.429682791149`, `R_phi <= 12 ln7 - target`, identities
  `R_phi+target = sum Ephi_levels`, `R2+target = sum EL_levels`,
  `target = Ea*(-ln u)`.
* Natural-order trie nodes `[3,9,27,81,135,147,147,153,153,153,153,153]`:
  first injective level **7**; `Ephi=EL=0` at level 6 and from level 8 on,
  positive at levels 0–5 and 7. (`Ephi_levels`:
  `[.6507251, .6351617, .5968851, .6552982, .3128426, .0365732, 0,
  .0441515, 0, 0, 0, 0]`.)

## 2. Rank-4 hitting feasibility & guidance (scripts 02, 02b; 53/53 + 41/41)

**Derivation (exact for a hitting parent).** Changing only column `j`,
`K'[:,j]=K[:,j]+v` (`v∈F7^4`), can only remove hits at `j`; a word with >=2
baseline hits keeps one outside `j`, and there are no baseline bad words. Only
the critical words `a∈E_j` (unique hit at `j`, value `c_j=aK_j∈{3,4}`) matter:
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}`.
(A new value 0 is counted bad, so rank-drop zero words are included; hence
every feasible replacement keeps rank 4: a rank drop gives a nonzero
coefficient word with all-zero codeword. Any `v∈ker(B)` is feasible.)
With `B=RREF(E_j)` (`r_j x 4`), `U=E_j[:,piv]`, `y=Bv`, `a=u^T B`:
`a·v=u·y`, constraints `u·y∈{0,bval}`, `bval=1` if `c=3` else `6`; therefore
`#feasible v = |Y_j| · 7^{4-r_j}` of `7^4 = 2,401`, where
`Y_j={y∈F7^{r_j}: U y satisfies all constraints}`.
Verified for every column by **direct enumeration of all 7^4 values of v**
from the critical-word formula (equal to `|Y_j|·7^{4-r_j}` for all 12
columns; total feasible v = **3,020 / 28,812**).

| col | m_j | r_j | \|Y_j\| | feasible v | frac | nonzero ker B |
|---:|---:|---:|---:|---:|---:|---:|
|0|18|4|4|4|1.666e-3|0|
|1|8|2|2|98|4.082e-2|48|
|2|2|1|2|686|2.857e-1|342|
|3|10|3|4|28|1.166e-2|6|
|4|32|4|4|4|1.666e-3|0|
|5|16|3|2|14|5.831e-3|6|
|6|2|1|2|686|2.857e-1|342|
|7|2|1|2|686|2.857e-1|342|
|8|2|1|2|686|2.857e-1|342|
|9|34|4|2|2|8.330e-4|0|
|10|10|3|4|28|1.166e-2|6|
|11|6|2|2|98|4.082e-2|48|

Most flexible columns: 2, 6, 7, 8 (686 each, r_j=1). Most rigid: col 9 (2),
cols 0/4 (4), col 5 (14).

**Classification of all 3,020 feasible v (script 02b).** Against the 24
single-entry vectors and 48 distinct column-shear vectors (24 overlap):
feasible v partition per column into zero (identity) / single-and-shear /
single-only / shear-only / signflip-only / genuinely-new. Totals:
**2,815 feasible v are genuinely new** (neither single-entry nor any column
shear), 205 are single-entry/shear-reachable. Genuinely new per column:
`{0:1, 1:77, 2:652, 3:18, 4:1, 5:5, 6:652, 7:662, 8:652, 9:0, 10:18, 11:77}`
(full list in `outputs/02b_feasible_classification.json`). Column 9 has only
`{0}` plus one single-and-shear vector; columns 1,2,5,7,9,11 have no feasible
vector outside single/shear/kernel.

**Symmetries / gauge.**
* All **72** elementary row shears + all **6** row swaps re-RREF to K; 5 random
  GL(4,7) mixing matrices give identical rowspace, D set, metrics (`0.0`).
* **±1 column sign flips are exact gauge:** all 12 single flips + 5 random
  multi-flip patterns (4 columns each) give `D(K')=s⊙D(K)`, metrics invariant,
  bad0.
* **All 48 non-sign single-column scalings** λ∈{2,3,4,5} break hitting: brute
  bad = `m_j` exactly (min 2, max 34); rank stays 4.

**Single-entry RREF edits (288 = 4×12×6).** All 288 rank 4. Predicted bad =
full 2,400-word brute bad for **all 288**. **123 feasible**
(165 infeasible; positive predicted bad 2..34). Feasible by column:
`{0:2, 1:13, 2:19, 3:8, 4:1, 5:7, 6:19, 7:14, 8:19, 9:1, 10:7, 11:13}`.

**Column shears `K'[:,j]=K[:,j]+aK[:,k]` (864 = 12×12×6).** Predicted bad =
full 2,400-word brute bad for **all 864**. **369 feasible** = 12 diagonal
sign flips (`j=k, a=5`) + **357 off-diagonal**; 495 infeasible. All feasible
rank 4.

**Random general replacements:** 120 uniform random `v∈F7^4` (10 per column,
seed 860035): predicted bad = full brute bad for all 120; 12 feasible (counts
consistent with the exact fractions).

**Order landscape (124 fresh orders, seed 860036).** Natural order is never
improved: adjacent swaps touching coordinates 0..4 are strictly worse
(5 swaps, min +7.98e-7) and the 6 swaps entirely inside the suffix 05..11
(`adj_swap_05_06` … `adj_swap_10_11`) are exact ties; all 11 nontrivial
cyclic rotations are worse (min delta +3.14e-2); reversed order is worse
(+0.21124); all 100 fresh random permutations are worse (min delta +0.07410,
mean +0.24671, max +0.40585).

## 3. Exact subset DP over all 12! orders (script 04, 17/17)

Fresh own_lib-only implementation of the Phase81 w3 order-DP claim. Cost of
adding coordinate `j` after prefix set `S` depends only on `S`; R_phi, R2 and
R_J are shortest paths on the Boolean lattice `2^12 = 4,096` states
(`12·2^11 = 24,576` transitions).

* **R_phi:** identity order is a **global optimum** over all
  `12! = 479,001,600` orders. DP optimum cost `2.9316374381884263` equals the
  identity direct order cost (gap `<1e-12`); `R_phi = opt - target =
  0.5590882802896152…`. Number of optimal R_phi orders: **25,920**; the
  lexicographically smallest is identity `[0,1,2,3,4,5,6,7,8,9,10,11]`.
  The brief alt order `[0,1,8,3,4,11,10,9,7,6,5,2]` is also optimal: same
  R_phi/R2 and R_J gain `+0.0008256786524` (verified to `1e-9`).
* **R2 / R_J:** identity is **not** optimal for these. Global R2-optimum
  (and R_J-optimum, 1,920 optimal orders each) has lex-smallest order
  `[0,9,3,4,1,5,11,2,6,7,8,10]`: trie R2 `0.0637359215687` (vs identity
  `0.334066366979`), R_J `0.0206862736049` (vs `0.251794567453`), but
  R_phi `0.680779910073` (vs `0.559088280290`). So ordering can lower R2
  below baseline but only by raising R_phi substantially; it cannot lower
  n12 R_phi below `.5590882802896152…`.
* DP horizon `R_full` is order-invariant (`-0.14440468029020392` in all rows).

## 4. Exact structural probes (script 03, 28/28)

Exact rank/RREF + exact MITM D (split 6+6, kernel verified) + float trie
metrics + sign-gauge test for **every feasible near-baseline move**:
all **123** feasible single-entry edits, all **369** feasible shears, and
**12** deterministic general feasible column replacements (one per column;
rows flagged whether the chosen `v` coincides with a single-entry/shear
vector).

* **No probe strictly improves baseline R_phi** (nor do any improve the
  R_phi-best values). Overall minimum R_phi over all 504 probes equals the
  baseline float `0.5590882802896151`, attained only by gauge ties.
* **Single-entry (123):** D range **121–175**; 15 gauge ties (D=153, all
  metrics exact ties), 108 nontrivial all worse (`min delta_R_phi
  = +0.009505298376`, `max +0.300545875`). Best nontrivial single edit:
  `i=0, j=3, t=5` (K[0,3]: 0→5), D=139, R_phi `0.5685935786652183`
  (+.0095052984), R2 `0.331936151900`, R_J `0.261796534429`, R_full
  `-0.038234944149`. (Best by R2: `i=1,j=2,t=2`, D=123, R2
  `0.3306887285683`, R_phi `0.5795167929`.) D is not monotone in R_phi.
* **Shears (369):** D range **121–183**; 37 gauge ties (12 diagonal sign
  flips + 25 off-diagonal), 332 nontrivial all worse (`min delta_R_phi
  = +0.009505298376`, `max +0.330548708`). Best nontrivial shear:
  `j=3, k=0, a=5`, D=139, R_phi `0.5685935786652183` — same matrix
  rowspace-canonical value as the best single edit (indeed `v=5K[:,0]` is
  also the single-entry vector `(5,0,0,0)`). Best by R2: `j=2,k=1,a=2`,
  D=123, R2 `0.3306887285683`.
* **Gauge refinement (important):** of the 15 single-entry gauge ties,
  **10** have rowspace equal to a column-sign flip of K (sign-flip gauge)
  and **5** are "D-sign-gauge-only": `D(K') = s⊙D(K)` exactly with
  `s∈{±1}^12` up to global sign, yet `RREF(K')` is not a column-sign flip
  of K (edits `(1,2,4),(1,6,4),(1,7,4),(3,7,4),(1,8,3)` in `(i,j,t)`).
  They are still exact ties in all trie metrics because the metrics depend
  only on the signed kernel D. Of the 37 shear gauge ties, 27 are
  sign-flip-rowspace and 10 are D-sign-gauge-only. So "gauge tie" is
  strictly broader than rowspace column-sign equivalence for n12.
* **General column replacements (12 probes):** 6 gauge (D=153: cols
  1,2,5,7,9,11 — all coincide with single-entry/shear vectors because
  feasible sets outside them are empty), 6 nontrivial: col 0 `[5,0,0,1]`
  D=159 R_phi `0.5958368142514` (+.036748534), col 3 `[0,4,0,5]` D=161
  R_phi `0.656445213989`, col 4 `[5,0,0,4]` D=129 R_phi `0.633884311158`,
  col 6 `[0,0,6,0]` D=153 R_phi `0.748163835427`, col 8 `[0,0,4,0]` D=153
  R_phi `0.748163835427`, col 10 `[0,2,0,5]` D=121 R_phi
  `0.596919583014`. Note cols 6 and 8 are nontrivial feasible single-entry
  edits. No improvement.
* **Decimal80 probe audit** (6 probes vs baseline Decimal160): gauge single
  entry and gauge diagonal shear give `delta R_phi = +6.43e-79` (Decimal80
  rounding of exact tie, `is_gauge_tie` True); best nontrivial single
  `+0.009505298375602633…`, second best single `+0.010195007545318975…`,
  best nontrivial shear identical to best single, best general replacement
  `+0.036748533961798885…` — all strictly worse, not ties.
* **Full-word brute validation** on 9 fresh samples (best nontrivial single,
  best nontrivial shear, best general replacement — all bad0 rank4 kernel
  exact; plus 6 random infeasible replacements with predicted bad 2/2/2/2/2/4
  matching full 2,400-word brute count exactly).
* D ranges across probes are non-monotone in R_phi; **no `R_phi <= 0`, no
  negative R2/RJ**, and the R_phi-best nontrivial candidates do not improve
  R2/RJ/R_full simultaneously.

## 5. n33 = n21 D7721 ⊕ n12 propagation baseline (script 05, 43/43, 12 s)

**n21 factor re-verified:** rank 7, pivots `[0,1,2,3,4,7,11]`, hitting bad0
over all 823,542 nonzero codewords (own brute + chunked scan, histograms
equal pinned), D=7721 by MITM 10+11 and second vectorized MITM (set equal,
kernel exact, pinned weight hist), `K_sha256 =
61df7b3f3aced81bcd698f99c5b120eaaba548af9c7f578152803f619da93595`,
`D_sha256_sorted_rows =
b10ed89769212d799aeff11932a51638076c7913df69577f6423092a2f6ad05c`.
Decimal80/120/160 converged; prior Phase80 Decimal100 witness agrees to
`<1e-95`; R_phi Decimal160 starts
`0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829854399`.

**n12 factor re-derived** in this script too: rank 4, bad0/2400, D=153 by
MITM 6+6, own MITM, and full 3^12 scan; Decimal160 matches Phase86 01 to
`<1e-150` and brief prefix.

**n33 baseline `K33 = blockdiag(K21, K12)`** (11×33):
* canonical RREF, **rank 11**, pivots
  `[0,1,2,3,4,7,11,21,22,23,24]`.
* **D = D21 × D12 = 7721 × 153 = 1,181,313** rows of length 33; two
  Cartesian implementations equal, duplicate-free, kernel exact (checked
  all rows), zero included, negation closed; weight histogram equals the
  convolution of factor weight histograms, e.g. ends
  `{0:1, 3:4, 4:10, …, 32:84, 33:4}` (sum 1,181,313; full hist in
  `outputs/05_propagation.json`).
* **Hitting:** direct-sum theorem — both blocks hit all nonzero words
  (823,542 and 2,400), so every nonzero 33-word has a nonzero block whose
  codeword hits; exact block count `7^11 - 1 = 1,977,326,742`, bad 0, with
  `nohit21=nohit12=1` (zero pair only), plus 100,000 deterministic random
  nonzero 33-dim coefficient words all hit (seed 860051). The 1.977e9 words
  are NOT materialized.
* **Additive metrics** confirmed by full float trie on all 1,181,313 rows of
  D33: vs additive factor formula max absdiff `5.0e-12` across all 9 keys
  (`R_phi` diff `-3.38e-12`); EC/Ephi level lists concatenate.
* **Exact Decimal160 additive baseline:**
  `R_phi = 1.505986090457734414147152494045588291185117068930102772737903635198563773703331320886882746397196500746718228283388208285119051259625994833982785932577945947424`
  = R_phi21 + R_phi12; `R2 = 0.93764537417565658743…`,
  `R_J = 0.66796343474452684866…`, `R_full = -0.61257999942887183317…`,
  `HminusL = 3.23438098907497410173…`, `Ea = 11.524287390302000853…`,
  `target = 6.78622190219970408812…`, `Z = 25.390649823684996567…`,
  `C_full = 0.00208363377401789007…` (full strings in output JSON).
* Matches prior Phase81 Decimal79 n33 witness with absdiff
  `7.42e-78`; brief record `1.5059860904577344` is the same binary64 double
  as Python float repr `1.5059860904577345` (printed from `float(Decimal160)`).
* **Conditional propagation formula (only if a strictly lower valid n12 with
  `Delta = Rphi12_baseline - Rphi12_new > 0` is found):**
  `K33_new = blockdiag(K21_D7721, K12_new)`, rank 11,
  `D33_new = 7721 * D12_new`, `R_phi33_new = R_phi21 + R_phi12_new =
  baseline - Delta`; R2/R_J/R_full/HminusL/Ea/target **add** the factor
  values; Z and C_full **multiply**; hitting all 7^11−1 nonzero words by the
  same direct-sum theorem. **No other current record uses n12**: n24 =
  n12 ⊕ n12 is old/not current; n36 = n21 D7721 ⊕ n15 uses n15, not n12.
* w3 found no strictly lower n12 candidate, so the n33 baseline is
  unchanged; propagation is a validated conditional formula only.

## 6. Caveats / non-claims

* Baseline-only verification, feasibility derivation, exact small probes,
  exact order DP, and propagation-formula validation. No global proof of
  anything; no all-n statement; no claim that n12 D153 is globally optimal
  or that R_phi is minimized over D-changing structures.
* The fresh large searches (random-gauge GL(4,7) structural SA, ILS, column
  SA, beam/evolution, crossover) are w1/w2; this member's probes are exact
  but local (single-column replacements, single-entry edits, column shears,
  coordinate orders). A lower record found by w1/w2, if any, must be
  independently validated; then this member's propagation formula applies.
* No `R_phi <= 0`; no negative R2/RJ. Corridor unchanged. EOH out of scope.

## 7. Deliverables

* `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py`
  (own Phase83–85 lineage libraries, no peer Phase86 imports),
  `baseline_data_12.py` (pinned K12/K21/n33 data + transcript checks),
  `01_verify_baseline_86.py`, `02_feasibility_guidance_86.py`,
  `02b_feasible_classification_86.py`, `03_probes_86.py`,
  `04_order_exact_86.py`, `05_propagation_86.py`,
  `06_build_submission_86.py`, `run_all.sh`;
  exploration scripts `00_explore_n12.py`, `00b_explore_feas.py` (pin
  derivation).
* `outputs/`: `00_summary.json`, `01_verify_baseline.json`,
  `critical_words.json`, `02_guidance.json`,
  `02b_feasible_classification.json`, `03_probes.json`,
  `04_order_exact.json`, `05_propagation.json`, plus `.log` files from the
  final run.
* `submission.json` and `README.md`.
