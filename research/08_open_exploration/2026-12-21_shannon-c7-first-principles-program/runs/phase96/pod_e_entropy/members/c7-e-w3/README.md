# c7-e-w3 — Phase 96 (formula / validator / rank-1 bounds / nested verification / propagation)

**Role:** independent verification for Phase96 Pod E: multi-column F2 mixing
formula, additivity and probability weights; rebuild and validate the current
eight Phase95 records and Phase95 propagation DP; exact rank/hitting/D/Decimal
candidate validator; rank-1 optimality/bounds from the n21/n12 coset spectra;
and independent verification of the nested-F2 candidates (improved Phase95
record used as source B) plus propagation DP closure. **Finite-level
R_phi certificates only; corridor unchanged; no global Theta(C7) claim.**

All work is under this directory. Pinned interpreter used throughout:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Deliverables / quick index

| path | what |
|---|---|
| `scripts/01_factors_records.py` | independent factor ranks/hitting/D, fresh n12/n21 spectra, exact Decimal coset values, construction + verification of the eight Phase95 records |
| `scripts/02_f2_multi_column_exact.py` | brute-force exact tests of the F2 formula for multi-column / rank>1 U, hitting/non-hitting A/B, weights, additivity |
| `scripts/03_rank1_analysis.py` | rank-1 optimisation over linear functionals: exhaustive for d_B<=7 (B=n3,n6,n9,n12), ternary enumeration d<=11, heuristics for larger d, rigorous bounds |
| `scripts/04_candidate_validator.py` | generic exact U-candidate validator (`--candidate spec.json`, `--selftest`): rank/hitting/D/Decimal/classification |
| `scripts/05_nested_verify.py` | exact nested-F2 validation (record-as-B), exact coordinate masses and full metrics, D sizes, K/reconstruction/hitting certification |
| `scripts/06_propagation_phase96.py` | exact Phase95 DP baseline, nested-candidate DP closure, all-copy thresholds, rank-1 drop bounds comparison |
| `scripts/07_crosscheck_w5.py` | read-only cross-check of own nested results against w5 Phase96 nested audit |
| `scripts/lib96.py`, `own_lib.py`, `hit_lib.py`, `mitm30_lib.py` | own GF(7), MITM, trie, hitting and Decimal libraries; no peer code imported |
| `outputs/01_factors_records.{json,log}`, `outputs/01_Rphi_tokens.json` | factor/record evidence, exact 260-digit R_phi tokens |
| `outputs/02_f2_multi_column_exact.{json,log}` | multi-column exact tests (222/222 PASS) |
| `outputs/03_rank1_analysis.{json,log}` | rank-1 tables and bounds |
| `outputs/04_validator_selftest.{json,log}` | validator self-tests (all eight records TIE; U=0 n24 WORSE) |
| `outputs/05_nested_verify.{json,log}`, `outputs/05_nested_candidates.json` | nested-F2 verification and candidate tokens (450/450 PASS) |
| `outputs/06_propagation_phase96.{json,log}`, `outputs/06_phase96_tokens.json` | Phase95 DP reproduction, Phase96 closure (301/301 PASS), thresholds |
| `outputs/07_crosscheck_w5.json` | cross-check vs w5 nested audit (98/98 PASS; R_J caveat below) |
| `submission.json`, `submission.md` | machine/human handoff |

## 1. F2 mixing formula, weights, multi-column tests (`02`, PASS 222/222)

B-first order: `K_new = [[U,K_A],[K_B,0]]`, `y in D_B`, `x in T_A(-U y)`,
`T_A(t)={x in {0,±1}^{nA}: K_A x=t}`, `Z_A(t)=sum_{x in T_A(t)} u^{wt(x)}`,
`u=1/(2cos(pi/7))`.  With `q_y = u^{wt(y)} Z_A(-Uy)/Z_new`:

```
R_phi(new) = R_phi_pref(D_B,q) + sum_y q_y R_phi(T_A(-U y))      (exact all A,B,U)
```

`R_phi_pref(D_B,q)` is the sequential-trie prefix term with arbitrary
normalized row weights `q_y` (including the `-E_q[wt(y)] ln(1/u)` part).
If **A is hitting**, Fourier vanishing gives `Z_A(t)=Z_A` constant for all t
(verified: `Z_A` spread < 1e-100), so `q_y=p_B(y)=u^{wt(y)}/Z_B` and

```
R_phi(new) = R_phi(B) + sum_{y in D_B} p_B(y) R_phi(T_A(-U y))
           = R_phi_A(0) + R_phi_B + sum_y p_B(y)(R_phi_A(-Uy)-R_phi_A(0)).
```

This holds for arbitrary **multi-column / rank>1 U**.  `R_phi`, `R2`, `Ea`,
`target` and `HminusL` are exact mixtures in this sense; `R_J` and `R_full`
are **not** linear averages under mixing (they are computed from averaged
collision levels / squared collision mass); under `U=0` all metrics including
`R_J,R_full,Z,C_full` are additive (product).
Tiny brute-force cubes (`{0,±1}^n`, Decimal 120) cover: A=K_hit/K6 rank2 hitting,
B=K_hit/non-hitting, multi-column U (incl. rank-2 `K6` U matrices with two/three
nonzero columns and rank-2 images), non-hitting A with Z varying (p_B formula
fails by 2.68e-2 in the tested cases; general q formula stays exact), and
`U=0` additivity/product checks.  D formula set-equality and weight histograms
match brute force in every case.

## 2. Current Phase95 factors and eight records (`01`, PASS 133/133, 101 s)

Direct exhaustive hitting scans bad0: n3 6, n6 48, n9 342, n12 2400, n15 16806,
n18 117648, n21 823542, n24 direct 5,764,800; n27/n30new via the hitting
product/F2 factor theorems (factors scanned).  D sizes:
`3,11,47,153,563,2069,7721,23163,97243,355543` (n3..n30new), each checked
rows-in-kernel/unique/weight-hist/digest.

Fresh independent FFT spectra (n12 2401, n21 823543) have Z constant
(rel spread <1e-12); only `±t12`, `t12=(0,0,0,5)`, lie below R12(0), and only
`±t*`, `t*=(0,0,3,0,0,6,0)`, below R21(0).  Exact Decimal coset values
(own trie at prec 300; float spectrum agrees ~1e-14):

| c | R12(c t12) exact (30 digits) | size | R21(c t*) exact (30 digits) | size |
|---|---|---|---|---|
|0|0.559088280289615205663072590189|153|0.946897810168119208484079903857|7721|
|±1|0.555536385034178105760125454327|149/149|0.946302473908215369289830017121|7517|
|±2|0.654615711894280876457740680672|161|1.025850155424490620319391917837|8123|
|±3|0.679426216108463100137422125142|158|1.070974171844176945926293317126|7972|

The eight records constructed from the brief formula match w5 Decimal230
tokens to <1e-215 for R_phi, ranks, pivots and D sizes:

| n | A | B | j | rank | D | R_phi (first 40 digits) |
|---|---|---|---|---|---|---|
|24|n21|n3|0|8|22,755|1.099236811613770282729227409438451878214|
|33|n12|n21|10|11|1,158,705|1.504221318887649889550562208096387966389|
|36|n21|n15|8|12|4,262,875|1.634095866649245593978524175750015617241|
|39|n21|n18|16|13|15,665,893|1.766750718926957515076567881875835350335|
|42|n21|n21|10|14|58,460,833|1.893499825435048557702879896159101859081|
|45|n21|n24|10|15|175,382,499|2.045990488388698881737000077151825020981|
|48|n21|n27|16|16|736,296,971|2.185716006143668493481541833662387360393|
|51|n21|n30new|22|17|2,698,013,711|2.312227294866506188968957224048261383928|

Coordinate zero-class counts for the source B factors (used by the D formula):
n3 (1,1,1), n15 (151,206,206), n18 (555,757,757), n21 (2069,2826,2826),
n24 (6207,8478,8478), n27 (26085,35579,35579), n30new (124495,115524,115524).

## 3. Rank-1 optimality and bounds (`03`)

Write `U = -t_A ell^T` (rank1, image in `F7 t_A`); `R_phi = R_B+R_A(0)-G`,
`G = delta_A a - loss2_A b - loss3_A c3`, where `a,b,c3` are the
`p_B`-masses on `ell(y) in {±1},{±2},{±3}` and
`delta_A=R_A(0)-R_A(t_A)`, `loss2=R_A(2t_A)-R_A(0)`,
`loss3=R_A(3t_A)-R_A(0)`.  Exact values:
A=n21: `delta=5.95336259903839e-4`, `loss2=7.89523452563714e-2`,
`loss3=1.24076361676058e-1`;
A=n12: `delta=3.55189525543710e-3`, `loss2=9.55274316046657e-2`,
`loss3=1.20337935818848e-1`.
Any rank-1 functional not proportional to `t_A` has all targets outside
`{0,±t_A}` and cannot improve (only `±t_A` are below baseline).  Since
`y=0` in D_B has mass `p_B(0)=1/Z_B`, rigorously `G <= delta_A(1-p_B(0))`.

Exhaustive over all `7^{d_B}` restrictions of linear functionals to
`span(D_B)` for `d_B<=7` (B=n3,n6,n9,n12; these are exact):

| A | B | d_B | max G (exhaustive, float) | equals best coordinate? |
|---|---|---|---|---|
|21|n3|1|1.51661507999250e-4|yes (j=0)|
|21|n6|3|2.29877817380133e-4|yes|
|21|n9|6|2.29877817380133e-4|yes|
|21|n12|7|2.70216273286798e-4|yes|
|12|n3|1|9.04842904717380e-4|yes|
|12|n6|3|1.37149705783856e-3|yes|
|12|n9|6|1.37149705783856e-3|yes|
|12|n12|7|1.61216435764268e-3|yes|

The exhaustive maxima equal the best single-column coordinate gain
(`delta_A * max_j pnz_B(j)`); the optimum is attained by coordinate
restrictions (some non-coordinate `ell` vectors represent the same restriction
on span(D_B); e.g. A21_Bn12 best c=[0,0,0,3,0,5,1] ties the coordinate max).
Exact ternary-functional enumeration (`ell(D_B) subset {0,±1}`, zero penalty)
for d_B<=11 gives the same maxima; for d_B>11 it was not exhaustively run.
For B=n15,n18,n21,n24,n27,n30new (d_B=9,11,13,14,17,19) multi-start coordinate
ascent finds **no** improvement over the best coordinate gain for any of the
seven A=n21 records nor for the A=n12,B=n21 record; the best heuristic gain
equals/rounds to the current coordinate gain.  This is heuristic evidence,
not proof.  Rigorous remaining rank-1 drop bounds from the current record
(`delta_A(1-p_B(0))-record_G`): n36 <=1.716e-4, n39 <=1.976e-4,
n42 <=2.235e-4, n45 <=2.429e-4, n48 <=2.573e-4, n51 <=2.601e-4,
n33 <=1.334e-3; n24 bound is exact and equals the record gain (no
improvement).  For n15,n18,n21,n24,n27,n30 the bound is positive, so
heuristic non-improvement is not a proof for those sources.

## 4. Generic candidate validator (`04`)

`04_candidate_validator.py --candidate spec.json` accepts
`{n,A,B,U}` or rank-1 `{n,A,B,ell}` or explicit `{K}` (F2/block split
auto-detected; B must be a pinned factor).  It reports shape/entries, rank,
RREF pivots, is_rref; a hitting certificate (direct exhaustive scan for
rank<=7, otherwise recursively tries every valid F2 split — largest ylen
first — and every block-diagonal split with all leaves exhaustively scanned);
exact D size from target histogram × exact A coset sizes, with explicit
materialization when ≤1.5M rows (kernel check, uniqueness, weight histogram,
lex digest); exact Decimal mixture `R_phi,R2,R_J,R_full,HminusL,Ea,target,Z,
C_full` using own coset tries (Z_A constancy checked up to Decimal rounding);
direct Decimal trie if D≤30k rows or direct float trie if D≤1.5M; and
LOWER/TIE/WORSE classification.  `--selftest` reconstructs and validates all
eight Phase95 records (all TIE), the U=0 direct-sum n24 (WORSE, D=23,163) and
a rank-1 `ell` spec; direct materialized checks succeed for n24 (22,755 rows,
Decimal match all metrics <1e-200) and n33 (1,158,705 rows, float trie match).
Selftest result: **PASS 76/76** (all eight records TIE; U=0 n24 WORSE D=23,163;
`ell` n24 TIE; wall 141 s), `outputs/04_validator_selftest.json`.

## 5. Nested-F2 candidates (`05`, PASS 450/450; `07`, PASS 98/98)

Using a Phase95 record `B'` as source and a hitting block `A' in {n21,n12}`
with single column `U'[:,j]=-t_A'`:
`R_phi(new) = R_phi(B') + R_A'(0) - delta_A' pnz_{B'}(j)`.  We reconstruct for
all eight Phase95 records: full exact Decimal statistics (R_phi,R2,R_J,
R_full,HminusL,Ea,target,Z,C_full) — all match w5's independent Phase95
tokens to <1e-215; exact coordinate pnz arrays and unweighted coordinate
zero-counts via F2 product/coset formulas.  Results:

* coordinate pnz arrays match w1's float `pnz_new` to ≤2.23e-16 on every
  record; best coordinate indices match w1 exactly:
  n24→13, n33→31, n36→28, n39→31, n42→34, n45→37, n48→40, n51→43;
* n24 record D materialized explicitly: 22,755 rows; coordinate pnz and all
  full metrics match the formula/direct Decimal trie (<1e-200);
* all 16 `(B',A')` nested pairs computed; the improving pairs and best per
  length exactly match w1's 9 improvements / 8 lengths.  Verified exact
  candidates (K constructed, rank, hitting certificate, D size):

| n | A' | source B' (length) | j | rank | D | exact R_phi (40 digits) |
|---|---|---|---|---|---|---|
|45|n21|24|13|15|172,312,299|2.045838826880699631948027401740906350403|
|54|n12|42|34|18|8,791,677,369|2.450731391890805354186050257887718166639|
|57|n21|36|28|19|32,345,284,499|2.580683479524308776860044500710527529232|
|60|n21|39|31|20|118,867,596,917|2.713337323670910870524617888311295502137|
|63|n21|42|34|21|443,581,757,513|2.840086430179001913150929902594562010883|
|66|n21|45|37|22|1,330,745,272,539|2.992577093132652237185050083587285172783|
|69|n21|48|40|23|5,586,777,055,099|3.132302610887621848929591840097847512195|
|72|n21|51|43|24|20,466,715,513,399|3.258812999753183054984822557285600641652|

All eight K matrices are rank r_A'+rank(K_B') with RREF pivots and hitting
certified recursively by the F2 factor theorem; D sizes match w5's nested
audit.  The out-of-best-length nested pairs (e.g. n45 from B'=33+A'=12) are
higher than the Phase95 record and are not adopted.
**Caveat on R_J:** w5's Phase96 nested audit computes R_J as a linear mixture
`R_J(B')+sum q R_J(A'(t))`; trie R_J is not linear (`x`-level collision
expectations must be averaged before `-ln`).  Our R_J uses the exact trie
formula and matches the direct n24 Decimal trie; R_phi,R2,R_full,Ea,target,Z,
C_full,pnz,D all match w5 to <1e-210, but nested R_J differs by ~1e-2 from
w5's linear value.  Do not use w5's nested R_J column.

## 6. Propagation DP baseline, Phase96 closure, thresholds (`06`, PASS 301/301)

Exact Decimal DP (own 260-digit tokens) over Phase95 primitive blocks
`{3,6,9,12,15,18,21,30new,24,33,36,39,42,45,48,51}` reproduces w5's Phase95
`new_DP_records` for every n≤300 (<1e-215).  Adding the eight verified nested
candidates as new primitive blocks (best per length, replacing the n45 block
and adding n54,57,60,63,66,69,72) gives **84 improved lengths** versus
Phase95:
`{45} ∪ {3k: 54 ≤ 3k ≤ 300}` (n48 and n51 unchanged).  Exact Phase96 DP
tokens are in `outputs/06_phase96_tokens.json`; examples:

* n45 `2.045838826880699631948027401740906350402915893137…` (delta −1.51661507999250e-4)
* n54 `2.450731391890805354186050257887718166638670198066…` (delta −3.87737164963744e-4)
* n57 `2.580683479524308776860044500710527529232109285828…` (delta −3.01301961726100e-4)
* n60 `2.713337323670910870524617888311295502136642480406…` (delta −3.11205424165853e-4)
* n63 `2.840086430179001913150929902594562010882634432405…` (delta −3.11205424165853e-4)
* n66 `2.992577093132652237185050083587285172782880926199…` (delta −1.59543916166603e-4; ties composition [63,3])
* n69 `3.132302610887621848929591840097847512194598434993…` (delta −7.33876389125059e-5)
* n72 `3.258812999753183054984822557285600641651911473326…` (delta −3.12105281442342e-4)
* n300 `13.545823009217146309514180146945122024635085659573…` (delta −6.54131751560183e-4 from Phase95 `13.546477140968706…`)

All-copy thresholds for further lowering each nested block (`T_n(L)` max
over k copies, `x<T_n` improves n; full tables in `06` JSON):

| nested L | any-strict-drop improves | smallest positive required drop (at n) |
|---|---|---|
|45|5 lengths: 45,108,171,234,297|1.54105229759938e-5 (n87)|
|54|12 lengths: 54,75,96,117,138,159,180,201,222,243,264,285|5.85115273497356e-3 (n111)|
|57|4 lengths: 57,120,183,246|1.00813110982743e-6 (n225)|
|60|22 lengths (list in JSON)|8.99857276489432e-7 (n111)|
|63|71 lengths (list in JSON)|8.99857276489432e-7 (n114)|
|66|4 lengths: 66,129,192,255|1.51661507999250e-4 (n108)|
|69|1 length: 69|2.38717642529837e-4 (n90)|
|72|22 lengths (list in JSON)|6.83295596583768e-3 (n129)|

Rank-1 drop bounds vs thresholds (no overclaim): exhaustive optimization
rules out any further rank-1 improvement for B in {n3,n6,n9,n12}; for the
current Phase95 records at n36,n39,n42,n48,n51 the heuristic search finds no
improvement, but the rigorous remaining drop bounds (1.7e-4..2.6e-4) are
larger than some smallest positive thresholds (e.g. n48's n111 threshold
2.387e-4, n39's n81 threshold 1.541e-5), so bounds alone do not prove that
no rank-1 source improvement could ever cross a propagation threshold.  No
such improvement was found; larger multi-column/rank>1 U remain covered only
by the general exact mixture formula and are searched by w1/w2/w5, not
exhaustively here.

## 7. Scope / honest limitations

* All certificates are finite-level R_phi for stated codes; no unconditional
  Theta(C7) bound; corridor unchanged; EOH out of scope.
* Exhaustive rank-1 search only d_B<=7; d_B=9/11 ternary exact; all larger
  source B use heuristics plus the exact universal bound `G<=delta(1-p0)`.
* The validator's exact Decimal path assumes A hitting (n12/n21 are hitting);
  for non-hitting A the q weights must use `Z_A(t)` (formula verified in 02
  but generic validator is scoped to hitting A).
* Nested K matrices for n54..n72 have D sizes up to 2.05e13; not materialized.
  Rank/hitting are structural theorems + exhaustive factor scans; D size and
  exact metrics use exact coset/coordinate formulas validated on n24 (and
  n33 in the validator).
