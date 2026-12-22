# Phase 87 — c7-e-w3 (Pod E entropy): n9 K9 D41 audit, rank-3 feasibility, exhaustive probes/order, n30 propagation

**Status: COMPLETE.** All checks PASS: **241/241** (88 baseline + 78 guidance/probes + 12 order + 63 propagation).
**Result: n9 baseline holds; no order or probe or single-column replacement is below baseline; n30 unchanged.**
Finite/incomplete search only — no global proof, no all-n proof, no unconditional Theta; corridor unchanged.
Pinned Python: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Files
- `scripts/`: `own_lib.py`, `hit_lib.py`, `mitm_lib.py`, `neighbor_lib.py` (this member's own Phase67–86 lineage library, reused unchanged); `baseline_data_9.py`; `00_explore_9.py`; `01_verify_baseline_9.py`; `02_guidance_9.py`; `03_order_exact_9.py`; `04_propagation_9.py`; `05_build_submission_9.py`; `run_all.sh`.
- `outputs/`: `00_summary.json`, `01_verify_baseline.json`, `02_guidance.json`, `03_order_exact.json`, `04_propagation.json`, `critical_words.json`, logs.
- `submission.json`. No code from w1/w2/w5 imported.

## 1. Baseline independently verified (88/88)
`K9 = [[1,0,4,3,5,1,0,6,0],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]`
- canonical RREF, rank **3**, pivots **[0,1,6]**, free cols [2,3,4,5,7,8], nullspace dim 6; K9 sha256 `467b2d45…c64a`.
- hitting: **bad 0 / 342** = 7³−1 nonzero words, by three independent enumerations (`hit_lib.scan_hitting`, `own_lib.hitting_brute`, 1+2 coefficient half-split) plus projective-line analysis. Hit histogram `{1:60,2:102,3:120,4:44,5:14,6:2}`, min1/max6, sum 882, hits by coordinate **[98]×9** (=2·7²).
- **Rank-3 line theorem**: hitting all 342 words ⇔ all 57 projective coefficient lines have coordinate values meeting all three nonzero ±-classes {±1},{±2},{±3}; for a line rep with class sizes n_P the six multiples cv have hit counts n_P (twice per class) and 0 otherwise. All 57 lines cover 3 classes and this re-derives the exact hit histogram.
- **critical (single-hit) words: 60**, by column `[10,6,6,18,10,4,2,2,2]`, hit values 3/4 split **30/30**; ranks of E_j `[3,2,2,3,3,2,1,1,1]`.
- **D = K9^⊥ ∩ {0,±1}⁹ = 41** by MITM splits (4,5),(5,4),(3,6),(6,3), a second vectorized MITM, syndrome-DP histogram and **full 3⁹=19,683 scan**; all sets equal; weight hist `{0:1,3:2,4:2,5:8,6:8,7:8,8:10,9:2}`, weight sum 256; D sha256 `32915369…2a7e`; zero row present, negation closed, kernel-exact.
- trie nodes `[3,9,27,39,41,41,41,41,41]`, first injective level **4**; Ephi and EL are positive at levels 0–4 and zero at levels 5–8.

Exact converged **Decimal160** (Decimal80/120/160 agree; 80-vs-160 residual ~1e-79):
- **R_phi = 0.429682791149130039462831578363108253811694013088059108811935619521964501169219093112049073147566708084059751129642507280438237699844109111031982514198653843198**
- R2 = 0.261451487651481126671171644344234342559060024804810365721678407421669228592897570283530724529072233680442012158283688037925247335321195382556608793589103106424
- R_J = 0.202629573137668253262914144376376527412717732164944777476417079139748557751560595554773371659553747848294029269786771604105291913908027386606346239506351004283
- R_full = −0.047144442520558181734816903589146928545150395619442959578264598314573203227528391308114557881279773855872176478595170799030542516795615366466408293131821071681
- HminusL = 0.882103906111356573198942658114172963500414408632462322147333541337252519420317917042555555597655149169788595826671255152689748311711120451653604246621466395619
- Ea 2.9012878582537066…, target 1.7084599282760006…, Z 2.41597735261586…, C_full 0.1898890194275421…
- R_phi > R2 > R_J > 0 > R_full; identities R_phi+target=ΣEphi, R2+target=ΣEL, HminusL=lnZ, Ea/target and bounds checked to 1e-145.

**Brief-token checks (no overclaim):** brief `R_phi .429682791149131` etc. differ from the exact-Decimal-to-float values by ≤3.1e-15 (`R_phi` 9.6e-16, `R2` 1.7e-16, `R_J` 3.0e-15, `R_full` 8.0e-16, `HminusL` 1.3e-16), and own float trie differs from Decimal by ≤1.1e-15. These are float/rounding artifacts only; **strict comparisons use converged Decimal**.

## 2. Rank-3 hitting feasibility formula (validated exhaustively)
For `K'[:,j] = K[:,j] + v` (`v∈F7³`), only critical words E_j can lose their sole hit:
`bad(K') = #{a∈E_j : (c_j + a·v) mod 7 ∉ {3,4}}` (new 0 counts bad, so rank drops are included).
With `B=RREF(E_j)` (`r_j×3`), `U=E_j[:,piv]`, `y=Bv`: `a·v = u·y`, constraints `u·y∈{0,bval}` (bval=1 if c=3, 6 if c=4), hence
**#feasible v = |Y_j| · 7^{3−r_j}** of 343. v∈ker B is always feasible. Every feasible replacement keeps rank 3.
Validated by direct enumeration of **all 9·343 = 3087 v** against all 342 words (predicted bad = brute bad for every v):
| col | m_j | r_j | Y_j | feasible v | kernel dim |
|---|---:|---:|---:|---:|---:|
| 0 | 10 | 3 | 4 | 4 | 0 |
| 1 | 6 | 2 | 2 | 14 | 1 |
| 2 | 6 | 2 | 2 | 14 | 1 |
| 3 | 18 | 3 | 2 | 2 | 0 |
| 4 | 10 | 3 | 4 | 4 | 0 |
| 5 | 4 | 2 | 4 | 28 | 1 |
| 6 | 2 | 1 | 2 | 98 | 2 |
| 7 | 2 | 1 | 2 | 98 | 2 |
| 8 | 2 | 1 | 2 | 98 | 2 |
| **total** | **60** | | | **360** | |
No non-sign scaling survives (λ=2,3,4,5 on every column breaks hitting, bad = m_j, exactly as predicted; 36/36). All 512 sign patterns are exact gauge (D sign-relabelled, metrics invariant, bad 0). GL(3,7) row gauge: 36 row shears + 3 swaps + 20 random GL trials all preserve rowspace/D/metrics.

## 3. All small probes and EXHAUSTIVE single-column replacements
- single-entry edits: 162 total, **64 feasible**, all rank 3 (feasible by col `{0:1,1:7,2:7,3:1,4:2,5:7,6:13,7:13,8:13}`); predicted bad = brute bad for all 162.
- column shears `K[:,j]+aK[:,k]` (j,k∈0..8, a=1..6): 486 total, **193 feasible** = 9 diagonal sign flips (a=5) + 184 off-diagonal; all rank 3; predicted = brute for all 486.
- random general replacements: 108 (fresh seed 870035), predicted = brute, 15 feasible.
- **exhaustive single-column replacements**: all **3087** vectors screened; **all 360 feasible hitting codes evaluated** (rank 3; hitting verified): **0 strictly below baseline** (float−1e−12 or Decimal160), **24 exact Decimal ties**, none lower. The 24 ties are metric-preserving gauge copies: 9 baseline copies (v=K[:,j], same rowspace), 9 single-column sign flips, and 6 other ± pairs on pivot columns 6–8 with identical D=41 and identical metrics (Decimal160 delta 0/1e−159). Best non-tie candidate D etc: no candidate below; D of feasible replacements ranges **33–43** (`{33:18,35:24,37:2,39:44,41:102,43:170}`), not monotone in R_phi.
- direct closed-form feasibility formula, single-entry/shear/brute checks, D hist and metrics all in `outputs/02_guidance.json`.

## 4. Exact order search over ALL 9! (12/12)
Order cost depends only on the prefix coordinate set S (blocks by equal values on S), so R_phi, R2, R_J are shortest paths on the Boolean lattice (2⁹=512 states, 2304 transitions). **Subset DP + explicit evaluation of all 9! = 362,880 permutations**:
- **identity order is a global R_phi optimum** (opt cost 2.1381427194251295; equals target + baseline R_phi; 120 optimal orders; identity lex smallest). Explicit 9! min = DP min, count = 120.
- R2/R_J optimum order = **[0,3,1,5,2,4,6,7,8]**, giving R2 0.092515923674, R_J 0.061481852246 but **R_phi 0.510562378506 (worse)**. So identity is not R2/RJ optimal; order search cannot lower R_phi.
- local landscape (fresh seed 870036): 226 orders (natural, reversed, 8 cyclic rotations, 8 adjacent swaps, 200 random): **0 orders below natural**; adjacent swaps 04–08 are exact ties (injective suffix), others worse; reversed +; all rotations/random worse.
- Column permutations of K are exactly coordinate-order changes of D, so the DP also proves no column permutation of K has lower R_phi.

## 5. n9 R_phi record context
Current R_phi records (ordering asserted): n3 .152490662953650324 < n6 .29684740434135826 < **n9 .4296827911491300…** < n12 .5590882802896152… < n15 .6874849560509863… < n18 .8201487036600282… < n21 .9468978101681192… < n24 1.0993884731217695… < n27 1.2437452145094772… < n30 1.3749699121019726… < n33 1.5059860904577344…
- **Correction to the brief wording:** n9 is the **smallest current rank-3 record** and third smallest overall, but **not** the "smallest non-n3 record": n6best R_phi .29684740434135826 is lower. n9 has the lowest R_phi per coordinate among n≤18 records (.0477425).
- n9 signs: R_phi>0, R2>0, R_J>0, R_full<0 → R_phi is the sole positive entropy relaxation of the four.
- `n9_bestR2` (Rphi .516431574789, R2 .006291) quoted from brief only; not independently re-verified here (not the R_phi record).

## 6. n30 = n21 D7721 ⊕ n9 propagation and threshold (63/63)
Factors re-verified from briefs: n21 D7721 rank7 piv[0,1,2,3,4,7,11], bad0/823542, D sha `b10ed897…ad05c`, R_phi Decimal160 = 0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797… (agrees prior Decimal100/160); n15 D563 rank5 piv[0,1,2,5,9], bad0/16806, sha pinned, R_phi Decimal160 = 0.687484956050986319391373981148873460695794098531819743712886993026244734434642734610262058695516584912656332420696284233641144973884617121253353422401690805918.
- **candidate n30 = n21 ⊕ n9**: blockdiag K30 rank10 piv **[0,1,2,3,4,7,11,21,22,27]**, D = 7721·41 = **316,561** rows (two Cartesian implementations equal, kernel exact, no duplicates, weight hist = convolution), hitting all 7¹⁰−1 = **282,475,248** nonzero words by the direct-sum theorem (not materialized) + 100k random nonzero words all hit. Full product float trie confirms additive float metrics (EC/Ephi level concatenation). Exact Decimal additive:
  **R_phi(n21⊕n9) = 1.376580601317249247946911482219755640704093699866339136133555843274426906690116…**
  **> current n30 = n15² = 1.374969912101972638782747962297746921391588197063639487425773986052…**
  by **Δ = +0.00161068921527660916416351992200871931250550280269964870778185722…** (candidate float 1.3765806013164372; brief 1.376580601317252 within 3e-15). **NOT a record; n30 unchanged.**
- **Exact threshold (converged Decimal):** a new valid n9 must have
  **R_phi9_new < 0.428072101933853430298668058441099534499188510285359460104153762300027063348388105461620249888619297591687983172812288753**
  = R_phi(n30 current n15²) − R_phi(n21). This is **0.42807210193385343029…**; the brief's float threshold `.4280721019338527` is the subtraction of two rounded float records and is lower by **7.30e-16** — strict comparison uses the exact Decimal threshold. Required drop from the current n9 baseline = **0.00161068921527660916…** absolute, **0.374855…%** relative. Equality does not suffice.
- **Conditional formula if triggered:** `n30_new = blockdiag(K21_D7721, K9_new)`; rank 10; pivots `[0,1,2,3,4,7,11] ∪ (21+piv9_new)`; D = 7721·D9_new; R_phi = R_phi21+R_phi9_new (n30 drops by exactly Δ); R2/RJ/Rfull/HminusL/Ea/target add factor values; Z and C_full multiply; hitting all 7¹⁰−1 words (direct-sum theorem). Validated on the baseline factors/full product.
- **Other n9 products are currently worse:** n9² (n18 candidate) R_phi .8593655822982601… vs current n18 .8201487036600282… (worse by +.03921687863823…; would need new n9 R_phi < .41007435183001408…); n9³ (n27 candidate) 1.2890483734473901… vs current n27 1.2437452145094772… (worse by +.04530315893791…; threshold .41458173816982574…); n15⊕n9 (old n24 product) 1.1171677472001164… vs current n24 1.0993884731217695… (worse by +.01777927407835…; threshold .41190351707078321…). The current n24 uses n21⊕line, n27 uses n21⊕n6best, n30 uses n15², n33 uses n21⊕n12; no current record uses n9 as a factor except the n30 candidate above.

## 7. Honest limitations
Only the finite probes/orders/column replacements stated were evaluated (all exact at the stated scope). This is **not** a proof that the n9 baseline is globally optimal over all rank-3 hitting n9 codes (the RREF space is 343⁶), nor an all-n result; no R_phi≤0 and no negative R2 were found. No new n9 record is claimed. Corridor unchanged. EOH out of scope.

## Reproduce
```
cd scripts
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error 00_explore_9.py
... 01_verify_baseline_9.py; 02_guidance_9.py; 03_order_exact_9.py; 04_propagation_9.py; 05_build_submission_9.py
# or: sh run_all.sh   (models ~10 s total)
```
