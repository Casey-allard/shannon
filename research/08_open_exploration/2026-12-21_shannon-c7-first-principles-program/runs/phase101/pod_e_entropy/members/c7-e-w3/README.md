# p101-w3 — D_B-specific P±1 search/verification; Lee-space Fourier lemma WITHDRAWN

**Role:** w3 (independent verification / theory / validator), Pod E Phase 101.
**Write scope:** only `runs/phase101/pod_e_entropy/members/c7-e-w3/`.
**Status: HONEST NEGATIVE / PARTIAL.** No valid all-ℓ proof of `max p_+ ≤ p*` for the actual
signed-ternary `D_B` distribution was obtained; no counterexample or candidate was found.

## 1. WITHDRAWN: the Lee-space Fourier lemma is NOT a proof for Phase101

`scripts/01_WITHDRAWN_lee_subspace_lemma.py` proves (exactly, `φ_s>0` for all s on the isolating
interval of `cos(π/7)`) that for the **full F7-linear subspace `W=span(D_B)`** with the **Lee weight**
`u^{wt_Lee(y)}`, `wt_Lee(y)=Σ_i |y_i|` with digits `0..6`,

    P_1 + P_6 < p* = 1/(1+cos(π/7)) = 0.5260475418008435153238273859896598040768669968576...

**This is not the Phase101 distribution.** The actual `B` law is supported on the signed-ternary
**subset** `D_B = {y ∈ {0,±1}^n : K_B y ≡ 0 mod 7}` (7721/22755/355543 rows), which is NOT closed
under F7-addition and is NOT `W` (dim W = 13/14/19). Its weight is Hamming weight on ternary digits
`u^{#nonzero y_i}`, and its single-coordinate transform of the ternary indicator `h(x)=u^{|x|}1_{x∈{0,±1}}`
is `1+2u cos(2πs/7)`, which **vanishes at s=±3** (unlike the Lee-weight transform, all of whose
values are strictly positive). Therefore the Fourier positivity/inversion proof does not transfer to
`D_B`. The lemma is retained only as a clearly labelled non-applicable result
(`outputs/01_WITHDRAWN_lee_subspace_lemma.json`, `STATUS=WITHDRAWN_NOT_A_PROOF_FOR_PHASE101`) and is
**not used** in any Phase101 conclusion. Lead scope correction accepted.

## 2. D_B-specific evaluation and search (exact/Decimal where quoted)

Evaluator: pair representatives of `D_B` from own phase100 `build_pairs`; `u=1/(2cos(π/7))`;
`Z = 1 + 2 Σ_pairs u^{wt}` (zero row included once, factor 2 correctly); each ±pair carries mass
`2u^{wt}/Z`. Checked: `Σ_pair masses = 1 − 1/Z`; exact `Z` = 7.83219221816107… / 10.5094734419566… /
18.92239902041132…; pairs 3860/11377/177771. This addresses w5's flag on the r=0 constant.

Search space: all F7-linear functionals on `W`, represented by `a ∈ F7^n` (physical coordinates,
`L_a(y)=a·y`), equivalent up to `W^⊥`. Done: exhaustive support ≤2; random supports 3/4/5
(30k/8k/4k n21; 15k/5k/1.5k n24new; 3.5k/1.2k/400 n30new); single-coordinate and pair-coordinate
hill-climb. Seeds 11010300+len(name). Also a basis-coordinate search (`03_high_p1_search.py`).

Best `p_+` found (all strictly `< p*=0.526047541800843515…`; full distributions in
`outputs/05_validator.json`):

| B | best functional | p1=P±1 | p2=P±2 | p3=P±3 | p1 margin to p* |
|---|---|---|---|---|---|
| n21 | a=[…,6 at10,1 at11,6 at16,2 at17] (≡ coordinate j10 on W) | 0.49685349459083358648… | 0 | 0 | +0.0291940472100099… |
| n24new | a=e2+e13 | 0.49845663482408279050… | 0.06328654520095440692… | 0 | +0.0275909069767607… |
| n30new | a=6·e22 (coordinate j22) | 0.51019044113344272118… | 0 | 0 | +0.0158571006674008… |

- For **n21** this matches the published coordinate baseline `.4968534945908336`; our exhaustive
  support≤2 and randomized/hill support≤5 find **no higher value**. We could **not** reproduce
  `.5250160329224`/`.5251337126058` attributed to n21 in the brief; those should not be cited as
  n21 `D_B` values without an independent source (w5 already flagged w1's preliminary support FFT).
- For **n24new**, support2 `e2+e13` improves on the coordinate baseline `.4968534946` to `.4984566348`.
- For **n30new**, coordinate `j22` gives `.5101904411`; no searched functional beats it.
- No searched `p_+` exceeds `p*`; the smallest margin is `.01586` (n30new).

Gains `G_A(ℓ)=δ_A p_+ − L2_A p_2 − L3_A p_3` for the best searched functionals above:
n21: `G_A21=0.000295794901189859…`, `G_A12=0.001764771570084574…` (p2=p3=0 so `G=δ p1`);
n24new: `G_A21=−0.004699871858088284…`, `G_A12=−0.004275135361906903…`;
n30new: `G_A21=0.000303734869063074…`, `G_A12=0.001812143007231287…`.
All satisfy the universal arithmetic bound `G_A < δ_A p*` implied by `p_+<p*` (if it held):
`δ21 p*=0.000313175176067323…`, `δ12 p*=0.001868465767856817…`. In particular the n21/n30
coordinate candidates remain below the `δ p*` improvement threshold.

## 3. What is and is not proved

- **Proved (exact Decimal, per specific functional):** the distributions above, their sums = 1, and
  `p_+ < p*` / `G_A < δ_A p*` for those specific functionals.
- **Search evidence only:** the maximum over all functionals of `W` on `D_B`. We have NO valid
  D_B-specific branch-and-bound/ILP/Fourier certificate closing `max p_+ ≤ p*`; the gap remains open.
- **No counterexample, no candidate, no new rate improvement.** Recurrence-only; not Theta;
  corridor unchanged. Rank≥2 exclusion and other Phase100 results are unaffected.

## 4. Files

- `scripts/01_WITHDRAWN_lee_subspace_lemma.py` + `outputs/01_WITHDRAWN_lee_subspace_lemma.json`
  — exact `φ_s>0` certificate for the inapplicable full-subspace Lee-weight statement (withdrawn).
- `scripts/02_dB_distributions.py` — D_B evaluator/coordinate scan (superseded by 03/04; no output
  written because n30 hill was killed for time; main computations live in 03/04).
- `scripts/03_high_p1_search.py` + `outputs/03_high_p1_search.json` — basis-coordinate search.
- `scripts/04_physical_functional_search.py` + `outputs/04_physical_functional_search.json` —
  physical-coordinate search (best results above).
- `scripts/05_validator.py` + `outputs/05_validator.json` — 40/40 PASS independent exact Decimal
  recomputation of the best candidates, scope/withdrawal checks, zero-row/factor-2 check.
