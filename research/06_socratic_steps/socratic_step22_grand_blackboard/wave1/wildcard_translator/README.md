# Step 22 Wave 1 — seat `wildcard_translator` (task-22)

**Date:** 2026-12-16 · **Anchor:** origin/main `110162c` (brief) · **Round 1 — independent** (no other Wave-1 seat dir read).
**Seat assignment:** external import I1 (valuation-weighted Smith–Haemers spectral point) + I3 (adelic product-formula ledger) + one out-of-field wildcard.
**Deliverable:** this README + scripts `01`–`05` + `results/*.json` in this directory. No commits; nothing written outside this seat dir.

## 0. Bottom line

1. **I1, valuation-weighted Smith–Haemers point: [Refuted] in both readings of the weight.** The Smith-valuation weight is multiplicative (elementary divisors add under tensor product) but the **minimum over fitting matrices is strictly submultiplicative**: F(C7)=4, F(C7²)≤14<16=F(C7)² and F(C5)=3, F(C5²)≤8<9=F(C5)² (exact clique-cover ILP).
   - *Reading A* (the brief's literal φ_λ=log Σ|d_j|_p^−λ=log Σp^{λe_j}): Σ p^{λe_j} ≥ #{e_j=0} = rank_{F_p} A ⇒ F ≥ one-shot Haemers H. Exact n=1: **F(C7)=4**, **F(C5)=3**, **F(G27)=7**. Its Fekete limit is ≥ asymptotic Haemers ≥ fractional Haemers H_f(C7)=3.5>ϑ. No p,λ reaches the window.
   - *Reading B* (the paper's actual P_λ=log Σ|d_j|_p^{λ}=log Σp^{−λe_j}, the one that 'interpolates rank_Q at λ→0 to rank_{F_p} at λ→∞'; note the audit's φ has the sign reversed): with x=p^{−λ}∈(0,1] and diagonal valuation k this is exactly **Step-19 round-8 Theorem α-1's β(A)=inf_{0<x≤1} x^{−k}Σx^{e_i}**. α-1(d) gives β(A)≥(m+½)ⁿ on C_{2m+1}^n (≥3.5 on C7, all n); α-1(e) says these are the *only* multiplicative Smith-form bounds. Already killed on the record.
   - Calibration: **G27 passes** (=7); **G1 fails** (F(C5)=3: not √5, and 3>χ̄_f(C5)=5/2 so no spectral point can take this value); W32.3 not applicable; G0 not applicable (sound upper bound, not a relaxation). One-shot **Haemers H(C7)=4** (corrects r6_shared's 'real Haemers on C7 = 5', which is only the circulant/symmetric-algebra value).
2. **I3, adelic ledger: instantiated; [Refuted] as an admissibility source.** Thm 1.3 (Simultaneous adelic comparison) says for integral T of rank q: Σ_p (log q − log Σ_j|d_j|_p^λ) ≤ λ log‖T‖_F. It is non-vacuous (C7 I+A, λ=1: 0.1001≤1.5223; G27 3(I−A), λ=1: 1.0986≤3.9455) but it is an inequality about **one chosen matrix** (q, ‖T‖_F, Smith data); on unit-SNF matrices the loss is 0 identically (slack 1.28–12.8), scaling T→kT only inflates the RHS, and there is no content about (f(C7),f(C7̄),f(C5)). The '(θ, H_f^{F7})' 2-place version has no instance: Thm 1.3's geometric value for a placed matrix is log q, not θ.
3. **Wildcard — Fisher–Rao/Cramér–Rao second-order bound on the coupling-constant family: [Idea], first test negative.** n=1 exact: Λ₁ jumps 0.2338→0.1461 at s_c≈0.60 (first-order), Fisher info I(s)≈0.85→0.06; the CR inequality holds but is vacuous (variance bound 0.0065 vs actual 0.110) and yields no lower bound on Λ. Abandoned as stated.

No new bound on Θ(C7); corridor unchanged: 3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited] < Θ(C7) ≤ ϑ = 3.3176672073940954.

## 1. Definitions and the exact first test

Fitting matrix (Haemers 1979 convention): integer A∈Z^{N×N}, A_ii≠0 for all i, and A_ij=0 whenever i≠j are non-adjacent (support = edges + diagonal). If I is independent then A_II is diagonal, so rank A ≥ α(G) — over any field, and over Z.
Smith data: e_1≤…≤e_q are the p-adic valuations of the invariant factors d_j of A (q=rank_Z A). Both weight functions below are the same sum at x=p^{λ} (A) or x=p^{−λ} (B):

    F_A(A)=Σ_j p^{λe_j};   F_B(A)=Σ_j p^{−λe_j};   φ_λ(A)=log F_A(A);   P_λ(A)=log F_B(A).

*Multiplicative object:* e(A⊗B) = {e_i+e'_j} (Smith form over a DVR; tensor of unimodular changes is unimodular), so Σ_j x^{e_j} is multiplicative for every x>0. *Not multiplicative:* the min over fitting matrices, F(G)=min_A F(A), is only submultiplicative; §2 gives two strict inequalities.
*Exact n=1 computations:* all fitting matrices tested are integral; SNFs via sympy; ranks via exact numpy / F_p elimination; exhaustive F_2 and F_3 minrank enumeration (only the 7 edge weights vary; diagonals are fixed to F_p^*), scripts 01–02.

## 2. First-test numbers (all in `results/01…05*.json`)

Fitting matrices used (all checked: diag≠0, 0 on non-adjacent pairs):
- **C7 block rank 4**: clique partition {0},{1,2},{3,4},{5,6}, block all-ones ⇒ rank 4, SNF (1,1,1,1), e=0 at every p. (Unrestricted one-shot Haemers H(C7)≤4; ≥H_f=3.5 ⇒ H(C7)=4.)
- **C5 block rank 3**: partition {0,1},{2,3},{4} ⇒ rank 3, SNF (1,1,1), e=0. H(C5)=3.
- **G27** (complement of Schläfli, 27 lines): I−A fits, rank 7, SNF (1^7), e=0; 3(I−A) fits, rank 7, SNF (3^7), e=(1)^7 at p=3 only. (This verifies the record's G27=7 positive control integrally.)
- **C7 I+A**: rank 7, SNF (1^6,3): e=(0^6,1) at p=3. **C5 I+A**: rank 5, SNF (1^4,3): e=(0^4,1) at p=3. **C7 2I+A**: e=(0^6,2) at p=2.

| object | q | H=log q | h∞=log‖T‖_F | F_A at λ=1 | F_B at λ=1 / λ→∞ | β (α-1) |
|---|---:|---:|---:|---:|---:|---:|
| C7 block (rank 4) | 4 | 1.386 | 1.2825 | 4 | 4 / 4 | 4 |
| C5 block (rank 3) | 3 | 1.099 | 1.0986 | 3 | 3 / 3 | 3 |
| G27 I−A | 7 | 1.946 | 2.8468 | 7 | 7 / 7 | 7 |
| G27 3(I−A) (k=1) | 7 | 1.946 | 3.9455 | 21 | 2.333 / 0 (×k-norm →7) | 7 |
| C7 I+A | 7 | 1.946 | 1.5223 | 9 | 6.333 / 6 | 6 |
| C5 I+A | 5 | 1.609 | 1.3540 | 7 | 4.333 / 4 | 4 |
| C7 2I+A | 7 | 1.946 | 1.8688 | 10 | 6.25 / 6 | 6 |

- **Exhaustive one-shot Haemers over F_2 and F_3**: C5 → 3, C7 → 4, both fields (2^7 and 3^7·2^7 enumerations; 01 script). So F_A(C7)≥4 for all p,λ by the Σ≥#units argument, and 4 is attained at every p and every λ by the block matrix (e=0).
- **Non-multiplicativity witnesses (clique-cover ILP, 02 script)**: minimum clique cover number of C7² = **14** (so a 14-clique partition gives a rank-14 all-ones fitting matrix with SNF all 1 ⇒ F(C7²)≤14) while F(C7)²=16 ⇒ **F(C7²)<F(C7)²**; C5² cover = **8** ⇒ F(C5²)≤8<9=F(C5)². (Lower: F(C7²)≥minrank(C7²)≥13 from H_f≤H; F(C5²)≥7.)
- **Asymptotic lower bound**: for Reading A, F(G^n)≥H(G^n)≥H_f(G)^n ⇒ lim F(C7^n)^{1/n}≥H_f(C7)=3.5. For Reading B, α-1(d) gives β(A)≥3.5^n directly. Either way no value <ϑ.
- **Adelic ledger** (05 script; paper sign): Σ_p(log q−log F_B^{p}) ≤ λ h∞. Values at λ=1: C7 block 0≤1.2825; C7 I+A 0.1001≤1.5223; C5 I+A 0.1431≤1.3540; G27 3(I−A) 1.0986≤3.9455; all λ∈{0.01,…,10} pass (JSON). At λ=10: C7 I+A 0.1542≤15.22; G27 3(I−A) 10.986≤39.45. Losses vanish identically for every unit-SNF (optimal) fitting matrix.

## 3. Hypothesis cards

```
H22-WT-1  Valuation-weighted Smith–Haemers spectral point + adelic ledger      State: refuted
Claim (exact, one sentence): The Smith-valuation weight F_{p,λ}(G)=min_A Σ_j p^{λ v_p(d_j(A))} (or its
  x=p^{-λ} twin, normalised by diagonal valuation) defines a multiplicative monotone spectral point
  f∈Δ(G) with f(C7)∈[3.2588,ϑ) fitting the W32.3 window.
Type: new spectral point
Assumption broken: 'all known spectral points have f(C7)≥ϑ' (A1) and 'the known list is exhaustive' (A5),
  via a p-adic (Smith) weight that is neither a field rank nor a conic mixture.
Nearest prior: Step-19 round-8 arithmetic seat, Theorem α-1(a)-(f) and its classification
  (research/06_socratic_steps/socratic_step19_blackboard/blackboard/round8_arith.md L73-L135); Stage-38 quick seal S1;
  spectral_synth README §1.1 (window, known points).
Why not sealed (Idea-level): a p-adic weight replaces rank by a non-rank function of the Smith form;
  the audit's I1 ranked it #1 precisely because it is not a field-linear rank.
Path to Θ(C₇) (3 lines): if f were a spectral point with f(C7)<ϑ then Zuiddam gives Θ(C7)≤f(C7)<ϑ;
  W32.3 would force f(C7̄)∈(7/ϑ,√5]; no such f is produced.
First test: SNF of the C7 Haemers-type fitting matrices (block rank-4, I+A, 2I+A) and C7⊗C7;
  scan p∈{2,3,5,7}, λ∈{0.01..10}; calibrate C5 (must be ≥√5, G1-tight √5) and G27 (≤7).
Calibration: W32.3 — inapplicable (c∉[√5,5/2]); G1 — FAIL (F(C5)=3≠√5, and 3>χ̄_f(C5)=5/2);
  G27 — PASS (=7 exactly); G0 — N/A (sound upper bound, no ghost).
Result / evidence: [Refuted] Reading A: F(C7)=4 (all p,λ), F(C5)=3, F(G27)=7; F(C7²)≤14<16;
  limit ≥H_f=3.5. Reading B: equals round-8 α-1 β, ≥3.5^n by α-1(d). Adelic ledger: non-vacuous
  on non-unimodular SNF matrices but gives no (x,y,c) constraint; no 2-place (θ,H_f) instance exists.
Falsification hook survived: F_A(C7)=4 and F_B(C7)≥3.5 — both >ϑ; no sign of the weight gives <ϑ.
```

```
H22-WT-2  Fisher–Rao / Cramér–Rao second-order bound on the coupling-constant family   State: raised → tested (negative)
Claim (exact, one sentence): for the Stage-30 coupling-constant equilibrium law p_s on Δ(ℤ₇ⁿ),
  the Cramér–Rao inequality for the conflict observable produces a second-order lower bound
  Var_n(s)≥(∂_sΛ_n)²/I_n(s) that is uniformly positive near u1, and Thm R30-1 then gives Θ(C7)<ϑ.
Type: structural lemma (information geometry import)
Assumption broken: 'only first-order/conic data can quantify the gap' — uses the Fisher information
  (a nonlinear functional of p_s) / variance, not a conic relaxation of p_s.
Nearest prior: Stage 30 Thm R30-1 and susceptibility χ_n; Stage 28 Fisher-information formulas
  (S28_C4_2, CYCLE5_ADVERSARIAL_REPAIR L66-L76). No Fisher–Rao/Cramér–Rao use computed on this family.
Why not sealed: information geometry is outside the eight seal families; a CR inequality is nonlinear.
Path to Θ(C₇) (3 lines): a uniform lower bound on the conflict variance near u1 → a lower bound
  Λ_n(s)≥c → ∫_{u1}^1 Λ_n ds/s>0 → Thm R30-1 → Θ(C7)<ϑ.
First test: n=1 exact coupling family W_s=I+sA(C7), s∈[u1,1]: support-enumerate the simplex QP
  (exact rational), compute Λ₁(s), ∂_sΛ₁, Fisher info I(s)=4Σ(∂_s√p_i)², conflict var c(1−c);
  ask if the CR bound is non-vacuous and converts to a lower bound on Λ.
Calibration: not a spectral point/SDP — W32.3/G1/G27/G0 do not formally apply. Sanity: computed
  ∫Λ₁ ds/s: fine trapezoid on [0.56,0.995] =0.09555, plus [u1,0.56]≈0.0048 => ≈0.1004 vs exact target ln(ϑ/3)=0.100650.
Result / evidence: [Numerical, n=1] Λ₁: 0.2338 (s=0.56) → jump → 0.1461 (s=0.62) → 0.1653 (s=0.95);
  I(s): 0.85→0.06; CR bound (∂_sΛ)²/I≈0.0065 vs actual variance 0.110 — true but vacuous; CR is an
  identity only for a 1-param exponential family with sufficient statistic = conflict, which p_s is not;
  no route from Var to Λ. Verdict: first test negative; keep only as [Idea] for a second-order route.
```

## 4. Novelty vs prior (archive_search, 2026-12-16)

Queries run (all `scripts/archive_search.py`): 'Smith normal form Haemers', 'valuation weighted rank',
'p-adic rank graph', 'adelic product formula', 'arithmetic tensor geometry', 'Smith normal form fitting
matrix', 'p-adic valuation independence number', 'height inequality tensor', 'Haemers bound C5 C7 value
rank', 'minrank C7 fitting matrix rank 3 4', plus wildcard probes ('joint spectral radius', 'Sturmian
substitution aperiodic construction', 'quasicrystal cut and project Meyer set', 'equivariant cohomology
Borsuk Ulam independence', 'quasispecies error threshold', 'information geometry Fisher Rao', 'random
matrix free probability independence number', 'sheaf cohomology local to global obstruction', 'guessing
number graph capacity', 'thermodynamic uncertainty relation fluctuation dissipation', 'de Finetti
exchangeability finite', 'Fisher information susceptibility bound').

- **Nearest prior = round-8 arithmetic Theorem α-1** (round8_arith.md L73-L135): p-adic Schatten bound,
  its all-n wall (d) and classification (e). Our Reading B is literally its β(A) after the sign correction;
  so I1's Reading B is a re-derivation of a killed route, not a new mechanism. Reading A (brief's literal
  sign) is new as a statement but is dominated by one-shot Haemers (a one-line proof).
- **Novel small facts claimed here:** (i) the sign correction: the paper's P_λ is log Σ|d_j|_p^{+λ} (decreasing
  weights), the audit's φ_λ=log Σ|d_j|_p^{−λ} is the opposite branch; (ii) unrestricted **H(C7)=4** and
  H(C5)=3 (block-clique fitting matrices; F2/F3 exhaustive enumeration), correcting the record's 'real
  Haemers on C7 is 5' (that is the circulant/symmetric-algebra value); (iii) non-multiplicativity witnesses
  F(C7²)≤14<16, F(C5²)≤8<9 via exact clique-cover ILP (14 and 8); (iv) first adelic-ledger instantiation
  on fitting matrices (non-vacuous, no constraint); (v) n=1 Fisher/Rao numbers for the coupling family.
- **Not new:** p-adic Schatten wall, fractional Haemers 3.5, ϑ, W32.3 window, H_f≤H, spectral-point catalogue.

## 5. Calibration summary (W32.3 / G1 / G27 / G0)

- **G1 (C5)**: candidate gives F(C5)=3 (>√5; >χ̄_f(C5)=5/2) → G1-tightness **fails**; not an over-kill (3≥√5).
- **G27 (positive control)**: F(G27)=7 exactly, via integral fitting matrices I−A (SNF 1^7) and 3(I−A) (SNF 3^7). **PASS**.
- **W32.3**: not applicable: a genuine spectral point needs c=f(C5)∈[√5,5/2], and c=3 is outside; also f(C7)=4>ϑ.
- **G0 (ghost)**: N/A — the candidate is a sound one-shot upper bound (Haemers family), not a relaxation; it does not fail on random sets because it is not a relaxation.
- **Controls**: Θ(C5)=√5, Θ(C6)=3, Θ(C14)=7 untouched; no false over-kill produced.

## 6. What would make me abandon / next (if reopened)

- H22-WT-1 is closed as stated; a future reopening would need a *new* Smith-form functional that is not of the
  form Σ x^{e_i} (α-1(e) classification) — e.g. a non-exponential weight on elementary divisors, or a
  non-diagonal invariant (the adelic theorem itself has no Smith form for ≥3-index tensors; a 3-tensor
  analogue of the valuation weight is the only untried piece, and it is [Idea] only).
- H22-WT-2 would need a variance→Λ inequality that avoids the exponential-family identity; the n=1 data
  show the CR inequality alone is vacuous. Next cheap check: the same numbers at n=2 on the certified
  `9K1+K4` optimizer at s∈[0.70,0.95] (data already in the record, not computed here).
- Any claim that Reading A beats Haemers would need a rank-3 integral fitting matrix for C7, which would
  contradict H_f(C7)=3.5; a claim that Reading B beats 3.5 would contradict α-1(d).

## 7. Files, reproducibility, job status

| file | content |
|---|---|
| `01_smith_haemers.py` → `results/01_smith_haemers.json` | fitting matrices, SNFs, both scans, ledger (raw sign), F2/F3 minrank enumeration |
| `02_clique_cover.py` → `results/02_clique_cover.json` | exact clique-cover ILP: C5²=8, C7²=14 (non-multiplicativity) |
| `03_coupling_fisher_n1.py` → `results/03_coupling_fisher_n1.json` | wildcard: n=1 coupling family p_s, Λ₁, Fisher info |
| `04_both_signs_and_ledger.py` → `results/04_both_signs_and_ledger.json` | both sign readings, β values |
| `05_adelic_ledger_paper_sign.py` → `results/05_adelic_ledger_paper_sign.json` | correct-sign adelic ledger |

All scripts run CPU-only on wick (`CUDA_VISIBLE_DEVICES=''`, OMP_NUM_THREADS=4, `/home/callard/shannon/.venv/bin/python -B`), seconds each. **No background jobs running; nothing pending.**
No file outside `wave1/wildcard_translator/` was modified; no commits.
