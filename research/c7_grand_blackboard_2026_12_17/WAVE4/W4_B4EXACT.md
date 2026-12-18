# W4-08 — b4 exactification attempt and B5 sizing

**Seat** `w4-b4exact` · **tree** `tree-bba8c42c2ad1a828` · **task** `w4-b4exact` · **shared task** `task-40`  
**Reads** `WAVE3/W3_B4.md`; `WAVE3_INTEGRATION.md` §4 (O-GEOM-L3 / W4-08), and `WAVE3_VERIFY.md` §2.  
**Write boundary** this file only; no commit; all solvers/searches CPU-only on `wick`; **no corridor claim**.

## 0. Headline

| item | result |
|---|---|
| B4 exact-rational subblock reduction | **author-exact**: 19 integer blocks, sizes `[31,15,64,30,6,3,116,1,4,35,18,57,56,12,38,15,19,14,42]`, total area 31768; exact integer character orthogonality verified |
| equivalent compressed B4 SDP | solved numerically: primal **119.53671015397009**, solver dual **119.53671497564575**, 43 iterations, `AlmostSolved` |
| **rigorous rational upper bound** | **b4 ≤ 61202798242797358407/512000000000000000 = 119.53671531796358** (exact rational dual + exact integer residual bound; §3) |
| rigorous lower bound | **NOT certified** — blocker §4 |
| best numerical primal | 119.53671015397009 (compressed solve; W3 stage-4 value 119.53670990742003) |
| **B5 orbit counts** | `|I5|=16565`; `|B5|=3840`; vertex orbits **51**; unordered distinct pair orbits **57187** (**57238** incl. diagonal); ordered pair orbits 112976; shift-reduced **C5=20551**; **36** irreps; max slice multiplicity 132 |
| B5 SDP | **not run**; sizing only (slice area ~6.07×, sum m³ ~12.3×, shift variables ~5.61× the B4 values) |

The rigorous object is a one-sided statement: the upper end of the b4 interval is certified by exact arithmetic; the lower end remains a numerical primal value. **No certified interval [L,U] with rigorous L is claimed.** No corridor move; b4 is finite-n only.

## 1. Exact rational subblock reduction for B4

The B4 SDP is the one of W3_B4 §1: B4 = C2^4 ⋊ S4-invariant, shift-reduced 3-point moment SDP on `I4`, `|I4|=2321`, with `C=3665` variables. W3's slice blocks used a numerically computed eigenbasis `W_lambda` (m_lambda columns) for the B4 isotypic blocks.

**Exact character data.** The integer B4 character table of W3 was reloaded and checked exactly: for all cycles/classes, `Σ_c |C_c| χλ(c)χμ(c) = 384 δλμ` (integer arithmetic); `Σ dλ²=384`, `Σ dλ mλ=2321`. Dims `[1,3,8,6,2,3,8,1,4,6,6,6,4,4,4,3,2,1,3,1]`; multiplicities `[31,15,32,30,6,3,58,1,4,35,18,57,56,12,38,15,19,14,42,0]`.

**Exact rational subspaces replacing the numeric slice bases.** For each irrep lambda with m_lambda>0 we constructed a rational subspace of the isotypic component V_lambda whose compression gives the same PSD test:

* `H = (C2)^4` = diagonal sign-flip subgroup. For a weight epsilon of H, `r = dim(E_lambda[epsilon]) = (1/16) Σ_{h∈H} χλ(h) χ_epsilon(h)`.
  The weight space is spanned by H-orbit Fourier sums; applying the exact integer group-algebra operator `Lλ = Σ_g χλ(g) ρ(g)` and taking a column basis gives an integer matrix `Wλ` of shape 2321 × (r·mλ).
* For an involution `t ∈ B4`, the ±1 eigenspace of E_lambda has dimension `(dλ ± χλ(t))/2`; the same projector construction on the t-orbits gives an integer basis of dimension `r·mλ`.
* For each lambda we chose the smaller positive option. The actual dimensions were verified to equal r·mλ for all 19 blocks (no warnings).

| λ | dλ | mλ | chosen subspace | rλ | sλ = rλ mλ |
|---:|---:|---:|---|---:|---:|
| 0 | 1 | 31 | H-weight | 1 | 31 |
| 1 | 3 | 15 | involution | 1 | 15 |
| 2 | 8 | 32 | H-weight | 2 | 64 |
| 3 | 6 | 30 | H-weight | 1 | 30 |
| 4 | 2 | 6 | involution | 1 | 6 |
| 5 | 3 | 3 | involution | 1 | 3 |
| 6 | 8 | 58 | H-weight | 2 | 116 |
| 7 | 1 | 1 | H-weight | 1 | 1 |
| 8 | 4 | 4 | H-weight | 1 | 4 |
| 9 | 6 | 35 | H-weight | 1 | 35 |
| 10 | 6 | 18 | H-weight | 1 | 18 |
| 11 | 6 | 57 | H-weight | 1 | 57 |
| 12 | 4 | 56 | H-weight | 1 | 56 |
| 13 | 4 | 12 | H-weight | 1 | 12 |
| 14 | 4 | 38 | H-weight | 1 | 38 |
| 15 | 3 | 15 | involution | 1 | 15 |
| 16 | 2 | 19 | involution | 1 | 19 |
| 17 | 1 | 14 | H-weight | 1 | 14 |
| 18 | 3 | 42 | involution | 1 | 42 |
| 19 | 1 | 0 | — | — | 0 |

`Σ sλ = 576`, `Σ sλ² = 31768`. The W matrices are integer matrices (entries bounded by 6144; Gram condition numbers ≤192).

**Why 19 compressed blocks are equivalent.** For B4-invariant M, on the isotypic component V_lambda one has `M|Vλ = I_{Eλ} ⊗ Aλ`. The chosen subspace is `Hλ = E' ⊗ Mλ` with `dim E' = rλ` (a sign-weight space or an involution eigenspace of the irreducible Eλ), hence the compression `Wλᵀ M Wλ (≅ I_{rλ}⊗Aλ)` is PSD iff `Aλ ≽ 0` iff `M|Vλ ≽ 0`. The 19 subspaces span every isotypic component, so `M ≽ 0 ⇔ all 19 exact compressions ≽ 0`. No numerical slice basis is used in the exact certificate.

**Compressed SDP data.** `A_comp` has shape (71114, 3665), `nnz=425154` (linear part 121957 nnz, PSD rows 303197 nnz), with PSD block sizes as in the table. Each block was scaled by a power of two (max coefficient ~1; scaling factors in `comp_meta.pkl`). `z` variable count is still 3665 (the W3 shift union-find structure). This is the same primal feasible set as the W3 slice SDP.

## 2. Numerical solve of the compressed SDP

Clarabel (direct, `tol_* = 1e-9`, max_iter=3000, CPU on wick): status `AlmostSolved`, **43 iterations**, 1841.4 s wall; `obj_val = -118.5367101539701`, `obj_val_dual = -118.53671497564575` ⇒ primal `1+qᵀz = 119.53671015397009`, dual bound `119.53671497564575`. This primal lies inside the W3 numerical bracket [119.5367099074, 119.5367122133]; the dual is 2.76e-6 weaker than W3's reported solver dual. Diagnostics: `max|Aᵀy+c| = 1.16e-8`; min nonnegative dual 1.13e-10; dual PSD blocks all have min eigenvalue ~1e-9–4e-8; primal block min eigenvalues ~−1e-10 (bottom face, as expected).

## 3. Rigorous rational upper bound (author-exact)

**Result.**

```
b4  <=  61202798242797358407 / 512000000000000000  =  119.53671531796358.
```

**Certificate construction and exact checks.** Let D=10^15. Take the Clarabel dual vector y of §2 and round:

* 505 equality duals `y_eq → round(D y)` (free); 54437 nonnegative duals `y_in → max(0, round(D y))`; after rounding all are positive integers (minimum 113446; no zeros).
* For each of the 19 PSD blocks, build the symmetric integer matrix `Y_l = round(D · Y_l^num)` where the svec→symmetric conversion is `Y_ii = v_diag`, `Y_ij = v_offdiag/√2`. Every one of the 19 integer matrices was checked for positive definiteness **exactly** with FLINT `fmpz_mat.fflu`: all returned `P=I` and all diagonal pivot entries >0 (the fflu diagonal is `det_{k-1} det_k`, so all leading principal minors are positive; no diagonal shift was added).
* With exact integer coefficients (reconstructed from `A_comp` as `raw = −A_comp_block·scale`, rounded to the exact integers; verified residuals <1e-3 before rounding) we computed the rational stationarity residual
  `r_c = q_c − (A_linᵀ y_lin)_c + Σ_l scale_l^{-1} ⟨Y_l, B_{l,c}⟩`, where `q=cvec` and `B_{l,c}=W_lᵀ A_c W_l` (unscaled). Common denominator `D·2^26 = 67108864000000000000000`; exact numerator sum of positives = `22972577115668480`, of negatives = `−270756573269065728`. Thus `Σ_c max(r_c,0) = 3.4231807463867185e-7`.
* `b_linᵀ y_lin = 118536714975645516/D = 118.53671497564552`. Therefore
  `U = 1 + b_linᵀ y_lin + Σ_c max(r_c,0) = 61202798242797358407/512000000000000000 = 119.53671531796358`.

**Weak-duality step.** For any primal-feasible z, the dual inequalities give
`qᵀ z = b_linᵀ y_lin + rᵀz − y_inᵀ(slack_ineq) − Σ_l ⟨Y_l, C_l(z)⟩ ≤ b_linᵀ y_lin + Σ_c max(r_c,0)`
because `y_in ≥ 0`, linear slacks ≥0, `Y_l ≻ 0` and `C_l(z) ≽ 0`. We also need `0 ≤ z_c ≤ 1`: compressed PSD gives M(z) ≽ 0 (via the exact subblock lemma) and M_00=1 with M_ii=M_0i=z_comp(0,i); Cauchy–Schwarz gives |M_ij|≤√(M_ii M_jj)≤1 and z_c=M_ij≥0. Hence the box bound on `rᵀz` is valid and `b4 = 1+max qᵀz ≤ U`.

The upper bound is 5.41e-6 above W3's numerical primal 119.53670990742003 and 3.10e-6 above W3's solver dual endpoint; its fourth root is 3.3065517907820694. This is a genuine rigorous one-sided bound; it is not a proof of any all-n statement.

## 4. Lower bound: blocker (no rigorous primal certificate)

**Not achieved.** A rigorous lower bound needs a rational z satisfying all exact linear constraints and `W_lᵀ M(z) W_l ≽ 0` for all 19 exact blocks. No such point was certified before closeout.

Attempts and what failed:

* The compressed solver primal `x_comp` is feasible only numerically: its scaled block minimum eigenvalues are ~−1e-10 (active face), and its own rational rounding at D=10^6 **does** satisfy all linear constraints exactly (z00=1, 30 equality pairs, 474 edge zero classes, 16924 triangle triples, z≥0 ×2; value 373552/3125 = 119.53664) but the **FLINT exact PSD check fails on 16 of 19 blocks** (only blocks 5,7,8 pass; block 0, 12, 18 have P≠I, others negative fflu pivots). The same happens for rounding the W3 stage-4 point at D=10^6.
* A max-margin interior SDP (maximize t subject to `C_l(z)−t I ≽ 0`) on the compressed data was launched to obtain a strictly feasible point for a rational convex-combination certificate, but it did not complete before closeout and was stopped; no value from it is used.
* Therefore the best rigorous statement issued here is the upper bound only. The numerical lower end remains 119.53671015397009 (compressed solve) / 119.53670990742003 (W3), both **NUMERICAL**. A future `PASS` needs either a rational feasible primal point with exact FLINT PSD verification or an exact optimal-face point (e.g. from the dual kernels).

## 5. B5 orbit / shift / slice counts

All counts were recomputed from scratch on wick (integer/Burnside arithmetic; no B5 SDP was run).

**States and Burnside.** `|I5| = 7^5 − 3^5 + 1 = 16565`; `|B5| = 2^5·5! = 3840`. Summing over the 3840 signed permutations: `Σ_g fix(g) = 195840` → vertex orbits **51**; `Σ_g fix(g)² = 433827840` → ordered pair orbits (incl. diagonal) **112976**; `Σ_g fix(g²) = 5760000`. Burnside for unordered distinct pairs: `(Σ fix² + Σ fix(g²) − 2Σ fix)/(2|B|) = 57187`; including diagonal (vertex) orbits: **57238**. Check: `Σ mλ² = 112976` and `Σ mλ(mλ+1)/2 = 57238` from the character decomposition below. B4 validation with the same code: 31 vertex, 18604 ordered pair, 9514 unordered distinct, 9545 incl. diagonal orbits.

**Shift reduction.** Unordered pair orbits were enumerated independently by classifying multisets of the 25 sign-classes of Z7² (B5: 57187 valid; B4 recovery: 9514 + 31). The shift union-find on orbit classes (`{u,v} ↔ {−u,v−u}`, both entries in I5 and nonadjacent, index-ordered exactly as in W3's `orbit_shift`) was validated on B4: it reproduces `C4 = 3634 + 31 = 3665` (9514 non-diagonal pair orbits → 3634 classes plus 31 diagonal). For B5: 55659 non-diagonal orbits processed, 1528 skipped (origin-containing or adjacent), 109836 unions; non-diagonal classes 20500 plus 51 diagonal = **C5 = 20551**. (B4 C=3665; ratio 5.61.)

**Irreps and slice sizes.** Using the exact C2 wr S5 wreath-product character formula (bipartitions (λ,μ), |λ|+|μ|=5; S5 characters via Murnaghan–Nakayama; exact integer orthogonality checked) gives **36 irreps**, |B5|=3840. Dimensions/multiplicities satisfy `Σd²=3840`, `Σd m=16565`, `Σm=1500`, `Σm²=112976`, `Σm(m+1)/2=57238`, `Σ(dm)²=19792625`; max d=20, max m=132, max d·m=2360. Multiplicity multiset (sorted): `[132,118,116,100,97,80,80,60,60,60,59,59,58,58,51,48,45,36,24,24,24,20,20,15,12,12,10,6,6,4,3,3,0,0,0,0]` (32 nonzero). Slice block sizes for a B5 isotypic-block SDP would be these mλ values.

| sizing | B4 | B5 | ratio |
|---|---:|---:|---:|
| states | 2321 | 16565 | 7.14 |
| group order | 384 | 3840 | 10 |
| vertex orbits | 31 | 51 | 1.65 |
| unordered pair orbits incl. diag | 9545 | 57238 | 6.00 |
| shift-reduced variables C | 3665 | 20551 | 5.61 |
| irreps (nonzero m) | 19 (20) | 32 (36) | |
| max slice block m | 58 | 132 | 2.28 |
| slice area Σm² | 18604 | 112976 | 6.07 |
| Σm³ | 841536 | 10336428 | 12.28 |
| full isotypic area Σ(dm)² | 584553 | 19792625 | 33.9 |

**Tractability assessment.** The orbit quotient and shift reduction remain tractable at n=5 (the counts above are cheap integer/Burnside/union-find operations); a b5 slice SDP would have ~5.6× the shift-reduced variables, ~6.1× the PSD area, ~12.3× the sum of cubed slice-block sizes, and max block size 132 (2.28×). No b5 solve was attempted, so no b5 value is claimed and tractability is not asserted; the size counts alone indicate it is a materially larger problem than b4 (b4's compressed solve took 43 Clarabel iterations / 1841 s under a loaded 32-core wick).

## 6. Verdict / status ledger

| item | status |
|---|---|
| B4 exact rational subblock bases (19 blocks, integer W, exact character orthogonality) | author-exact, pending independent grader |
| compressed SDP evaluation | NUMERICAL; AlmostSolved, 43 iters, primal 119.53671015397009, solver dual 119.53671497564575 |
| rigorous upper bound b4 ≤ 119.53671531796358 | **author-exact** (rational dual + exact residual; FLINT fflu PSD checks all 19 pass), pending independent grader |
| rigorous lower bound for b4 | **NOT CERTIFIED (blocker)**; numerical primal only |
| certified interval | none (upper half only); W3 numerical bracket remains [119.5367099074,119.5367122133] |
| B5 sizing: 51 vertex / 57187 pair orbits / 57238 incl diag / C5=20551 / 36 irreps | exact recomputation, author-level |
| b5 SDP | not run |
| corridor | unchanged; no corridor claim; no commit |

Transient wick artifacts used for this work (not in repo): `/tmp/w4b4/slices.pkl` (integer W_l, choices), `/tmp/w4b4/comp_meta.pkl`, `/tmp/w4b4/A_comp.npz`, `/tmp/w4b4/y_comp.npy`, `/tmp/w4b4/dual_cert2.py` (exact upper bound), `/tmp/w4b4/try_primal.py` (FLINT primal check), `/tmp/w4b4/shiftcheck.py` (B4/B5 shift counts), `/tmp/w4b4/b5_irreps.py` (B5 character/multiplicity computation). Scripts are transient; the assertions and numbers above are the report.