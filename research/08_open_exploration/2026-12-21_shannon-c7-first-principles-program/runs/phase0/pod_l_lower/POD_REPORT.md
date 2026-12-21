# Pod L — POD REPORT (phase 0): all-n lower-bound / equality architecture

**Pod:** `c7-pod-l` + 5 direct workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree / task:** `tree-6be26c8968d658d3`, `task-48` (claimed rev 2, owner `c7-pod-l`).
**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program`,
pod dir `runs/phase0/pod_l_lower/`.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7) = 3.3176672073940954`.
  No new all-n construction, no equality proof, no strict upper bound was
  obtained. **No finite witness is claimed as a capacity proof.**
- **Definition-first deliverables complete:** `OBJECT.md`, `CALIBRATION.md`,
  `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`, `POD_REPORT.md/json`, and six
  member directories with README / submission.json / scripts / outputs.
- **Candidate architecture defined:** *versioned block products* (VBP), a
  finite-alphabet re-encoding that contains the row-dependent substitution
  mechanism and all product/Gao/BPZ/Tandon compositions as special cases.
  Exact rate functional `R_m(A)`; universality `sup_{m,A} R_m(A)=Θ(C7)`;
  exact renormalization monotonicity `R_{mN}(B)≤R_m(A)`.
- **Single missing lemma (L★):** existence of a θ-tight block system
  (`∃m,A: R_m(A)=θ`), equivalently a sequence `W_N` of independent sets of
  the looped conflict graph `H_A^⊠N` with weight rate `→θ`. See `BLOCKER.md`.
- **New structural obstructions proved:** (i) iteration/re-encoding cannot
  raise the base rate (Lemma 2.1); (ii) row-budget ceiling
  `rate≤ρ|W|^{1/(mN)}` (Lemma 2.2), with paper-layout ceiling
  `3.305468<θ` and required row count `N_min=289955` vs actual `22001`;
  (iii) **Perron obstruction:** `θ` has a Galois conjugate `−11.59179…` of
  modulus `>θ`, so `θ` is not the spectral radius of any nonnegative
  integer/rational matrix — no finite-state linear integer transfer tower
  can attain rate `θ`; (iv) `θ^d∉Q` for all `d`, `α(C7^d)<θ^d` strictly.
- **New analytic reformulation (w3):** explicit optimal theta dual `M_n` for
  all strong powers and exact defect identity
  `(1/7^n)Σ_{a∈B_0\{0}} μ̂_n(a)|1̂_S(a)|² = |S|(θ^n−|S|)`, forcing
  `Θ=θ ⇒ δ_n→0 and φ_n→0`. The missing strict-branch lemma is a uniform
  Fourier-defect / Booleanity gap (`BLOCKER §5(a)`).
- **New arithmetic candidate family (w2):** `F_7`-linear codes from
  dissociated sets `D_7(m)`; `floor(5m/2) ≤ D_7(m) ≤ floor(2.606193906…·m)`,
  rate `7^{L_n/n}`; explicit `[5,3]` code size 343 (`7^{3/5}=3.214096`).
  First open case `D_7(5)∈{12,13}`; attaining density `2.606193906…` would
  give `Θ=θ` via linear codes; Conjecture C (`D_7(m)=floor(5m/2)`) would
  make the linear route strictly below `θ`.
- **Dead routes recorded with exact falsifiers:** homomorphism monotonicity
  (`C5→C3`, `K2→C5`), full symmetry-invariant gauge codes (rate 3),
  Delsarte LP as a new bound (equals `θ^n`, fractional complementary
  slackness, strict LP>α at tested n), circular-orbit rounding (max 362 at
  `d=5`, rate 3.24894; phase-averaged max 3.225373), cyclic/power arithmetic
  families (exhaustive fails at `(2,5),(4,10),(5,12),(5,13)`), pure products.

---

## 1. Deliverables index

| file | contents |
|---|---|
| `OBJECT.md` | exact construction family (VBP), base identities B1–B7, rate recurrence/renormalization, row-budget ceiling, Perron obstruction, proof obligation L★, worker-verified sub-objects |
| `CALIBRATION.md` | exact θ brackets/floors, record/efficiency table, exact small powers, C5/G27 controls, base identities, preprint price data, worker calibration results |
| `BLOCKER.md` | single missing lemma L★, proved constraints P1–P13, status of every route, exact numeric gap, equivalent analytic formulations and next sub-lemmas |
| `LEDGER.md` | L-01…L-32 object→definition→laws→calibration→falsifier→blocker→status |
| `ROSTER.json` | 6 members, dirs, directions, key results, deliverables, environment |
| `POD_REPORT.md/json` | this report |
| `members/c7-pod-l/` | lead README/submission, `scripts/lead_analysis.py`, exact output |
| `members/c7-l-w1/` … `members/c7-l-w5/` | worker README/submission, runnable scripts, captured outputs (all present) |

All Python was run with `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No installs, no
network, no git, no pycache/binaries, no protected or old-tournament paths.

---

## 2. Per-member results

### c7-pod-l (lead)
- `OBJECT.md` framework: Definitions 1.1–1.5, Lemma 1.3 (separation/weight),
  Lemma 2.1 (renormalization monotonicity), Lemma 2.2 (row-multiplicity
  ceiling), Lemma 3.1 (no single-version θ-tightness), Prop 3.3 (Perron
  obstruction), Lemma 3.4 (all `θ^d` irrational).
- `lead_analysis.py`: exact 60-digit θ bracket, roots/conjugates, exact
  `floor(θ^d)` d≤10, C7 `α_1=3` / `α_2=10` witness (MILP-confirmed), C5
  pentagon code, block-system base-identity checks B1–B7.
- Outputs: `members/c7-pod-l/outputs/lead_analysis.json`.

### c7-l-w1 — recursive row-dependent substitution algebra
- Formalized the profile/row operator with weight `Σ_rows ∏|R_j|`;
  Lemma 4.1 tests compose; variant choices = maximum-weight closure;
  min-cut verified 40/40 vs brute force; exact price
  `λ=a/(b−a)=y/(x−y)` and break-even `ΔQ/(−ΔJ)`; paper switch prices
  reproduced (`18.874601, 15.878019, 13.653242, 11.988526`), placement
  `λ*=15.575061`, width-5 repeat `+1,435,286.37`.
- Ordinary algebra: `|N|=|E_k|=(367^k+277^k)/2`,
  `|R_k|=(367^k−277^k)/2`; balanced `B` rate `3.2586275363`; universal
  bound `3.2923503905<θ`; exact DP bound `3.2613769999` (`k≤35`).
- **Row-budget theorem:** `rate≤ρ N^{1/L}`; self-similar degree-`k` towers
  `limsup ≤ R_0 M^{1/(L_0(k−1))}`. Paper layout (`L=700,N=22001`):
  `ρ_θ=3.2706142977`; ceilings `3.3054681848<θ` (`ρ_side`) and
  `3.3082970166<θ` (DP); iterated (`k=140`) ceilings `3.305075<θ` /
  `3.259176<θ`. Needs `N_min=289955` rows (13.2×) or `N_min=338630`
  (`367^{1/5}`), or `N_min=309192` iterated. Blockers: ancillary
  `code.json`/node tables absent (finite mixed-token DP not replayable).

### c7-l-w2 — arithmetic box-avoiding codes
- `D_7(m)` = max dissociated set in `F7^m`; `L_n = n − min{m:D_7(m)≥n}`;
  `Θ≥7^{L_n/n}`. Exact `D_7(1)=2, D_7(2)=5, D_7(3)=7, D_7(4)=10, D_7(6)=15,
  D_7(8)=20` (witnesses verified by independent meet-in-the-middle).
- `floor(5m/2) ≤ D_7(m) ≤ floor(2.606193906…m)`; explicit `[5,3]` linear
  code `H=ker[[1,0,2,4,1],[0,1,1,1,3]]` size 343 (58,653 pairs, 0 conflicts).
- `3/5 ≤ R_lin ≤ log_7 θ = 0.616298696…`; cyclic/power family fails
  exhaustively at `(2,5),(4,10),(5,12),(5,13)`; one exists at `(3,7)`.
- Open `D_7(5)∈{12,13}`; Conjecture C (`floor(5m/2)`) ⇒ linear rate
  `7^{3/5}`; `D_7(5)=13` would give `Θ≥7^{8/13}=3.311771`. Blockers:
  no density-`2.6061939` construction or `≤(5/2)m+O(1)` upper bound.

### c7-l-w3 — equality architecture / theta dual
- Exact theta algebra: unique optimal primal & dual at `n=1`; explicit
  optimal dual `M_n` for all `n` with eigenvalues
  `μ̂_n(a)=∏w(a_i)−7^nδ_{a,0}`; `θ^n` irrational for all `n`.
- Exact defect identity (★) and bounds with `φ_n`; `φ_1=0.09058`,
  `φ_2=0.06746`; C5 `n=2` attains `δ=φ=0`.
- Mechanism LP model: exact 0-1 program + dual potential; Layout A
  `M=U=9`; Layout B `M=6, U=17.5>θ²`; width-1 menus encode every code so
  `sup_L M(L)^{1/d(L)}=Θ(C7)`; missing uniform all-n dual potential.
- Missing lemma identified: uniform Fourier-defect / Booleanity gap.
  Blockers: both branches open; no general theorem.

### c7-l-w4 — exact calibration laboratory
- Exhaustive exact `α(C7)=3`, `α(C7^2)=10` (BnB 1061 nodes; Bron–Kerbosch
  83,181 maximal sets, 980 maximum 10-sets); `α(C7^3)≥33` explicit witness
  verified (528 pairs, 0 conflicts; upper `≤33` cited from read-only Lean
  `ShannonC7/AlphaC7Cube.lean:5679` / Baumert, not recomputed); C5 control
  exact.
- Exact weight-rule/Lemma 2.1 toys: 28 codes, 784 products, 306,936 row
  pairs, 0 mismatches; weight=popcount; mixed widths; parity histograms.
- 90-digit θ bracket, exact Chebyshev/cubic identities, exact `floor(θ^d)`,
  price/break-even tables, exact row-multiplicity thresholds
  (`289955, 338630, 309192`); cross-verified w1/w2/w3/w5 numbers.
- Blocker: real preprint data absent; `α_3` upper bound only cited.

### c7-l-w5 — homomorphism/gauge/quotient/circular/Delsarte
- Refuted homomorphism monotonicity; stated valid transfer laws (subgraph,
  surjective pullback, strong product) and transfer no-go.
- Delsarte/Fourier LP over signed-permutation orbits = `θ^n` for `n≤5`
  (`3.317667, 11.006916, 36.517283, 121.152193, 401.942659`); C5 `5^{n/2}`;
  strict `LP>α`; fractional complementary-slackness support → no integral
  design.
- Appendix-A rounding reproduced: 382 images, 31 conflict edges, HiGHS MIS
  362; 362-word code verified; rate `3.248940`. Phase-averaged rounding
  bound `Θ≥(N−E)^{1/d}`, best scanned `3.225373`.
- Translation quotient codes: d2 max 7, d3 max 28, d4 max 105 (verified
  union-of-cosets witness), d5 explicit 343 linear code; signed-permutation
  & sign-flip invariant optima `3^d` (rate 3).
- Blockers: no all-slope rounding theorem; Delsarte exactly θ; d5 quotient
  search sampled.

---

## 3. Claim ledger (one-line)

| claim | status | evidence |
|---|---|---|
| VBP rate functional/universality; renormalization monotonicity | proved (written, pod-reviewed) | `OBJECT.md` Lemmas 1.3, 2.1 |
| Row-multiplicity ceiling + paper-layout ceiling `<θ`, row thresholds | proved exact | `OBJECT.md` Lemma 2.2; w1/w4 outputs |
| `θ` not Perron; no finite-state linear integer tower attains `θ` | proved | `OBJECT.md` Prop 3.3; w3 `theta_exact.json` |
| `θ^d∉Q` for all `d`; exact floors d≤10 | proved/exact | w3 Thm 1.1; w4 `theta_exact_brackets.*`; lead output |
| Exact theta dual `M_n` for all n; defect identity (★) + bounds | proved (w3), exact Q(θ) n=1,2, float n=3,4 | `members/c7-l-w3/outputs/dual_structure_theorem.*` |
| `α_1=3`, `α_2=10` exact; `α_3≥33` witness (upper cited) | exact (citations noted) | w4 `exact_small_powers.*`; lead UI output |
| C5 control `α=2, α(C5²)=5`, pentagon code; `R_1(Z5)=√5` | exact | w4; lead output |
| Weight rule (2)/Lemma 2.1 toy validation (306,936 pairs 0 mismatches) | exact | w4 `weight_rule_toys.*` |
| Price/min-cut model matches preprint prices; placement arithmetic | exact | w1 `mincut_closure.txt`, w4 `break_even_rate.*` |
| Ordinary algebra bounds `3.261377` (k≤35), `3.292350<θ` | exact/proved bounds | w1 `ordinary_*` |
| `D_7(m)` exact values/bounds; `[5,3]` linear code 343; `R_lin` bounds | exact/proved | w2 `verification.json`, `dissoc_*.json` |
| Homomorphism monotonicity false; valid transfer laws | proved/refuted | w5 README §1 |
| Delsarte LP = `θ^n` (n≤5), strict gap, fractional support | exact (HiGHS) | w5 `lp_delsarte.json`, `delsarte_support.*` |
| Appendix-A 362-code/MIS; phase-averaged bound max `3.225373` | exact computation | w5 `circular_rounding.json`, `averaging_scan.json` |
| Quotient/gauge-invariant code maxima | exact small | w5 `quotient_codes.json`, `union_cosets_n4_105.json` |
| **θ-tight block system (L★)** | **OPEN** | `BLOCKER.md` |
| Uniform Fourier-defect gap / uniform dual potential / linear density threshold | **OPEN** | `BLOCKER.md §5` |
| `Θ=θ` or `Θ<θ` | **OPEN** | corridor unchanged |

---

## 4. Calibration quartet status

- **C5 control (must not over-kill):** passed. `α(C5)=2, α(C5²)=5`
  independently exact; pentagon code `{(i,2i)}` verified; `R_1(Z5)=√5=θ(C5)`
  attained at `N=2`; Delsarte LP `5^{n/2}` and tight at `n=2`; C5
  `n=2` defect `δ=φ=0`. The VBP formalism reproduces it.
- **G27 positive control (θ not attained elsewhere):** recorded:
  `θ(G27)=9`, `Θ(G27)≤7<9` via rank-7 Haemers certificate (prior). Contrast
  only; not used for C7.
- **W32.3 complement-sacrifice window:** not applicable to a constructive
  lower-bound pod; no new multiplicative `Φ` is claimed here. (The theta
  dual defect identity of w3 concerns `C7` itself, not a new `Φ`.)
- **Null / random-MIS controls:** not applicable to exact constructive
  codes; all witnesses are exact integer codes with 0 conflict pairs; no
  statistical/finite-level claim is promoted to a Θ bound.

---

## 5. Blockers / honest limitations

1. **Main blocker L★:** no θ-tight block system is known; all finite
   records are strictly below `θ`, and `θ^d∉Q` forbids finite attainment.
2. **Analytic blocker:** uniform Fourier-defect / Booleanity gap on
   near-extremal independent sets is unproved; the exact identity (★) only
   relates defect to `δ_n`.
3. **Arithmetic blocker:** no density-`2.606193906…` dissociated family;
   `D_7(5)` open; upper bound `≤(5/2+o(1))m` open.
4. **Mechanism blocker:** all-n uniform dual potential for growing layouts
   is equivalent in difficulty to a new multiplicative upper-bound
   functional (strict branch).
5. **Data gap:** the row-dependent preprint's ancillary certificate bundle
   (`bpz_seed.json`, `rules.json`, `code.json`, `rectangles.json`,
   `exchanges.txt`, node/representation tables) is absent repo-wide; its
   `J_k,Q_k` numbers are used as external data only, and the exact
   mixed-token DP against `ρ_θ` could not be replayed.
6. **No general theorem** forcing `Θ(C7)=θ` or `Θ(C7)<θ` was found;
   theta-tight (C5, Kneser) and theta-loose (G27) examples show both
   behaviours possible.

---

## 6. Recommended next steps (phase 1+)

1. **Finite-screen small-width block systems** (`m=2,3,4`) with weighted
   theta `θ_w(H_A)` computed on realized conflict graphs; rule out all
   `θ_w(H_A)^{1/m}<θ` candidates; search for a θ-tight base.
2. **Attack the Fourier-defect gap** (w3): prove a uniform lower bound on
   `φ_n` for `|S|≥(1−ε)θ^n`, or construct independent sets with `φ_n→0`
   fast; equivalently attack the uniform `Φ_d≤c<1` theta-face Booleanity.
3. **Decide `D_7(5) ∈ {12,13}`** (exact search/certificate) and push
   `D_7(m)` bounds; either find density `2.606193906…` or prove
   `(5/2)m+O(1)`. If `D_7(5)=13`, `7^{8/13}=3.311771` is a large finite
   lower-bound jump (still not a capacity proof).
4. **Growing-state / nonlinear tower** not representable as re-encoding of a
   fixed base (Lemma 2.1 does not apply); by the Perron obstruction it must
   be nonlinear or have growing state.
5. If the preprint's ancillary bundle becomes available, run the finite
   mixed-token block-rate DP against `ρ_θ=3.2706142977` and check the exact
   separation tables; still only a finite-layout statement.

---

## 7. Pod status

**Phase 0 complete; pod deliverables delivered; shared `task-48` ready for
lead acceptance.** No corridor movement; `Θ(C7)` remains open. The single
missing lemma for Pod L's equality architecture is **L★ (θ-tight block
system)**, with equivalent analytic forms in `BLOCKER.md §5`.
