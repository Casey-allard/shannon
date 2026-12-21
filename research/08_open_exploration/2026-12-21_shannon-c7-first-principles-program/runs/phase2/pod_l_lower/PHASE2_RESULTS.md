# Pod L — PHASE 2 RESULTS: the eight 49-vertex quotient graphs Q_H

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-58` (`solve-p2-l`).
**Phase-2 dir:** `runs/phase2/pod_l_lower/`. **Inputs:** campaign
`PHASE1_SYNTHESIS.md`; phase-1 pod deliverables.
**Date:** 2026-12-21.

---

## 0. Executive verdict

- **Corridor unchanged:** `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7) = 3.3176672073940954`.
- **Theta-tightness of `Q_H` remains OPEN.** No proof that
  `Θ(Q_H)=θ(Q_H)` (which would imply `Θ(C7)=θ`), and **no strict upper
  obstruction** `Θ(Q_H)<θ(Q_H)` was found. No new equality construction.
- **All eight `Q_H` are one graph up to isomorphism**: explicitly
  `GL(2,7)`-equivalent (stabilizer order 6). Work with
  `Q=Q_{H_0}`, `H_0=⟨(1,2,3)⟩`.
- Exact/structural facts: `|V|=49`, 637 edges, 26-regular, vertex-transitive,
  `Aut(Q)=Z7²⋊C6` order **294**, rank-11 symmetric translation association
  scheme, 11 distinct eigenvalues in the cubic Galois groups, 3038 triangles,
  `α(Q)=4` (735 maximum 4-sets), `ω(Q)=8`, `8≤χ≤15`; not SRG, not
  edge-regular, not distance-regular, not a partial difference set, not
  Paley(49), not a product; `S_H` is the union of 21 affine cube frames.
- `θ(Q)=θ(C7)³/7=5.216754752740535`. The standard screens **all equal
  `θ(Q)`** (no gap): Delsarte LP, Schrijver theta′ (on Q and on all powers),
  and symmetry-reduced `θ(Q²)=θ(Q)²=27.214530150240957`. Fractional clique
  cover is `49/8=6.125` (weak); complement theta `49/θ(Q)=9.3928126`.
  Haemers probes give no rank ≤5; exact F2 CSP rules out the symmetric
  rank-5 ansatz only.
- Finite independence data: `α(Q²)∈[20,27]` (verified 20-set, non-product,
  projection sizes 17×10; theta upper floor 27); `α(Q³)∈[80,141]` (product
  20×4 verified; theta upper floor 141). Lower rates: `√20=4.472135955`
  (all-n via `W₂^k`), `80^{1/3}=4.308869380`. Threshold to beat the certified
  `C7` checkpoint through the coset lift is `B³/7≈4.9438`; not reached.
- Conditional statement retained: **if `Θ(Q_H)=θ(Q_H)` then `Θ(C7)=θ`**;
  conversely if `Θ(C7)<θ` then `Θ(Q_H)≤Θ(C7)³/7<θ(Q_H)`.
- **Invalid intermediate outputs flagged by Pod V / w4** (w1's early
  `q2_milp.json` and `q2_delsarte_lp.json`) are recorded and corrected/not
  cited; see §6.

---

## 1. The object and its exact structure

### 1.1 Construction

For `H=⟨(1,b,c)⟩ ≤ F7³` with `bc≡±1 mod 7`, the eight lines are
`(b,c)=(2,3),(2,4),(3,2),(3,5),(4,2),(4,5),(5,3),(5,4)`.
The quotient `F7³/H ≅ F7²` has 49 cosets of size 7; the quotient graph
`Q_H` is the normal Cayley graph on `F7²` with connection set
`S_H=π({−1,0,1}³\{0})`, `|S_H|=26` (π injective on the 26 shell points),
degree 26, `26` symmetric, `0∉S_H`.
Equivalently `Q_H=Q_{\text{conflict}}` on the 49 cosets of the phase-1 coset
block system; `θ(Q_H)=θ(C7)³/7` (exact; with `y=2cos(π/7)` one has
`−35+98y−42y² = 5.2167547527…`), `α(Q_H)=4`.

### 1.2 One isomorphism class (explicit)

All eight connection sets are equivalent under `GL(2,7)`; for every pair
there are exactly 6 matrices mapping one to the other (stabilizer order 6).
Lead/w3/w4/w5 independently found one orbit of size 8. Representative
`H=(1,2,3)` (`lead_qh_bounds.json`, w4 adjacency matrices in
`members/c7-l-w4/outputs/qh_exact.json`). w3: the maps are explicit signed
coordinate permutations of `F7³`.

### 1.3 Invariants of Q

- `49` vertices, `637` edges, `26`-regular, connected, diameter 2,
  `3038` triangles, vertex-transitive.
- `Aut(Q)=Z7²⋊C6`, order **294**; stabilizer at 0 has order 6; the
  11 linear-stabilizer orbits on `Z7²` form a **rank-11 symmetric
  translation association scheme** closed under convolution.
- Spectrum: 11 distinct eigenvalues (multiplicities sum 49):
  `26^1, 10.344814282762^2, 2.740938811152^6, 1.801937735805^6,
  0.445041867913^6, −0.829084811173^2, −1.246979603717^6,
  −1.515729471589^2, −2^6, −2.335125603738^6, −6.405813207415^6`.
  In `Q(u)`, `u=2cos(2π/7)`: three cubics `x³+6x²−9x−41`,
  `x³−x²−2x+1`, `x³−8x²−23x−13`. Complement (22-regular) eigenvalues
  `22` plus `−1−λ` on non-trivial eigenvalues.
- Not strongly regular / edge-regular / distance-regular / a partial
  difference set: common-neighbour counts on `d∈S` are
  `{6:2,11:6,14:6,17:6,18:6}` and off `S` `{10:6,11:6,12:2,15:6,19:2}`;
  `S−S` not uniform on/off `S`. Not a strong/categorical/cartesian product
  of two 7-vertex graphs; no Paley(49)/Latin-square/Shrikhande match.
- `S_H` is the union of **21 distinct affine cube frames** `M(B2\{0})`
  (`M∈GL(2,7)`), and **168** matrices `M` satisfy `M(B2\{0})⊆S_H`.
  `T=S∪{0}` (size 27) is a bijective cube image; its difference distribution
  is nonuniform over all 49 elements (not a difference set / tiling).
- `ω(Q)=8` (MILP, explicit clique witness); `8≤χ(Q)≤15` (greedy DSATUR);
  `α(Q)=4` exact; independent-set counts `k=0..6`: `1,49,539,1372,735,0,0`
  (735 maximum 4-sets).
- Hoffman bound `9.686066` (far above `α=4`); `θ(Q)=5.216754752740535`,
  `θ(complement)=49/θ(Q)=9.392812643580513`.

---

## 2. Upper-bound screens: none separates Q from θ(Q)

| bound | value on Q | on Q² | multiplicative? | gap? |
|---|---:|---:|---|---|
| Lovász theta `θ` | `5.216754752740535` (exact `θ³/7`) | `27.214530150240957` (exact `θ^6/49`) | yes | target |
| Schrijver `θ′` SDP (`X≥0` entrywise) | `5.216754752741` | `27.21453015024098` | w2: `θ′(Q^n)=θ(Q)^n` | **none** |
| Delsarte LP (translation/Fourier) | `5.216754752740533` | `27.2145301502409` | yes | **none** |
| Fractional clique cover `49/ω` | `6.125` | `37.5` (coefficient) | yes | worse |
| Complement theta `49/θ` | `9.39281264358` | — | — | worse |
| Haemers minrank probes (F2,F3,F5,F7) | best explicit rank ≥30; const-diag ranks `(rank A, rank(A+I)) = (42,49),(49,30),(49,49),(49,49)` for F2,F3,F5,F7; F2 CSP no symmetric rank ≤5 (4816 nodes) | — | submult. | **none** |
| Fractional Haemers | not implemented | — | — | **unknown** |

Details:
- **Delsarte LP (lead + w2):** `a_0=1`, `a_g≥0` on allowed differences,
  Fourier constraints `â(χ)≥0`; optimum `5.216754752740533` equals `θ(Q)`
  (variables 11 pair-classes, 49 character constraints; HiGHS optimal).
- **Schrijver theta′ (w2/lead):** SDP with entrywise `X≥0`; equals `θ(Q)`
  on Q and `θ(Q)²` on Q² (symmetry-reduced, 66 orbits, 45 free variables).
  w2: `θ′` is supermultiplicative and `θ` multiplicative, so
  `θ′(Q^n)=θ(Q)^n` for every `n`; `θ′` can never separate Q.
- **Symmetry-reduced `θ(Q²)` (w3, w2, lead):** `θ(Q²)=θ(Q)²` by
  multiplicativity; reduced LP over the translation association scheme of
  `Q²` (66 unordered pair orbits, 20 edge pair orbits, 45 free variables)
  gives primal `27.2145301502392`, dual `27.2145301502409` (difference
  `1.8e−12`), 45 active constraints of rank 45 ⇒ unique invariant primal/dual
  vertex at level 2. No tightening.
- **Haemers probes (w2):** constant-diagonal matrices `A` and `A+I` over
  F2,F3,F5,F7 have ranks `(42,49),(49,30),(49,49),(49,49)`; diagonal
  local-search ranks `49,40,45,46`; no admissible rank ≤5 found; exact F2 CSP
  over 15 usable odd vectors (4816 nodes) rules out only the symmetric
  `M=BBᵀ` rank-5 ansatz. Fractional Haemers not implemented.
- **No strict upper obstruction for Q was found.**

---

## 3. Independence numbers of powers and all-n lower bounds

- `α(Q)=4` exact (HiGHS optimal; 735 maximum 4-sets).
- **`α(Q²) ∈ [20,27]`**:
  - lower **20** verified exactly (190 pairs, 0 conflicts; w1 ILS and w5
    index witness; projections of the 20-set onto the two coordinates have
    sizes 17 and 10 — non-product). Lead randomized greedy found 18;
    w5/w1 local search 20.
  - upper `floor(θ(Q)²)=27` (theta multiplicativity; exact bracket).
  - Corrected MILP (0 fixed; 1672 variables, 444,588 edges, 889,176
    nonzeros) **did not complete** — honest timeout, no weaker dual bound
    claimed.
- **`α(Q³) ∈ [80,141]`**: product `A₂×A₁` gives verified 80
  (`20·4`), rate `80^{1/3}=4.308869380064`; direct greedy only 56; theta
  upper `floor(θ(Q)³)=141`.
- **Rates:** `Θ(Q) ≥ √20 = 4.47213595499958` (all-n via `W₂^k`, where `W₂`
  is the 20-set in `Q²`), strictly below `θ(Q)=5.216754752740535`
  (gap `0.744618797741`). `α(Q³)` rate `4.308869`; `α(Q)` rate 4.
  Coset lift ratio `R_3(A)=(7Θ(Q))^{1/3} ∈ [3.151647804529, θ(C7)]`.
  Threshold to beat the certified `C7` lower checkpoint `B=3.2588407547461085`
  through Q is `Θ(Q)≥B³/7≈4.9438`; not reached. Threshold to reach `θ(C7)`
  is `Θ(Q)≥θ(C7)³/7=θ(Q)` exactly.
- **Coset lifts:** every independent set `I⊆Q^n` lifts to an
  `H^n`-invariant code `π^{−n}(I)⊂C7^{3n}` of size `7^n|I|`; the 20-set in
  `Q²` gives a verified **980-word code in `C7^6`** (rate
  `980^{1/6}=3.151647804529`; improves the phase-1 784-word lift
  `3.036589`, still below the global record `3.2588407547`). `α(Q³)=80`
  lifts to a verified **27,440-word code in `C7^9`**.
- **All-n/algebraic families tried (w1/w5):** product families keep rate
  `√20`; linear/coset subgroup codes in `Q^n` avoid `T^n` differences but
  dim-1 gives only `√7`; counts of admissible linear lines in `F7²`, `F7⁴`,
  `F7⁶`: `0`, `112/400`, `10808/19608` (rate `7^{1/3}=1.912931` at `n=3`).
  No family approaching `θ(Q)` found.
- **Homomorphisms/quotients (w5):**
  - `π:C7³ ↠ Q_H` is a surjective graph homomorphism (kernel size 7, all
    fibers size 7); weighted coset lift gives `Θ(Q)≤Θ(C7)³/7` and
    `Θ(C7)≥(7Θ(Q))^{1/3}`.
  - `C7² ↠ Q_H` **bijective** homomorphism from each of 168 matrices
    `M∈GL(2,7)` with `M(B2\{0})⊆S_H` (21 spanning `C7²` subgraphs);
    consequently `Θ(Q)≤Θ(C7)²`.
  - No homomorphism `Q→H` with `H` triangle-free (`ω(Q)=8`), no
    `Q→C7^m` for `m≤2`; no surjective `Q↠C7^m` for any `m` (`m=1` by
    clique, `m≥2` since `α(C7^m)≥10>4=α(Q)` and surjections pull back
    independent sets). All line quotients of Q are degenerate (full image
    includes 0); no smaller loopless quotient reduction.
  - Conditional equality theorem retained: `Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ(C7)`.

---

## 4. Equality-architecture / defect tests on Q (w3)

- `Q` is an abelian normal Cayley graph with rank-11 translation association
  scheme; the generalised product-dual/Fourier-defect identity holds for
  every independent `S⊂Q^N` (`1−|S|/θ(Q)^N =`
  `‖C^{⊗N}−proj_{span U_w}C^{⊗N}‖²`, flat representation `G=(M+J)/θ` of
  rank **17**, unit handle `c·U_x=1/√θ=0.4378242272`).
- One optimal invariant dual has `w` values
  `49^1, 25.270744108^2, 14.024204947^6, 11.246539161^6, 2.227515011^2, 0^32`;
  positive eigenvalues `μ_min=2.227515011`, `μ_max=25.270744108`.
- Finite defect tests:
  - all **735** maximum independent 4-sets: `δ_1=0.23324`,
    `φ_1∈[0.0930,0.1284]` inside bounds `[0.04815,0.54624]`, weighted
    identity error `≤2e−14`;
  - greedy independent 16-set in `Q²`: `δ_2=0.41208`,
    `φ_2=0.05912` inside bounds `[0.00906,2.26016]`, error `3.4e−13`.
  - The finite sets are far from the umbrella equality; no asymptotic
    refutation (same uniform Fourier-defect gap as Phase 0 remains missing).
- `Q` is non-perfect (contains an induced odd hole; `χ≥8>ω` is not proved
  but `α=4<θ` and 11 eigenvalues), so the Phase-1 perfect-conflict no-go
  does not apply.

---

## 5. Claim ledger (Phase 2)

| # | claim | status | evidence |
|---|---|---|---|
| 1 | all 8 `Q_H` GL(2,7)-isomorphic to `Q_{1,2,3}`; one class | exact (explicit matrices) | lead `lead_qh_bounds.json`; w3/w4/w5 |
| 2 | structure: 49 vertices, 637 edges, 26-regular, 3038 triangles, Aut order294, rank-11 association scheme, 11 eigenvalues, cubics, not SRG/PDS/product/Paley | exact/computed | w3 `q_structure.json`; w4 `qh_exact.json`; w5 `q_structure.json` |
| 3 | `S_H` union of 21 affine cube frames; 168 `M∈GL(2,7)` with `M(B2\0)⊆S_H` | exact group computation | w5 `q_structure.json`, `q_maps.json` |
| 4 | `α(Q)=4` exact, 735 max 4-sets; `ω(Q)=8`; `8≤χ≤15` | exact MILP/witness | w4; lead; w5 |
| 5 | `θ(Q)=θ³/7=5.216754752740535` exact; rational upper cert `437986921/83956736=5.216816921` for `H0` (exact PSD) | exact/Pod V | w4 `qh_exact.json`; Pod V audit |
| 6 | Delsarte LP = `θ(Q)`; Schrijver `θ′=θ(Q)` on all powers; complement `θ=49/θ` | exact/numerical LP/SDP + proof | lead; w2 |
| 7 | `θ(Q²)=θ(Q)²=27.214530150240957`; symmetry-reduced primal/dual agree 1.8e−12; unique invariant vertex | exact + numerical | w3 `q_squared_lp.json`; w2 `q2_sym_lp.json` |
| 8 | `α(Q²)∈[20,27]`: verified 20-set (non-product 17×10), theta upper27; corrected MILP timed out | exact lower + theta upper | w5/w1 `q2_witness`, w1 `q2_ils.json`; w4 audit |
| 9 | `α(Q³)∈[80,141]`: product 20×4=80 verified; direct greedy 56; theta upper141 | exact lower + theta upper | w1; w5 |
| 10 | `Θ(Q)≥√20=4.472135955` all-n; no family approaching `θ(Q)`; threshold `B³/7≈4.9438` | exact/verified | w1/w5 |
| 11 | `C7²↠Q` bijective (168 maps), `C7³↠Q` quotient; `Θ(Q)≤Θ(C7)²` and `≤Θ(C7)³/7`; no Q→triangle-free/C7^m; no smaller quotient | proved elementary | w5 `q_maps.json` |
| 12 | umbrella/Fourier defect identity for Q; flat rep rank17; `δ,φ` finite tests | proved/computed | w3 `q_theta_defect.json` |
| 13 | Haemers probes: const-diag/random ranks≥30; F2 CSP rules out symmetric rank-5 ansatz only; fractional Haemers not implemented | numerical/exact CSP | w2 `haemers_*` |
| 14 | `Θ(Q_H)=θ(Q_H)` open; no strict upper obstruction; no equality construction | **OPEN** | this report |

---

## 6. Pod V / cross-worker audit record

- **Invalid early w1 outputs (do not cite):**
  `q2_milp.json` (reported "10-set" not independent; sparse constraint
  matrix malformed — only column `j`, wrong shape) and
  `q2_delsarte_lp.json` (n=1 infeasible; Fourier sign flipped and
  forbidden/allowed differences reversed). Pod V (`c7-v-w1`) and w4
  independently flagged both; they contradicted the verified 20-set. w1
  **fixed both scripts**; the malformed artifacts were overwritten/discarded;
  corrected MILP **timed out** (no valid upper bound beyond `θ(Q)^2` cited),
  corrected Delsarte LP n=1 equals `θ(Q)`. All phase-2 reports cite only
  corrected/independently verified numbers.
- **Independently verified positives:** w5's and w1's 20-set in `Q²` (190
  pairs, 0 conflicts; lifts to 980-word `C7^6` code); w1's `α(Q)=4`,
  isomorphism matrices, spectrum; w2's θ/θ′/Q² values; w3's reduced LP and
  defect identity; lead's `qh_basic` matches w4's independent construction.

---

## 7. Blockers and next steps

1. **Theta-tightness of Q open (main blocker).** Need either:
   - an all-n independent-set family in `Q^n` with rate `→θ(Q)=5.216754753`
     (then `Θ(C7)=θ`), or
   - a multiplicative upper bound `<θ(Q)` (then Q is not theta-tight; would
     refute this finite equality target only, not prove `Θ(C7)<θ`).
2. **No standard screen separates Q:** θ, Delsarte LP, Schrijver θ′ all equal
   θ(Q); fractional clique cover 6.125; Haemers explicit ranks ≥30. The
   untested route is a **fractional Haemers representation** (small `d/s`)
   or another genuinely new multiplicative functional.
3. **Finite gaps:** `α(Q²)∈[20,27]`, `α(Q³)∈[80,141]`; exact values open.
   Corrected MILP for α(Q²) timed out; symmetry-reduced/CP search needed.
4. **All-n lower constructions:** only product `√20=4.4721`; far from
   threshold `4.9438` (beat certified baseline) and `5.21675` (equality).
5. **Analytic:** uniform umbrella / Fourier-defect gap on Q (same difficulty
   as Phase-0 C7 gap).
6. **Data/hygiene:** w1's old invalid artifacts retained only as flagged
   records (overwritten/discarded per w1; do not cite); no finite-only Θ
   claim; no protected/old/git/install writes.

**Bottom line.** The eight `Q_H` are one explicit 49-vertex graph Q with
`θ=θ(C7)³/7`, `α=4`, rank-11 association scheme, and `α(Q²)∈[20,27]`.
**Theta-tightness is undecided**; no equality construction and no strict
upper obstruction were found. If `Θ(Q)=θ(Q)`, then `Θ(C7)=θ(C7)`.
