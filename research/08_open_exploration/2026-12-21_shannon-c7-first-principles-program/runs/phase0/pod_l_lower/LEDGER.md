# Pod L — LEDGER (object → definition → laws → calibration → falsifier → blocking lemma → status)

**Pod:** `c7-pod-l` (+ `c7-l-w1`..`c7-l-w5`); **tree/task:** `tree-6be26c8968d658d3`, `task-48`.
**Status symbols:** `PROVED` (written proof, reviewed inside pod), `EXACT`
(exact integer/rational computation), `OPEN`, `DEAD` (refuted as a route to
close the gap), `LIVE` (not refuted; blocked), `EXTERNAL` (reported data not
re-certified here). Every row links to evidence in this pod dir.

| id | object / idea | definition & laws | calibration / checks | falsifier / blocker | status |
|---|---|---|---|---|---|
| L-01 | Versioned block-product architecture (`A=(A_1..A_s)`, looped `H_A`, `R_m(A)`) | OBJECT §1; Lemma 1.3 separation & weight (1); universality `sup R_m=Θ` | C5 `R_1=√5`; C7 `R_1=Θ`; small codes B1–B7 | finite-`N` non-attainment `θ^d∉Q` | **PROVED framework, LIVE** |
| L-02 | θ-tight block system (`∃m,A: R_m(A)=θ`) — main missing lemma L★ | OBJECT §4; BLOCKER §1 | `s=1` impossible; mixing needed | no known `(m,A)`; no sequence `W_N` | **OPEN (single blocker)** |
| L-03 | Iterating row-dependent substitution / re-encoding as a rate raiser | OBJECT Lemma 2.1 | renormalization `R_{mN}(B)≤R_m(A)`; proof | cannot exceed base `R_m(A_0)` | **DEAD as rate raiser; PROVED** |
| L-04 | Row-multiplicity ceiling `rate≤ρ N^{1/L}` | OBJECT Lemma 2.2; BLOCKER P9 | paper layout `N=22001`: ceiling `3.305468<θ`; `ρ_θ=3.270614`; `N_min=289955/338630/309192` (w1,w4) | any θ-tight system needs exponentially many rows base `θ/ρ` | **PROVED** |
| L-05 | Pure products / one-shot / one-version towers | B3/B4/B5 | rates `≤ max M_d^{1/d}<3.2589`; records table | never reaches θ | **DEAD as θ route** |
| L-06 | Finite-state integer/rational linear transfer towers | OBJECT Prop 3.3 | θ has conjugate `≈−11.5918` (modulus>θ); θ not Perron | impossible for rate exactly θ | **DEAD; PROVED** |
| L-07 | Ordinary seed-tuple algebra (7-letter table) | w1 §3; `|N|=(367^k+277^k)/2`, `|R_k|=(367^k−277^k)/2` | balanced `3.258627536`; DP `≤3.261377` (`k≤35`); universal `3.292350<θ` | rates `367^{1/5}`-level, far below θ | **DEAD as θ route; PROVED bounds** |
| L-08 | Closure/min-cut + price `λ=a/(b−a)` model of preprint | w1 §2; w4 §3; weight `W=aJ+(b−a)Q` | prices `18.874601, 15.878019, 13.653242, 11.988526` match; 40/40 min-cut; width-5 repeat `+1,435,286.37` | finite-layout only; gains `O(10^{−8})`; P4/P9 apply | **EXACT model; DEAD as all-n closure** |
| L-09 | `F_7`-linear / dissociated arithmetic codes `D_7(m)`, `L_n=n−min{m:D_7(m)≥n}` | w2; exact dictionary; size `7^{L_n}`; rate `7^{L_n/n}` | `D_7=2,5,7,10,15,20` at `m=1,2,3,4,6,8`; `floor(5m/2)≤D_7(m)≤floor(2.60619m)`; explicit `[5,3]` code size 343, rate `3.214096` | open `D_7(5)∈{12,13}`; need `D_7(m)/m→2.606193906` for θ or `≤2.5` for strict gap | **LIVE (candidate family B)** |
| L-10 | Cyclic/power codes `{1,α,…,α^{n−1}}⊂F_{7^m}` | w2 §5 | exhaustive: none `(2,5),(4,10),(5,12),(5,13)`; one `(3,7)` | fails block bound at `m=5` | **DEAD (exhaustive small)** |
| L-11 | Non-subgroup algebraic families (quadratic/trace/polynomial fibers/RS) | not yet defined | none tested | none | **UNTESTED / next** |
| L-12 | Homomorphism monotonicity `G→H⇒Θ(G)≤Θ(H)` | w5 §1 | counterexamples `C5→C3`, `K2→C5`; θ not monotone either | false | **DEAD (refuted)** |
| L-13 | Valid transfer laws: subgraph, surjective pullback, strong product | w5 §1 | `H⊆G⇒Θ(H)≤Θ(G)`; `G↠H⇒Θ(H)≤Θ(G)`; `Θ(G⊠H)≥Θ(G)Θ(H)` | only lifts codes already in `C7^{dm}` / evaluates bounds at C7 | **PROVED; no free rate** |
| L-14 | Translation quotient / union-of-cosets codes | w5 §2 | d2 max 7; d3 max 28; d4 max 105 (verified witness); d5 343 | all below records; sampled at d5 | **EXACT small; DEAD as θ route** |
| L-15 | Signed-permutation / sign-flip invariant codes | w5 §2 | optimum `3^d` (`{0,±2}^d`) for tested d | rate 3 | **DEAD** |
| L-16 | Circular-orbit phase rounding (Appendix A) | w5 §3 | phases `(0,14,83,220,379)`: 382 images, 31 edges, exact MIS 362, code verified; rate `3.24894` | sharp 362 for prescribed d=5 images (preprint) | **EXACT reproduction; DEAD as θ route** |
| L-17 | Phase-averaged rounding `Θ≥(N−E)^{1/d}` | w5 §3 (exact E formula) | max scanned power-7 slopes d≤8: `3.225373` at `(5,382)` | no all-slope/all-N theorem; below baseline | **THEOREM + EXACT scan; DEAD so far** |
| L-18 | Delsarte/Fourier LP over signed-permutation orbits | w5 §4; spectrum `λ_a=∏(1+2cos)−1`, `λ_min=−0.8019377·3^{d−1}−1` | `LP_n=θ^n` for n=1..5: `3.317667, 11.006916, 36.517283, 121.152193, 401.942659`; C5 `5^{n/2}`; strict LP>α | complementary slackness: fractional orbit support, no integral design | **PROVED/reduced; no lower family; DEAD as new bound** |
| L-19 | Exact theta dual `M_n` for all strong powers + defect identity (★) | w3 Thm 2.1, Thm 3.1; `μ̂_n(a)=∏w(a_i)−7^nδ_{a,0}`; `(★)` | exact Q(θ) n=1,2; float 1e−13/2.5e−12 n=3,4; φ₁=.09058, φ₂=.06746 | none (structural) | **PROVED** |
| L-20 | Uniform Fourier-defect / Booleanity gap (strict-branch lemma) | BLOCKER §5(a); `inf φ_n ≥ c(ε)>0` for `|S|≥(1−ε)θ^n` | finite δ_n>0; δ_n→0 ⇒ φ_n→0 | unproved; equivalently uniform `Φ_d≤c<1` on theta face | **OPEN** |
| L-21 | Equality characterization `Θ=θ ⇔ δ_n→0 ⇔ φ_n→0` (needs both) | w3 §3 (star-bounds) | C5 n=2 attains δ=φ=0 | would prove equality if constructible | **PROVED conditional; OPEN** |
| L-22 | Per-layout mechanism LP dual `U(L)` | w3 §4; exact 0-1 program + dual potential | Layout A `M=U=9`; Layout B `M=6,U=17.5>θ²` | no uniform all-n dual potential `≤(θ−ε)^d`; equivalent to strict branch | **PROVED finite; OPEN uniform** |
| L-23 | Small exact powers | w4 §1; lead calibration | `α_1=3` exact; `α_2=10` exact (two exhaustive bitset algos + MILP); `α_3≥33` witness, upper `≤33` cited Lean/Baumert | finite only | **EXACT; no θ** |
| L-24 | C5 control | B2; w4 §1; w3/w5 calibration | `α(C5)=2, α(C5²)=5` exact; pentagon code; `R_1(Z5)=√5=θ(C5)` attained at N=2 | architecture not defective | **CALIBRATION PASSED** |
| L-25 | G27 contrast | prior; w4/w3/w5 | `θ(G27)=9`, `Θ(G27)≤7` via rank-7 Haemers | shows strict branch possible elsewhere | **KNOWN CONTROL** |
| L-26 | Lemma 2.1 / weight rule (2) toy validation | w4 §2 | 28 codes, 784 products, 306,936 row pairs: 0 mismatches; weight=popcount; mixed widths/parity histograms | real preprint data absent | **EXACT toys; EXTERNAL large instances** |
| L-27 | Exact θ algebra & floors | lead; w3; w4 | cubic `p`, 60/90-digit brackets, roots, `floor θ^d` table d≤10; T7 identity | — | **PROVED/EXACT** |
| L-28 | Preprint ancillary certificates (`bpz_seed.json`, `rules.json`, `code.json`, `rectangles.json`, `exchanges.txt`) | searched repo-wide | **absent** | reported `J_k,Q_k` etc. used as external data; exact mixed-token DP not replayable | **EXTERNAL / data gap** |
| L-29 | Finite witnesses as capacity proofs (any `d≤700` record) | — | all `M_d < floor(θ^d) < θ^d`; efficiencies ≤0.913 | invalid as proof | **DEAD as proof** |
| L-30 | "θ attainable by finite-state linear integer tower" | follows L-06 | θ not Perron; conjugate `−11.59179…` | impossible | **DEAD; PROVED** |
| L-31 | Real-weight / nonlinear / growing-state towers | only glimpsed via transfer map in w1 §3 (naive max-plus invalid) | — | no construction; intended home of L★ | **OPEN / LIVE** |
| L-32 | Small-width block-system finite screen (`m=2,3,4`) via weighted theta | BLOCKER §5(d)(1) | not executed | needs weighted-theta SDP on realized `(H_A,w)` | **OPEN (next)** |

---

## Summary by status

- **Proved new structural facts:** L-01 (VBP equivalence/weight), L-03
  (renormalization monotonicity), L-04 (row-budget ceiling), L-06/L-30
  (Perron obstruction), L-07 (ordinary algebra bounds), L-19 (explicit dual
  + defect identity), L-27 (exact θ algebra), L-13 (valid transfer laws).
- **Exact new computations:** L-08 (price/min-cut), L-14/L-16/L-17/L-18
  (quotients, circular rounding, averaging, Delsarte LP), L-23/L-24
  (small powers, C5 control), L-26 (weight-rule toys), L-09 (dissociated
  exact values & linear code).
- **Dead as routes to close the gap:** L-03 (iteration alone), L-05 (pure
  products), L-06 (finite-state integer towers), L-10 (cyclic subfamily),
  L-12 (homomorphism monotonicity), L-15 (full symmetry invariant codes),
  L-18 (Delsarte as new bound), L-29 (finite witnesses).
- **Live but blocked:** L-02 (θ-tight block system — main), L-09
  (linear/dissociated density, Conjecture C), L-11 (non-subgroup algebraic),
  L-20 (Fourier-defect gap), L-21, L-22, L-31, L-32.
- **Single missing lemma:** L★ = L-02; equivalent analytic forms L-20/L-21,
  L-22, and L-09 density threshold.
