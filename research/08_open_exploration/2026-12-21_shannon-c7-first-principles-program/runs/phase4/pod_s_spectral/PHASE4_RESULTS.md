# Pod S — PHASE 4 RESULTS (task-68, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:** only
`runs/phase4/pod_s_spectral/`. **Status:** Phase-4 complete after harness
restart recovery (files persisted; reports finished from disk). **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`. Phase-0..3
inputs are read-only; no unproved all-`n` claim promoted.

**Target:** `Q = Q_H = Q_{⟨(1,2,3)⟩}`, normal Cayley graph on `Z7²`, connection
set `S_H = π({−1,0,1}³\{0})`, `π(x1,x2,x3)=(x2−2x1, x3−3x1) mod 7`. 49
vertices, 637 edges, 26-regular, vertex-transitive, `Aut(Q)=Z7²⋊C6` order 294,
rank-11 translation scheme; exact `α(Q)=4`, `ω(Q)=8`,
`θ(Q)=θ(C7)³/7=5.216754752740535`, `θ(Q²)=27.214530150240957`;
`θ′=Delsarte=θ` on Q and powers; fractional clique cover `49/8=6.125`;
`α(Q²)∈[21,23]`; conditional equality `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)` (converse not
established).

**Question:** seek a new monotone multiplicative graph functional/closure that
separates `Q_H` from `θ(Q_H)` (or prove no tested standard mechanism can);
calibrate C5/G27.

---

## 1. Bottom line

1. **No new all-graph monotone multiplicative functional/closure with a
   certified strict value on `Q` below `θ(Q)` was found.**
2. However, **standard local relaxations DO separate `Q` from `θ(Q)` at the
   finite level**: **Lasserre-2 `ρ₂(Q)=4=α(Q)`** (strictly below
   `θ(Q)=5.21675475`, gap 1.21675475; numerically certified 4≤ρ₂(Q)≤4.00657<θ
   via primal/dual residual certificate) and **VSC(Q)=5.07863647 (CLARABEL) /
   5.07863466 (SCS) < θ(Q)** (strict by 0.1381183, 2.65%). Neither is an all-n
   multiplicative bound; both are finite-level laboratory separations.
3. **Conditional all-n closure theorem (lead synthesis from w1):** if the open
   Phase-1 H3 bound `ρ₂(G⊠H) ≤ C ρ₂(G)ρ₂(H)` holds with
   `C < θ(Q)/ρ₂(Q) = 5.21675475/4 = 1.3041886882` — in particular with
   `C=5/4=1.25` — then the supermultiplicative Fekete closure
   `F₂(Q)=lim_n ρ₂(Q^{⊠n})^{1/n}` satisfies
   **`Θ(Q) ≤ F₂(Q) ≤ C ρ₂(Q) = 4C ≤ 5 < θ(Q)`**, i.e. an all-n upper bound on
   `Θ(Q)` strictly below `θ(Q)`. Under H3, `F₂` is exactly strong-product
   multiplicative (supermultiplicativity gives ≥, H3 gives ≤), cohom-monotone
   (H2 proved Phase 1), normalized (`K1, K_n, K̄_m`), hence a genuine monotone
   multiplicative closure (spectral point if additive under disjoint union).
   **H3 remains OPEN**; observed sup ratio R=1.25 (Phase 1); C5² forces C≥5/4.
   Even granting H3, this separates **Q only**; it does NOT give
   `Θ(C7)<θ(C7)` (the covering inequality goes the other way: `Θ(C7)³≥7Θ(Q)`),
   and if true it would refute the conditional equality route
   `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ` (i.e. show equality-branch hypothesis false), not
   settle C7.
4. New/surviving mechanisms all killed or finite-level only: reflexive
   hom-density monomial LP gives finite-testbed `f(Q)=√21=4.5825757<θ(Q)` but
   every candidate is invalid on explicit connected/disconnected graphs and
   nonmonotone; PSD box has no rank-4 witness (only rank-4 would give
   `Φ_box=5<θ`; rank-6 witness gives ≤7>θ); Haemers minrank 7>θ; inertia 21;
   Schrijver θ′=θ; asymmetric/quotient corner operations reduce to K̄2 forcing
   / product constraints; covering/coset lift direction is wrong for upper
   bounding Q.

## 2. Exact Q calibration (w1,w2,w3,w4,w5; independent)

- Q reconstruction verified 49 vertices, 637 edges, 26-regular, connected;
  `α(Q)=4` exact (HiGHS, dual bound 4.000000000000114; witness
  `{7,9,22,36}`), `ω(Q)=8` exact; 735 maximum 4-sets (Phase 2 record).
- Spectrum (11 distinct eigenvalues, rank-11 scheme):
  `26^1, 10.3448142828^2, 2.7409388112^6, 1.8019377358^6, 0.4450418679^6,
  -0.8290848112^2, -1.2469796037^6, -1.5157294716^2, -2^6,
  -2.3351256037^6, -6.4058132074^6`; inertia `n+=21,n−=28,n0=0`; Cvetković
  bound 21; shifted scalar `min_c n_+(I+cA_Q)=21`.
- `θ(Q)=θ(C7)³/7 = -35+196c-168c²` (`c=cos(π/7)`) =
  `5.216754752740535...`; full SDP CLARABEL `5.216754752784`, SCS
  `5.216754753125`; `θ(Q²)=27.214530150240957`.
- `θ′(Q)=θ(Q)` (full SDP; translation-invariant circulant LP has optimal
  `X` with nonnegative entries, `f_d≥0` unchanged optimum, explaining
  Schrijver=Delsarte=θ). `Delsarte LP=θ`.
- `Hoffman bound=9.686066`; complement `θ(Q̄)=49/θ(Q)=9.392812643580507`;
  fractional clique cover `49/8=6.125`; `Aut` order 294 verified; character
  orbits under `Aut` sizes `[1,6,6,6,6,6,6,2,6,2,2]`.
- `α(Q²)∈[21,23]` (Phase 3), `θ(Q²)=27.214530150240957`.

## 3. Spectral/local relaxation separations on Q

### 3.1 Lasserre-2: `ρ₂(Q)=4=α(Q)` (w1)
- Translation-Fourier reduction: basis 589 = `13+48·12`; 55 Aut-orbit
  variables (1 singleton + 11 pair + 28 triple + 15 quadruple orbits); 25 real
  PSD blocks (13×13 + 24×24).
- CLARABEL `3.9999999895` (`optimal_inaccurate`), SCS `4.0000001627`
  (`optimal`); reconstructed full 589×589 moment matrix from SCS optimum has
  objective `4.0000001627`, `min eig = −1.83e-8` (feasible pseudo-distribution).
- Exact lower bound `ρ₂(Q)≥α(Q)=4`; dual cert blocks PSD to −7.1e-7,
  stationarity 4.6e-5, dual objective 4.000000004; rational-rounded dual
  (denom 1e6) gives PSD +8.2e-6, objective 4.00001, residual sum 0.00656 ⇒
  numerical upper `ρ₂(Q)≤4.00657<θ(Q)`. So `4 ≤ ρ₂(Q) ≤ 4.00657 < θ(Q)`.
- **Finite-level separation**: gap `θ−ρ₂≥1.2102`; note ρ₂ is supermultiplicative
  (not an all-n upper bound). Conditional all-n consequence via H3 in §1.3.
- `ρ₂(Q)≥α(Q)=4` exact; solver 1.05e-8 below 4 is tolerance noise.

### 3.2 VSC: `VSC(Q)=5.07863647 < θ(Q)` (w3)
- Symmetry-reduced exact perspective SDP (stabilizer 6, 231 orbit variables,
  464 vars, two 50×50 PSD blocks): CLARABEL `5.078636472520074`
  (`optimal_inaccurate`), SCS `5.0786346600402315` (`optimal`), agreement
  1.8e-6; `c=0.1036456, λ=0.8963544`. Strictly below θ(Q) by 0.1381183
  (2.65%), above α=4. **Finite-level only**: VSC not submultiplicative
  (C5: 2<√5 but VSC(C5²)=5>4); no power-law/exponential-deficit proof.
- `VSC(Q)` is a strict finite-level separation; no all-n multiplicative
  closure established.

### 3.3 Other relaxations equal/above θ(Q)
- Schrijver θ′=θ (verified); Delsarte LP=θ; clique/cut strengthenings equal θ.
- Cvetković inertia bound `B(Q)=21>θ`; shifted scalar same 21 (dead).
- Haemers minrank/minrank search: no rank≤6 witness (loss 19.03, 12.0, 5.008
  for r=4,5,6); explicit admissible rank-7 matrix over R (max nonedge
  5.06e-10, max diag error 9.1e-11, rank 7) ⇒ `H^R(Q)≤7>θ(Q)`; prior no
  rank≤5. Fractional Haemers not below θ obtained (`H_f(Q)≤7`); no separation.
- PSD box `Φ_box(Q)=1+r_+(Q)`: rank-4/rank-5 negative-obtuse Gram search found
  no strict witness (best max nonedge dot +0.009637 at r=4, +0.005559 at r=5);
  **rank-6 witness** (max nonedge dot −0.158035) ⇒ `r_+(Q)≤6`, `Φ_box(Q)≤7>θ`.
  Only `r_+=4` would give `Φ_box=5<θ`; none found. Lead translation-invariant
  rank≤4 LP ruled out all Aut-invariant supports. Nonmultiplicative.
- Inertia/fractional clique cover/complement theta/Hoffman/other nonconic
  (nonnegative/sign rank, cut norm, biclique cover, graph entropy/fractional
  chromatic): no valid sub-θ bound.

## 4. Weighted-type, graph-limit, reflective monomials on Q

### 4.1 Reflexive hom-density monomial LP with Q constraints (w2)
- Added `f(Q)≥4` and exact `f(Q²)=f(Q)²≥21` (so LP lower bound
  `√21=4.582575695<θ(Q)=5.216754753`) plus standard C5/C7/C7²/G27/testbed/
  edgeless constraints. For all three F sets (lead F, all connected F≤5,
  extended 38 F with C6..P8), with/without `f(C7)≥Θ_lo`: LP optimum
  **`f(Q)=√21`** (finite-testbed), with f(C5)=√5 (small/extended), f(G27)=6≤7,
  f(C7)=3.5 or 5.142759, f(C7²)=12.25 or 26.447968.
- **All extremals are invalid globally**: 28–31 connected-graph violations
  (worst f=0.4774<α=5), 19–24 disconnected-graph violations (e.g. lead
  `K2+K1`: f=0.3506<α=2; extended `drand_7` f=0.0369<α=6), and explicit
  connected ≤5-vertex cohom-monotonicity failures (extended `c2→c5`:
  f=4.2993>2.0). Single density t(K2,C5)=3/5>3/7=t(K2,C7) for C5≤_cC7
  persists. So `√21` on Q is a finite-testbed artefact, not a valid bound.
- Q reflexive densities: t(K2,Q^refl)=1323/2401=0.5510204; t(K3,Q)=22099/117649
  =0.187838; etc.

### 4.2 Weighted-type / Vrana refinement on Q (w2)
- Q vertex-transitive ⇒ for any spectral point f, `P↦log f(Q,P)` is concave and
  Aut(Q)-invariant, hence `f(Q,P)≤f(Q,U)` and `f(Q)=F(Q,U)`;
  `θ(Q,P)≤θ(Q,U)=θ(Q)`; `Θ(Q,P)≤θ(Q,P)≤θ(Q)`. Uniform type maximizes;
  weighted-thieves cannot lower the uniform value.
- Numerically Marton weighted-theta SDP on Q (SCS): uniform `5.216754422`;
  nonuniform `spike_50=3.096196`, `Dirichlet=4.562305`,
  `line-weighted=4.995716` — all strictly below uniform. No type-adaptive
  value below θ(Q) at uniform; no new refinement with strict drop.
- Delsarte LP=θ′=θ on Q and powers (Phase 2/3 record).

### 4.3 Quotient/coset mechanism (w4)
- `π:C7³→Q` is a 7-fold covering map (`H=<(1,2,3)>`, `H∩D3={0}`,
  `π(D3)=S_H`, closed neighborhood maps bijectively). Preimage of a 4-set
  independent set of Q is 28-set independent in C7³ (0 conflicts; recorded
  α(C7³)=33).
- `α^H(C7^{3n})=7^n α(Q^n)` ⇒ `Θ(C7)³ ≥ 7Θ(Q)` ⇒ `Θ(Q)≤Θ(C7)³/7`: a
  **lower-bound direction for C7** / upper on Q, wrong for upper-bounding Q
  below θ(Q). `θ(C7)³/7=θ(Q)` exactly; θ and fractional clique cover satisfy
  `f(Q)=f(C7)³/7` equality; `H_f(Q)≤49/8`. H-invariant code rate is exactly
  Θ(Q) (tautological/unknown); weighted theta on cover =θ(Q). No all-graph
  monotone multiplicative functional obtained.
- Proper homomorphisms C7²→Q give only pullback `Θ(Q)≤Θ(C7)²`; no push of
  codes into Q.

## 5. Asymmetric / tensor-root / corner mechanisms on Q (w4 + lead)

- K̄2 forcing: any C1+C3 convex-corner functor has `C(K̄_m)=simplex`,
  `f(K̄_m)=m`. Wrong-side operations on Q fail at Q̄: `TH(G)` gives
  f(Q)=θ(Q̄)=9.3928126 (ok) but f(Q̄)=θ(Q)=5.2167548<8=α(Q̄) invalid;
  `VP(G)` gives Q=49/4=12.25, Q̄=49/8=6.125<8; antiblocker same as TH wrong
  side; all fail already at K̄2 (f=1<2).
- `C_λ(G)=conv(TH(Ḡ)∪λVP(G))`: for vertex-transitive G,
  `f_λ(G)=1/max(1/θ(G), λα(G)/n)`.
  - Q: threshold `λ_Q=49/(4θ(Q))=2.3482>1`, so `f_λ(Q)=θ(Q)` for every
    λ≤1 (set may enlarge at λ=1 but value unchanged).
  - Q̄: threshold `λ0=θ(Q)/8=0.6520943`; for λ>λ0, `f_λ(Q̄)=49/(8λ)<θ(Q̄)`,
    but K̄2 forces λ≤0.5; product bound `f_λ(Q)f_λ(Q̄)≥49=α(Q⊠Q̄)` holds iff
    λ≤λ0. Exact conflict: lowering Q̄ requires λ>0.6520943; K̄2 allows only
    λ≤0.5. Every K̄2-admissible λ leaves Q and Q̄ values unchanged; every λ
    lowering Q̄ violates product bound.
- Tensor-root sets `D_k^A/B`: on Q sup geo =1/θ(Q) (value 5.2167548 if
  convex), on Q̄ 1/θ(Q̄) (9.3928126); never below θ; axiom status unchanged
  from Phase 2 (A C2-left/C4 open; B C4/C2-left open; convexity/C2-right/C3
  open; D_2^A(C5) strict set enlargement exists).
- Weighted-type corners on Q: no P-dependent enlargement satisfying P1–P4;
  uniform symmetry forces no improvement.

## 6. Independent certification (w5)

- Reconstructed Q independently; `q_cert.json`: exact `S_H`, 49 vertices, 637
  edges, degree 26, connected; exact spectrum in `Q(cos π/7)` with 11 groups
  matching numpy to 8.9e-15; inertia `n+=21,n-=28,n0=0`; Aut order 294;
  `α(Q)=4` exact MILP, `ω(Q)=8`; `θ(Q)` exact formula/bracket, full SDP;
  `θ′(Q)=θ(Q)`; Delsarte LP; `θ(Q²)=θ(Q)²`; anchors C5/G27 reproduced.
- `qh_worker_audit.json` pass=True; orbit counts for w1 rho₂ Fourier reduction
  reproduced exactly (1/11/28/15, 55 vars); w2 monomial Q candidates flagged
  INVALID (connected/disconnected violations, nonmonotone); w3 VSC flagged
  solver `optimal_inaccurate` on CLARABEL; PSD box/Haemers/inertia/ESH/
  asymmetric thresholds verified consistent. Discrepancies: solver tolerances
  only; no semantic discrepancy.
- `w5_qh_cert` README/submission: see directory (harness-restart recovery).

## 7. Conditional all-n theorem and blockers

**Conditional Theorem (H3 ⇒ Q separation).** Assume H3 for ρ₂: `∃C`.
Then `F₂(G)=lim_n ρ₂(G^n)^{1/n}=sup_n` exists and satisfies
`F₂(G)≤Cρ₂(G)` (Fekete with n=1). For Q, `ρ₂(Q)=4=α(Q)`, so
`Θ(Q)≤F₂(Q)≤4C`. If `C<θ(Q)/4=1.3041886882` (e.g. C=5/4, the C5²-forced
lower bound and observed sup ratio 1.25), then `F₂(Q)≤5<θ(Q)`:
an all-n upper bound separating Q from θ. Under H3, `F₂` is exactly
strong-product multiplicative (supermultiplicativity gives ≥, H3 gives ≤),
cohom-monotone, normalized (spectral point if additive). **H3 is open**;
if H3 fails no conclusion. Even if proved, this settles only Q, not C7.

**Blockers:**
1. H3 constant `C≤5/4` (or <1.30419) for ρ₂ — exact missing law for the
   conditional all-n Q separation. Phase 1: C=1 false, forced C≥5/4, observed
   sup ratio 1.25; no proof of finite C, no unbounded sequence.
2. VSC closure: exponential absolute deficit `VSC(Q^n)≤(cθ(Q))^n` i.o. `c<1`
   (or proof ratio→1); VSC not submultiplicative; no power data.
3. New global monotone multiplicative functional below θ(Q): none found;
   reflexive monomials invalid/nonmonotone; needed C1–C4 corner with
   `C(Q)⊋TH(Q̄)`, `C(Q̄)⊊TH(Q)`, C5 tight (K̄2 forcing/product constraints
   block natural enlargements); or a genuinely new type-adaptive/weighted
   mechanism.
4. PSD box `r_+(Q)=4` question: only rank-4 gives separation; no witness found
   (rank≤4 translation-invariant ruled out; rank6 gives Φ≤7>θ); exact lower
   bound `r_+(Q)≥5` not proved.
5. Finite-level separations are NOT all-n bounds; no finite value promoted.

**No Theta(C7) or Theta(Q) bound claimed beyond the conditional implication.**
