# PHASE1_RESULTS.md — Pod T (task-52, tree `tree-6be26c8968d658d3`)

**Campaign:** `2026-12-21_shannon-c7-first-principles-program`
**Phase-1 dir:** `runs/phase1/pod_t_tensor/` · **Roster:** same 6 = lead `c7-pod-t`
+ `c7-t-w1`..`c7-t-w5` (no new agents).
**Verdict: no corridor move. No `Q~(T) < theta(C7)=3.3176672073940954` and no
spectral point `H` with `3 < H(T) < theta` was constructed. New rigorous lower
bounds on classes and a narrowed blocker were obtained exactly.**

## 1. Headline results

1. **Three maximal 77-support sound families fixed and verified.**
   Masks bits `1={12}, 2={13}, 4={23}`; the maximal graph-universal `⊠`-sound
   support families containing `K3=7` are
   `F357={3,5,7}`, `F367={3,6,7}`, `F567={5,6,7}`;
   each has **77** allowed triples = 49 clique (`K3`) + 14 + 14 non-clique from
   two `P3` masks; all 7 true diagonals included. Exhaustive over all subsets
   containing `K3` (Stage-34 twin-partition criterion): 7 sound subsets, 3
   inclusion-maximal. All three are mode-permutation isomorphic
   (`swap_1_2`: F357→F367; `swap_0_2`: F357→F567; verified on actual supports).
   `P3`-star `{3,7}` (63) is not maximal; `{3,5,6,7}` is not sound.
   (This corrects the Phase-0 overstatement "P3-star unique maximal", per Pod V.)

2. **Exact 77-support monomial-degeneration classification (dense seal at ≥4).**
   Per family: 90,727 support 4-matchings, 3,346 symmetry-orbit reps
   (`D7 × mode-swap`, order 28), **139 feasible orbit reps / 3,864 distinct
   feasible `D`** (diagonal-count histogram `{0:2688, 1:1064, 2:112}`),
   **3,752 distinct hyperedges** `E_D` (sizes `{2:112, 3:952, 4:2688}`),
   **exact minimum hitting set = 36 of 70 off-diagonal triples** (HiGHS ILP;
   w2, w4, w5 independent). Therefore **every 77-support fitting tensor with
   ≥35 nonzero off-diagonal triples (≤35 zero off-diagonals) satisfies
   `⟨4⟩ ≤_deg T`**, so every degeneration-monotone spectral point gives
   `H(T) ≥ 4 > theta`. The coordinate-weight degeneration-free escape locus
   requires **≥36 zero off-diagonal triples (≤34 nonzero off-diagonal)**; an
   explicit maximal degeneracy-free support `O34` (34 nonzero off-diagonal) was
   constructed (ranks see §4).
   (Compare `P3`: 8,470 matchings, 56 off-diag, min hitting 36 ⇒ ≥21 nonzero
   off-diag sealed, escape ≤20.)

3. **Rigorous generic lower bound: `Q(T) ≥ 4` on a Zariski-dense open subset of
   every 77-support space.** Two independent exact witnesses of
   **maps-only Jacobian rank 64** of `Φ(T,A,B,C) = (A⊗B⊗C)T` at `Φ = D4`:
   - lead: `agents/c7-pod-t/outputs/dominance_lift.json` — family `{3,5,7}`,
     integer maps `A,B,C ∈ Z^{4×7}` (`dominance_fast.json`, seed 6 trial 188),
     exact rational `T1` with 64 nonzero entries, all 7 diagonals nonzero,
     `(A⊗B⊗C)T1 = D4` exactly over Q (linear solve consistent over Q;
     lcm denominator `253562400`), maps-only derivative rank **64** (mod
     1000003; hence over Q);
   - w5: `agents/c7-t-w5/outputs/exact_dominance_witness.json` — family
     `{5,6,7}`, integer maps and integer `T` (64 nonzero entries, diagonals
     nonzero), `(A⊗B⊗C)T = den·D4` over Q (`den = 529247470752`), maps-only
     Jacobian rank 64 mod 1000003 **and** mod 1000033;
   - w1 independently reproduced both and generated a third rational witness.
   By the implicit-function theorem over C/Q, at such a point the incidence map
   is a submersion; hence there is a nonempty Euclidean-open neighbourhood of
   `T1` in the 77-support space where every `T'` admits `D4 ≤ T'`, i.e.
   `Q(T') ≥ 4`. That open set is Zariski dense in the irreducible linear space
   `V_77`, and mode permutations carry it to all three families. **Theorem:
   the set `{T ∈ V_{77}: Q(T) ≥ 4}` contains a nonempty Zariski-open dense
   subset of each maximal 77-support space (equivalently generic 77-support
   C7-fitting tensors have plain subrank ≥4).**
   **Caveat:** the witnesses are generic points (64–74 nonzero entries).
   `T_cover`, w4's sparse `T4`, and the all-ones dense tensors are singular
   points of the incidence variety (maps-only Jacobian rank only 40/64); the
   dominance theorem does **not** cover sparse special tensors or the 63-space.

4. **Exact rational `D4 ≤ T` certificates for 16 sparse/structured sound
   tensors (hence exact `Q(T) ≥ 4`, `Q~(T) ≥ 4`, and `H(T) ≥ 4` for EVERY
   admissible monotone submultiplicative normalised `H`, additive or not).**
   Two exact certificate mechanisms (w3; cross-verified w4/w5):
   (a) coordinate projection `A=B=C` onto a 4-subset `W` with `T|_{W^3}`
   diagonal nonzero; (b) block ansatz `A=B` = 0/1 block-indicator matrix of a
   partition of `[7]` into four nonempty blocks, `C` solved exactly over Q.
   Exact certificates (`agents/c7-t-w3/outputs/p1_d4_certificates.json`):
   `T_w4_rank4_P3` (W=(0,2,4,6)), `T_lead_minO_allones` (blocks
   {[0,2,3,5],[1],[4],[6]}), `T_sparse_edge01` (W=(0,2,3,4)),
   `T_sparse_cycle7` (blocks {[0,1,2,3],[4],[5],[6]}),
   `T_sparse_p3_extra14` (W=(0,1,3,4)), `T_sparse_random_P3_8/12/16/20`,
   `T_sparse_random_77_S357/S367/S567_20`, `T_cover` (W=(0,2,4,6)),
   `T_O20_extraheavy_allones_357/367/567` (W=(0,2,3,5)/(0,2,3,4)/(0,2,3,5)).
   All 16 are sparse/structured (≤20 nonzero off-diagonal or T_cover).
   In particular `T_w4_rank4` (14 nnz, P3-fitting, fits all three 77 families)
   has **`Q(T) = Q~(T) = 4` exactly**: `D4 ≤ T` (projection maps) and the
   `(modes12)|3` flattening rank 4 bounds `Q~ ≤ 4`.
   Independent check: w4 re-verified the block certificate for
   `T_lead_minO_allones` over Q; w5 audited the coordinate certificates.
   **Additional class lower bound (w5):** any tensor supported on the true
   diagonals plus one of the four size-7 D7-circulant escape orbits
   `((x,x,x±1),(x,x±1,x))` with nonzero diagonal has `Q(T) ≥ 4` over any field
   (triangular shift-submatrix argument; `OBSTRUCTION_P1.md` §4).

5. **All-`H` seal theorem (elementary, w3/w5).** Any `(M1)-(M3)` functional
   (no additivity required) satisfies `H(T) ≥ Q~(T) ≥ Q(T)`. Hence every
   tensor with `Q(T) ≥ 4` is sealed above theta for every admissible `H`
   (including any exotic non-additive `H`), and cannot be a winning pair.

6. **Certified real-valued spectral intervals (w3).** For 24 evaluated sound
   tensors, uniform-`theta` CVZ intervals
   `F_theta(T) ∈ [max(3.5, certified identity-purity lower), exact flattening
   upper]`; every upper endpoint is `≥ 4` (mostly 6–7); **none enters the
   window `(3.2588407547, 3.3176672074)`**. `T_cover` has `F_theta=4` exactly.
   `T_w4_rank4` interval `[5.3061, 5.8088]`. Numeric-only candidates (no exact
   D4 certificate from coordinate/block ansatz): five dense all-ones tensors
   (sealed by monomial degenerations where applicable) and three `O34_allones`
   (support 41, 34 offdiag; ranks `(7,7,6)` F357, `(7,7,7)` F367, `(5,7,7)`
   F567; numeric D4 residual `~1e-16`; not exact-certified).

7. **No `Q(T)=3` witness and no `H(T)<theta`.** All tested sparse candidates
   have exact `Q(T) ≥ 4`. No new admissible `H` below theta was constructed:
   `H_env^inf` collapses to `F_theta`, `H_env^sup` is supermultiplicative,
   monotone convex homogeneous moment-polytope functionals are suprema of
   `F_theta` (≥3.5), fixed-basis support entropy is not restriction-monotone,
   arithmetic-paper cut-integral/cut-rank/two-cluster/envelope values are
   `≥4` on every sound tensor and placement. No finite-only Theta claim.

## 2. Updated blocker (single missing lemma)

> **ML-P1.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T)=3`** (necessary: `3 ≤ Q(T) < theta < 4` is an integer) and a certified
> upper bound `Q~(T) < theta(C7)` — equivalently, by Strassen duality
> `Q~ = inf_φ φ(T)`, an explicit restriction-monotone multiplicative normalised
> spectral point/`H` with `H(T) < theta` (weaker target `< 3.5`); **or** prove
> `Q(T) ≥ 4` (or `Q~(T) ≥ 7/2`) for every sound C7-fitting tensor.

The 16 exact certificates + the generic dominance theorem leave only:
- sparse `P3`-star escape tensors with ≤20 nonzero off-diagonal triples;
- sparse 77-support escape tensors with ≤34 nonzero off-diagonal triples;
- higher-order connected/disconnected sound patterns (P4/P5/…);
not covered by an exact `Q(T) ≥ 4` proof. The only concrete candidates still
lacking an exact proof are the three `O34_allones` (numeric residual `~1e-16`)
and other sparse supports not yet certified. No `Q=3` member of the sound class
is known. A proof `Q(T) ≥ 4` for all sound C7-fitting tensors would close the
entire tensor-spectral-point route at `H(T) ≥ 4 > theta`.

## 3. Exact objects

**77-support families.** For `S ⊆ {0,..,7}` a triple `t` is allowed iff its
closed-adjacency relation mask `pat(t) = {pairs (i,j) : t_i = t_j or t_i~t_j}`
contains some mask of `S`. Relation-mask counts on C7:
`{0:42, 1:70, 2:70, 3:14, 4:70, 5:14, 6:14, 7:49}`. Each maximal family has
77 triples: masks 7 (49), 3/5/6 (14 each for two of them).

**Sparse escape supports.** `P3`: ≤20 nonzero off-diagonal triples (support ≤27).
`77`: ≤34 nonzero off-diagonal (support ≤41); `O34` examples:
`agents/c7-t-w4/outputs/sparse77_tensors.json` and w2
`agents/c7-t-w2/outputs/enum77_results.json`. Lead minimal `O20` support:
`runs/phase0/pod_t_tensor/agents/c7-pod-t/outputs/minimal_hitting.json`.

**Dominance witnesses / exact certificates:** see §1.3–1.4 paths; all data are
exact integers/rationals in JSON (no floats used for claims).

## 4. Exact calibration values

- `alpha(C7)=3`, `Theta(C7) ∈ [3.2588407547461085, 3.3176672073940954]`,
  `H_f(C7)=7/2`, `minrank_F(C7)=4`.
- Named exact flattening ranks over Q (and tested primes): `T_clique (7,7,7)`;
  `T_cover (4,4,4)`; `T_P3_allones (7,7,7)` (mod 3: 7,6,6); `T_77_allones
  (7,7,7)`; `T_w4_rank4 (7,7,4)` (tensor rank 7 exact, `Q=Q~=4` exact);
  lead minimal `O20` all-ones `(7,7,7)`; `O34_allones`: F357 `(7,7,6)`, F367
  `(7,7,7)`, F567 `(5,7,7)`; sparse edge01 `(6,6,6)`; sparse cycle7 `(7,7,7)`;
  sparse p3_extra14 `(7,7,7)`; random sparse P3/77 candidates `(7,7,7)` or
  `(7,7,6)`.
- `F_theta` intervals: all upper endpoints ≥4; `T_cover=4`; `T_w4_rank4`
  `[5.3061,5.8088]`; `T_clique ≈7` etc. (w3 `p1_scan.json`).
- Calibration quartet: C5 `sqrt5` respected (all floors ≥2.5/3); G27
  `rank_Q(I-A)=7<9=theta`; K2/edgeless exact; C7 never below theta.

## 5. Audit / errata carried into Phase 1

- Pod V corrections adopted: three maximal 77-support families (P3-star not
  unique maximal); S30-3C.1 proves `<4>≤_deg T_clique` (all-ones/dense), not
  every sparse clique tensor; B9 dual part valid (`Q~=inf_φ φ(T)`), interval
  connectedness external/not needed.
- w5 audit confirms: 3,864 feasible `D`, 0 structural defects, 3,752 hyperedges,
  min hitting 36, 139 orbit reps weights verified; w3 coordinate certificates
  exact; lead/w5 dominance witnesses exact and rank 64 at two primes.
- w4 phase-0 stale files unchanged; authoritative numbers as in Phase-0 report.
- w1 notes ordinary spectral points are degeneration-monotone; arithmetic-paper
  cut-integral `I(T;x) ≥ 2Δ(x)` bits ⇒ `Φ_cut ≥ 4` on every sound tensor and
  placement (equilateral values: `T_w4_rank4 5.808786`, lead minimal O20
  `7.000000`, `T_star_677 6.649400`, `T_77_allones 7.0`); no evaluable non-cut
  geometric/compatible point reached below theta.
- **Not proved:** `Q(T) ≥ 4` for all sound tensors; exact `D4 ≤ T` for the three
  `O34_allones` (numeric residual only); any `Q~ < theta`; any `H < theta`.
- w5's corrected `audit_phase1.json` now reports all three 77 families
  sound-by-full-twin-partition and inclusion-maximal (the earlier singleton-only
  false fields were a transient draft bug).

## 6. Per-worker summaries (all deliverables complete)

- `c7-t-w1`: 77-family construction/soundness (7 sound subsets, 3 maximal,
  mode-permutation isomorphisms), arithmetic-geometry obstruction on sparse
  tensors (cut integral ≥4, no non-cut evaluable point below theta), independent
  verification of both dominance witnesses + third witness.
- `c7-t-w2`: exact 77 enumeration per family (90,727 matchings / 3,346 orbits /
  3,864 feasible D / 3,752 hyperedges / min hitting 36 / max escape offdiag 34),
  sparse escape invariants/ranks/entropies, exact subrank cross-checks.
- `c7-t-w3`: 24-candidate certified spectral intervals; exact rational `D4`
  certificates for 16 sparse/structured tensors; all-`H` seal theorem; audits of
  `H` candidates; full maps in `p1_d4_certificates.json`.
- `c7-t-w4`: 77 monomial classification + hitting set, exact 139 weight
  certificates, sparse 77/P3 tensors (`O34 all-ones`, extra-heavy `O20`, etc.),
  exact `Q=Q~=4` certificate for `T_Q4`, re-verification of lead `O20` cert.
- `c7-t-w5`: dominance witnesses/audit, 77 enumeration + w3 certificate audit,
  all-`H`/obstruction statement, Phase-1 claim ledger/blocker.

## 7. Files

- `COMMON_BRIEF_P1.md` — Phase-1 brief.
- `PHASE1_RESULTS.md` — this report.
- `BLOCKER.md` — updated blocker (ML-P1).
- `LEDGER.md` — updated idea/status ledger.
- `ROSTER.json` — same 6 roster.
- `agents/c7-pod-t/` — lead scripts/outputs (`jacobian_d4.py`, `dominance_fast.py`,
  `lift_dominance.py`, `dominance_t4.py`, `f77_structure.py`,
  `sparse_maps_lead.py`, outputs `dominance_fast.json`, `dominance_lift.json`).
- `agents/c7-t-w1/` … `agents/c7-t-w5/` — each with `README.md`,
  `submission.json`, runnable `scripts/`, captured `outputs/`.
