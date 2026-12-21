# LEDGER.md — Pod T ideas tried, live/dead/blocked, with exact reasons

Status key: **PROVED** (exact/written), **EXACT-COMP** (computer-assisted exact),
**KILLED/DORMANT** (refuted or floored above theta), **OPEN** (live but no
certificate below theta), **DIAGNOSTIC** (numerical only, not a claim).

## A. Definitions / scope (resolved)

| id | idea / object | status | exact reason / evidence |
|---|---|---|---|
| T-A1 | "C7-fitting" = zero outside cliques (K3, 49 support) | KILLED as sole target (closed sub-case) | `T_clique` sealed `⟨4⟩≤_deg` by prior S30-3C.1 ⇒ all degeneration-monotone spectral points `>=4`; `T_cover` GL-equiv `⟨4⟩` ⇒ every spectral point `=4`. Prior w06 interval `[3.396,4]` pinned to 4. |
| T-A2 | sound pattern-fitting `T`-fitting class (`P3`-star 63, `P4` 189, …) | OPEN — the live class | `gen1_proposal.md` §3.1 / Thm 3; connected-pattern fitting is sound; `P3`-star is unique maximal `⊠`-closed 3-mode support family; prior `W1-TENSOR-03` frontier. |
| T-A3 | capacity implication for any sound tensor (`Theta<=H(T)`) | PROVED (lead, standard) | independent set restriction `D_{|S|} <= T^{⊗n}`; (M1)–(M3). See OBJECT §2. |
| T-A4 | integer-valued monotone multiplicative invariants `>=4` on sound tensors (Fact A) | PROVED | `H(T)>=Theta(C7)>3.25884`, integer ⇒ `>=4`. |
| T-A5 | a winning H must be non-integer in `(3.25884,3.31767)` | PROVED | immediate from A4 + upper target. |

## B. H-functionals tried

| id | H / construction | status | exact value / reason |
|---|---|---|---|
| T-B1 | cut flattening ranks `R_S(T)` | KILLED | prior Stage-34 Thm 34-T2.3: `R_S>=minrank_F(C7)=4` on every sound C7-fitting tensor; integers. |
| T-B2 | Gaussian cut integral `I(T;x)` / `phi_cut=I^{1/Δ}` (arithmetic paper §2, Thm A.1) | KILLED | weighted geometric mean of `R_{S_t}` with positive weights ⇒ `>=4` on every sound tensor, every placement/order/field. Cannot beat theta. |
| T-B3 | arithmetic-paper ordinary compatible spectral systems `H=Δ log phi_S` (`H(D_I(q))=Δ(I) log q`) | NOT EVALUABLE BELOW θ | genuine ordinary spectral points; the paper's construction is a lower bound on wire cost; its computable geometric cut-integral value is `>=4`; no explicit system evaluated `<theta`. Paper's Appendix A exact formula only for abelian code tensors; only diagonal code tensor is C7-fitting (w4 subgroup-code no-go), trivial value `q`; no non-diagonal fit tensor. |
| T-B4 | scored exterior powers (paper Appendix B, Thm B.1) | DORMANT | spectral value formula for determinant tensors; no C7-fitting determinant tensor identified; not below theta. |
| T-B5 | CVZ quantum functionals `F_theta` | KILLED for sound tensors | prior Stage-34 Thm 34-T2.2: `F_theta(T) >= H_f^C(C7)=3.5` for all orders/sound families/fields; consistent with external Mergen collapse. |
| T-B6 | Strassen support functional `rho^theta` (and the correct GL-invariant definition) | KILLED | Stage-34: `rho^theta(T) >= 3.5`. Note the naive "max entropy over fixed-basis support" is NOT restriction-monotone: it gives 7 on `T_cover` where every genuine spectral point is 4. Correct object is GL-invariant/inf over bases. |
| T-B7 | slice rank, partition rank, tensor rank, border/asymptotic rank | KILLED | `>=4` (integers / minrank floor; Stage-34). |
| T-B8 | asymptotic subrank `Q~` | OPEN (only escape) | monotone, multiplicative, `Q~(⟨m⟩)=m`, non-additive; lower `>=Theta(C7)`; no upper bound below 3.5 on sparse P3 escape tensors; missing lemma = ML. |
| T-B9 | Equivalence `∃ H: H(T)<θ` ⇔ `Q~(T)<θ` | PROVED conditional on connectedness of tensor asymptotic spectrum (Vrana–Zuiddam 2026, external) | `Q~ = inf_phi phi(T)`; values form `[Q~,R~]` interval for a connected compact spectrum. |
| T-B10 | non-additive constructions: geometric means/combos of `R_S` with weights summing to 1 | KILLED | all `>=4`. |
| T-B11 | additive families via direct sums / "direct-sum budget" | OBSTRUCTION (partial) | genuine spectral point φ: φ(nonzero)>=1, so `φ(T)<θ` forces any `T⪯⊕ T_j` decomposition to use ≤3 summands with total `<θ`; non-product 3-tensors have asymptotic border rank `>=2`; no decomposition candidate found. |

## C. Tensors / constructions tried

| id | T / family | status | exact result |
|---|---|---|---|
| T-C1 | `T_clique` (49 all-ones) | KILLED | ranks (7,7,7); `⟨4⟩≤_deg` (S30-3C.1) ⇒ all spectral points ≥4. |
| T-C2 | `T_cover` (4-clique partition, 25 nnz) | KILLED | ranks (4,4,4); GL-equiv `⟨4⟩` ⇒ every spectral point exactly 4. |
| T-C3 | `T_diag` (unit tensor ⟨7⟩) | value 7 | all spectral points =7. |
| T-C4 | `T_P3_ones` (63 all-ones) | KILLED | ranks (7,7,7) over Q, (7,6,6) over F3; sealed `⟨4⟩≤_deg` by adapted certificate ⇒ ≥4. |
| T-C5 | generic fully-supported P3 tensors | KILLED at ≥4 | w4: any P3 tensor with ≥21 nonzero off-diagonal triples has a monomial `⟨4⟩` degeneration (8470-matchings enumeration; min hitting set 36). |
| T-C6 | D7-translation-invariant (circulant) P3 family, 9 orbit parameters | NO GAIN FOUND | all 256 Boolean circulant patterns have flattening ranks (7,7,7); lead/w4 scans; not the low-rank locus. |
| T-C7 | sparse P3 tensors with ≥36 zero off-diagonals (≤20 nonzero off-diag) | OPEN/CAUTION — escape locus, but w4 exact sparse tensor has Q=Q~=4 | no monomial `⟨4⟩` certificate from w4's matching list; lead explicit example (diag+20 offdiag) ranks (7,7,7); Q~ unknown; no H below theta certified. |
| T-C8 | order-4 P4-path fitting (189 support), P5 (567) | GENERIC KILLED at ≥4; sparse analog open | w4 explicit P4 weight certificate unique minimisers D={(6,5,5,6),(0,6,0,0),(5,4,3,4),(2,1,2,1)} seals generic P4 at ≥4; P4 all-ones ranks (7,7,7) on 1-3 cuts, 21 on {0,2}/{0,3} cuts. |
| T-C9 | abelian code tensors `T_C` (paper Appendix A) | KILLED for non-diagonal fitting | w4: subgroup codes/cosets over Z7 contained in P3/clique support are only diagonal/edge cosets; only trivial wire values; no non-diagonal code tensor is C7-sound-fitting. |
| T-C10 | exterior-power/determinant tensors (Appendix B) | NOT CONSTRUCTED | no C7-fitting determinant tensor found. |
| T-C11 | clique-cover + twist / cancellations / random coefficient optimization | NO GAIN | dense P3/generic sealed ≥4; sparse escape locus has no certified small H. |
| T-C12 | `T` with small plain subrank `Q(T)=3` | NOT FOUND | w2/w4 and lead LS diagnostics: residual ~1e-12..3.5e-15 indicates plain `Q(T)>=4` for named P3 tensors and the max escape all-ones tensor; no exact `Q=3` witness. |

## D. Obstruction computations (exact)

| id | computation | result |
|---|---|---|
| T-D1 | support counts / independent sets | clique 49; P3 63 (=49+14); P4 189; P5 567; C7 independent sets 7,14,7 by size; α=3. |
| T-D2 | exact flattening ranks of named tensors over 10 primes/Q | see CALIBRATION table; min 4 at `T_cover`. |
| T-D3 | Stage-30 clique certificate vs P3 support (lead) | exactly ONE non-diagonal selected triple with exponent ≤0 is P3-allowed: (i,j,l)=(3,3,2), tuple (4,5,3), exponent −1 (non-clique); so S30 does not seal general P3. |
| T-D4 | universal true-diagonal monomial certificate search (lead `find_degen2.py`) | exhaustive 2401/2401 vertex 4-tuples infeasible; no certificate using only the 7 true diagonal triples. |
| T-D5 | w4 enumeration of P3 monomial 4-matchings | 8470 feasible `D`; histogram of true-diagonal entries in D `{0:5278,1:2800,2:378,3:14}`. |
| T-D6 | min hitting set of `E_D` hyperedges | 36 of 56 off-diagonal triples (w4 HiGHS; lead independent ILP 36) ⇒ ≤35 zeros (≥21 nonzero off-diag) always sealed at ≥4. |
| T-D7 | lead finding: no universal monomial seal on all P3 | from T-D4/T-D6: escape supports require ≥36 zeros; sparse unsealed example has 20 nonzero off-diag, ranks (7,7,7). |
| T-D8 | Stage-34 scope verification (w5 lead-audited) | `Thm 34-T2.2/34-T2.3` apply to all graph-universal `⊠`-sound families (connected or disconnected), all orders/fields/blowups; floor `H_f(C7)=3.5`, rank floor 4. |
| T-D9 | exact T_cover GL-equivalence | T_cover = Σ_{i=1}^4 v_i^{⊗3}, v_i linearly independent disjoint supports ⇒ GL-equiv `⟨4⟩`; every semiring spectral point =4 (w1 `verify_core.json`, w4). |

## E. Dead ends / explicit falsifiers (do not restart as the same object)

- Closed clique-fitting / clique-cover tensors (49/25 support) — sealed at ≥4 (T-C1/C2).
- Running CVZ quantum functionals on clique/clique-cover/P3/generic tensors — sealed
  ≥3.5 by Stage-34; prior Mergen collapse consistent.
- Naive max-entropy-over-support "support functional" — not restriction-monotone
  (gives 7 on T_cover, must be 4); correct Strassen support = GL-invariant/inf.
- Arithmetic-paper Gaussian cut integral — ≥4 (Fact B); not able to beat theta.
- Finite-level-only SDP/polynomial bounds — not spectral points; excluded.
- D7-circulant Boolean P3 family for low flattening rank — all rank (7,7,7).
- Trying to seal all P3 tensors with a single true-diagonal monomial degeneration —
  impossible (T-D4).
- LS residual heuristics as exact subrank claims — diagnostics only.

## F. Open entries (handoff to next round)

1. Can `Q~(T) >= 7/2` be proved for every sound C7-fitting tensor (esp. sparse P3
   escape supports)? Known lower bounds only `>=Theta(C7)`; no degenerations beyond
   ⟨3⟩ found on sparse supports.
2. Alternatively, an explicit sparse P3-fitting `T` (support containing no `E_D`)
   and a new non-additive monotone multiplicative `H` with `H(T)<theta`; or a direct
   upper bound `Q(T^{⊗n}) <= (theta-eps)^n` (no method known).
3. Higher connected patterns (`P4`, `P5`, …) and disconnected graph-universal sound
   families: generic monomial seals analogues to T-D5/D6 not yet enumerated.
4. Whether the arithmetic paper's individual compatible systems can be bounded
   strictly below the cut integral on non-code tensors (unknown; the cut integral
   itself is ≥4).
