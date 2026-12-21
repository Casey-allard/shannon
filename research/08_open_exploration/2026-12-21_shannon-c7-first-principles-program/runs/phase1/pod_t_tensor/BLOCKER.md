# BLOCKER.md (updated Phase 1) — Pod T task-52

**Status: no corridor move; no `Q~(T)<theta` or `H(T)<theta` constructed.
New rigorous lower bounds obtained; the missing lemma is narrowed.**

## 0. What would count as success

A sound (pattern-fitting; P3-star 63 / one of the three 77-support maximal
families / higher connected pattern) C7-fitting tensor `T` and a genuine
restriction-monotone multiplicative normalised `H` with
`H(T) < theta(C7)=3.3176672073940954` (equiv. `Q~(T)<theta`).

## 1. The single missing lemma (updated)

> **ML-P1.** Exhibit a sound C7-fitting tensor `T` with plain subrank
> **`Q(T) = 3`** (necessary: `Q(T)` is an integer and
> `3 = alpha(C7) ≤ Q(T) < theta < 4`), together with a certified upper bound
> `Q~(T) < theta(C7)`; equivalently (Strassen duality `Q~ = inf_φ φ(T)`) an
> explicit restriction-monotone multiplicative normalised spectral point `H`
> with `H(T) < theta` (weaker target `< 3.5`). **Or prove `Q(T) ≥ 4`**
> (stronger: `Q~(T) ≥ 7/2`) **for every sound C7-fitting tensor** (which would
> seal every admissible `H` at `≥4>theta`).

## 2. What Phase 1 proved (all exact/computer-assisted-exact)

1. **All-`H` seal theorem.** Any `(M1)` restriction-monotone, `(M2)`
   submultiplicative, `(M3)` `H(⟨m⟩)≥m` functional (additivity not required)
   satisfies `H(T) ≥ Q~(T) ≥ Q(T)`. So any tensor with exact `Q(T) ≥ 4` is
   sealed above theta for **every** admissible `H`, additive or exotic.
2. **Exact `Q(T) ≥ 4` for 16 sparse/structured sound tensors** via explicit
   rational maps `A,B,C∈Q^{4×7}` with `(A⊗B⊗C)T=D4` (w3
   `agents/c7-t-w3/outputs/p1_d4_certificates.json`; coordinate-projection
   method and block-ansatz method). Includes w4's rank-4 P3 tensor
   (`Q=Q~=4` exactly, also fits all three 77 families), the lead minimal `O20`
   all-ones support (27 nnz), edge/cycle/extra supports, random sparse P3/77
   supports, the 77-family extra-heavy `O20` candidates, and `T_cover`.
3. **Rigorous generic lower bound: `Q(T) ≥ 4` on a nonempty Zariski-open dense
   subset of each of the three maximal 77-support spaces.** Two independent
   exact witnesses of submersion (maps-only Jacobian rank 64 of
   `Φ(T,A,B,C)=(A⊗B⊗C)T` at `Φ=D4`, over Q): lead
   `agents/c7-pod-t/outputs/dominance_lift.json` (family F357; exact rational
   `T1`, 64 nnz, diagonals nonzero, lcm denom 253562400) and w5
   `agents/c7-t-w5/outputs/exact_dominance_witness.json` (family F567; integer
   `T`, 64 nnz, `den·D4` exact, rank 64 mod two primes). Implicit-function
   theorem + irreducibility of the linear 77-support space + mode-permutation
   symmetry. **Caveat:** sparse special points (T_cover, w4 T4, all-ones) are
   singular (maps-only rank 40/64); the theorem does not cover them.
4. **Dense 77-support monomial seal at ≥4.** Exact enumeration per 77 family:
   90,727 4-matchings, 3,346 orbit reps, 3,864 feasible `D`, 3,752 hyperedges
   `E_D`, minimum hitting set 36 of 70 off-diagonal triples. Hence every
   77-support fitting tensor with **≥35 nonzero off-diagonal triples**
   (≤35 zeros) has `⟨4⟩ ≤_deg T`, so every degeneration-monotone spectral
   point gives `H(T) ≥ 4`. Escape requires ≤34 nonzero off-diagonal triples.
   (P3: min hitting 36/56 ⇒ ≥21 nonzero off-diag sealed, escape ≤20.)
5. **Certified real-valued spectral intervals.** All evaluated candidates have
   uniform-`theta` `F_theta` intervals with upper endpoint `≥4` (none in the
   window); `T_cover=4` exact; `T_w4_rank4 ∈ [5.3061,5.8088]`.
6. **No `Q(T)=3` witness; no `H(T)<theta`.** The only tested candidates without
   an exact `Q≥4` certificate are the three `O34_allones` (support 41, 34
   nonzero off-diagonal; ranks `(7,7,6)`, `(7,7,7)`, `(5,7,7)`; numeric `D4`
   residual `~1e-16`, not certified) and other untested sparse supports.

## 3. Precise remaining gap / live locus

- **Sparse `P3` escape tensors:** ≤20 nonzero off-diagonal triples (support ≤27).
  All tested members have exact `Q(T) ≥ 4` certificates. Need a member with
  `Q(T)=3` (none found) or a proof `Q(T)≥4` for the whole class.
- **Sparse 77-support escape tensors:** ≤34 nonzero off-diagonal triples
  (support ≤41). All tested members either have exact `Q(T)≥4` or are
  `O34_allones` (numeric only).
- **Higher-order** connected/disconnected sound patterns (P4/P5/…): generic
  `⟨4⟩≤_deg` known (P4 w4 weights); sparse escape not classified.
- **Structural gap:** a proof `Q(T) ≥ 4` for all sound C7-fitting tensors
  (or a rigorous lower bound `Q(T) ≥ 4` on the sparse escape locus) would close
  this route entirely at `H ≥ 4 > theta`; otherwise a genuine `Q(T)=3` tensor
  with `Q~<theta` is needed. Note `Q(T)≥4` is a lower bound on the
  upper-bound functional `Q~`; it does not by itself improve `Theta(C7)`.
- **No missing step is hidden in known families:** cut ranks / Gaussian cut
  integral / two-cluster / envelope values `≥4` on all sound tensors (w1);
  CVZ `F_theta`, Strassen `ρ^θ`, asymptotic slice rank `≥ H_f(C7)=7/2`
  (Stage-34); integer ranks `≥4`; arithmetic-paper scored exterior powers have
  no order-3 7-dim sector; fixed-basis support entropy not monotone; analytic
  rank / Rényi fail `(M2)/(M3)`; monotone moment-polytope functionals are
  suprema of `F_theta` hence `≥3.5`.

## 4. Routes explicitly NOT blockers (closed)

- Closed clique / clique-cover tensors (`T_cover = ⟨4⟩`; `T_clique` sealed by
  S30-3C.1 for all-ones/dense; T_cover every spectral point =4).
- Cut-rank / arithmetic-geometric cut-integral functionals: `≥4` on all sound
  tensors; paper's compatible systems not evaluable below the cut integral and
  target lower bounds on wire cost.
- All additive known spectral families: `≥3.5`/`≥4` (Stage-34).
- Dense/generic P3 (≥21 nonzero off-diag), dense/generic 77 (≥35 nonzero
  off-diag), generic P4: monomial degeneration `⟨4⟩≤_deg` ⇒ `≥4`.
- Finite-level-only SDP/polynomial numbers: not spectral points; excluded.
