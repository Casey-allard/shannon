# Phase 4 lead probe notes — Q_H target

Pod `c7-pod-s`, task-68, tree-6be26c8968d658d3. Phase-0..3 inputs read-only.

## Target definition (from Phase-2/3 Pod L)
`Q = Q_H = Q_{⟨(1,2,3)⟩}`: normal Cayley graph on `Z7²`, connection set
`S_H = π({-1,0,1}³\{0})`, `π(x1,x2,x3) = (x2-2x1 mod 7, x3-3x1 mod 7)`.
- 49 vertices, 637 edges, 26-regular, vertex-transitive, Aut order 294
  (`Z7²⋊C6`), rank-11 translation association scheme.
- Exact `α(Q)=4`, `ω(Q)=8`, `θ(Q)=θ(C7)³/7 = 5.216754752740535`; Delsarte LP =
  Schrijver θ′ = θ on Q and Q² (`θ(Q²)=27.214530150240957`); fractional clique
  cover `49/8=6.125`; `α(Q²)∈[21,23]`.
- Conditional equality: `Θ(Q)=θ(Q) ⇒ Θ(C7)=θ(C7)`; contrapositive
  `Θ(C7)<θ ⇒ Θ(Q)<θ(Q)`; (converse not established).

## Lead quick probe (scripts/qh_spectrum_box.py)
- Spectrum of Q (adjacency): 11 distinct eigenvalues, multiplicities 11
  classes (1,2,6): `26^1, 10.3448^2, 2.7409^6, 1.8019^6, 0.4450^6, -0.8291^2,
  -1.24698^6, -1.5157^2, -2^6, -2.3351^6, -6.4058^6` (as found);
  equivalently distinct character sums over S_H.
- Aut linear parts: 6 matrices (order 6); character orbits under dual action:
  sizes `[1,6,6,6,6,6,6,2,6,2,2]`.
- Translation-invariant PSD Gram test for the PSD box `Φ_box(Q)=1+r_+(Q)`:
  For a translation-invariant PSD matrix `X` (Fourier eigenvalues λ_χ≥0),
  `X_{0,d}=Σ_χ λ_χ cos(2π⟨χ,d⟩/7)` must be `<0` for all 22 non-edge
  difference classes `d∉S_H∪{0}`. Averaging over Aut keeps PSD and negativity;
  an Aut-invariant witness has λ constant on the 11 character orbits, rank =
  sum of sizes of supported orbits. Enumerated all unions of orbits with total
  size `≤4` (supports of rank≤4) and solved LP feasibility
  (`∃λ≥0, Σλ=1, X_{0,d}<0 ∀ nonedges`) — **none exists**. Since
  `r_+(Q)≥α(Q)=4` and `Φ_box(Q)=1+r_+(Q)`, a rank-4 witness would be the only
  way to get `Φ_box(Q)=5<θ(Q)=5.2168`. Therefore **no translation-invariant
  rank-4 PSD box witness exists**; any rank-4 witness would have to be
  non-translation-invariant (assigned to w3).
- Note `r_+(Q)=5` would give `Φ_box(Q)=6>θ(Q)`, so the only possible finite
  PSD-box separation on Q is exactly `r_+(Q)=4`.

## Phase-4 working hypotheses (assigned)
- w1: stronger/local SDP relaxations on Q (Lasserre-2 rho₂(Q), ESH k=3,
  theta′, Terwilliger, inertia, H_f) — finite separation lab data; check laws.
- w2: graph-limit/reflexive hom-density monomial LP with Q constraints;
  weighted-type/Vrana refinements on Q; quotient/typed functionals.
- w3: nonconic invariants on Q: PSD box rank 4 question (non-translation-
  invariant), fractional Haemers/minrank, VSC, inertia, sign/PSD/nonnegative
  rank, entropy etc.; closure evidence.
- w4: asymmetric/quotient/H-invariant corner mechanisms; Kbar2 forcing;
  tensor-root/other new monotone functionals on Q/Qbar.
- w5: independent Q certification and reproduction of any claimed values.

No finite-level value is a Θ(C7) or Θ(Q) bound without a proved all-n
monotone multiplicative closure.
