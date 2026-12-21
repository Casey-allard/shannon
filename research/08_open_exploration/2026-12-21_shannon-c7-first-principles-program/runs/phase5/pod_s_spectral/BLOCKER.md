# Pod S — Phase 5 BLOCKER (task-74, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Target H3 for level-2 Lasserre bound:
`ρ₂(G⊠H) ≤ C ρ₂(G)ρ₂(H)` for all finite graphs. Known: H2 proved, supermultiplicativity proved, C=1 false.

## B1. Phase-4 conditional C≤5/4 is (numerically) dead; rigor nuance

Exact verified: Q² has a 21-point independent set (210 pairs, 0 conflicts)
⇒ `ρ₂(Q²)≥α(Q²)≥21`. H3 for G=H=Q gives `C≥21/ρ₂(Q)²`.
- If `ρ₂(Q)=4`: `C≥21/16=1.3125`.
- With Phase-4 numerical rounded-dual bound `ρ₂(Q)≤4.0065661058`:
  `C≥1.3082015799 > θ(Q)/4=1.3041886882`.
- **Rigor nuance (Pod V/lead):** the upper bound `ρ₂(Q)≤4.00657` is a
  numerical residual certificate (floating cosine blocks, PSD margin 8.24e-6,
  objective 4.00001, residual sum 0.006556), not exact rational PSD. Exactly
  proved disjunction: `[ρ₂(Q)≥√(21/(5/4))=4.0987803] OR [H3 with C≤5/4 fails]`.
  Numerical SDP ~4.000000 strongly contradicts the first alternative, but a
  fully rigorous refutation of C≤5/4 needs an exact/interval certificate of
  `ρ₂(Q)<4.09878`. **H3 remains OPEN.**
- Consequence for F₂(Q): with H3 constant C≥1.3082, n=1 bound gives
  `F₂(Q)≤4C≥5.2328>θ(Q)=5.21675`; the Phase-4 `F₂(Q)≤5<θ(Q)` route is dead.
  Any F₂(Q)<θ(Q) proof now needs n≥2 finite-level control (open).

## B2. Universal finite C remains OPEN; no unbounded-ratio falsifier found

- **Proved size-dependent bound (w3):**
  `R(G,H)=ρ₂(G⊠H)/(ρ₂(G)ρ₂(H)) ≤ min(|V(G)|/ρ₂(G), |V(H)|/ρ₂(H)) ≤ min(|V(G)|,|V(H)|)`.
  Proof by slice marginals `ν_v(S)=μ(S×{v})` feasible on G, `η_u(T)=μ({u}×T)`
  feasible on H; objectives a_v≤ρ₂(G), b_u≤ρ₂(H); sum O≤|H|ρ₂(G), O≤|G|ρ₂(H).
  Valid finite C(G,H) linear in sizes; not universal; tight for single-fiber
  method (K_n gives n).
- **Necessary condition for constant H3 (w3):** iterating gives
  `α(G^n)≤ρ₂(G^n)≤C^{n-1}ρ₂(G)^n` ⇒ `Θ(G)≤Cρ₂(G)` for every G ⇒
  `C≥sup_G Θ(G)/ρ₂(G)`. Falsifier: family with Θ(G)/ρ₂(G)→∞. None found.
  Observed: C5 1.118, C7 1.106, Q √21/ρ₂(Q)≥~1.1438, Paley13 1.202,
  Mycielski complements θ/ρ₂ 1.118..1.319 (Θ unknown; α(M_k²)=5 ⇒ Θ≥√5 only),
  G27 θ/ρ₂=1.5 (Θ unknown).
- **Best lower bounds:** exact C≥5/4 (C5²); exact C≥21/ρ₂(Q)² given Q² 21-set;
  numerical C≥1.30820 (Q; or 1.3125 if ρ₂(Q)=4). w2 reports Paley13
  `α(P13²)=13`, `ρ₂(P13)=3.00000000006`, `ρ₂(P13²)=13` ⇒
  `R(P13,P13)=13/9≈1.44444` (conservative ≥1.43486); **not independently
  re-certified** (w4 MILP timed out, w5 audit predates). Small census n≤6 and
  all pairs |V|≤5 max R=1.25; 45 structured pairs max 1.25.
- **No unbounded family:** Mycielski complements give R=5/4 constant (Ramsey
  upper α(M_k²)≤5 since α=2 graphs: α(G²)=ω(H∨H)≤R(3,3)-1=5 for triangle-free
  H). Random α=2 complements α(G²)∈{4,5}.

## B3. Missing upper-bound lemma

A rounding/conditioning construction from any feasible degree-4
pseudoexpectation μ on G⊠H to feasible pseudoexpectations on G,H with product
objective ≥O/C for a universal constant C (necessarily C≥1.3082 and
C≥sup_G Θ/ρ₂). Marginalization only gives O≤|H|ρ₂(G), O≤|G|ρ₂(H); no
universal constant follows. Falsifier: explicit family with
Θ(G_k)/ρ₂(G_k)→∞ or R(G_k,H_k)→∞.

## B4. Secondary open items

- Exact/interval certificate of `ρ₂(Q)<4.09878` to eliminate the rigor caveat.
- Independent certification of Paley13 α(P13²)=13 and ρ₂(P13)≤3.01 (or exact3).
- F₂(Q)<θ(Q) with corrected H3 constant: needs n≥2 or other control.
- Mycielski complements: determine whether Θ(M_k)/2→∞ (would refute finite C)
  vs bounded; currently only R=5/4/α(M_k²)=5 known.

## Single most important blocker to carry forward

> **Prove or refute a universal constant C for H3: either a universal-loss
> rounding/conditioning construction from G⊠H pseudoexpectations to factors
> (C necessarily ≥1.3082/1.4444), or an explicit family with
> Θ(G)/ρ₂(G)→∞ (equivalently unbounded R). Phase-4 C≤5/4 is done.**
