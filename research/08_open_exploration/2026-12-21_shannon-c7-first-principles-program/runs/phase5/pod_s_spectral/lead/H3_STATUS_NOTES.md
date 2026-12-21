# Phase 5 lead notes — H3 status after H3 attack

Pod `c7-pod-s`, task-74, tree-6be26c8968d658d3. Target H3:
`rho_2(G⊠H) <= C rho_2(G) rho_2(H)` for all finite graphs; `rho_2` = level-2
Lasserre bound. Known: H2 cohom-monotone proved; supermultiplicativity
`rho_2(G⊠H)>=rho_2(G)rho_2(H)` proved; C=1 false (`rho_2(C5²)=5>4`).

## 1. Correction to Phase-4 conditional (with rigor nuance)

Phase-4 proposed: if H3 holds with `C<=5/4` (or `C<theta(Q)/4=1.3041886882`),
then `F_2(Q)<=4C<=5<theta(Q)=5.216754752740535`. **This conditional route is
dead** because H3 itself forces a larger lower bound on C.

Using the Phase-3 21-point independent set in `Q²` (independently re-verified
here: 21 distinct points, 210 pairs, 0 conflicts):
`rho_2(Q²)>=alpha(Q²)>=21`. If H3 holds for `G=H=Q`:
`21 <= rho_2(Q²) <= C rho_2(Q)^2`, so
**`C >= 21/rho_2(Q)^2`**.

- Numerical Phase-4 bounds: `4 <= rho_2(Q) <= 4.006566105809835` (dual rounded
  certificate: objective 4.00001, residual sum 0.006556, blocks PSD +8.24e-6;
  floating cosine coefficients). Then
  `C >= 21/4.0065661058^2 = 1.3082015799109814` (or `1.3081990369` using
  4.00657). This is strictly above `theta(Q)/4=1.3041886882`.
- If `rho_2(Q)=4` exactly: `C >= 21/16 = 1.3125`.
- **Rigor nuance (Pod V/lead):** the upper bound `rho_2(Q)<=4.00657` is a
  numerical rounded-dual residual bound, not an exact rational PSD certificate.
  Rigorously, what is proved exactly is the disjunction:
  `[rho_2(Q) >= sqrt(21/(5/4)) = 4.0987803]  OR  [H3 with C<=5/4 fails]`
  (and similarly for any C: `[rho_2(Q)>=sqrt(21/C)] OR [H3 C fails]`).
  Since the numerical SDP value is ~4.000000 (CLARABEL 3.99999999, SCS
  4.00000016; rounded dual bound 4.00657), H3 with `C<=5/4` is strongly
  contradicted numerically, but a fully rigorous refutation of C<=5/4 needs an
  exact/interval certificate of `rho_2(Q)<4.09878`. H3 remains OPEN.

## 2. Proven general finite (size-dependent) H3 bound (w3)

For all nonempty finite graphs G,H:
```
rho_2(G⊠H) <= C(G,H) rho_2(G) rho_2(H),
C(G,H) = min( |V(G)|/rho_2(G), |V(H)|/rho_2(H) ) <= min(|V(G)|,|V(H)|).
```
Proof: for a feasible degree-4 pseudoexpectation μ on G⊠H, fix v∈V(H) and set
ν_v(S)=μ(S×{v}) for independent S⊆V(G), |S|≤2. Since S independent in G ⇒
S×{v} independent in G⊠H and edge-containing unions stay edge-containing,
ν_v is a feasible level-2 pseudoexpectation on G (principal submatrix of μ's
moment matrix) with objective a_v=Σ_u μ({(u,v)})≤rho_2(G). Symmetrically fix
u∈V(G), objective b_u≤rho_2(H). Summing:
O=Σ_{u,v}μ({(u,v)})=Σ_v a_v≤|V(H)|rho_2(G) and O≤|V(G)|rho_2(H).
Divide by rho_2(G)rho_2(H) and use rho_2≥alpha≥1 for the last inequality. ∎
This is a valid H3 with constant depending linearly on vertex counts — not a
universal constant; tight for the single-fiber method (K_n gives n/1=n).

## 3. Lower bounds / witness tables

- `C >= 5/4 = 1.25` exact (C5: rho_2(C5)=2 exact rational; rho_2(C5²)=5 exact
  sandwich alpha=5≤rho2≤theta=5).
- `C >= 21/rho_2(Q)^2`: numerical ≥1.30820158 (or exact conditional 21/16=
  1.3125 if rho_2(Q)=4).
- w2 reports Paley(13): `alpha(P13)=3`, `rho2(P13)=3.00000000006` (SCS),
  `theta(P13)=sqrt(13)`, exact MILP `alpha(P13²)=13`, hence
  `rho2(P13²)=13` by sandwich `alpha≤rho2≤theta(P13)²=13`; ratio
  `R(P13,P13)=13/9≈1.444444` (conservative rho2(P13)≤3.01 gives ≥1.43486).
  **Status: w2 report; not independently certified in this round (w4 MILP
  attempt timed out; w5 audit predates).** If accepted, best numerical lower
  bound is C≥~1.4444.
- Other exact/numeric: C7 10/9, C9 18/16=1.125, C11 27/25=1.08;
  Mycielski-complement M_k: alpha=2, rho2=2, alpha(M_k²)=5 (w2: exact for
  k≤3; Ramsey R(3,3)=6 bound gives ≤5 all k), ratio 5/4 constant; Paley/Kneser
  theta-tight cases R=1.
- n≤6 square census (w1): all 207 unlabeled graphs n=2..6, max
  alpha(G²)/alpha(G)²=1.25; no ratio >1.3125. All 1,326 pairs with |V|≤5:
  max R=1.25. Random alpha=2 complements n=8,10,12: alpha(G²)∈{4,5}.
- Pair search (w4): 45 pairs among C5,C7,C7bar,C9,C11,Petersen,Grötzsch,
  Grötzsch complement, Paley9: max R=1.25.

## 4. Necessary condition / obstruction for constant C

Iterating H3 on a fixed G: `rho_2(G^n) <= C^{n-1} rho_2(G)^n`; with
`alpha(G^n)<=rho_2(G^n)` and nth roots:
`Theta(G) <= C rho_2(G)` for every G. Hence
**`C >= sup_G Theta(G)/rho_2(G)`**. Any explicit family with
`Theta(G)/rho_2(G) -> infinity` refutes every finite constant C (falsifier).
No such family found: known ratios: C5 sqrt5/2=1.118; C7 1.106; Q
sqrt21/rho2(Q)≈1.1438 (using upper 4.00657) or 1.1456 (rho2=4); G27
theta/rho2=1.5 (Theta(G27) unknown); Paley13 sqrt13/3=1.2019; Mycielski
complements theta/rho2 grows 1.118..1.319 (theta grows while rho2=2), but
Theta(M_k) not known to grow; alpha(M_k²)=5 gives only Θ≥√5.

## 5. Summary of status

- H3 with a *universal finite constant* C: **OPEN** (no proof, no unbounded
  falsifier found).
- C≤5/4 / C≤1.3041887: **numerically contraindicated** by Q² (exact
  disjunction needs certified rho₂(Q)<4.0988 for full rigor); Phase-4
  conditional `F_2(Q)<=5` is dead unless the numerical SDP bound is certified
  exact enough (it is not an exact rational certificate).
- General finite size-dependent H3: **PROVED** (w3) with
  `C(G,H)=min(|G|/rho_2(G),|H|/rho_2(H))`.
- Best rigorous (given rounded dual numeric) lower bound C≥1.3082 (Q);
  w2-reported Paley13 gives numeric C≥~1.4444 (unverified independently);
  exact rigorous unconditional lower bound C≥5/4 (C5²) and 21/rho_2(Q)².
