# OBJECT.md — Pod T: exact tensors, exact H's, and their laws

**Task `task-47` / tree `tree-6be26c8968d658d3`. Campaign
`2026-12-21_shannon-c7-first-principles-program`. All statements below are
exact/rational unless labelled numerical/diagnostic.**

## 0. The target, stated as a proof obligation

Find a **sound C7-fitting tensor `T`** (non-product / non-closed-clique) and a
**genuine restriction-monotone multiplicative tensor functional `H`**, normalised on
unit tensors, such that

```
H(T) < theta(C7) = 7 cos(pi/7)/(1 + cos(pi/7)) = 3.3176672073940954...
```

which, via the implication in §2, gives `Theta(C7) <= H(T) < theta(C7)` and closes
the strict branch. Corridor: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`;
`alpha(C7)=3`; `Theta(C5)=sqrt(5)`; `H_f(C7)=7/2=3.5`; `minrank_F(C7)=4` for every field.

## 1. Exact fitting notions (two nested classes; the larger one is the live frontier)

Let `V=Z/7`, `C7` the cycle on `V` with edges `v ~ v±1` (mod 7), and write
`u ≈ v` for **closed adjacency** (`u=v` or `u~v`).

### 1.1 Clique-fitting (K3 pattern; the closed sub-case, 49 support triples)
A 3-tensor `T in F^{V^3}` is **clique-fitting** iff `T(v,v,v) != 0` for all `v`,
and `T(u_1,u_2,u_3)=0` whenever some pair is neither equal nor adjacent. Since `C7`
is triangle-free, the allowed support is the 49 triples whose distinct values form
a vertex or an edge: 7 diagonal + 42 edge-repeats. This is the strict reading of
`DIAGNOSIS.md`. It is the **closed** object: `T_clique` (all-ones on the 49
triples) is sealed at `>=4` for every degeneration-monotone spectral point by the
prior Stage-30 monomial border-subrank degeneration `⟨4⟩ ≤_deg T_clique`
(`research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md`,
Thm S30-3C.1; certificate `A=[1,6,3,4]`, `B=[2,6,3,5]`, `C=[2,5,3,4]`,
`α=(0,4,3,4)`, `β=(0,-4,-1,-3)`, `γ=(0,0,-2,-1)`).

### 1.2 Pattern-fitting = sound fitting (the live class; P3-star 63 triples)
Let `T = ([s], E(T))` be a connected pattern graph on the modes `[s]` (or, more
generally, `S` a graph-universal `⊠`-sound support family in the sense of prior
Stage-34 `Thm 34-T2.1`). A tensor `T in F^{V^s}` is **`T`-fitting (pattern-fitting)
for `C7`** iff
- `T(v,...,v) != 0` for all `v in V`;
- `T(u_1,...,u_s) = 0` unless `u_i ≈ u_j` for every edge `{i,j} in E(T)`.

`T`-fitting with connected `T` is **sound**: for every `n` and every independent set
`S ⊆ V(C7^{⊠n})`, `T^{⊗n}|_{S^s}` is diagonal with nonzero diagonal. (If a
nonzero `T^{⊗n}(x_1,...,x_s)` had two different `x_i != x_j`, connectivity of `T`
gives an edge-path `i=i_0,...,i_r=j`; at each edge the strong-product coordinates
are closed-adjacent; independence of `S` forces equality along every edge, hence
`x_i=x_j`, contradiction.) Pattern-fitted tensors are `⊠`-closed: `T` fits `G`,
`T'` fits `H` ⇒ `T⊗T'` fits `G⊠H` (prior `gen1` Thm 3(2)).

**On C7:**
- `P3`-star (edges `{1,2},{1,3}`; modes 2,3 are the leaves): support = `7·3^2 = 63`
  triples = the 49 clique triples **plus 14 extra triples**
  `(u,u-1,u+1)` and `(u,u+1,u-1)` (the two leaves are non-adjacent; only the
  center–leaf pairs must be closed-adjacent). `P3`-star is the unique inclusion-
  maximal `⊠`-closed 3-mode support family (`gen1_proposal.md` Thm 3(3)); it is
  the "free, non-tight, non-product" class, object of prior `W1-TENSOR-03`
  (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_TENSOR.md`
  lines 245–330; `Conjecture BS`).
- `P4`-path: `7·3^3 = 189` quadruples. `P5`: 567. (For `s>=4` the clique pattern
  has support only on the diagonal, so pattern-fitting is the only non-trivial notion.)
- `T`-fitting tensors are **not** required to be zero outside cliques; this is the
  distinction from §1.1.

**Non-product meaning.** A tensor is "product" if it is a single simple tensor
`a_1⊗...⊗a_s` or a direct sum of rank-1 blocks (e.g. the clique-cover tensor). A
"free" tensor is a genuinely non-block coefficient pattern on the `P3` support
(63 entries, 56 off-diagonal parameters after normalising the diagonal to 1).
The lead/worker constructed objects are listed in §4.

## 2. The capacity implication (holds for every sound tensor and every sound H)

Call `H` a **capacity spectral point** if
- (M1) restriction-monotone: `X ≤ Y` (a tensor restriction: one linear map per mode)
  ⇒ `H(X) ≤ H(Y)`;
- (M2) multiplicative/submultiplicative: `H(X⊗Y) ≤ H(X)H(Y)`;
- (M3) normalised: `H(⟨m⟩) ≥ m` for the `s`-way unit tensor
  `⟨m⟩ = Σ_{j=1}^m e_j^{⊗s}`.

(`H=a log phi` for an ordinary spectral point `phi` in the paper's sense —
restriction-monotone semiring homomorphism with `phi(⟨m⟩)=m` — satisfies (M1)–(M3);
a monotone multiplicative `H` that is not additive on direct sums still satisfies
what the capacity bound uses. `Q~`, the asymptotic subrank, is such a non-additive
candidate.)

**Theorem (capacity implication).** Let `T` be sound for `C7`, `s` its order.
Then for every independent `S ⊆ V(C7^{⊠n})`, the map
`Λ_S: (F^V)^{⊗n} -> F^S`, `e_{x_1}⊗...⊗e_{x_n} |-> e_x` if `x=(x_1,...,x_n)∈S`,
else `0`, applied at each of the `s` modes gives
`Λ_S^{⊗s}(T^{⊗n}) = Σ_{x∈S} T(x,...,x)^n e_x^{⊗s}`, a scaled `⟨|S|⟩`. Hence
`|S| ≤ H(T^{⊗n}) ≤ H(T)^n`, so **`Theta(C7) ≤ H(T)`**. Consequently any winning
`H` must take a non-integer value in `(3.2588407547, 3.3176672074)`.

## 3. Exact catalogue of H's and what is proved about each

### 3.1 Cut flattening ranks and the arithmetic-geometry cut integral (`>= 4`)
For `∅≠S⊊[s]` let `R_S(T)` be the rank of the `S|S^c` flattening. `R_S` is
restriction-monotone, multiplicative (`R_S(T⊗T') = R_S(T)R_S(T')`), and
`R_S(⟨m⟩)=m` — a spectral point. Prior Stage-34 `Thm 34-T2.3` (and its 2-line
block-diagonal lemma) proves `R_S(T) >= minrank_F(C7) = 4` for every `S` and every
sound C7-fitting tensor (over `F`). Hence every `R_S(T)` is an integer `>=4`.

**Arithmetic tensor geometry (OpenAI, Dec 9 2026).**
The paper (extracted text `paper_text.txt`) defines, for tensors with factors
placed at points `x_i` of a Euclidean plane, the Gaussian cut integral
`I(T;x) = exp( (sqrt(2π)/2) E_{g~N(0,I)} ∫_R log r_T({i: g·x_i > t}) dt )`
(§2, Theorem A.1; `r_T(S)` = flattening rank across cut `S|S^c`). `I` is
restriction-monotone and multiplicative (integral/geometric mean of the cut-rank
spectral points `R_{S_t}`) and satisfies `I(D_I(q);x) = q^{Δ(I)}`, where
`Δ(I)` is half the perimeter of `conv{x_i : i∈I}` (normalised spectral point
`phi_cut = I^{1/Δ}` gives `phi_cut(D_I(q))=q`). For three modes,
`phi_cut(T;x) = R_1^{w_1} R_2^{w_2} R_3^{w_3}` (weights `w_i>0`, `Σw_i=1`; at an
equilateral placement `w_i=1/3`).

**Exact obstruction (Pod T, Fact B).** Every `R_S` of a sound C7-fitting tensor is
`>=4`, hence
`I(T;x) >= 4^{Δ(I)}`, i.e. `phi_cut(T;x) >= 4 > theta(C7)`,
for every sound `T`, every order `s`, every placement `x`, every field. The
arithmetic-paper cut formula / Gaussian cut integral therefore **cannot beat
theta** on any sound C7-fitting tensor. (For code tensors of Appendix A the
integral is exact; the only C7-fitting abelian code tensor is the diagonal one —
w4 proved the subgroup-code no-go — so no direct formula applies to non-diagonal
fit tensors anyway.) The paper's "compatible ordinary spectral systems" `phi_S`
with `H(D_I(q)) = Δ(I) log q` are genuine ordinary spectral points; every
individual one satisfies `>= Q~(T)` only, and the paper's construction is a
*lower* bound on wire cost (opposite to the upper bound we need). No explicit
geometric system was evaluated below theta; the cut-integral valuation above is the
computable geometric object and it is `>=4`.

The paper's scored exterior powers (Appendix B, Theorem B.1) give the exact
spectral value of determinant tensors on a flat as an expectation
`E max_B Σ_{i∈B}(t_i + x_i·Z)`; no C7-fitting determinant tensor was identified,
so no value below theta is obtained from it.

### 3.2 Additive families sealed at `>= H_f(C7)=7/2=3.5` (prior Stage-34)
Stage-34 `Thm 34-T2.2` (`[PROVED]`, all orders `s>=2`, every graph-universal
`⊠`-sound support family, every field `F`, every blowup `b>=1`):
`H_f^{Fbar}(G) <= sr_F(T)/b <= sr~_F(T)/b <= rho^theta_F(T)/b`, and over `C`
`H_f^C(G) <= F_theta(T)/b` for every `theta in Δ_s`. On `C7` every field has
`H_f(C7)=7/2`, so for every sound C7-fitting `T`:
- **CVZ quantum functionals** `F_theta(T) >= 3.5` for every `theta in Δ_s`;
- **Strassen support functionals** `rho^theta(T) >= 3.5`;
- **asymptotic slice rank** `sr~(T) >= 3.5`, **slice rank** `sr(T) in Z_{>=1}` with
  `sr(T) >= 4` (integer, and `>= minrank_F(C7)=4` at `b=1`);
- **partition rank** (where the collapse is proved; Class #2 all orders, Class #1
  for `m_{01}<=1`) `>=4`; **tensor rank**, **flattening rank** `>=4`;
  **border/asymptotic rank** `>=4`.
These are all `> theta(C7)`, so no H from these families can win. (The external
Mergen "collapse" preprint is consistent with and superseded for our purposes by
the in-repo Stage-34 theorem.)

### 3.3 The only open escape: non-additive asymptotic subrank `Q~`
`Q(T) = max{m : ⟨m⟩ ≤ T}` (plain subrank), `Q~(T) = lim_n Q(T^{⊗n})^{1/n}`.
`Q~` is restriction-monotone, multiplicative (`Q~(T⊗T')=Q~(T)Q~(T')`),
`Q~(⟨m⟩)=m`, and equals `inf_phi phi(T)` over ordinary tensor spectral points.
It is non-additive on direct sums and is **not** bounded below by cut-rank products
(prior `W1-TENSOR-03`). For every sound C7-fitting `T`, `Q~(T) >= Q(T) >= α(C7)=3`
(and `>= Theta(C7) = 3.25884...` since `T` is sound). The missing object is a sound
(sparse `P3`) fitting tensor with `Q~(T) < theta(C7)` (weaker target `<3.5`), or a
proof that `Q~(T) >= 3.5` for all sound `T`.

**Equivalence (w5, proved; no connectedness needed):** for a fixed sound `T`,
there exists a restriction-monotone multiplicative normalised `(M1)-(M3)` `H` with
`H(T)<theta` iff `Q~(T)<theta`. Proof: for every `(M1)-(M3)` `H`,
`Q(T^{⊗k}) <= H(T^{⊗k}) <= H(T)^k`, hence `Q~(T) <= H(T)`; conversely `H=Q~`
itself is a normalised monotone multiplicative functional, and Strassen
compactness gives `Q~ = min_{phi in Δ} phi(T)`. So the target and the
asymptotic-subrank target are the same condition. (w5 also notes a winning `T`
must have plain subrank `Q(T)=3` since `3 <= Q(T) < theta < 4` is an integer,
`Q(T^{⊗k}) < theta^k` for all `k`, `R~(T)>=4`, and no decomposition `T ⪯ ⊕_{j=1}^r T_j`
with `r>=4` nonzero summands; sparse P3 escape needs `<=20` nonzero off-diagonals.)

### 3.4 Monomial-degeneration seals at `>=4` (new, Pod T / w4)
A monomial degeneration `⟨4⟩ ≤_deg T` means: diagonal scalings
`D_i(ε)=diag(ε^{w_i(v)})` (invertible for `ε != 0`) give
`(D_1⊗D_2⊗D_3)T -> scaled ⟨4⟩` as `ε->0`. For every restriction-monotone
semiring spectral point `φ` that is **degeneration-monotone** (equivalently lower
semicontinuous at the limit; this holds for every named spectral point — prior
Stage-30 Corollary lists Strassen support, CVZ quantum, slice, asymptotic
subrank/rank/partition — and for continuous ordinary spectral systems, including
the arithmetic-paper ones), `φ(T)=φ(T_ε)` for `ε != 0` (local scalings are
invertible restrictions both ways) and `φ(⟨4⟩)=4 <= liminf φ(T_ε)=φ(T)`. Hence
`H(T)>=4`. (For an arbitrary Zorn-lemma spectral point with no semicontinuity the
monomial argument needs the extra lsc hypothesis; all constructed/named points
have it.)
- **Clique tensor:** `⟨4⟩ ≤_deg T_clique` (prior S30-3C.1) for every clique-fitting `T`.
- **Generic `P3` tensors:** w4 enumerated all 8470 feasible monomial 4-matchings `D`
  for the `P3` support; a simple certificate is
  `α=(0,-2,-4,-6,2,10,10)`, `β=γ=(0,1,2,3,4,4,5)` with unique minimisers
  `D={(0,6,6),(1,0,0),(2,1,1),(3,2,2)}` (all clique triples; exponent `>=0` on all 63
  `P3` triples, `>=1` off `D`). A support `O` of off-diagonal triples admits a
  coordinate-weight certificate iff `E_D=D\diag ⊆ O` for some `D`. The exact minimum
  hitting set of the 8470 hyperedges `E_D` has size **36 of 56** (ILP, lead
  independently reproduced 36). Hence **every `P3`-fitting `T` with `>=21`
  nonzero off-diagonal triples (`<=35` zeros) satisfies `⟨4⟩ ≤_deg T`**, so
  `H(T)>=4` for every degeneration-monotone spectral point.
- **Escape locus:** only sparse supports with `>=36` zero off-diagonal triples
  (`<=20` nonzero off-diagonal) can escape. No universal certificate exists using
  only the 7 true diagonal triples (lead exhaustive 2401/2401 vertex systems
  infeasible; w4's matching list: every `D` uses at most 3 true diagonal triples).
  A minimal-escape support example (lead, from the min hitting set) has 20 nonzero
  off-diagonal triples; its all-ones tensor has flattening ranks `(7,7,7)`.
- No universal monomial seal on the full `P3` class is known; the sparse escape
  locus is the live search space for `Q~<theta`.

## 4. Exact named objects and their invariants

| object | support | exact flattening ranks | status |
|---|---|---|---|
| `T_diag` (diagonal) | 7 | (7,7,7) | spectral points all =7 (unit tensor `⟨7⟩`) |
| `T_clique` (closed-clique all-ones) | 49 | (7,7,7) on every prime/Q | `⟨4⟩≤_deg`; every spectral point ≥4 |
| `T_cover` (`Σ_{C∈{{0,1},{2,3},{4,5},{6}}} (Σ_{v∈C}e_v)^{⊗3}`) | 25 | (4,4,4) on every prime/Q | **GL-equivalent to `⟨4⟩`** (the 4 clique vectors are linearly independent with left inverses); every semiring spectral point `=4` exactly |
| `T_P3_ones` (all-ones on 63 P3 triples) | 63 | (7,7,7) over Q; over `F_3` (7,6,6) | sealed `⟨4⟩≤_deg` (w4 cert); every spectral point ≥4 |
| generic `P3` (all 56 off-diag nonzero) | 63 | generically (7,7,7) | sealed `≥4` by a w4 matching certificate (any ≥21 nonzero offdiag) |
| sparse unsealed example (lead; diag + 20 offdiag) | 27 | (7,7,7) | no monomial `⟨4⟩` certificate; open for `Q~` |
| w4 sparse P3 rank-4 tensor (`tensor_p3_rank4_Q4.json`) | avoids all 8470 monomial matches | (7,7,4) | `⟨4⟩<=T`; `Q(T)=Q~(T)=4` exactly — escape from monomial seals does not imply `<4` |
| `T_path4_ones` (P4 all-ones) | 189 | (7,7,7) (1-3 cuts); (0,2),(0,3) cuts rank 21 | calibration; generic P4 also sealed `⟨4⟩<=_deg` by w4 weights |

Support sizes for order `s`: `K3` clique `s=3`: 49; `P3`: 63; `P4`: 189; `P5`: 567;
general connected pattern on `C7`: allowed triples/quads per pattern.

## 5. Why `H` is restriction-monotone / multiplicative (axiom check)

- **Flattening rank `R_S`:** `R_S(L_1⊗...⊗L_s(T)) = rank(L_S M_T L_{S^c}^T) ≤ R_S(T)`
  for any local linear maps (restriction monotonicity); `R_S(T⊗T')=R_S(T)R_S(T')`
  because the flattening of `T⊗T'` is the Kronecker product `M_T⊗M_{T'}`.
- **Cut integral `I`:** pointwise integral/geometric mean of monotone multiplicative
  `R_{S_t}`: monotone; `I(T⊗T')=exp(E∫(log R_{S_t}(T)+log R_{S_t}(T'))) = I(T)I(T')`.
  It fails additivity on direct sums (the paper's noted obstruction); (M1)–(M3) hold.
- **CVZ `F_theta`, support `rho^theta`, slice/partition/tensor rank:** standard
  spectral points/ranks (Christandl–Vrana–Zuiddam; Strassen; Sawin–Tao); (M1)–(M3)
  hold (ranks subadditive/multiplicative; `F_theta(D_I(q))=q`).
- **`Q~`:** restriction monotone, multiplicative, `Q~(⟨m⟩)=m`; non-additive.
- **Ordinary spectral points of the arithmetic paper:** semiring homomorphisms
  (`phi(X⊕Y)=phi(X)+phi(Y)`, `phi(X⊗Y)=phi(X)phi(Y)`, monotone under restriction),
  `H=a log phi`, `H(D_I(q))=Δ(I)log q`; hence they satisfy (M1)–(M3). Their value
  on a general tensor is bounded above by tensor rank/flattening ranks and below by
  `Q~`; not computable from the paper beyond code tensors / cut integral.
