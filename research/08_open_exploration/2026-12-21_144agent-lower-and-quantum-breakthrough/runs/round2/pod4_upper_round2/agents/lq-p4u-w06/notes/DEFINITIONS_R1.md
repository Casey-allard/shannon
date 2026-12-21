# w06 — exact definitions of the 2×2 clique localizers at degree 4

Status: initial definition note for cross-verification (w03). Code and final
numbers are in `clique_localizers.py` / `outputs/clique.json`; this note fixes
the conventions and the redundancy claims independently of the numerics.

## Site / moment conventions (same as the degree-3 baseline)

- `V(C7 ⊠ C7) = Z_7^2`, `|V|=49`, vertices `u=(u0,u1)` with coordinates mod 7.
- Messages `i ∈ {0,1,...,m-1}`; a site is `a=(i,u)` (or `b=(j,x)` below).
- Normalized trace `τ(X) = Tr(X)/d`, `τ(1)=1`, `τ(H)=1/d ≤ 1`.
- Protocol operator facts: `H ⪰ 0`, `A_i^u ⪰ 0`, `Tr H = 1`,
  `Σ_{u∈Z7²} A_i^u = H` for every `i`, and
  `A_i^u A_j^v = 0` whenever `i≠j` and `u≈v` (equal or adjacent in C7⊠C7,
  i.e. `max(norm7(v0-u0), norm7(v1-u1)) ≤ 1`).
- Moment of a word `w = A_{a1}...A_{ak}` is `τ(w)`, with traciality
  `τ(XY)=τ(YX)` and Hermiticity `τ(X*) = conj(τ(X))`.

## The clique and the two message operators

Fix the representative 2×2 clique (a maximal 4-clique of C7⊠C7)

```
Q0 = { a, a+e1, a+e2, a+e1+e2 } = {(0,0),(0,1),(1,0),(1,1)}   (a=0).
```

For a message `i` and clique `Q`:

```
A_i(Q) := Σ_{u∈Q} A_i^u          (degree 1 operator, PSD, 0 ≤ A_i(Q) ≤ H)
B_i(Q) := H - A_i(Q)             (degree 1 operator, PSD; this is the definition
                                  of B_i(Q) in this seat; the old degree-3 note
                                  used the letter B for A_i(Q) itself)
V_Q    := Σ_i A_i(Q),  R_Q := H - V_Q = Σ_i B_i(Q) - (m-1)H
```

Elementary valid facts (all proved from the protocol):
`0 ⪯ A_i(Q) ⪯ H`, `B_i(Q)=H-A_i(Q) ⪰ 0`, and
`A_i(Q) A_j(Q)=0` for `i≠j` (every pair of vertices of a clique is confusable,
so every term `A_i^u A_j^v` vanishes).
**`V_Q ⪯ H` is FALSE for non-uniform H** (explicit full-protocol counterexample
below); only the trace bound `Tr V_Q ≤ Tr H` holds.  Consequently the localizer
`L_{R_Q}` is *not* valid and is not imposed.

### Counterexample to `Σ_i A_i(Q) ⪯ H` (full protocol on C7⊠C7, m=2)

`H = [[1, 1/2],[1/2, 1]]`, `A_1(Q)=diag(3/4,0)`, `A_2(Q)=diag(0,3/4)`.
Full protocol: message 1 supported on `(0,0)` (operator `diag(3/4,0)`) and
`(3,3)` (`H-diag(3/4,0)`); message 2 supported on `(0,1)`
(`diag(0,3/4)`) and `(3,5)` (`H-diag(0,3/4)`).  All effects are PSD,
each message sums to H, and the only confusable cross-message pair
`((0,0),(0,1))` has product `diag(3/4,0)diag(0,3/4)=0`.  Yet
`V_{Q0}=diag(3/4,3/4)` and `H-V_{Q0}` has eigenvalue `-1/4`.
(Scale H by 1/2 if `Tr H=1` is required.)

## Degree-4 clique localizers (word basis, ordering)

Word space `W = span{ 1 } ⊕ span{ A_{j,x} : j∈[m], x∈Z7² }`,
`dim W = 1 + m·49` (= 540 at m=11).  Every word is in this basis; a word
`w∈W` is a degree-≤1 word (either `1` or one site `A_{j,x}`).

For any PSD operator `P` the **localizing matrix** is

```
L_P[w,w'] := τ( w† P w' ),      w,w' ∈ {1} ∪ {A_{j,x}},
```

which is Hermitian PSD (Gram matrix of `P^{1/2} w`).  Since `w†` reverses the
word, `L_P[w,w'] = conj(L_P[w',w])`.

The degree-4 operators and matrices:

1. **Squared clique localizer** `P = A_i(Q)^2`:
   `L_{A_i(Q)^2}[w,w'] = τ(w† A_i(Q)^2 w')`,
   entries degree ≤4 (max for `w=A_b,w'=A_c`: `τ(A_b A_i(Q)^2 A_c)`).
2. **Squared complement localizer** `P = B_i(Q)^2 = (H-A_i(Q))^2`:
   `L_{B_i(Q)^2}[w,w'] = τ(w† (H-A_i(Q))^2 w')`.
3. **`H^2` localizer** `P = H^2`: `L_{H^2}[w,w'] = τ(w† H^2 w')`.
4. **Cross / master single-message clique localizer** (all closed under
   squaring linear combinations `cH + dA_i(Q)`):

```
K_i(Q) = [[ L_{H^2},          L_{H A_i(Q)}    ],
          [ L_{A_i(Q) H},     L_{A_i(Q)^2}    ]]   ⪰ 0,
```

where `L_{UV}[w,w'] = τ(w† U V w')`; `K_i = L_{(cH+dA_i(Q))^2}` cone in the
sense `[c,d] K_i [c,d]^T = L_{(cH+dA_i(Q))^2} ⪰ 0` for all real c,d.
In particular `L_{A_i(Q)^2}`, `L_{B_i(Q)^2} = [I,-I] K_i [I;-I]` and
`L_{H^2}` are principal/compressed blocks of `K_i`.
5. Also valid and derived in `clique_localizers.py`:
   - `L_{B_i(Q) A_i(Q) B_i(Q)}` type positive operators where they are degree
     ≤4; `L_{A_i(Q) B_i(Q) A_i(Q)}` is degree-3 only (redundant, see below).
   - `L_{(H-V_Q)^2}`, `L_{(cH+dV_Q)^2}` (V_Q is Hermitian; its square is PSD
     even though V_Q⪯H is false). `V_Q^2 = Σ_i A_i(Q)^2` because
     `A_i(Q)A_j(Q)=0`, so `L_{V_Q^2}=Σ_i L_{A_i(Q)^2}`.
   - zero-product matrices `τ(w† A_i(Q) A_j(Q) w')=0` (`i≠j`) and
     `τ(w† A_i(Q) A_j(Q') w')=0` for any two maximal cliques `Q,Q'` sharing a
     vertex (all pairs of vertices of a common clique are confusable; in
     `Z7²` a `2×2` clique is maximal, so `A_i(Q)A_j(Q')=0` whenever
     `Q∩Q'≠∅`? -- only if all pairs (u∈Q,v∈Q') are confusable, which for
     2×2 squares forces Q=Q'; checked in code).
   - all trace/sum-rule identities obtained from `Σ_u A_i^u = H` and
     traciality.

## New degree-4 moment variables used by the representative localizer

Fix representative message `0` and clique `Q0`.  With `b=(j,x)`, `c=(k,y)`:

```
X[b,c] := τ( A_b H^2 A_c )                       (H^2 block, HH)
T[b,c] := τ( A_b H A_0(Q0) A_c )                 (cross H–A block, HA)
E[b,c] := τ( A_b A_0(Q0)^2 A_c )                 (A^2 block, AA)
```

and the Hermitian conjugate order is
`τ(A_b A_0(Q0) H A_c) = conj(T[c,b])`.
`X` is invariant under `S_m × Aut(C7²)`; `T,E` are invariant under
`S_{m-1} × Aut(C7²)_{Q0}` where `Aut(C7²)_{Q0} ≅ D4` (order 8, stabilizer of
the square setwise).  `E` obeys `E[b,c] = conj(E[c,b])`; `X` is real
(`X[b,c]=conj(X[c,b])`, and `(c,b)` is in the same orbit as `(b,c)` because
Aut contains coordinate negation).  `T` is complex with no internal reversal
relation; its conjugate order appears as the transpose block.

## Exact redundancy / novelty claims to be checked by w03

- **Degree 3 (already known, re-checked in code):**
  `L_{A_i(Q)} = Σ_{u∈Q} L_{A_i^u}` and
  `L_{B_i(Q)} = Σ_{u∉Q} L_{A_i^u}` are sums of PSD site localizers, so they
  add no new PSD constraint at degree 3; `A_i(Q)A_j(Q)=Σ_{u,v∈Q}A_i^uA_j^v`
  is a sum of already-imposed site zero products.
- **Degree 4, genuinely new versus degree-3 site localizers:**
  `L_{A_i(Q)^2}` contains the cross-site moments
  `τ(A_b A_i^u A_i^v A_c)` with `u≠v∈Q`; these are not sums of site
  degree-3 localizers and not present in the degree-3 moment list.  Likewise
  `L_{B_i(Q)^2}` contains `H`-coupled moments `T,X` and pair moments outside
  the site-diagonal class.  They are valid constraints on degree-4 moments
  that are *not* implied by the degree-3 site-localizer system.
- **Degree 4, implied by the full degree-4 NPA moment matrix:** `L_P` for any
  PSD degree-2 operator `P` is a compression of the full degree-4 moment matrix
  `M_2` indexed by words of degree ≤2: rows `A_b A_{a1}...` (more precisely
  `L_{A(U)^2}` is the principal submatrix of `M_2` on the span of words
  `A_i(Q) w`, `w∈W`).  Hence no clique degree-4 localizer can certify more than
  the full degree-4 NPA SDP; the clique-localizer-only SDP is the minimal lift
  using only these blocks.
- **Zero-product consequences at degree 4:**
  `τ(w† A_i(Q) A_j(Q) w')=0` for `i≠j`, `w,w'∈W`, equals
  `Σ_{u,v∈Q} τ(w† A_i^u A_j^v w')=0`, a sum of individual site zero products
  (`A_i^u A_j^v=0` since `u≈v` in the clique) — valid but redundant with the
  site zero-product relations; they are imposed as linear equalities `=0`.
- **`V_Q ⪯ H` is not valid** (counterexample above); `L_{R_Q}` must not be
  imposed.  `R_Q^2=(H-V_Q)^2` *is* PSD and its localizer is valid.

## Numerical outputs (filled after runs)

See `outputs/clique.json`: parameter counts, orbit counts, block sizes,
reduced SDP data, CLARABEL status/primal/dual/residuals/eigenvalues for
m=10 and m=11, redundancy tests on random moment points, and reproducibility
commands.  Any result that uses the invalid `V_Q⪯H` assumption is reported
only as a diagnostic comparison, never as a valid certificate.
