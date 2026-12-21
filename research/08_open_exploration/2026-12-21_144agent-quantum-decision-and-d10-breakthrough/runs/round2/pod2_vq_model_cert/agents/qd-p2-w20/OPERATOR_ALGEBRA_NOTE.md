# Operator-algebra note: validity and compression of the V_Q Gram localizer K_V

**Agent:** qd-p2-w20 (Round-2 Pod 2, task-42). Scope: independent re-derivation and
numerical validation only; no SDP certificate, no exclusion of m=11, no change to
`alpha*(C7⊠²) in {10,11}`.

## 0. Conventions (unambiguous notation)

Fix m (m=11 for the model). Let `Q0={(0,0),(0,1),(1,0),(1,1)}`. Protocol:
`H⪰0`, `Tr H=1`; `A_i^u⪰0` for messages `i=0..m-1`, vertices `u∈Z7²`;
`Σ_{u∈Z7²} A_i^u = H` for every `i`; and `A_i^u A_j^v=0` whenever `i≠j`
and `u ~ v` (equal or confusable in `C7⊠C7`). Let `τ(X)=Tr(X)/d`, so
`τ(1)=1`, `τ(H)=1/d≤1`, and `⟨U,V⟩_τ:=τ(U† V)` is a positive-semidefinite
(positive-definite on operators) inner product.

Define, with **B_i := A_i(Q0) = Σ_{u∈Q0} A_i^u** (not `H−A_i(Q0)`; the
earlier w06 DEFINITIONS note used B for the complement in its first section),
```
V_Q := Σ_{i=0}^{m-1} B_i,        R_Q := H − V_Q.
```
Every vertex of Q0 is confusable with every vertex of Q0, hence for `i≠j`
and any `u,v∈Q0`, `A_i^u A_j^v=0`; summing gives
```
B_i B_j = 0  (i≠j),      V_Q^2 = Σ_i B_i^2,      B_i = B_i^* ≥ 0,  B_i ≤ H.
```
(Also `0≤B_i≤H` because `H−B_i=Σ_{u∉Q0} A_i^u≥0`.)

Word space: `W = span{1} ∪ {A_{j,x}: j=0..m-1, x∈Z7²}`, dimension
`D = 1+49m = 540` at m=11. For self-adjoint `X,Y` define the Hermitian localizer
matrix `L_{XY}[w,w'] := τ(w† X Y w')`. Note
`L_{Y X} = L_{X Y}^*` (conjugate transpose), since
`conj(L_{XY}[w',w]) = τ(w† Y X w')`.

## 1. K_V is a Gram matrix (operator-algebra proof)

Let `W` be the list of word operators `w_1,...,w_D`. For any self-adjoint
operators `X_0,...,X_r`, the block matrix
`G[X_0,...,X_r]_{(a,α),(b,β)} = ⟨X_α w_a, X_β w_b⟩_τ`
`= τ(w_a† X_α X_β w_b)` is a Gram matrix, hence PSD. Concretely, with
`Z_α = (X_α w_1,...,X_α w_D)` rows, `G = Z Z† ⪰ 0` (or for coefficient
vectors, `c†Gc = τ((Σ c_{a,α} X_α w_a)†(Σ c_{b,β} X_β w_b)) ≥ 0`).

Take `r=2`, `X_0=H`, `X_1=V_Q` (both self-adjoint). Then
```
K_V = [[ L_{H²},       L_{H V_Q} ],
       [ L_{V_Q H},    L_{V_Q²}  ]]
    = Gram_τ( {H w : w∈W} ∪ {V_Q w : w∈W} ) ⪰ 0.
```
Entry-by-entry:
- top-left: `⟨H w, H w'⟩_τ = τ(w† H² w') = L_{H²}[w,w']`;
- top-right: `⟨H w, V_Q w'⟩_τ = τ(w† H V_Q w') = L_{H V_Q}[w,w']`;
- bottom-left: `⟨V_Q w, H w'⟩_τ = τ(w† V_Q H w') = L_{V_Q H}[w,w'] = (L_{H V_Q})^*[w,w']`;
- bottom-right: `⟨V_Q w, V_Q w'⟩_τ = τ(w† V_Q² w') = L_{V_Q²}[w,w']`.

Here `H` and `V_Q` are self-adjoint (H by protocol, `V_Q=Σ_i B_i` is a sum of
PSD operators), but they need not commute; `L_{H V_Q}` is complex general
(`L_{V_Q H}=L_{H V_Q}^*`), while its diagonal blocks are Hermitian PSD.

**Sum-of-squares form.** For coefficient vectors `u,v∈C^D`, with
`U=Σ_a u_a w_a`, `V=Σ_a v_a w_a`,
```
[u;v]† K_V [u;v] = τ( (H U + V_Q V)† (H U + V_Q V) ) ≥ 0.
```
Also for real `c,d`, `L_{(cH+dV_Q)²} = [cI,dI] K_V [cI;dI]^T ⪰ 0` (square of
the self-adjoint operator `cH+dV_Q`). Conversely at the level of *arbitrary*
block matrices, the scalar family `L_{(cH+dV_Q)²}⪰0` for all real c,d does
not imply full `K_V⪰0`: with `A=C=I_2`, `B=[[0,2],[0,0]]`, `K=[[A,B],[B*,C]]`
has a negative eigenvalue (`||B||=2`), whereas
`[cI,dI]K[cI;dI]^T = (c²+d²)I_2 + cd(B+B*)` has eigenvalues `(c±d)²≥0`.
Thus `K_V` is the full block-Gram constraint and is *strictly stronger* than
the scalar square localizers in a general SDP relaxation; the interface's
"equivalently" must be read one-way (K_V ⇒ scalar family), which is all that
validity needs. Both hold for every true protocol.

**Compression of the full degree-4 moment matrix `M_2`.** Let `M_2` be the
Gram/moment matrix indexed by all words of degree ≤2 (e.g. rows `A_a A_b` /
`1` etc.) in the state `τ`, `M_2[U,V]=τ(U†V)`. Since `H=Σ_u A_{0}^u` and
`V_Q=Σ_{i,u∈Q0} A_i^u` are linear combinations of the degree-1 generators,
each `H w_a` and `V_Q w_a` lies in the span of degree-≤2 words. Hence there is
a coefficient matrix `C` with
```
K_V = C† M_2 C ⪰ 0
```
(equivalently `K_V` is the principal compression of `M_2` to the subspace
`span{HW, V_Q W}`). Therefore K_V is a valid degree-4 NPA/localizer consequence
of the protocol and cannot exclude any true protocol; adding it to the SDP
only removes fake relaxed points, never true moment vectors. No claim of
infeasibility or certificate is made here.

## 2. Moment entries in the Pod1 E/T/X variables

With sites `a=(j,x)`, `b=(k,y)` the degree-4 variables are
```
X[b,c] := τ(A_b H² A_c),
T[b,c] := τ(A_b H B_0 A_c),
E[b,c] := τ(A_b B_0² A_c)      (B_0 = A_0(Q0)).
```
(These are not reducible to degree-3 data: `τ(HX)≠τ(X)` and the H–B cross
moments are genuine degree-4 objects.)

The K_V entries are:
- `HH = L_{H²}`: identical to the K_i top-left block. Old part uses
  `τ(H²)=Σ_d n_d N a_d`, `τ(H² A_{j,v})`; new part is the `X` orbit matrix
  `X[b,c]`, with `X[b,c]=conj(X[c,b])`, and by pair-swap symmetry of the
  orbits `X` is real symmetric (20 real variables).
- `HA = L_{H V_Q}`:
  - old entries: `[1,1]=m cHA` where `cHA=τ(H B_0)`; for a site `t=(j,v)`,
    `[1,A_t]=τ(H V_Q A_t)=cHA1_rel[0,v]+(m-1)cHA1_rel[1,v]`;
    `[A_s,1]=τ(A_s H V_Q)=cAH1_rel[0,v]+(m-1)cAH1_rel[1,v]`; these use
    `τ(H B_0 A_{j,v})` and `τ(A_{j,v} H B_0)` (message-category counts:
    one same-message term + `m−1` different-message terms).
  - new entries: `T_V[s,t] := Σ_{i=0}^{m-1} τ(A_s H B_i A_t)`.
    By S_m covariance of the moment variables, with `vp` the D4(Q0) vertex-pair
    orbit of `(v_s,v_t)`,
    ```
    T_V[s,t] =
      T[0,vp] + (m-1) T[3,vp],       if msg(s)=msg(t),
      T[1,vp] + T[2,vp] + (m-2)T[4,vp], if msg(s)≠msg(t),
    ```
    where category 0=(both center), 1=(center,other), 2=(other,center),
    3=(other,other same message), 4=(other,other different message); the
    message-sum has one `i` in the center categories, `m−2` in category 4.
    `T` variables are independent complex pairs (no internal `T[b,c]=T[c,b]`
    relation); the conjugate-order block is `L_{V_Q H}=HA^*`, i.e. bottom-left.
- `AA = L_{V_Q²}`: using `V_Q²=Σ_i B_i²` and B_iB_j=0:
  - old entries: `[1,1]=m cA2`; `[1,A_t]=cAA1_rel[0,v]+(m-1)cAA1_rel[1,v]`
    for `τ(V_Q² A_t)`; `[A_s,1]=conj` for `τ(A_s V_Q²)`.
  - new entries `E_V[s,t]=Σ_i τ(A_s B_i² A_t)` with the same message
    counting formula in the `E[cat,vp]` variables (categories 0..4 as above).
  - `E[b,c]=conj(E[c,b])`: swap-paired orbits use conjugate real/imaginary
    coefficients `(re,±i·im)`; swap-fixed orbits have one real variable.

**Zero patterns** built into both the prior and VQ parametrization are
operator identities, not extra assumptions:
`T[b,c]=0` if `msg(c)≠0` and `vert(c)∈Q0` (then `B_0 A_c=0` because every
vertex of Q0 is confusable with c); `E[b,c]=0` if either b or c is a site of
message `≠0` with vertex in Q0 (`A_b B_0=0` or `B_0 A_c=0`). At m=11 this
gives 84 zero T orbits and 162 zero E orbits (verified on orbit pairs).

**Independent numerical verification vs Pod1 export.**
`scripts/independent_kv_coefficients.py` assembles K_V(x) for arbitrary real
x∈R^4957 from the definitions above (only the shared prior w06 orbit/layout/D4
basis tables are imported read-only; no Pod1 build code is used), compresses it
with the 10 H0-adapted bases, realifies via upper-triangular √2 svec
`[[Re,−Im],[Im,Re]]`, and compares to Pod1 `VQ_blocks_rowmajor.npz`
`R0..R9 @ x` on 16 Gaussian + 4 family-only + all-ones test vectors.
Result: **max abs diff over all rows = 1.1576e-3** at max Pod1 output
magnitude **3.5035e4**, i.e. at float32 rounding precision of the exported
`R_k` matrices (`float32 eps≈1.19e-7`); all variable families (old/X/E/T) are
active. Layout counts match the interface: old 392, X 20, E 1463, T 3082,
total 4957; 1625 TE orbits, 1541 active T (84 zero), 1463 active E (162
zero). Hermitian symmetries: X pair-swap symmetric; E swap involution with
conjugate-paired coefficients and swap-invariant zero set; T complex-paired
with zero pattern matching operator vanishing; all verified true.

## 3. Model integrity / sign erratum

`scripts/model_integrity.py` confirms all 18 current Pod1 model files match
`VQ_MODEL_SHA256.json` (all hashes and byte sizes), block metadata totals
13,552 VQ rows and dimensions `[42,20,12,6,24,12,24,12,48,24]`, and the
corrected full row-major `Apsd` **last 13,552 rows equal `−R` exactly**
(`max |A + R| = 0.0` blockwise). Column-major equals row-major permuted
exactly (0 nonzero differences). Thus the conic slack `b − A x = +svec(K_V(x))`
is the valid K_V PSD cone; the earlier `+R` export (which enforced `K_V⪯0`)
is superseded and must not be used. `Aineq44` row 0 is `−p≤0` (`p≥0`), row 1
is `49p≤1`; the trace bound is already implied (§4).

## 4. Implied / missing constraints and trace bounds

- **Implied by K_V (compressions/principal blocks):**
  - `L_{H²}` (top-left), `L_{V_Q²}` (bottom-right), `L_{V_Q H}` (bottom-left);
  - `L_{(H−V_Q)²} = [I,−I] K_V [I;−I]^T = HH − HA − HA^* + AA ⪰ 0`, valid
    because `(H−V_Q)²` is the square of a self-adjoint operator even though
    `H−V_Q` itself need not be PSD;
  - `L_{V_Q}=Σ_{i,u∈Q0} L_{A_i^u}⪰0`, already implied by the old site
    localizers; `L_{V_Q²}=Σ_i L_{B_i²}` (bottom-right equals sum of K_i
    bottom-right blocks).
  - scalar family `L_{(cH+dV_Q)²}≽0` for all real c,d (weaker than full K_V
    as noted in §1).

- **Invalid, must not be imposed:** `L_{R_Q}` / `R_Q⪰0`. Explicit scaled
  protocol on C7⊠², m=2: `H=½[[1,½],[½,1]]`, `A_0^{(0,0)}=½diag(3/4,0)`,
  `A_0^{(3,3)}=H−that`, `A_1^{(0,1)}=½diag(0,3/4)`, `A_1^{(3,5)}=H−that`;
  all effects PSD, each message sums to H, only confusable cross pair
  `((0,0),(0,1))` has zero product. Numerically `R_Q` min eig = **−0.125**
  while `K_V` min eig = **−1.14e−16** (PSD). Correctly excluded.

- **Trace bounds.**
  1. General theorem: `Tr V_Q ≤ Tr H`. Since `B_i≥0` and `B_iB_j=0` (i≠j),
     the ranges of the `B_i` are pairwise orthogonal. Let `P_i` be the
     orthogonal projection onto `ran(B_i)`; then `P_iP_j=0`, `B_i=P_iB_iP_i`,
     and `B_i≤H ⇒ P_i(H−B_i)P_i≥0 ⇒ Tr B_i≤Tr(P_iHP_i)`. Summing:
     `Tr V_Q = Σ_i Tr B_i ≤ Tr(H Σ_i P_i) ≤ Tr H`.
  2. In the symmetrized model with `p=τ(A_i^u)=1/(49d)`, `τ(H)=49p` and
     `τ(V_Q)=4mp=44p` (m=11), so `Tr V_Q≤Tr H` is `44p≤49p ⇔ 5p≥0`, already
     implied by the exported inequality row 0 (`−p≤0`). `Tr H=49p≤1` is row 1
     (`49p≤1`). `Tr(H−B_i)=45p≥0` and `Tr B_i=4p≥0` are likewise implied by
     `p≥0`. **No missing linear trace inequality at m=11.**
  3. `L_{V_Q}` PSD (V_Q≥0) is old; `L_{H V_Q}` is not PSD alone.

- **Potential additional valid degree-4 constraint not in the exported 32
  blocks (recommendation, not certified redundant):** the full joint Gram
  matrix of `{Hw} ∪ {B_0 w,...,B_{m-1}w}`,
  ```
  G = [[ L_{H²},   L_{H B_0}, ..., L_{H B_{m-1}} ],
       [ L_{B_0 H}, L_{B_0²}, 0, ..., 0 ],
       ...
       [ L_{B_{m-1}H}, 0,..., L_{B_{m-1}²} ]] ⪰ 0,
  ```
  because `B_iB_j=0` for i≠j. Every entry is a known degree-≤4 moment; G is
  the Gram matrix of those operator vectors and is a compression of `M_2`.
  `K_V` is a compression of G (sum the B blocks: `V_Q=Σ_i B_i`) and each `K_i`
  is a principal submatrix of G (block `{H,B_i}`), so **G ⇒ K_V and all K_i**.
  Generic block algebra shows pairwise `K_i,K_V` do not imply G: with scalar
  blocks `A=1.15, B_1=10,B_2=0.5,C_1=100,C_2=1`, `A C_i≥|B_i|²` and
  `AΣC_i≥|ΣB_i|²` both hold, but G PSD requires
  `A≥Σ|B_i|²/C_i=1.25`, which fails. The S_m×D4 symmetry reduction of G may be
  strictly more restrictive than the current blocks; we did not certify that
  it is independent on the invariant cone, so we flag it as a candidate valid
  constraint to test in the exported model rather than a missing proof step.

## 5. Random true-protocol numerical checks

`scripts/random_protocol_checks.py` builds six genuinely feasible protocols
and checks every protocol axiom numerically (all max violations ≤1e-15):
1. scaled explicit m=2 counterexample (`d=2`; R_Q min eig −0.125);
2. random rich noncommuting m=2, 5 direct-sum randomized counterexample blocks
   (`d=10`; both `B_0,B_1` nonzero; R_Q min eig −0.01859);
3. random rich m=3, 3 blocks (`d=6`; R_Q min eig −0.03049);
4. random noncommuting m=5 two-site-per-message protocol (`d=8`);
5. random block-diagonal m=10 on independent 10-sets, 12 blocks (`d=24`);
6. random block-diagonal m=10, 6 blocks (`d=18`).

For each, directly constructed `K_V = Gram_τ({Hw,Vw})` (dimension `2(1+49m)`)
matches the block-moment assembly with **max diff 0.0**; PSD eigenvalues over
all protocols have minimum **−1.1351e−16** (roundoff; all within 1e−11);
`max |V_Q²−Σ_i B_i²| = 4.6e−18`; `max |B_iB_j|=5.0e−18`; `L_{(H−V)²}`,
`L_{(cH+dV)²}`, `L_{V_Q}` all PSD; `Tr V_Q≤Tr H` holds for all six; three
protocols have `R_Q` with a negative eigenvalue while K_V remains PSD. No
m=11 true protocol is known or claimed; the operator proof is m-independent.

## 6. Bottom line

K_V is a valid Gram/compression localizer for every true protocol; adding it
cannot exclude any true protocol. Its entries match Pod1's E/T/X variables and
the corrected `Apsd` sign (`−R`) exactly (within float32 export precision);
`L_{(H−V_Q)²}`, `L_{V_Q²}`, `L_{H²}` are implied; `L_{R_Q}` is invalid and
correctly absent; trace bounds are valid and already implied at m=11 by
`p≥0`; one further valid joint Gram constraint G is flagged as potentially
missing. No certificate or exclusion is claimed.
