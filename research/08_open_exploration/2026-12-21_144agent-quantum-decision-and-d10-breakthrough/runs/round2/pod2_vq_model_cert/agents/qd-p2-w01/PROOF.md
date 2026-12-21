# First-principles validity proof of the `V_Q` Gram localizer `K_V`

Agent `qd-p2-w01`, Pod 2 (`pod2_vq_model_cert`), Round 2 / task-42.
**Verdict: `K_V` is valid for every true protocol. No validity issue found.**
Every assumption used is listed in §5; the invalid `R_Q = H - V_Q ⪰ 0` and
`L_{R_Q} ⪰ 0` are **not** used anywhere.

---

## 1. Protocol axioms and inner product

Let the protocol act on a finite-dimensional Hilbert space of dimension
`d ≥ 1` (at m=11 the local-dimension variable ranges over d=4..11 in the
campaign). Write `τ(X) := Tr(X)/d`, so `τ(1)=1`. On the full matrix algebra
`M_d(C)` define

```
⟨X,Y⟩_τ := τ(X† Y) = Tr(X† Y)/d.
```

This is a positive-semidefinite (indeed positive-definite on `M_d(C)`)
sesquilinear form: `⟨X,X⟩_τ = ||X||_F²/d ≥ 0`, conjugate-symmetric, linear in
the second argument. Only its positivity is needed below.

The **protocol axioms** are:

1. `H ⪰ 0` (hence `H† = H`), `Tr H = 1`.
2. `A_i^u ⪰ 0` (hence `(A_i^u)† = A_i^u`) for `i ∈ {0,…,m−1}`,
   `u ∈ Z_7²`, `|Z_7²| = 49`.
3. `Σ_{u∈Z_7²} A_i^u = H` for every message `i`.
4. `A_i^u A_j^v = 0` whenever `i ≠ j` and `u ~ v`, where `u ~ v` means
   `u = v` or `{u,v}` is an edge of the strong product `C_7 ⊠ C_7`
   (closed-neighborhood confusability, coordinate cyclic distance ≤ 1).

The word space is `W = span_C{1} ∪ {A_{j,x} : j,x}`; at m=11 its dimension is
`1 + 49m = 540`. All words in the chosen basis are Hermitian (`1` is Hermitian
and each `A_i^u` is PSD hence Hermitian). For an operator `P` (not necessarily
Hermitian) the localizer matrix is

```
L_P[w,w'] := τ(w† P w') = Tr(w† P w')/d,     w,w' ∈ W.
```

---

## 2. The clique `Q_0` and the operators `B_i`, `V_Q`

Take `Q_0 = {(0,0),(0,1),(1,0),(1,1)}`. Every two vertices of `Q_0` differ by
coordinates in `{0,1} mod 7`, so every pair `u,v ∈ Q_0` is confusable
(`u ~ v`, including `u = v`). Thus `Q_0` is a clique of `C_7 ⊠ C_7`.

**Notation.** Following the assignment/Round-2 wording,
`B_i := B_i(Q_0) := Σ_{u∈Q_0} A_i^u` is the **clique sum**. (Prior round-1
`DEFINITIONS.md` used the letter `B_i(Q)` for the complement `H − A_i(Q)`; its
`A_i(Q)` is our `B_i`. To avoid ambiguity, the complement is written
`C_i := H − B_i` here if needed.) Define

```
B_i := Σ_{u∈Q_0} A_i^u,      V_Q := Σ_{i=0}^{m−1} B_i,      R_Q := H − V_Q.
```

**Lemma 1 (clique sums).**

1. `B_i ⪰ 0` and `B_i† = B_i` for every `i`.
2. `B_i B_j = 0` for every `i ≠ j`.
3. `V_Q ⪰ 0` and `V_Q† = V_Q`.
4. `V_Q² = Σ_i B_i²`.

*Proof.*

1. Each `A_i^u ⪰ 0`; a finite sum of PSD operators is PSD and Hermitian.
2. For `i ≠ j`,
   `B_i B_j = Σ_{u∈Q_0} Σ_{v∈Q_0} A_i^u A_j^v = 0`
   because all pairs `u,v ∈ Q_0` satisfy `u ~ v`, so every summand vanishes by
   axiom 4.
3. `V_Q` is a finite sum of PSD operators `B_i`, hence PSD and Hermitian.
4. Expanding and using (2),
   `V_Q² = (Σ_i B_i)(Σ_j B_j) = Σ_i B_i² + Σ_{i≠j} B_i B_j = Σ_i B_i²`.
   (Since the `B_i` are Hermitian, `B_i B_j = 0` also gives
   `B_j B_i = (B_i B_j)† = 0`; only the ordered zero products are needed in
   the expansion.) ∎

No commutativity between different `B_i`, or between `H` and `V_Q`, has been
assumed; the only facts used are the axioms above. In general `[H,V_Q] ≠ 0`
(verified explicitly in protocol B below, `||[H,V_Q]||_F = 1.414e-2`).

**Remark on `R_Q` (invalid constraints).** `R_Q = H − V_Q` is Hermitian as a
difference of Hermitian operators, but it is **not** generally PSD:
`V_Q ⪯ H` is false for non-uniform `H` (counterexamples A and B below have
`λ_min(R_Q) = -0.125` and `-0.07656`). Therefore `R_Q ⪰ 0` and the localizer
`L_{R_Q}` are **not valid constraints and are never imposed**. What *is* valid
is `R_Q² = R_Q† R_Q ⪰ 0` (for Hermitian `R_Q`), i.e.
`L_{R_Q²} = L_{(H−V_Q)²} ⪰ 0`. More generally for any real `c,d`,
`cH + dV_Q` is Hermitian so `(cH+dV_Q)² ⪰ 0` and its localizer is valid.
A valid consequence one may mention separately is `Tr V_Q ≤ Tr H`; it is not
needed below.

---

## 3. Gram interpretation of `K_V`

Order the word basis as `w_1,…,w_n` (`n ≤ 1+49m`; at m=11, `n=540`). Each
`w_a` is Hermitian. Define operator vectors in `M_d(C)`:

```
v_a^H := H w_a,          v_a^V := V_Q w_a,          a = 1,…,n.
```

Let `G_V` be the `2n × n²` matrix whose rows are the coordinates of
`v_1^H,…,v_n^H, v_1^V,…,v_n^V` (in any fixed orthonormal basis of `M_d(C)`
with the `τ`-inner product; e.g. row-major vectorization divided by `√d`).
Then `K_V = G_V† G_V` is the Gram matrix of these `2n` vectors:

```
⟨v_a^H, v_b^H⟩_τ = τ((H w_a)† H w_b) = τ(w_a† H† H w_b)   = τ(w_a† H² w_b)  = L_{H²}[a,b],
⟨v_a^H, v_b^V⟩_τ = τ((H w_a)† V_Q w_b) = τ(w_a† H† V_Q w_b) = τ(w_a† H V_Q w_b) = L_{H V_Q}[a,b],
⟨v_a^V, v_b^H⟩_τ = τ((V_Q w_a)† H w_b) = τ(w_a† V_Q† H w_b) = τ(w_a† V_Q H w_b) = L_{V_Q H}[a,b],
⟨v_a^V, v_b^V⟩_τ = τ((V_Q w_a)† V_Q w_b) = τ(w_a† V_Q† V_Q w_b) = τ(w_a† V_Q² w_b) = L_{V_Q²}[a,b].
```

Here we used only `H† = H` and `V_Q† = V_Q` (no commutation!). Therefore

```
K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]]
    = G_V† G_V ⪰ 0.
```

Equivalently, for arbitrary `x,y ∈ C^n` and
`z := Σ_a x_a H w_a + Σ_a y_a V_Q w_a`,

```
[x;y]† K_V [x;y] = τ(z† z) = ||z||_F² / d ≥ 0.
```

So `K_V ⪰ 0` for every true protocol. Its off-diagonal blocks satisfy
`L_{H V_Q}† = L_{V_Q H}` (because `(H V_Q)† = V_Q H`), which makes the block
matrix Hermitian for every protocol even when `[H,V_Q]≠0`. `L_{H²} ⪰ 0`
since `H² = H†H ⪰ 0`; `L_{V_Q²} ⪰ 0` since `V_Q² = V_Q†V_Q ⪰ 0`; both are
principal blocks of `K_V`.

---

## 4. Companion strengthened localizers

The same Gram argument proves validity of every listed localizer without any
assumption on `R_Q`:

- `K_0(Q_0) = [[L_{H²}, L_{H B_0}], [L_{B_0 H}, L_{B_0²}]]` is the Gram matrix
  of `{H w_a}` and `{B_0 w_a}` (`B_0 ⪰ 0`, Hermitian), hence `⪰ 0`. Similarly
  all `K_i = Gram({H w_a},{B_i w_a}) ⪰ 0`.
- `L_{B_i²} = Gram({B_i w_a}) ⪰ 0` because `B_i² = B_i† B_i ⪰ 0`
  (`L_{B_i²}[a,b] = τ(w_a† B_i† B_i w_b) = ⟨B_i w_a, B_i w_b⟩_τ`).
- `L_{(H−V_Q)²} = Gram({R_Q w_a}) ⪰ 0` because `R_Q† = R_Q` and
  `R_Q² = R_Q† R_Q ⪰ 0`.
- `L_{H²} = Gram({H w_a}) ⪰ 0`.
- `L_{V_Q²} = Σ_i L_{B_i²}` by linearity of `w ↦ L_P[w,w']` and Lemma 1(4);
  it is PSD (also a principal block of `K_V`).
- The generalized pencil `L_{(cH+dV_Q)²}` is PSD for all real `c,d`, since
  `cH+dV_Q` is Hermitian; `K_V` is the `2×2` block matrix encoding this cone.

**Invalid object, explicitly excluded:** `R_Q ⪰ 0` and `L_{R_Q} ⪰ 0`. `R_Q` is
Hermitian but not PSD; indeed `L_{R_Q}` has negative eigenvalues on protocols
A and B (`-2.282e-2`, `-9.592e-3`). None of the proofs of `K_V`, `K_0`,
`L_{B_i²}`, or `L_{(H−V_Q)²}` uses `L_{R_Q}` or `R_Q ⪰ 0`.

---

## 5. Complete assumption checklist

| # | Assumption used | Where used | Valid from protocol? |
|---|---|---|---|
| A1 | finite dimension `d ≥ 1`, `τ(X)=Tr X/d`, `⟨X,Y⟩_τ=τ(X†Y)` PSD | Gram positivity | definition/normalization |
| A2 | `H†=H`, `H ⪰ 0`, `Tr H=1` | `H²`, `K_V`, `K_0` blocks | axiom 1 |
| A3 | `(A_i^u)†=A_i^u`, `A_i^u PSD`, `(A_i^u)†=A_i^u` | `B_i PSD`, words Hermitian | axiom 2 |
| A4 | `Σ_u A_i^u = H` | `B_i ≤ H`, completeness; not needed for `R_Q` | axiom 3 |
| A5 | `A_i^u A_j^v=0` for `i≠j`, `u~v` | `B_iB_j=0` ⇒ `V_Q²=ΣB_i²` | axiom 4 |
| A6 | every pair in `Q_0` confusable | termwise `B_iB_j=0` | verified for `Q_0` |
| A7 | `B_i ⪰ 0`, `V_Q ⪰ 0`, `V_Q†=V_Q` | Gram blocks | Lemma 1 |
| A8 | `w_a†=w_a` for basis words (all Hermitian) | Gram entry identification | `1`, PSD effects |
| — | `R_Q ⪰ 0` | **NOT USED** | false in general |
| — | `L_{R_Q} ⪰ 0` | **NOT USED** | false in general |
| — | `[H,V_Q]=0` | **NOT USED** | not required |
| — | `B_i B_j = B_j B_i` | follows by Hermitian conjugation, not separately needed | valid |

---

## 6. Exact-protocol numerical validation

Script `scripts/verify_localizers.py` constructs four explicit protocols with
rational matrices, checks all protocol axioms and operator identities in exact
`Fraction` arithmetic, then builds the localizer matrices numerically and
checks PSD via eigenvalues and explicit Gram factorizations. Full results are
in `outputs/localizer_protocol_checks.json` (log
`outputs/verify_localizers.log`). PSD tolerance `-1e-9`; all reported minimum
eigenvalues are floating-point zeros (`~1e-16..-5.6e-15`).

Protocols:

- **A** `m=2, r=2` prior non-uniform counterexample scaled to `Tr H=1`:
  `H=[[1/2,1/4],[1/4,1/2]]`, `B_0=diag(3/8,0)`, `B_1=diag(0,3/8)`, complements
  at non-confusable sites `(3,3),(3,5)`.
- **B** `m=2, r=2` non-commuting `H,V_Q`:
  `H=[[1/2,1/5],[1/5,1/2]]`, `B_0=diag(2/5,0)`, `B_1=diag(0,7/20)` both at
  clique site `(0,0)`; complements at `(3,3),(3,5)`.
- **C** `m=3, r=3` all `B_i` nonzero, non-commuting: `H` diagonal `1/3`,
  off-diagonal `1/50`; `B_i=diag(s_i)` at `(0,0)` with
  `s=(1/4,1/5,1/6)`; complements at `(3,3),(3,5),(5,3)`.
- **D** `m=10, r=1` classical control: 10 mutually non-confusable vertices
  `(0,0),(0,2),(1,5),(2,1),(2,3),(3,5),(4,1),(4,3),(5,6),(6,4)`; `H=[1]`,
  `A_i` at its vertex `=1`.

| protocol | m | r | word dim | exact axioms | `R_Q` PSD? | `λ_min(R_Q)` | `||[H,V_Q]||_F` | `λ_min(K_V)` | `max|K_V−G†G|` | `λ_min(K_0)` | `λ_min(L_(H−V_Q)²)` | `λ_min(L_Bi²)` range | `λ_min(L_RQ)` invalid (not used) |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| A | 2 | 2 | 99 | all true | **False** | -0.125 | 0 | -8.852e-17 | 5.55e-17 | -9.971e-17 | -1.393e-17 | [-1.076e-17,-6.237e-18] | **-2.282e-2** |
| B | 2 | 2 | 99 | all true | **False** | -0.076556 | 1.414e-2 | -9.426e-17 | 1.11e-16 | -4.932e-17 | -6.181e-18 | [-7.503e-18,-6.939e-18] | **-9.592e-3** |
| C | 3 | 3 | 148 | all true | True | +0.074494 | 2.906e-3 | -3.315e-17 | 2.78e-17 | -1.272e-17 | -1.197e-18 | [-1.455e-18,-8.148e-19] | -7.154e-18 |
| D | 10 | 1 | 491 | all true | True | 0 | 0 | -5.555e-15 | 0.0 | -5.555e-15 | 0.0 | [-7.969e-16,0] | 0.0 |

Exact `Fraction` checks passed for all four protocols: `H` Hermitian PSD and
trace 1; every `A_i^u` Hermitian PSD; `Σ_u A_i^u = H`; all confusable
cross-message products vanish (`441`, `441`, `1323`, `19845` pairs checked for
A,B,C,D respectively); `B_iB_j=0`; `V_Q†=V_Q`, `V_Q ⪰ 0`;
`V_Q² = Σ_i B_i²` exactly; `R_Q` Hermitian (and PSD only in C,D).

Additional numeric checks: `L_{V_Q²} = Σ_i L_{B_i²}` (max abs diff 0 to
3.47e-18); `L_{H V_Q}† = L_{V_Q H}` (max abs diff 0 to 6.94e-18); `K_V`,
`K_0`, all `K_i` (i=0..m−1), all `L_{B_i²}`, `L_{(H−V_Q)²}`, `L_{H²}` are
Hermitian and PSD; explicit Gram matrices agree with the corresponding
localizers to `≤1.11e-16` for A,B,C and exactly for D. `all_protocols_valid =
True`.

---

## 7. Conclusion / honesty

`K_V = [[L_{H²}, L_{H V_Q}], [L_{V_Q H}, L_{V_Q²}]]` is the Gram matrix of
the vectors `{H w_a}` and `{V_Q w_a}` in the positive `τ`-inner product, hence
PSD for every true protocol. The proof uses only Hermiticity of `H` and `V_Q`,
the clique identity `B_iB_j=0`, and positivity of `τ`; it never assumes
`R_Q=H−V_Q ⪰ 0` or `L_{R_Q} ⪰ 0` (both false in general and explicitly
demonstrated by protocols A,B where `R_Q` is indefinite while `K_V` remains
PSD). This is a **validity proof** for the constraint `K_V ⪰ 0`; it makes no
claim that the m=11 strengthened SDP is infeasible or feasible. Pod1's
`VQ_MODEL_INTERFACE.md` appeared after an initial absence check and was read
later; its `K_V` definition (`H`, `V_Q=Σ_i B_i(Q_0)` self-adjoint, same Gram
block) matches this proof. Its corrected export at 16:23:35 UTC
(`VQ_full_Apsd_rowmajor` sha256 `51caee1a…b199b2ad`, VQ tail `A=-R`) has no
impact on the validity argument. This proof is independent of any exported
block indexing or solve results.
