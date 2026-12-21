# PROJECTION_REPORT_R2 — C7 projection rank theorem hardened; operator bound false

**Agent:** `qd-p1-w20` (Pod 1 Gap sub-track, Round 2, task-41; tree
`tree-a7e8c2de89848c9d`). Writes only under
`runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w20/`.

## Bottom line

| Item | Round-2 status |
| :--- | :--- |
| `Σ_b rank P_b ≤ 3d` for all `d≥1`, cyclic `P_b P_{b+1}=0` | **PROVED** (self-contained inertia proof; exact rational congruence + charpoly + tensor scaling verified) |
| Equality `3d` for every `d` | **PROVED** (direct sums of `d=1` classical tuple; verified `d=1..8`) |
| `Σ_b P_b ≤ 3I` | **FALSE** for all `d≥4` and already `d=3`; exact rational `d=7` witness `λmax=22/7>3`; exact charpoly $(x-22/7)\cdot(\text{monic degree }6)$ computed, `S·1=(22/7)·1` |
| PSD-effect extension of rank theorem | **PROVED** for cyclic tuple `0≤X_b≤I_d`, `X_b X_{b+1}=0`: `Σ Tr X_b ≤ 3d` (support-projection reduction). Without the `≤I` normalization it is unbounded. |
| Per-message orthogonal decompositions on strip graph `G_m` | Inertia bound applies but gives no `3d` bound; CLARABEL `θ(G_m)=m` (`m≤3`), `θ(C7)=3.317667...` (`m≥4`). No `3d` proof, no counterexample. |
| Exact/algebraic counterexample to general strip `Tr V_P≤3` at `d=4..7` | **None found.** w19 subspace family gives PSD-only best `T≈2.329<3`; complex orthogonal-decomposition line searches and general penalized PSD searches found no feasible `T>3` (heuristic only). General strip inequality remains **OPEN**. |
| Uniform-H reduction status | R2-B inequality `Tr V_P ≤ (1/d)Σ_i dim V_i` remains valid; w19 refutes the all-subspace sufficient lemma but yields no PSD-effect counterexample; our `ΣP_b>3I` witness does not touch the rank-based reduction. |

No `alpha*(C7⊠²)≤10` claim; the Gap Lemma remains open.

---

## 1. Clean rigorous proof note: `Σ_b rank P_b ≤ 3d` for all `d ≥ 1`

**Setting.** `P_0,...,P_6` are orthogonal projections on `C^d` (finite `d≥1`)
with cyclic indices mod 7 and `P_b P_{b+1}=0`.

### 1.1 Projective-packing inertia theorem (with proof sketch)

For a graph `G=(V,E)` and orthogonal projections `P_v` on `C^d` with
`P_u P_v=0` for `uv∈E`, the packing value is `(1/d)Σ_v rank P_v`; its
supremum is `α_p(G)`. For any Hermitian **zero-diagonal** weighted adjacency
matrix `W` of `G`, Wocjan–Elphick, arXiv:1808.10820, Theorem 2, gives

```
α_p(G) ≤ n⁰(W) + min{n⁺(W), n⁻(W)}.
```

Self-contained proof: let `{ψ_{v,k}}_{k=1}^{r_v}` be an orthonormal eigenbasis
of `ran P_v`. The vectors `e_v⊗ψ_{v,k}` in `C^{|V|}⊗C^d` are mutually
orthonormal, so their span `U` has dimension `Σ_v r_v`. For a Hermitian form
`M=W⊗I_d`,
`⟨e_u⊗ψ, M(e_v⊗φ)⟩ = W_{uv}⟨ψ,φ⟩`, which is zero for `u=v` (zero diagonal),
for `uv∈E` (orthogonal ranges), and for non-adjacent `u≠v` (`W_{uv}=0`).
Thus `U` is totally isotropic for `M`. By Sylvester normal form, a Hermitian
form with inertia `(n⁺,n⁰,n⁻)` has maximal totally isotropic dimension
`n⁰+min(n⁺,n⁻)`. Apply to `M=W⊗I_d`, whose inertia is
`d·(n⁺,n⁰,n⁻)(W)`.

### 1.2 Exact inertia of `C7` (verified by exact rational congruence)

Take `W=A(C7)` (zero diagonal, edges `b↔b±1`). Our
`scripts/rank_theorem_r2.py` computes the exact symmetric congruence
(Sylvester `LDL^T` with `1×1`/`2×2` rational pivots) and obtains

```
(n⁺, n⁰, n⁻)(A(C7)) = (3, 0, 4).
```

It also verifies `det(xI-A) = (x-2)(x³+x²-2x-1)²` at 9 integer `x` values
with exact `Fraction` determinants, and isolates the cubic's roots by rational
sign changes: `f(-2)=-1<0`, `f(-1)=+1>0`, `f(0)=-1<0`, `f(1)=-1<0`,
`f(2)=+7>0`, i.e. two negative roots and one positive root; plus `x=2>0`.
Exact tensor inertia `(3,0,4)·d` is checked directly by rational congruence
for `d=1,2,3`: `(3,0,4), (6,0,8), (9,0,12)`; for general `d`, if
`SᵀAS=D` diagonal with `S` invertible then
`(S⊗I_d)ᵀ(A⊗I_d)(S⊗I_d)=D⊗I_d`, so each eigenvalue repeats `d` times.

Hence for `M=A(C7)⊗I_d`, `n⁰+min(n⁺,n⁻) = d·(0+3) = 3d`, and therefore

```
Σ_{b=0}^{6} rank P_b ≤ 3d     for every d≥1.
```

Since `rank P_b=Tr P_b`, for a projection tuple the trace strip bound
`(1/d)Σ_b Tr P_b ≤ 3` is equivalent.

### 1.3 Sharpness and direct sums

The `d=1` tuple `P_0=P_2=P_4=1`, `P_1=P_3=P_5=P_6=0` is valid (no adjacent
nonzero pair) with rank sum `3=3d`. Direct-summing `d` copies gives
`Σ rank P_b = 3d` and `Σ P_b = 3I_d` in every dimension (verified explicitly
`d=1..8` in `rank_theorem_r2.json`). Direct sums preserve cyclic adjacent
orthogonality and add ranks/traces, so the bound is sharp. The earlier `d=4`
pattern `[1,2,2,2,1,2,2]` is another equality point.

---

## 2. Extensions: per-message decompositions and POVM/PSD effects

### 2.1 PSD effects with bounded norm (valid extension, proved)

**Lemma.** Let `X_0,...,X_6` be PSD operators on `C^d` with
`0≤X_b≤I_d` and `X_b X_{b+1}=0` cyclic. Then

```
Σ_b Tr X_b ≤ 3d.
```

**Proof.** Since `X_b,X_{b+1}≽0`, `X_b X_{b+1}=0` implies
`Tr(X_b X_{b+1})=Tr(X_b^{1/2}X_{b+1}X_b^{1/2})=0`, hence
`ran X_b ⊥ ran X_{b+1}`. Let `Q_b` be the orthogonal projection onto
`ran X_b`; then `Q_b Q_{b+1}=0`. By §1, `Σ_b rank X_b = Σ_b rank Q_b ≤ 3d`.
Because `0≤X_b≤I_d`, all eigenvalues of `X_b` lie in `[0,1]`, hence
`Tr X_b ≤ rank X_b`. Summing gives `Σ Tr X_b ≤ 3d`. ∎

This strictly extends the projection case to arbitrary PSD effects on the
cyclic 7-tuple (not necessarily idempotent) **when each effect is bounded by
`I`**. The bound `≤I` is essential: without it, `X_0=X_2=X_4=cI_d` and others
zero has adjacent products zero and `Σ Tr X_b=3cd→∞`. (This shows the naive
"projection to PSD" extension is false without normalization.)

*Per-message orthogonal decompositions (strip graph).* Let `G_m` have vertices
`(i,b)`, `i=1..m`, `b∈Z7`, with edges inside each message (`b≠b'`) and between
different messages when `|b-b'|_7≤1`. A family of projections `P_i^b` with
same-message pairwise orthogonal (`P_i^b P_i^{b'}=0`) and cross-message strip
orthogonality is exactly a projective packing of `G_m`, with value
`(1/d)Σ_{i,b} rank P_i^b`. The inertia theorem applies to `G_m` for any
weighted adjacency matrix, but the resulting bound is not `3d`: standard
adjacency inertia gives only `35d` at `m=11`, and the Lovász theta of `G_m`
computed in `scripts/strip_graph_theta.py` is

```
θ(G_m) = m  (m=1,2,3);    θ(G_4)=3.3176672338, ..., θ(G_11)=3.3176672345,
```

matching `θ(C7)=7cos(π/7)/(1+cos(π/7))=3.3176672074`. Thus `α_p(G_m)≤θ(G_m)`
only yields a `3.3177d` bound for `m≥4`, not `3d`. We did not prove
`α_p(G_m)≤3` nor find a projective packing with value `>3`; the
orthogonal-decomposition strip subproblem is open. (For `m=3`, the covariant
construction with three cyclically shifted orthonormal bases attains `3d`.)

*General POVM effects.* For a genuine protocol with uniform `H=I_d/d`, the
R2-B inequality (prior w07) gives
`Tr V_{P_a} ≤ (1/d)Σ_i dim V_i`, where `V_i=Σ_b ran S_i^b`. The ranges
`R_i^b=ran S_i^b` satisfy cross-message/adjacent-column orthogonality, but
within a message they need not be orthogonal and `S_i^b` are not projections;
the projection theorem does not directly apply. No general-PSD reduction to
the projection theorem is proved.

---

## 3. Operator bound `Σ_b P_b ≤ 3I`: false; exact rational witnesses

### 3.1 Primary exact rational counterexample (`d=7`)

Let `U` be the cyclic right shift on `Q^7`, `(Ux)_k=x_{(k-1) mod 7}`, and

```
w = (4, 15, -5, 15, 0, 5, 10).
```

Then `Q(w):=Σ_k w_k w_{k-1}=0` (equivalently `wᵀUw=0`), `Σw_k=44`, `‖w‖²=616`.
Set `P=|w⟩⟨w|/616` and `P_b=U^b P U^{-b}`, `b=0..6`. `scripts/operator_counterexample_r2.py`
verifies with exact `Fraction` arithmetic:

* each `P_b` is Hermitian idempotent (rank 1), and `P_b P_{b+1}=0` for all `b`;
* `Σ_b rank P_b = 7 ≤ 21 = 3d` (so the rank theorem is not contradicted);
* `S:=Σ_b P_b` also satisfies the **exact eigenvector identity**
  `S·1 = (22/7)·1`, hence `⟨e,Se⟩=22/7>3` for `e=1/√7`;
* exact characteristic polynomial `det(xI-S)` was interpolated over `Q` and
  divided exactly by `x-22/7` with remainder `0`; its largest root is `22/7`
  (float eigenvalues: `0.06059` ×2, `0.10876` ×2, `1.75922` ×2, `22/7`).
* trace is `7 ≤ 21`.

Thus `Σ_b P_b` is not `≤ 3I_7`; direct-summing with zeros gives the same
failure in every `d≥8` (and `d≥4` by padding the `d=3` witness below). In
particular the operator bound is **false for `d≥4`**.

A small rational scan from the quadric parametrization found further exact
integer witnesses, e.g. `w=(0,-3,1,-2,-1,-1,-2)` gives
`(Σw)²/‖w‖²=64/20=16/5=3.2>3` (see JSON `rational_scan_other_witnesses`).

### 3.2 Minimal `d=3` algebraic witness (`θ(C7)` eigenvalue)

Over `K=Q(ζ_7,√(2c))`, `c=cos(π/7)`: `U=diag(1,ζ^3,ζ^4)` on `C^3`,
`w=(√(2c),1,1)`, so `w^*w=2(1+c)` and `w^*Uw=2c+ζ^3+ζ^4=0`. Then
`P_b=U^b|w⟩⟨w|U^{-b}/‖w‖²` are rank-1 projections with adjacent products
zero, and in the `U` eigenbasis
`Σ_b P_b = diag(7c/(1+c), 7/(2(1+c)), 7/(2(1+c)))`; top eigenvalue
`θ(C7)=7c/(1+c)=3.3176672074>3` (exact since `π/7<π/6 ⇒ c>√3/2>3/4`).
Numerical cross-check in the script matches to `1e-15`.

---

## 4. Counterexample search for the general strip inequality (`d=4..7`)

The general strip-local PSD problem (prior w08): `X_i^b≽0` (`i=1..m=11`,
`b∈Z7`), `Σ_b X_i^b≤I_d`, `X_i^b X_j^{b'}=0` for `i≠j`, `|b-b'|_7≤1`;
maximize `T=(1/d)Σ_{i,b}Tr X_i^b`. `T>3` would falsify the Gap strip-local
relaxation.

1. **w19's `R^4` subspace family analysed as PSD effects.** w19's 14 lines
   satisfy cross-message/adjacent-column orthogonality to `~1e-15`, with
   within-message line angles `|c| = 1, .5691, .7686, .0608, .6883, .9014, .1180`.
   For one message with two rank-1 line ranges at angle `c`, the largest
   `Tr(X_1+X_2)` with `X_k≽0` supported on the lines and `X_1+X_2≤I_4` is
   `2/(1+|c|)` (balanced scalings; one-line option gives `1`). Summing per
   message gives `Σ_i max Tr B_i = 9.316058`, hence
   **`T_w19 = 9.316058/4 = 2.329015 < 3`**. The R2-B bound is
   `13/4 = 3.25`, not attained by actual effects. So w19's family does
   **not** give a strip-local PSD counterexample.
2. **Orthogonal-decomposition projection search (`strip_line_search.py`).**
   For `d=4,5,6,7` (`N=3d+1=13,16,19,22` lines on `G_m`, `m∈{6,7,8,9,11}`,
   complex lines, Riemannian gradient on orthogonality defect, 60 s budget)
   no feasible family was found; smallest losses `0.344, 0.334, 0.330, 0.332`
   (positive local minima — **not** a proof). This is consistent with
   `θ(G_m)=θ(C7)<3.318` but leaves `α_p(G_m)≤3` open.
3. **General complex PSD-effect penalized search (`strip_psd_effects_r2.py`).**
   `X_i^b=V_i^b V_i^{b†}` for `d=4,5,6`, `m=11`, two seeds each. Optimizer
   reaches large `T` only with orthogonality residuals `0.05–0.11` (e.g.
   `d=4`: `T=4.71–4.87` with `orth_max≈0.053–0.057`; `d=5`: `T≈5.78–5.98`
   with `orth≈0.059–0.097`; `d=6`: `T≈6.65–6.93` with `orth≈0.054–0.107`).
   No feasible `T>3` point found; positive residuals are far above machine
   tolerance, so these are **not counterexamples**.
4. **Seeding from our `d=7` operator witness.** The witness `P_b` has
   `Σ_b rank P_b=7= d`, so as a one-effect-per-column strip configuration its
   objective is `T=7/7=1`, and in general the failure of `ΣP_b≤3I` is about
   `λmax`, not trace; it therefore gives no direct `T>3` PSD-effect seed.
   (Indeed `Σ_b Tr P_b=7≤21`.) No exact algebraic counterexample to
   `Tr V_P≤3` was found at `d=4..7`; status open.

---

## 5. Effect on uniform-H reductions

* **w19's subspace counterexample.** It refutes the R2-B **all-subspace
  sufficient lemma** `Σ_i dim V_i≤3d` (d=4, 13>12) and therefore closes that
  particular proof path. It does **not** invalidate the valid R2-B inequality
  `Tr V_P≤(1/d)Σ_i dim V_i` itself, does not produce PSD effects with `T>3`
  (actual best `T≈2.329`), and does not contradict the cyclic rank theorem:
  w19's multi-message cross-orthogonal ranges are not a single 7-tuple
  `V_b⊥V_{b+1}` (the inertia theorem applies to projective packings of `C7`,
  not to the larger multi-message graph `G_m`). The general uniform-H strip
  inequality remains open.
* **Our `Σ_b P_b>3I` witness.** It does **not** invalidate the rank-based
  uniform-H reduction: R2-B uses only ranks/traces (`Tr B_i≤rank(B_i)/d≤dim V_i/d`),
  not the operator inequality `ΣP_b≤3I`. The witness shows only that the
  stronger operator-order statement `ΣP_b≤3I` is false; its trace
  `7≤21=3d` and rank bound hold. For the one-projection-per-column uniform-H
  ansatz, the rank theorem still gives `Tr V_P≤3`.

---

## 6. Files and reproducibility

Directory `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w20/`:

| file | content |
| :--- | :--- |
| `scripts/rank_theorem_r2.py` → `outputs/rank_theorem_r2.json` | exact rational congruence inertia `(3,0,4)`, charpoly check, tensor inertia `d=1..3`, equality construction |
| `scripts/operator_counterexample_r2.py` → `outputs/operator_counterexample_r2.json` | exact `Fraction` verification of `d=7` witness, exact charpoly of `S`, `d=3` theta witness, small rational scan |
| `scripts/strip_graph_theta.py` → `outputs/strip_graph_theta.json` | CLARABEL `θ(G_m)`, `m=1..8,11` |
| `scripts/strip_line_search.py` → `outputs/strip_line_search.json` | complex line search for orthogonal-decomposition packings `d=4..7` |
| `scripts/strip_psd_effects_r2.py` → `outputs/strip_psd_effects_r2.json`, `.log` | w19 PSD-effect analysis + general PSD penalized search `d=4,5,6` |
| `PROJECTION_REPORT_R2.md`, `README.md`, `submission.json` | report, readme, claim ledger |

Environment: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
No git, no installs, no protected paths; no `__pycache__`/`.pyc`/binaries.
