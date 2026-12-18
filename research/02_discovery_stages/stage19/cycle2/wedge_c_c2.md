# Wedge C — Cycle 2: Settling the `svc` kill-switch, coset-cut fusion, and the Sign-Pattern Iteration Wall

**Author:** `@alien-ub-inventor` · **Stage 19, Cycle 2** · probes `research/02_discovery_stages/stage19/probes/wc_c2_*.py` (+ logs), CPU only, each run `<60 s`, zero GPU, zero `/tmp`.
**Inputs:** `[c1-audit]` #364, my C1 memo, Wedge B C1 (`wedge_b_c1.md`), helper data `probes/svc_rate/`.

**Direct-hit sentence:** This cycle decides whether any **sign-pattern** functional (`svc`, `Phi_Box`, strict vector colourings, and their products) can ever bound `Theta(C_7)` below `vartheta`. It also decides whether equivariant topology is capped. A positive answer to either would be a UB mechanism; a negative answer closes Door `C2'` for this whole family.

---

## 0. Verdict table

| Task | Result | Status |
|---|---|---|
| T1 non-invariant `svc(C_7^{⊠d})` rate | Breaking invariance gives **no improvement**. `d=3`: no rank-7 colouring found (block ansatz and seeded full-coordinate descent). `d=4`: none below the certified invariant 22 (tested 20, 19, 17). Upper bounds `svc ≤ 8, 22, 68` and the general bound `svc ≤ chi−1` place the rate in `[2, 7/Theta]`. | **Open, leaning `≥ 2.11`.** Wall-32 via `svc` is not triggered, and topology is neither killed nor revived (no index lower bounds exist). |
| T1′ the real closure | **Sign-Pattern Iteration Wall (Thms C2.1–C2.4):** every `⊠`-iterable sign-pattern construction is `≥ vartheta`; non-iterable ones (`svc`, `Phi_Box`) bound only a single `d` and say nothing about `Theta`. Toy test on the certified Stage-18 `49×10` colouring: band ratio `0.022`, and the best lift violates `1,254,768 / 5,570,320` pairs of `C_7^4`. | **Proposed Wall 32** (proofs complete for the stated scope) |
| T2 coset-cut × Wedge B `COP(0.75)` | Every coset identity is a linear consequence of `g = p⋆p ≥ 0`, `ĝ = |p̂|² ≥ 0` (Delsarte LP), which already equals `vartheta`. The "hitting" strengthening only bites for **support-size** objectives, which COP is not. | **Fusion negative** (Wall 1/15 twin). This is proved below. |
| T3 fresh mechanism | Not triggered: `svc` did not seal. §4 records the one escape the wall leaves open, as a falsifiable target with its toy test. | Proposal only |

---

## 1. T1 — Non-invariant `svc(C_7^{⊠d})` (Wall-32 kill-switch)

Recall: `svc(H)` is the least `k` with nonzero `v_x ∈ R^k` such that `<v_x,v_y> < 0` on every edge. The obtuse-sphere ceiling (C1 §3.1) gives every `Hom(T,·)`-index chi-bound `≤ |V(T)|·svc + O(1)`.

**1.1 Probes.**
- `wc_c2_svc_block_ansatz.py`: a partially-invariant ansatz (invariant in `d−1` coordinates, **free complex rank-1 blocks** in the last coordinate; strictly more general than Cayley). Random and annealed supports. Gradient checked (`3.6e-5`), and the code reproduces the `d=3` dimension-8 colouring when seeded with its support.
  - `d=3`, dim 7: not found (354 random supports + 78 annealed swaps).
  - `d=4`, dims 17 and 19: not found.
- `wc_c2_svc_truncate_descent.py`: seeded from the certified invariant colourings and truncated to rank `r`, then descended over **all** `7^d·r` coordinates (invariance broken freely).
  - `d=3`, `r=7`: residual 539, max edge inner product `+0.71`, **infeasible**.
  - `d=4`, `r=22`: sanity check feasible (`−1.000`).
  - `d=4`, `r=20`: residual `1.4e4`, **infeasible**.
- Helper data (`svc_rate/`): invariant `k_4 ∈ [16,22]` (22 certified), `k_5 ≤ 68`. Random-start L-BFGS at `d=4` fails even at dims 22–24, so non-invariant numerics carry no weight there.

**1.2 Structural sandwich (new, proved).** Colour classes mapped to simplex vertices give `svc(H) ≤ chi(H) − 1`. Hence
`2^d − 1 ≤ svc(C_7^{⊠d}) ≤ chi(C_7^{⊠d}) − 1`, so `lim svc^{1/d} ∈ [2, 7/Theta(C_7)] ⊂ [2, 2.148]`.

Consequences:
- Wall 32 via `svc` requires `svc` to be **exponentially smaller than `chi`**. We see compression only at `d=3` (8 against `chi ≥ 11`).
- Conversely, `svc` can never certify more than `chi` does. Topology survives the cap only if `Theta < vartheta` already holds. So the `svc` question **cannot by itself move the window in either direction**.
- **Verdict:** retire `svc` as a kill-switch. The decisive closure of the sign-pattern family is §2.

## 2. T1′ — Proposed Wall 32: Sign-Pattern Iteration Wall (proofs)

Setting: a *strict colouring of `\bar G`* consists of unit `v_x ∈ R^k` with `<v_x,v_y> < 0` for distinct non-adjacent `x,y`, and adjacent pairs free. Then `α(G) ≤ k+1`. This is the `Phi_Box`/`svc` family.

**Thm C2.1 (Flatness ⇒ Lovász).** If every non-adjacent cosine equals the same `−ε < 0` ("flat"), then `k+1 ≥ vartheta(G)`.
- *Proof.* Set `B = Gram + εJ`. It is PSD, has rank `≤ k+1`, and `B_xy = 0` on non-adjacent pairs. So `B` is the Gram matrix of an orthogonal representation of `G` (non-adjacent ⇒ orthogonal). Then `k+1 ≥ rank B ≥ ξ(\bar G) ≥ vartheta(G)`, using the standard chain `ω ≤ vartheta(\bar·) ≤ ξ ≤ chi`. ∎
- Flat colourings **are** `⊠`-closed with `(k+1)` multiplicative (homogenise with `ρ = ε`; then the product kernel is constant `−ε_Gε_H` on all non-adjacent pairs). So the flat functional is a sound, submultiplicative UB that is **never below `vartheta`**.

**Thm C2.2 (Compactness: near-flat ⇒ Lovász).** Suppose for every `δ>0` there is a dimension-`k` colouring whose non-adjacent cosines lie in `[−ε(1+δ), −ε]`. Then `k+1 ≥ vartheta(G)`.
- *Proof.* Pass to a limit (sphere and `ε∈(0,1]` are compact). If `ε* > 0`, the limit is flat, so Thm C2.1 applies. If `ε* = 0`, the limit is an orthogonal representation in `R^k`, so `k ≥ ξ(\bar G) ≥ vartheta(G)`. ∎
- *Non-Archimedean remark:* the same holds over `R((t))` (Tarski transfer plus standard part). Infinitesimal hierarchies of flatness do not escape.

**Thm C2.3 (Band amplification for bilinear Schur lifts).** Every degree-`(1,1)` Schur kernel with constant projection is, after scaling, `F(c_1,c_2) = (c_1+ρ)(c_2+ρ') − ρρ'`, with dimension `(k_G+1)(k_H+1)−1`.
- Validity forces the non-adjacent band `[−R,−g]` of each factor to satisfy `1 − g/R ≲ ρ/(1+ρ)`.
- The output band deviation is amplified by the factor `(1+ρ)/ρ ≥ 1/ε`.
- Iterating `m` times therefore needs base deviation `δ → 0`, and Thm C2.2 then gives rate `≥ vartheta`.
- *Toy test* (`wc_c2_band_amplification_toy.py`, on the certified Stage-18 `49×10` colouring of `\overline{C_7^2}`):
  - band `[−0.7415, −0.0163]`, ratio `0.022` (needed `> 0.57`);
  - best `ρ = 0.30` violates `1,254,768 / 5,570,320` non-adjacent pairs of `C_7^4`;
  - if the lift had worked it would have given `α(C_7^4) ≤ 121 < vartheta^4 = 121.15`.
- **The `d=2` beat `11 < vartheta^2` cannot be lifted.**

**Thm C2.4 (Recurrence no-go for phase-multiplicative schemes).** Suppose a scheme uses Hermitian (complex) or compact-group-valued Gram entries, multiplies them under `⊠`, and reads signs by `Re`. Then it fails at a finite level.
- *Proof.* The `d`-fold diagonal non-adjacent pair carries `h^d = r^d e^{idθ}`, and by Dirichlet recurrence `cos(dθ) > 0` for some `d`. Equivalently: a semigroup inside an open half-plane of a compact group is impossible. ∎

**Scope and remaining escape.** C2.1–C2.4 cover flat, near-flat, infinitesimally flat, bilinear-homogenised and unitary-phase constructions. They do **not** cover arbitrary PSD contraction maps `Q` on `(â⊗b̂)` beyond constant projection, or non-compact (e.g. nilpotent/unipotent) block algebras. Note also that any fixed-`d` construction is just a value of `svc(\overline{G^d})` and bounds nothing asymptotically. Combined with Stage-18 `Thms 3B.1, 4B.1–4B.3`, **Door `C2'` is closed for sign-pattern functionals** apart from the escape in §4.

## 3. T2 — Coset-cut × Wedge B `COP(0.75)` (fusion verdict: negative, proved)

Write `p^T L_α^{(d)} p = Σ_z w(z) g(z)`, where `g = p⋆p` (`g(z) = Σ_x p_x p_{x+z} ≥ 0`), `ĝ = |p̂|² ≥ 0`, `Σ_z g = 1`, and `w = w_α^{⊗d}` is supported on `{0,±1}^d`.

- **Every coset identity follows from the LP.** For any subgroup `L` and shift `a`: `Σ_{z∈a+L} g(z) = (|L|/7^d) Σ_{s∈L^⊥} |p̂(s)|² ω^{s·a}`. These are linear consequences of the Fourier pair `(g, ĝ)`. The relaxation `{g ≥ 0, ĝ ≥ 0, Σg = 1}` is the Delsarte LP for the Cayley structure, whose value is `vartheta^{-d}` for all `α ≥ u_1`. This matches Wedge B's DNN optimum `X* = (J + 2u_1C_3)/49`, which vanishes on edges.
- **No subgroup sits inside the objective's support.** `{0,±1}^d` contains no nontrivial subgroup of `Z_7^d`. So the coset sums that are not implied (cosets inside the non-edge set `N`, e.g. `L = <(1,2)>`) carry `g` mass that the objective does not price.
- **The hitting strengthening needs a support objective.** "`S` must hit `L^⊥`" is a combinatorial strengthening only when the objective counts support size (as in the `svc`/rank problem). COP's objective is mass-weighted.

**Conclusion:** the fusion reproduces `vartheta` exactly (Wall 1/15 twin). Wedge B's own diagnosis stands: any `Theta_COP(0.75) < vartheta` proof must price rank-1 edge mass `α^{d_H}`, which no LP in `(g, ĝ)` sees.

## 4. The single escape left by Wall 32 (falsifiable target, not yet a mechanism)

**Non-compact block sign colourings (NCBC).** These are block-matrix-valued Gram schemes `G_{(x,y),(x',y')} = Tr(A(x,x') Q B(y,y')^T)`, with `A, B` drawn from a **non-compact, non-normal** block algebra (unipotent/Heisenberg type), so that Thm C2.4's recurrence fails. `Q` is a general PSD contraction, which escapes the constant projection in C2.3.
- **Gate:** NCBC must reproduce `vartheta` (or `sqrt5`) on `C_5`. It must also not be flat in the sense of C2.1/C2.2 (otherwise `≥ vartheta`).
- **Toy kill-switch (`d=1→2`, cheap):** find 2×2 unipotent-block colourings of `\bar C_7` and `\bar C_5` whose product scheme is a strict colouring of `\overline{G^{⊠2}}` and **also iterates** to `\overline{G^{⊠4}}` with dimension `< vartheta^4 = 121.15` for `C_7`.
- **Prior:** it will fail. Every PSD Gram matrix is a real Gram matrix, so NCBC is still an `svc` of the product graph. Iterability needs a sign-preserving semigroup, and Thm C2.4's argument extends to any scheme whose normalised block entries stay in a compact set. Hence only **unbounded** (non-normalisable) blocks escape, and those must still be checked against Thm C2.2's compactness. I recommend **one** cheap `d=2→4` test in Cycle 3 before burying Door `C2'` entirely.

## 5. Files
- `probes/wc_c2_svc_block_ansatz.py` (+ `.log`, `wc_c2_svc_block_anneal.log`)
- `probes/wc_c2_svc_truncate_descent.py` (+ `.log`)
- `probes/wc_c2_band_amplification_toy.py` (+ `.log`)
- C1 artefacts: `cycle1/wedge_c_c1.md`, `probes/wc_*.py`, `probes/svc_rate/`
