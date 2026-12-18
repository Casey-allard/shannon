# Wedge C — Cycle 1: Outside-the-Box UB Invention Beyond Walls 1–31

**Author:** `@alien-ub-inventor` (+ helper `@svc-rate`) · **Stage 19, Cycle 1** · all probes in `research/02_discovery_stages/stage19/probes/` (`wc_*.py`, logs `wc_*.log`, `<60 s` CPU each, zero GPU, zero `/tmp`)
**Sources read:** `CORE_THEORY_MAP.md`, `DEAD_ENDS_REGISTRY.md`, `STAGE18_DOSSIER.md`, cycle26/28 scoreboards, and the four OpenAI preprints. The PDFs were missing from the local mirror, so I fetched them from the public `openai/math` GitHub repo, extracted the text to `probes/refs_c/*.txt`, and deleted the PDFs. No binaries are kept.

**Direct-hit sentence:** If everything here succeeded, it would give an exponential-rate lower bound on `chi(C_7^{⊠d})` above `7/vartheta(C_7) = 2.109916`. By the bridge in Section 2 that is exactly a proof that `Theta(C_7) < vartheta(C_7)`.

---

## 0. Executive verdict (plain English)

| Item | Verdict | Load-bearing evidence |
|---|---|---|
| T1 Direct `Phi_Box` kill-switch | **RETIRE** | Exact symmetric (Cayley) MILP: `C_7^2 → 12` (worse than the certified 10, so symmetry loses); `C_7^3`: best found 60, proven LB 30, nowhere near 35. Separately, the natural product lift **cannot iterate** (§1.2). |
| F158 (plane not 5-colorable) | **One real transfer:** the VT bridge `lim chi(G^{⊠d})^{1/d} = |V|/Theta(G)` (§2.1). Its averaging/Haar-rigidity half is a Delsarte twin (Wall 1/6). | §2 |
| Topological chi route (`Z_2` Box, `Z_7`/`D_7` Fadell–Husseini on `Hom(C_7,·)`) | **Capped by a new lemma ("obtuse-sphere ceiling")** at `|V(T)|·svc(H_d)+O(1)`. Invariant `svc(C_7^{⊠d}) = 2, 4, 8` for `d=1..3`, so at `d=3` the Box bound is `≤ 9 < 2.11^3`. **But** `16 ≤ k_4 ≤ 22` (certified) and `k_5 ≤ 68`, with a fitted rate of ≈2.17–2.3 `> 2.11`. **Wall 32 is NOT established.** Topology stays open, contingent on the non-invariant `svc` rate. | §3, §7 |
| F177 (coboundary expanders) | **Retire as a UB engine.** One useful lemma: odd-order transfer means `Z_7` indices must use `F_7` coefficients (`F_2`-Borel cohomology of `BZ_7` is trivial). | §4 |
| F302 (radius of comparison = mdim/2) | **Retire.** Its product-power compression amplifies *existence* (a lower bound on a rate). It is structurally a sparse-support / type-class argument (Walls 11/14). | §4 |
| F354 (isoperimetry of the cubic 3-torus) | **Retire.** Discrete isoperimetry on `T_7^d` reduces to Hoffman/Cheeger, i.e. spectral (Walls 1/6). The continuous cube-packing family `Theta(L)` periodic-lift inequality is checked to be useless (`vartheta(C_{7m})/m → 3.5`). | §4 |
| Claw-free/regular Viennot `P_4` | **DEAD at the `C_5` gate.** `P_n(G) ≥ |V(G)|` and `P_n(empty_m) = m`, so every monotone normalisation gives `≥ 5 > sqrt5` on `C_5`, while root normalisation is unsound. | §5 |

---

## 1. Task 1 — Surgical kill-switch on direct `Phi_Box` (≈15% effort)

### 1.1 Exact translation-invariant (symmetry-guided) MILP — `wc_phibox_cayley_milp.py`, `wc_phibox_c73_cosetcuts.py`
- **Search space:** Gram `M_{xy}=f(x−y)` with `f=Σ_{s∈S} c_s cos(2π s·z/n)` and `c≥0`. The real rank is `[0∈S] + 2·#pairs`. The MILP is exact over all supports, with `f ≤ −10^{-3}` on every non-adjacent `z`.
- **Results:**

| Graph | Invariant optimum `k_inv` | `Phi_Box ≤` | Reference |
|---|---|---|---|
| `C_5^2` | 6 (optimal) | 7 | certified `Phi_Box(C_5^2)=7` ✓ calibration |
| `C_7^2` | **12** (optimal) | 13 | certified non-invariant **11**, so invariance is lossy |
| `C_5^3` | 20 (optimal) | 21 | `alpha=10`, `sqrt5^3=11.18` |
| `C_7^3` | best 60–62, **proven LB 30** (with exact coset-hitting cuts) | ≤ 61 | target `≤ 35` |

- **Coset-cut lemma (new, exact):** Suppose a coset `a+L` of a subgroup `L` lies in the non-edge set `N`. Then `Σ_{z∈a+L} f(z) = |L| Σ_{s∈S∩L^⊥} c_s cos(2π s·a/7) < 0`, so `S` must hit `{s∈L^⊥ : s·a≢0}`. For `C_7^3` there are 421 such cuts; on their own they give a hitting-set LB of 26.

### 1.2 Structural reason the direct route cannot reach an asymptotic UB
`Phi_Box(G^d)` is not `⊠`-submultiplicative, so a finite-`d` beat (even `≤36` at `d=3`) gives no bound on `Theta`. The natural Schur-homogenisation lift works as follows. Take `â=(s a, t)` and `b̂=(s' b, t')`, tensor them, and project out `e_t⊗e_t'`. This has rank `(r_G+1)(r_H+1)−1`, and its kernel is
`F(c_1,c_2) = (c_1+ρ)(c_2+ρ') − ρρ'`, with `ρ=t²/s²`.
- It is a strict colouring of `\overline{G⊠H}` only if every non-adjacent cosine of each factor lies in a narrow band `[−ρ, −γ]`, with `ρ < γ(1+ρ')`.
- Its output cosines spread over `[−ρρ', −ε]`, so the band condition fails at the next level.

**No iteration is possible, so RETIRE direct `Phi_Box` permanently.**

---

## 2. F158 — *The Euclidean plane is not five-colorable* → mechanisms

### 2.0 What the paper actually does
1. **Transfer.** It restricts an arbitrary colouring to the countable algebraic plane `E=F(i)` and averages over translations and algebraic rotations `K` (amenable). It then splits label indicators spectrally on the compact dual `D = Ê`. *Rigidity:* any `K`-invariant law with `ν(C)=0` (no continuous characters) is Haar, so the "wild" part has zero correlation at every non-zero algebraic translation. Projecting onto the continuous-character factor gives a weak measurable colouring.
2. **Obstruction.** Weak-* angular "palettes" have at most 2 labels almost everywhere. Smoothed and thresholded, they define a map into the 1-skeleton of `K_5`. A planar cover/loop argument forces a label cycle of length 3, 4 or 5. Connected continua `K_j` with exclusion regions `Δ(K_j)` then kill each case (Moser spindle for length 3, parity for 4, six-step words for 5).

### 2.1 The one genuine transfer: the VT integrality-free bridge
For vertex-transitive `G`: `chi_f(G^{⊠d}) = n^d/alpha(G^{⊠d}) ≤ chi(G^{⊠d}) ≤ chi_f(G^{⊠d})(1+ln alpha(G^{⊠d}))`. Hence
$$\lim_d \chi(G^{\boxtimes d})^{1/d} = |V(G)|/\Theta(G),\qquad \Theta(C_7)<\vartheta(C_7)\iff \chi(C_7^{\boxtimes d})\ge(2.109916+\varepsilon)^d \text{ i.o.}$$
- **Consequence 1:** integer-valued chromatic lower bounds (topological, F158-style palettes/continua, algebraic) are **fully admissible** at exponential scale. `Thm 3B.1` restricts `⊠`-regularised integer *bases*; it does not apply here.
- **Gates:** `C_5` is automatically sound (`chi`-rate `= sqrt5`). `W32.3` does not apply because no submultiplicative functional is claimed. It is consistent anyway: the `C_7^c` `chi`-rate `= 7/Theta(C_7^c) ≤ 3.437`. The route is non-conic, so Wall 15 does not apply. It is asymptotic by construction (Wall 30 `d≥15`).
- **Consequence 2 (honest cost):** for VT graphs, `chi` and `chi_f` differ only by a `poly(d)` factor. Any integral method at rate `r` therefore *implicitly* proves `alpha ≤ (7/r)^d·poly(d)`. Integrality is admissible but not free power.

### 2.2 The F158 palette/continuum engine on `C_7^{⊠d}`
The F158 engine needs a **continuum** with the forbidden relation of measure zero (unit distance), plus simple-connectedness of `R^2` to force label cycles. For `C_7^{⊠d}` the continuum model is `T_7^d` with the **open** `L∞` relation (`alpha_open-2 = alpha`). There:
- every positive-measure set contains forbidden pairs, so weak measurable colourings are vacuous;
- the space is a torus (`π_1 = Z^d`), which is exactly where the planar loop argument breaks.

We confirmed this combinatorially: the neighbourhood complex `N(C_n^{⊠2})` has reduced `F_2` Betti numbers `(0, 2, 52/100, 1, 0)` (`wc_nbhd_complex_homology.py`). Its `H_1 = F_2^2` is the torus, so the Lovász connectivity bound is only 3, against `chi(C_7^{⊠2}) ≥ 49/10 → ≥ 5`. **The F158 loop mechanism has no foothold on a torus.**

---

## 3. Task 3 — Non-`Z_2` equivariant topology (`Z_7`/`D_7` Fadell–Husseini) and the obtuse-sphere ceiling

### 3.1 New lemma (Obtuse-Sphere Ceiling, proof complete)
Let `H` have a strict vector colouring `v: V(H) → R^k \ 0` (`<v_x,v_y> < 0` on edges), and let `T` be any test graph. Define the map `Hom(T,H) → X_k(T) := {(u_t) ∈ (R^k\0)^{V(T)} : <u_t,u_{t'}><0 ∀ tt'∈E(T)}` cell-wise by `u_t = Σ_{v∈η(t)} λ_{t,v} v_v`.
- *Why it is well defined:* all pairs in `η(t)×η(t')` are distinct and adjacent, so `<u_t,u_{t'}> < 0`, which forces `u_t ≠ 0`.
- It is `Aut(T)`-equivariant.
- For `T=C_7` the `Z_7` action is free on both sides: a fixed point needs `<u,u> < 0`, or `η(t)×η(t) ⊂ E`.
- `X_k(T)` is a free `Z_7`-manifold of dimension `k|V(T)|`. Obstruction theory gives an equivariant map `X_k(C_7) → Hom(C_7, K_M)` once `7k ≤ M−3`, because `Hom(C_7,K_M)` is `(M−4)`-connected (Čukić–Kozlov: `Hom(G,K_n)` is `(n−Δ(G)−2)`-connected). By monotonicity, any index or connectivity argument (Babson–Kozlov type) then certifies at most `chi ≥ M`.

**Therefore every `Hom(T,·)` equivariant-index chromatic bound, including the `Z_7`/`D_7` Fadell–Husseini ideal-valued index (with the required `F_7` coefficients, §4), satisfies `τ_T(H) ≤ |V(T)|·svc(H) + O(1)`.** `Z_7` escapes the antipodal `Z_2` collapse by at most the constant factor `|V(T)| = 7`. It can never change the exponential rate.

### 3.2 `svc(C_7^{⊠d})` is pinned at the clique number for `d ≤ 3` — `wc_box_index_ub_milp.py`
Exact translation-invariant MILP (edges negative):

| `d` | `k_inv(C_7^{⊠d})` | support | clique LB `2^d−1` | needed rate `2.1099^d` |
|---|---|---|---|---|
| 1 | **2** | `{3}` | 1 | 2.11 |
| 2 | **4** (optimal) | `{(1,3),(3,1)}` | 3 | 4.45 |
| 3 | **8** (optimal) | `{(1,1,4),(1,4,1),(2,4,5),(3,0,1)}` | 7 | **9.39** |

These are independently re-verified in `wc_svc_verify.py`: an explicit Gram construction, all `7^d·(3^d−1)` ordered edge pairs, max inner product `−1.000` after LP scaling. Hence `ind(Box(C_7^{⊠3}))+2 ≤ 9 < 9.39 < 11 ≤ chi(C_7^{⊠3})`. **Box topology of `C_7^{⊠d}` sees only `omega = 2^d`.** For comparison, the umbrella tensor gives `3^d−1` for all `d` (rate 3). Orthogonal-representation lifts cannot go below `vartheta(\overline{H_d}) = 2.1099^d`, so a sub-`2.11` rate needs genuinely sign-type constructions.
- *Calibration:* `C_5^{⊠2}: 4`, `C_5^{⊠3}: 10`.
- *Search notes:* symmetric (`S_d`-orbit) supports fail at `d=3,4` (`wc_svc_symmetric_search.py`). Reweighted-`ℓ1` is weak (`d=4: 48`, `d=5: 122`, `wc_svc_reweighted_l1.py`). Plain MILP at `d=4`: 28 in 50 s (not optimal).

### 3.3 Status and kill-switch
- **If `lim svc(C_7^{⊠d})^{1/d} < 2.109916`:** then by §3.1 **every equivariant-topology chi route is dead**. That would be a proposed **Wall 32 (Equivariant-Topology chi-Collapse)**.
- **If the rate is `≥ 2.11`:** topology survives only as a cap-free possibility. Even then, a positive result needs index lower bounds of exponential size, which no known test graph provides.

**Update (§7):** the invariant data `k_4 ∈ [16,22]` and `k_5 ≤ 68` point to an invariant rate `> 2.11`. Only a non-invariant construction could still trigger Wall 32.

---

## 4. F177 / F302 / F354 — mechanism extraction and adaptation verdicts

**F177 (bounded-degree `F_2` coboundary expanders, all `d≥3`).**
- *Mechanism:* coset complexes of `U ≤ SL_{2d+1}(F_q[t])` (opposite-chamber subcomplex of an affine twin building), plus Kac–Moody–Steinberg cosystolic expansion, plus pro-stability (Morrow/Iwasa). **Odd-order transfer** makes `F_2`-homology vanish on the congruence quotients.
- *Adaptation tried:* coboundary expansion / topological overlap of `Cl(H_d)` or `Ind(H_d)` as an `alpha`-certificate. **It fails:**
  1. `N(H_d)` carries `H_1 = F_2^d` (torus), so it is not a coboundary expander.
  2. Overlap theorems count faces through a point; they are not bounds on maximum face size.
  3. Cheeger-type constants are ≤ spectral, which is Wall 1/6.
- *Kept:* the **odd-order transfer lemma** itself. `H^*(X/Z_7;F_2) = H^*(X;F_2)^{Z_7}`, so `Z_7` Fadell–Husseini indices over `F_2` are vacuous and must use `F_7[x,y]/(x^2)`. This feeds the §3.1 cap.

**F302 (Phillips–Toms: `rc = mdim/2`).**
- *Mechanism:* the orbit-block nerve dimension rate. The cover is coloured, colour packets are turned into cube "slots", and **boundary-preserving compression in large product powers** (an `MU`-cobordism nilpotence of a Chern-class obstruction) pushes a positive fraction `(a/8)` of slots to the boundary. The packet ratio `p/(2p+2) → 1/2` produces the constant ½.
- *Adaptation tried:* a "topological capacity" as the rate of nerve dimension in `⊠`-powers of the confusability structure.
- *Verdict:* the compression theorem amplifies **existence** (smaller covers), i.e. it lower-bounds a rate. A UB on `Theta` needs the opposite direction (a non-vanishing obstruction in powers). The positive-fraction-of-slots principle is structurally the sparse-support/type-class mechanism already covered by Walls 11/14. **Retire.**

**F354 (isoperimetric profile of the cubic flat 3-torus).**
- *Mechanism:* the ball → tube → slab phases, settled at `4π/81` and `1/π` by nested planar sections, a corner calibration, Jensen, and a section flux identity.
- *Adaptation tried (`T_7^d`):* `alpha(C_7^d)` = maximum number of disjoint unit cubes in `(R/3.5Z)^d`.
  1. Vertex/edge isoperimetry of `T_7^d` does not see independence beyond Hoffman/Cheeger, which is spectral (Wall 1/6).
  2. Nested sections give only `density_d ≤ density_k` (constant, not exponential).
  3. The continuous family `Theta(L)` obeys the exact periodic lift `Theta(mL) ≥ mTheta(L)`, so `Theta(C_7) ≤ Theta(C_{7m})/m`. But `vartheta(C_{7m})/m → 3.5`, so this is useless.
- The ball/tube/slab ⇔ point/line/slab defect dictionary belongs on the LB side (Wall 31C dislocations). **Retire on the UB side.**

---

## 5. Claw-free / regular Viennot `P_4` → `W32.3` check — `wc_viennot_gate.py`
`P_n(G) = [p^n]\, p Z_G'(-p)/Z_G(-p)`. Exact values:
- `P_{1..6}(C_5) = 5, 15, 50, 175, 625, 2250`
- `C_7: 7, 21, 70, 245, 882, 3234`
- `C_7^c: 7, 35, 196, 1127, 6517, 37730`
- `empty_m: m` for all `n`

**No-go.** Soundness on empty graphs forces any normalisation `F` to satisfy `F(m) ≥ m`. Also `P_n(G) ≥ |V(G)|` (stacked single-vertex pyramids). So every monotone `F` has `F(P_4(C_5)) ≥ 5 > sqrt5`, which **fails the `C_5` gate**. The root normalisation `P_n^{1/n}` is unsound (`5^{1/4} = 1.495 < 5 = alpha(empty_5)`). Stage 18 already showed the complement version `1/p_1(\bar G)` is supermultiplicative. **Viennot `P_4` is closed as a `Door C2'` UB.**

---

## 6. Open item (helper `@svc-rate`) and Cycle-2 hooks
- **Open lemma (load-bearing for Wall 32):** the non-invariant rate `lim svc(C_7^{⊠d})^{1/d} < 2.109916`. The invariant rate appears to be `> 2.11` (§7), so a non-invariant construction is needed.
- **Cycle-2 fusion hooks:**
  - **Wedge B (`COP(0.75)`):** the coset-cut lemma (§1.1) is a non-conic, exact, sign-pattern constraint on Fourier supports. It applies verbatim to `p^T L_α p` minimisers with crystalline support (a coset of `L` inside the zero set forces mass in `L^⊥`).
  - **VT bridge (§2.1):** this reframes `Door C1''` as a chromatic statement, `chi(C_7^{⊠d})` rate `> 2.11`.

## 7. Helper result (`@svc-rate`)
`research/02_discovery_stages/stage19/probes/svc_rate/SUMMARY.md` (+ `verify_cert.py`, re-run by me: all certificates OK).
- **Invariant values:** `k_4 ∈ [16, 22]`. The 22 is certified: rationalised `c`, `max_E f = −0.00763`. Local search fails at 16/18/20. `k_5 ≤ 68`, and search fails for all `m ∈ [20, 34]`; a rate `< 2.11` would need `k_5 ≤ 41`. So `(k_d+1)^{1/d} = 3, 2.236, 2.080, ≤2.19, ≤2.33`. The `d=3` dip below `2.11` looks like a finite-size artifact.
- **Structure:**
  1. *Exact reformulation:* `k_d` is the least number of product-character atoms `⊗_i(1,ω^{s_i})` whose positive combination is an obtuse Gram matrix on the cube `{0,1}^d`.
  2. *Products need flatness:* umbrella products need `r_a + r_b ≳ 1`, where `r = ε/M`. Optimal colourings have `r = 1, .154, .0177, .0117`. The full product-support LP is infeasible for 2×2, 3×2 and 3×3. Exactly flat colourings are `(k+1)`-submultiplicative, but the flat minima are `2, 6, ≤18` (rate ≈ 2.65).
  3. *Parity construction:* `Π cos(2πℓ_i·z/7)` gives `r(d) = 1, 2, 4, ≥6`.
- **Non-invariant `svc`:** 4 at `d=2`, ≤ 8 at `d=3`; numerics are uninformative at `d=4`.
- **Verdict:** the obtuse-sphere ceiling stands as a lemma, but invariant colourings do **not** kill equivariant topology. The kill-switch is now precise: the non-invariant rate `lim svc(C_7^{⊠d})^{1/d}` versus `2.109916`. Note also that a *lower* bound `svc ≥ c^d` with `c > 2.11` would **not** revive topology by itself. It removes the cap but supplies no index lower bound.
