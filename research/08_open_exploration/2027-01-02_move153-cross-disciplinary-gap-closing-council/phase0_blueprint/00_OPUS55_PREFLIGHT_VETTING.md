# Move 153 · Phase 0 · Chair 6 (`adversarial-repair`) — Preflight Vetting and Beat-0A Lemmas

_2027-01-02. Base HEAD `94fbbf814` (after Move 152). Campaign: `research/08_open_exploration/2027-01-02_move153-cross-disciplinary-gap-closing-council/`._

**Corridor:** `3.25885888404125 < Θ(C_7) ≤ ϑ(C_7) = 3.3176672073940954`. Lean: `3.258840066218353`. Both `Θ < ϑ` and `Θ = ϑ` are open.

**Tags.** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. This document makes no compute claims beyond the one sanity check listed in §6. Every other number is traced to its repo source.

## Verdict table

| Track | Verdict | One-line reason |
| :--- | :--- | :--- |
| **1A** `SyncNPA_2^{comm}(C_7^{⊠n})` | **SHARPEN** | The hierarchy is `⊠`-supermultiplicative (Move 152 Thm T3.2), so finite-`n` values only **lower**-bound the best bound the route can ever give (Lemma 1A.1). Run the `n = 2, 3` evaluations as a *ceiling test*. The proof direction needs an all-`n` dual. Its only concrete candidate is the Fourier product-form (quartet) dual of Lemma 1A.3. |
| **1B** `T₁`/`T₂` N-representability | **KILL** | **Theorem 1B.1 (proved).** The phase twirl reduces fermionic/Jordan–Wigner `DQG + T₁ + T₂` to its diagonal part. On that part every condition is a square of a degree-≤2, 0/1-valued polynomial, or `M_1 ⪰ 0`. All of these are implied by `Las_2`. On commuting variables the conditions are literally inside `Las_2`. On projections they sit inside `NPA_3^{tr}`, which is not a new primitive. |
| **2A** `H3` corner Step-4 probe on `C_7^{⊠2}` | **GO** (exact spec in Lemma 2A.2) | A single exact certificate `ζ^θ(g·T) < 11.006916` proves `Θ(C_7) < ϑ(C_7)` outright (Lemma 2A.1). No Beat-0A lemma excludes it. The live window is **`[10.620161, 11.006916)`**: the certified Ocean bound forces every fitting tensor to have `ζ^θ ≥ 10.620161` (Lemma 2A.3). |
| **2B** Hauptman–Karle quartets | **KILL as a separate primitive → REDIRECT into 1A** | The exact (non-statistical) content of quartet invariants is the translation-averaged 4-point function. That is `Las_2` on the Cayley graph `ℤ_7^n` (Lemma 2B.1). The cross-term "conditioning" is a random-atom probability estimate, not a valid inequality. The only usable form is the product-form dual ansatz of Lemma 1A.3. |
| **3A** Catalytic `G⊠A ≤ G⊠B` | **SHARPEN** | **Catalyst cancellation (Lemma 3A.1, proved).** A `ϑ`-tight catalytic relation contributes exactly the LP row `D(A) ≤ D(B)`, with `ϑ(A) = ϑ(B)`. The catalyst drops out. Search only pairs `(A, B)` that pass the Strassen filter (3A.2) and cut the current LP optimum `D*` (3A.3). |
| **3B** Exact `ℚ(u_1)` `J`-Leibniz on `G_43^{⊠2}` | **GO as a labelled diagnostic** | By Move 152 Lemma 2B it cannot move the Farkas LP by itself. It decides whether the Galois obstruction witness survives at `G_43^{⊠2}`. It needs exact facial reduction (Lemma 3B.1). |
| **4** Curved-space disclinations / Frank–Kasper | **Upper: KILL · Lower: REDIRECT** | Upper: every *local* defect tax vanishes on the `T_MDS` dilutions, whose rates tend to `Θ` (Lemma 4.1, a generalisation of Thm H6.2). The continuum "uncurving" is Universal Snapping (B188). Lower: a Frank–Kasper defect-corridor code is a B188 shear/gluing template. Pursue it only under B188's escape clause with exact size targets (Lemma 4.2). |
| **5A** Break the `372^{1/5}` ceiling | **REDIRECT** | The ceiling is the fractional box-cover number of a **fixed whole-block alphabet** (Lemma 5.1). It is **not binding**: Ocean sits `0.007836` below it (Lemma 5.2). Single-coordinate "wobble" breaks it trivially, to `3.5`, and gains nothing. The required first step is a cover LP for the proposed enlarged alphabet, together with a new decoding proof. |
| **5B** `hull = True` / non-stationary / deeper | **KILL as a gap-closing track** (allowed only as bookkeeping) | These steps are legal (Move 152 Audit A, M2–M3), but each moves the bound in the 11th–12th decimal. Move 152's float64 ablation gives `0.1338` vs `0.1272` margin at the same rate. |

---

## Track 1 — Upper: `SyncNPA_2^{comm}` on `C_7^{⊠n}`, plus `T₁`/`T₂` N-representability

**Prior art and broken assumption.**
- Prior work: `TRACIAL.md` (Move 100 S2: six-block root exactly `ϑ`, via a flat pair-kernel), Move 152 Track 3 (Gate 0(b) breaks that witness under coupled anchors; `Las_2`/`SyncNPA_2` are Haemers-blind on `G_27^{⊠3}` at `≥ 7.054`), and B38/B39 (PSD and positive-map collapse).
- 1A breaks the assumption that a **flat** pseudo-moment family stays feasible once anchor histories are coupled.
- 1B breaks nothing (Theorem 1B.1).

**Lemma 1A.1 (one-sidedness of finite evaluations; proved).**
- Let `σ(G) := lim_n SyncNPA_2^{comm}(G^{⊠n})^{1/n}`. Move 152 Thm T3.2 gives supermultiplicativity, so `σ(G) = sup_n (·)^{1/n}`.
- Every finite evaluation `L_n := SyncNPA_2^{comm}(C_7^{⊠n})` therefore gives `σ(C_7) ≥ L_n^{1/n}`.
- Consequence: **no finite computation can show `σ(C_7) < ϑ`.** Finite values measure the route's **ceiling of usefulness**, `ϑ − L_n^{1/n}`: the largest improvement this route can ever deliver.
- Complement duality does *not* constrain `σ`. Because `σ` is supermultiplicative, `σ(C_7)σ(C̄_7) ≤ σ(C_7⊠C̄_7)` gives no W32.3 paradox. That is why the route is live; the same fact makes it unprovable by finite data.

**Lemma 1A.2 (Beat-0A ceiling test; spec).**
- Compute `L_2` exactly on `C_7^{⊠2}`:
  - 49 vertices, so the `Las_2^{card}` moment matrix is `1 + 49 + 1176 = 1226` square;
  - per Prop T3.4, the non-trivial `S_k` blocks add `< 2·10^{-4}`;
  - `N > 500`, so run it on `wick`.
- Compute `L_3` on `C_7^{⊠3}`:
  - 343 vertices, symmetry `D_7 ≀ S_3` of order `14^3·6 = 16,464`;
  - this is smaller than the `G_27^{⊠3}` pipeline that Move 152 already ran (19,683 vertices).
- Report `ϑ − L_n^{1/n}` as the route's ceiling.
- Calibration: `Las_2(C_7) = 3 = α(C_7)` (Stage 38 D6 table; odd-hole inequalities have `N_+`-rank 1). So `L_1` carries no information, and `n ≥ 2` is the first informative level.

**Lemma 1A.3 (what an all-`n` proof must look like; proved as a reduction).**
- `C_7^{⊠n}` is a Cayley graph on `ℤ_7^n`. Averaging any `Las_2` feasible point over translations and `D_7 ≀ S_n` keeps feasibility and value.
- The optimum is therefore attained by a translation-invariant 4-point function `g_n(a, b, c)`. Its Fourier transform is indexed by quartets `h_1+h_2+h_3+h_4 = 0` (Lemma 2B.1).
- A **tensorising** dual is the only known mechanism that can give `L_n ≤ r^n` for all `n`. Concretely: a dual certificate whose Fourier multiplier is a product `∏_i μ(h_{1,i}, h_{2,i}, h_{3,i})` of a single-coordinate kernel `μ` on `ℤ_7^3`.
- Beat-0A test:
  - find `μ` with dual value `r < ϑ` at `n = 1` **and** check that dual feasibility survives tensoring at `n = 2, 3` (exact rational `μ`, interval eigenvalues);
  - if feasibility fails at `n = 2`, the product-form dual is dead and 1A has no proof mechanism.
- The Move 100 / Stage 38 precedent is the product Lovász dual, which tensorises because `ϑ`'s dual is a spectral (2-point) object. Whether any 4-point product kernel survives tensoring is **open** (`conjecture`, neither direction known).

**Theorem 1B.1 (`T₁`/`T₂` add nothing beyond `Las_2` for stable-set relaxations; proved).**
Setting: an `α(G)` relaxation over 2-RDM-type variables. The objective `Σ⟨n_i⟩`, the edge constraints `⟨n_i n_j⟩ = 0` and the trace constraints are diagonal. The constraints are `DQG + T₁ + T₂`, with fermionic CAR or Jordan–Wigner qubits.

1. *Twirl.*
   - The one-body phase unitaries `U_θ = exp(iΣθ_j n_j)` preserve every N-representability cone: `P, Q, G, T₁, T₂` are `U(N)`-covariant.
   - They also preserve the diagonal data.
   - Averaging over `θ ∈ T^N` maps any feasible point to a feasible point with the same value, and it kills every moment with a nonzero formal charge vector.
2. *Surviving blocks.* Write `x_i = ⟨n_i⟩` and `x_{ij} = ⟨n_i n_j⟩`.
   - **T₁.** Triples `A = a_i a_j a_k` with distinct charge are mutually orthogonal. Each gives `AA† + A†A = 1 − n_i − n_j − n_k + n_in_j + n_in_k + n_jn_k`, the triangle inequality.
   - **T₂.** Terms `a_i†a_ja_k` (`i ∉ {j, k}`) form `1×1` blocks equal to `n_i − n_in_j − n_in_k + n_jn_k`. The sector of charge `−θ_k` is `span{a_k, n_i a_k (i ≠ k)}`. On it, `(P a_k)(P a_k)† + (P a_k)†(P a_k) = P²` with `P = s + Σ_{i≠k} t_i n_i`. That is a bordered `M_1 ⪰ 0` on `V∖{k}`.
   - **G.** `[x_{ik}] ⪰ 0 ⊕ diag(x_i − x_{ij})`.
   - **P, Q.** `x_{ij} ≥ 0` and `1 − x_i − x_j + x_{ij} ≥ 0`.
3. *Containment in `Las_2`.* Each scalar condition is `E[p]` for a **degree-2 polynomial `p` that is 0/1-valued on `{0,1}^V`**. Hence `p ≡ p²` modulo `x_i² = x_i`, and `E[p] = E[p²] ≥ 0` is a `Las_2` certificate. The matrix conditions are principal submatrices of `M_1 ⊆ M_2`.
4. *Conclusion.* The value of the fermionic or qubit `DQG + T₁ + T₂` relaxation is **`≥ Las_2(G)`**: it is weaker. Move 152 measured the non-commutative analogue: `NPA_2^{tr}(G_27^{⊠2}) = 45.388 > Las_2 = 42.621`.
   - For non-commuting projections (`P_iP_j = 0` on edges), "`T`-type" conditions are positivity of combinations of length-≤3 words. They lie in `NPA_3^{tr}` (intermediate level), which is not a new primitive.
   - Computer check (§6): the Jordan–Wigner operator identities in item 2 hold exactly on 4 modes, and the cross-triple `T₁` term is purely off-diagonal (charge `θ_2 − θ_3`).

---

## Track 2 — Upper: the `H3` corner on `C_7^{⊠2}`, and Hauptman–Karle quartets

**Prior art and broken assumption.**
- Prior work: Move 152 Track 4 (Thm 4.5(1): `Φ_θ(G_27) ≤ 8.766 < 9` for `θ_0 > 0.813831`), Audit A §4.7, and B16 (submodular ranks lock `H_f(C_7) = 3.5`).
- 2A breaks B16's assumption of **flattening-rank/submodular dimension**. It uses the support-entropy of an *unstable* orbit point, not ranks.
- 2B breaks nothing beyond `Las_2` (Lemma 2B.1).

**Lemma 2A.1 (implication; proved).**
- Let `T` be a 4-tensor on `V(C_7^{⊠2})` with `T_{vvvv} ≠ 0` for all `v` and support inside `∪_{cliques K} K^4`.
- For any independent `I ⊆ C_7^{⊠2n}`, the restriction `T^{⊗n}|_{I^4}` is diagonal with nonzero diagonal. Off-diagonal entries need all indices in one clique, and distinct points of `I` are non-adjacent. So `α(C_7^{⊠2n}) ≤ Q(T^{⊗n}) ≤ ζ^θ(T)^n`, because upper support functionals are submultiplicative and bound the subrank.
- Hence **`Θ(C_7) ≤ ζ^θ(g·T)^{1/2}` for every `g`, `θ`**. One certificate below `11.006916` proves `Θ(C_7) < ϑ(C_7)`, with no finite-to-asymptotic gap.

**Lemma 2A.2 (exact certification spec; proved, elementary).**
1. **Support must be exact.** Choose `g ∈ GL_{49}(ℚ)^4` (or over a number field) and compute `supp(g·T)` in exact arithmetic. Numerically small entries **are** support. A float orbit point certifies nothing.
2. **Gibbs dual.** For rational distributions `q_i` on `[49]`, Gibbs' inequality gives `Σθ_iH(P_i) ≤ max_{x∈supp(g·T)} Σ_i θ_i log(1/q_i(x_i))` for every `P` on the support. This is a **finite max**, evaluated in interval arithmetic. Certificate: `U := exp(that max) < 11.006916`.
3. **PASS** means `U < 11.006916` with exact `T`, `g`, `θ`, `q`. Then `Θ(C_7) ≤ √U < ϑ(C_7)`.
4. **Bug flags (mandatory).**
   - `U < 10.620161` contradicts the certified Ocean bound (Lemma 2A.3).
   - Any `θ`, `T'` fitting `C̄_7^{⊠2}` with `ζ^θ(T)·ζ^θ(T') < 49` contradicts complement duality: `α(C_7^{⊠2} ⊠ C̄_7^{⊠2}) ≥ 49`, and `T ⊗ T'` fits the product.
   - Any `U < 5` on `C_5^{⊠2}` contradicts `Θ(C_5) = √5`.
5. **KILL rule.** There is none by search failure. Burial needs an analytic lower bound `F^θ ≥ 11.006916` over all fitting `T` on `C_7^{⊠2}`, for example from the moment polytope.
6. **Necessary structure** (Audit A §4.7). Mode-0 rank `≥ 13`, since `minrk_ℂ(C_7^{⊠2}) ≥ ⌈12.25⌉`. Modes 1–3 must be **unstable**: if `T` is jointly semistable, Kempf–Ness puts uniform marginals in the moment polytope, giving `F^θ = 49`. Haemers-type lifts give `≥ 15.17`.

**Lemma 2A.3 (the live window; proved).**
- `ζ^θ(T) ≥ Q̃(T) ≥ Θ(C_7^{⊠2}) = Θ(C_7)^2 > 3.25885888404125^2 = 10.620161` for every fitting `T` and every `θ`. This is the asymptotic subrank bound.
- So the target window is **`[10.620161, 11.006916)`**, with relative width `3.6%`. This is tighter than Move 152's `13^{θ_0+θ_3}` floor (`≈ 9.6–10.4`).
- No other Beat-0A lemma excludes the window.

**Lemma 2B.1 (quartets are `Las_2` in Fourier coordinates; proved).**
- For a code `I ⊆ ℤ_7^n` with Fourier transform `F`, the translation-averaged 4-point function is `E_x 1_I(x)1_I(x+a)1_I(x+b)1_I(x+c) = Σ_{h_1+…+h_4=0} F(h_1)F(h_2)F(h_3)F(h_4) e(h_2·a + h_3·b + h_4·c)/7^{3n}`, up to normalisation. Its magnitudes and the phase sums `φ(h_1)+…+φ(h_4)` are exactly the Hauptman–Karle quartet invariants.
- *Valid* constraints on these invariants, for all codes, are positivity or support conditions on 4-point functions. After translation averaging, that is `Las_2` on the Cayley graph (Lemma 1A.3).
- The crystallographic *conditional* phase law given `|F(h_1+h_2)|, |F(h_1+h_3)|, |F(h_1+h_4)|` is a random-atom probabilistic estimate. It holds for no specific code and yields no inequality.
- CS38-D6-1 (Stage 38 D6 L34–L60) already says that closure "requires genuine 4-point (or higher) non-edge obstructions". `Las_2` is exactly that level.
- **Verdict.** There is no new primitive. The only bound-producing use is the product-form Fourier dual in Lemma 1A.3. Merge 2B into 1A.

---

## Track 3 — Equality: catalytic `Thm BD-Fin`, and `J`-Leibniz

**Prior art and broken assumption.**
- Prior work: Move 152 Track 2 (NP-Prod, RowSum-Farkas, ClassB-DeadEnd; `min_D(C_7) = −0.30284`, unchanged) and Move 152 Preflight Lemmas 2A–2D.
- 3A breaks ClassB-DeadEnd's assumption that the small side is **admissible**: in a catalytic relation both sides contain `G`.

**Lemma 3A.1 (catalyst cancellation; proved).**
- Suppose `G⊠A ≤_co G⊠B` is `ϑ`-tight. Then `ϑ(A) = ϑ(B)`, because `ϑ` is multiplicative and `ϑ(G) > 0`.
- Leibniz then turns `D(G⊠A) ≤ D(G⊠B)` into `ϑ(G)(D(A) − D(B)) ≤ 0`, that is **`D(A) ≤ D(B)`**.
- The catalyst `G` and its admissibility class leave the LP row. The catalytic search can only **realise** a row `D(A) ≤ D(B)` whose direct cohomomorphism does not exist.
- Catalytic `≤` implies `f(A) ≤ f(B)` for every spectral point `f` (Strassen), so the row is sound.

**Lemma 3A.2 (Strassen prefilter; proved).**
- If any computable spectral point separates `A` from `B` (`f(A) > f(B)`), no catalytic or asymptotic relation exists. The candidates are `χ̄_f`, `ϑ` (equality is forced), and fractional Haemers `ℋ_f^F` where computable.
- Run this exact, cheap filter before any cohomomorphism search on `|G|·|A|`-vertex hosts.

**Lemma 3A.3 (informativeness; proved, from Lemma 2A of Move 152).**
- A row `D(A) ≤ D(B)` moves the LP only if it cuts the current optimal face. Concretely, `D*(A) > D*(B)` for an optimiser `D*` attaining `−0.30284`.
- `A` and `B` must already be LP nodes or lie in the `⊠`/`⊔` semiring generated by them. A fresh node on one side only is pendant, hence void.
- **Sharpen.** First enumerate `ϑ`-equal pairs `(A, B)` in the current semiring that have `D*(A) > D*(B)` and survive 3A.2. Then search catalysts `G ∈ {G_43B, G_43C, H_331}` for **those pairs only**.
- Controls per LP change: `C_5` stays forced (`min_D = 0`); `G_27` stays unforced (`−10`).

**Lemma 3B.1 (`J`-Leibniz test: exactness and meaning; proved).**
- *Meaning.* The test decides whether the Galois witness `D_Gal` obeys Leibniz at `G_43^{⊠2}`. The outcomes are:
  - it fails, which is necessary, not sufficient, for `BD-Fin` progress;
  - it holds, which closes the `G_43`-generated door.
- It does not change `min_D(C_7)` by itself (Move 152 Lemma 2B).
- *Exactness.*
  - `A_{G_43^{⊠2}} = aff(F_{G_43^{⊠2}})` must be computed by exact facial reduction over `ℚ(u_1)`, starting from `range(W) ⊆ ker(ϑK − J)` (1,849 dimensions, on `wick`).
  - The numerical escape `≥ 0.2469` does not make the escaped directions `ℚ(u_1)`-rational.
  - Apply `σ_2` only after rationality is proved.
  - Check `h_Z(e^{φ_DV} ⊗ e^{φ_DV}) ≷ ϑ_7^4` in interval arithmetic with a gap `≥ 10×` the certified tolerance (Move 152 Lemma 2C).

---

## Track 4 — Curved-space frustration (Nelson–Spaepen disclinations, Frank–Kasper defect corridors)

**Prior art and broken assumption.**
- Prior work: Thm H6.1/H6.2 (Move 151 `REPAIR_CHAIR3_ALGEBRAIC_TOPOLOGICAL.md` L140–L158; `T_MDS` from Move 113), B188 (Plotkin-shear collapse and Universal Snapping), and `seat_psiC` Thm B.1–B.2 and C (`research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md` L190–L206).
- The frustration is **arithmetic**, not curvature: side-2 cubes on a period-7 circle. The "curved space" in which the ideal packing closes is the continuum torus `(ℝ/3.5ℤ)^n`, and Universal Snapping (B188) gives `M_max(T_{3.5}^n) = α(C_7^{⊠n})`. Curving adds nothing that the continuum torus did not already contain.

**Lemma 4.1 (local defect taxes are capacity-neutral; proved, generalising Thm H6.2).**
- Let `Ψ ≥ 0` be any defect functional computed from the restrictions `C ∩ box_j(u)` to axis-boxes, where `box_j(u) = {x : x_i ∈ {u_i, u_i+1}, i ≠ j}`. Suppose `Ψ(C) = 0` whenever every such window contains at most one codeword.
- By Thm H6.2(2), every `T_MDS(B, L)` has `Ψ = 0`, and its rate tends to `α(C_7^{⊠n})^{1/n}`. Hence `sup{rate : Ψ = 0} = Θ(C_7)`.
- A claim "zero-defect codes have rate `≤ r`" is therefore **exactly as hard as `Θ ≤ r`**. A claim "rate `> r` forces defect density `≥ c`" is false for every `r < Θ`.
- A salvageable upper-bound formulation must count configurations with **≥ 2 separating coordinates in distinct blocks**, which `T_MDS` does not zero. It is then a new global functional, subject to Gates 1–3 (W32.3 window `(2.109916, √5]` for any `⊠`-submultiplicative version; `C_5`; `G_27`). **Upper side: KILL** as specified.

**Lemma 4.2 (lower side: where a defect-corridor family must land; proved thresholds plus cited caps).**
- Required exact code sizes to beat `3.25885888404125`: `α ≥ 368` at `d = 5` (`Ocean^5 = 367.56`), `1,198` at `d = 6`, `3,904` at `d = 7`, `135,101` at `d = 10`.
- A fixed finite corridor block `H` caps every product construction at `ϑ(H)^{1/d}` (`seat_psiC` Thm B.1). The family must have **growing complexity** (Branch A).
- Periodic defect networks glued by shears are B188 templates. These are closed over perfect bases by QSTAB integrality. The only open clause is "imperfect bases (`α* > α`), rank-≥2 couplings and wall-crossing swaps achieving `γ_* > 1.001525` at `d_0 = 5`". **REDIRECT** there, with an exact MILP or exact verification of every claimed code.

---

## Track 5 — Lower: the Ocean grammar ceiling, and `hull = True` / non-stationary pushes

**Lemma 5.1 (the exact assumption behind `372^{1/5}`; proved, restating Move 100).** In `OCEAN_AUDIT.md`, "How far can tuning go?", the cap uses three assumptions:
- (i) coordinates split into **aligned 5-pitch blocks** with message-independent boundaries;
- (ii) every occupied block is one of the **1,352 rotation-closed words**, and unoccupied blocks are whole stars; prefix exits are included;
- (iii) separation is witnessed at a jointly fixed pitch.

Sampling one cell per block from the certified weights (`data/ocean372.txt`: 1,285 cells, total `372D`, every allowed box `≥ D`) accepts a word with `b` occupied blocks with probability `≥ 372^{-b}`, and accepts disjointly across messages. For any alphabet `W` of length-`m` blocks, the cap is `ρ*_m(W)^{1/m}`, where `ρ*_m(W) = min{Σ_c w_c : Σ_{c ∈ box(x)} w_c ≥ 1 ∀x ∈ W}`.
- With single-coordinate freedom (cuts anywhere, i.e. "wobble" at pitch resolution), per-coordinate sampling gives only `(7/2)^{1/1} = 3.5`. The cap disappears, and nothing is gained by that alone.
- Approaching `ϑ` needs `ρ*_5(W) ≥ ϑ^5 = 401.94`, against `372`.

**Lemma 5.2 (the ceiling is not the bottleneck; proved arithmetic).**
- The headroom is `3.266695 − 3.258859 = 0.007836`, unused by every tuning to date. Move 152's full-horizon BPTT plus completions moved the bound by `2.0e-11`.
- **REDIRECT 5A** to a prerequisite triple:
  - the cover LP `ρ*` for the *proposed* enlarged or variable-boundary alphabet (its ceiling);
  - a new `ocean_decode`-style exact separation proof for the new plans (Move 152 Audit A, M4);
  - a weight evaluation at a target rate.
- Breaking the ceiling is necessary for rates `> 3.266695` but says nothing about reaching them.

**Lemma 5.3 (5B legality and size; proved / numerical).**
- `hull = True` with fresh independent realisations per disjoint factor (OCEAN_HULL), non-stationary continuations and depth `> 1250` are all legal (Move 152 Audit A §5.5, M2–M3).
- The expected gain is in the 11th–12th decimal (`numerical`, from the Move 152 float64 ablation).
- This has no gap-closing value; label any result "corridor bookkeeping".

---

## Cross-track rules for Phase 1

1. **Direction of finite evidence.** For supermultiplicative hierarchies (1A, the 2B merge), finite values lower-bound the route's limit: they can cap the route, never prove a bound. For submultiplicative certificates (2A), one exact finite certificate is a theorem.
2. **Mandatory bug flags.** Any upper certificate below the certified lower bound (`ζ^θ < 10.620161` on `C_7^{⊠2}`), a complement product below `|V|`, or `C_5` below `√5` is a bug, not a result.
3. **Exactness.** Supports, affine hulls, Farkas vectors and codes must be exact. Solver statuses must be checked, not inferred from timeouts (Move 152 Track 2 pattern). MILP gaps must be set to 0 whenever the objective is large (Move 152 Audit A 5.12).
4. **Hygiene.** Dense `N > 500` runs on `wick`. Locally: single-threaded, `-B -W error`, and a clean `scratch/`.

## 6. Sanity check run for this vetting

`computer-assisted (exact up to float64 identity checks on 16×16 matrices)`. The script lives outside the repo, in the agent scratch directory (`chk_m153_jw.py`). It builds Jordan–Wigner CAR operators on 4 modes, verifies the CAR relations, and checks the three operator identities of Theorem 1B.1(2). It confirms that the cross-triple `T₁` term has zero Fock-diagonal, and it checks 0/1-valuedness of both degree-2 polynomials on `{0,1}^3`. It also prints `ϑ^2 = 11.006915699`, `Ocean^2 = 10.620161226`, `Ocean^5 = 367.5596`, `Ocean^{10} = 135,100.06`, `ϑ^5 = 401.9427`, `372^{1/5} = 3.266695001` and `7/ϑ = 2.109916264`.
