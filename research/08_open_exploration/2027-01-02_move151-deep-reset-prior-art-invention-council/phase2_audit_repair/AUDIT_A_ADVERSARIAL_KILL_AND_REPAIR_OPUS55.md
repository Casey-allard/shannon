# Move 151 · Phase 2A · Chair 6 (`adversarial-repair`) — Adversarial Audit and Repair Plan for P2.1–P5.3

_2027-01-02. Base HEAD `f78da16d7`. This audit applies the rubric in [`00_OPUS55_CALIBRATION_AND_TRAPS.md`](00_OPUS55_CALIBRATION_AND_TRAPS.md) to the four Phase 1 dossiers, cross-checked against `phase0_archaeology/00_PRIOR_ART_AND_BLINDSPOTS.md`._

**Corridor (unchanged):** `3.258858884021 (Ocean) < Θ(C_7) ≤ ϑ = 3.3176672073940954`.

**Tags:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. All checks in this session were run single-threaded with `python3 -B -W error`. Scratch scripts: `chk_chair2.py` and `chk_audit.py` in the conversation scratch directory.

**Correction to my own rubric.** The Crack 2A window `ρ_F ∈ (2.109916, 2.148]` is **not new**. It is `seat_omega.md` Ω-1 (L19–22, bound `2.148011`). `seat_omega.md` L142–151 also warns that this window is for the OR-power *rate*, not for a single-graph value `f(C̄_7)`. Rubric Gate 1 uses only `[7/x, min(Φ(C_5), 7/3)]` for `Φ(C̄_7)`, so Gate 1 is consistent with that warning. The "new" label on Gate 8 item 1 is withdrawn.

---

## 1. Verdict table

| ID | Verdict | First disputed implication / failed gate | Repair or hybrid | Clean falsifier of the repaired version |
| :--- | :--- | :--- | :--- | :--- |
| **P2.1** | WOUNDED, hybridizable | The `1.5724^n` off-DC overlap is a **counting identity valid for every set**, with no independence content (§3, L1). The raw idempotence defect is `u_1`-weighted, so `G0` defeats it (L2). The kill-test Part B is a Lovász dual, so it will return `ϑ^n` by construction. | Merge into **H5**. Work only with the *inverted* residuals `R_d(s)` of `PHASE_LOSS.md` (L62–65), restricted to one commutative code. | Signed-domain `D_n/M` at `n = 2, 3` with the three-channel constraints added. If it equals the plain PHASE_LOSS value, the Galois coupling adds nothing. |
| **P2.2** | WOUNDED, deprioritize | Stage I bounds `Θ_lin` and the NL-1 regime. No known good `C_7` code lies in NL-1 (the dossier's own `d[X;X]/d = 0.61–0.84`), so no decision about `Θ` changes. Stage II's direct sum `I ⊕ {0,1}^n` is **equivalent** to independence. P2.2-A is PSD positivity, which `q*` passes. | Stage I could be a standalone finite-field theorem (Conj C6-A2). Restate it for **independent subsets of relative density `7^{-o(n)}` in a subspace coset**, not for linear codes. | Exhaustive `GL_3(F_7)` search for `F(M) > γ^{r_mono(M)}`. |
| **P2.3** | WOUNDED, hybridizable | The Ladder I "immediate large-deviation conflict" is **false as stated**: an atom of mass `0.553^m` at `Z_0 = 0` adds `→ 0` to the variance. Lemma P2.3-A holds for **every ℤ-valued f**, including `G0` and `S_401` (L3). It encodes integrality only. | Ladder II's congruence becomes an *integrality input* to **H5**. Ladder I duplicates P4.1-B upper; both are side-graph problems (§2). | Integrality plus Lovász positivity at `n = 2` in the PHASE_LOSS signed domain: does `D_2` rise? |
| **P3.1** | WOUNDED, repairable (falsification program) | **KT-3.1B's "clean falsifier" logic is wrong.** A rank-19 solution on the 192v subgraph is only necessary (Thm 144.1), not sufficient (L8). All LP lower-bound engines are finite-`n` lower bounds, which carry no asymptotic weight (`ρ_F = inf`). | Keep one decision-changing test: **lift audit of the Step 12 `F_16` `n = 6` (`87`) / `n = 8` (`365`) patterns to ℚ, `F_7`, `F_3`**. Add a full-graph `n = 4`, `r ≤ 19` search. | Any char-0 (or char-7) fitting with `rank/b ≤ ⌊ϑ̄^n⌋` (`n=4: 19`, `n=5: 41`, `n=6: 88`) kills Crack 2A in that characteristic. |
| **P3.2** | WOUNDED, split | **Leg A** is sound in form (a submultiplicative tensor functional) but untested on Gate 1's cheap side. **Leg B** (`[6,85]`) has **no implication for `Θ(C_7)`**. **Leg C** duplicates P5.1 Tier 1. | Leg A → **H3**. Leg C + P5.1-T1 → **H2**. Defer Leg B. | H3: any explicit clique-fitting tensor on `C̄_7` with `F^θ ≤ ϑ̄ = 2.109916` kills Leg A for that `θ` (§4). |
| **P3.3** | WOUNDED, repairable (sub-theorem) | The HDX branch restates `H_2^{fiber} ≥ c`. The "Cheeger self-repair" goes the wrong way: a small cut removes little wake mass. Finite `α_lift(C_7^3) = 32 < 33` carries no asymptotic weight for `Θ_lift` (Gate 6). | Keep only **`Θ_lift(C_7) < ϑ`** as **H6**, a concrete `C_7`-specific sub-theorem. | A product-closed family of globally liftable codes with rate `> 3.2589` (or `→ ϑ`). |
| **P4.1** | WOUNDED, hybridizable | Prong A restates RADIUS/POSTERIOR (inf `E_z` is a closed formula). **Prong B lower threshold is wrong:** `367.549380 = C23^5` (root `3.2588407546`). Breaking Ocean needs **`> 367.5596`** (`P_R`: `> 335.5596`) (L5). The Prong B upper TH-face inequality cannot *by itself* give a weighted gap (L7). `E_y Var_S(Z_y) = 0.16m` holds for any set with uniform 1-coordinate marginals. | Prong B lower → **H4** with corrected thresholds. Prong A stays parked until a concrete inequality exists. | `C_5[M,1,1,1,M]^{⊠k}`, `M = 2..5`: does the rate climb past `(M^2+2M+2)^{1/2}` as `k` crosses `M`? |
| **P4.2** | WOUNDED, deprioritize | **Broken link:** a zero-free disk for the *finite-β* `Z_n(s; γ)` does not bound the *β = ∞* ground-state slope `Λ_n(s)`. `m_n(s)` has level-crossing kinks at finite `n` (M132: `s = 0.60`, `n = 5`) (L6). L4.2-A alone has no consequence for `Θ`. L4.2-B at `β = ∞` is the Freezing-Lemma restatement, as the dossier concedes. | Keep only Conj P1 (`Q_n ≤ Q_2`) as a finite falsifiable sub-question (diagnostic). | Frank–Wolfe ascent on `M_3` to `Q_3 > 0.672333` refutes P1. |
| **P4.3** | WOUNDED, hybridizable | P4.3-1(a–c) is **correct** (re-derived). But (i) L4.3 over *all tracial* representations bounds `Θ_tr`, which is **stronger** than needed and possibly false. (ii) For codes, `op/λ_0^n` is pinned to `M/ϑ^n` (measured ratios `1.075, 1.050, 1.012` at `d = 1, 2, 5`), so L4.3 is the size statement in disguise (L9). (iii) The free-compression heuristic assumes the conclusion. | Commutative part → **H5**. Drop the tracial claim. | Kill-test 4.3A(ii): non-commuting `M_d(ℂ)` projections on `C_7^{1,2}`. If they reach `op → 1` faster than codes, the tracial L4.3 is dead. |
| **P5.1** | WOUNDED, hybridizable | Tier 1: Thm BD's corollary needs the one-sided derivative to be finite (`r7_tight_fill.md` §15 states this hypothesis), and the 42-core field is "beyond quick tools" (L711). Tier 2 uses the **wrong threshold `367.549380` / `335.549380`** (L5). | Tier 1 → **H2** (merged with P3.2-C). Tier 2 → **H4**. | H2: `(★x)` tilt gap on `K_42` below `1e-9` at `s = 0.02, 0.05, 0.1` closes that gadget. |
| **P5.2** | **KILLED as stated** | Conditions (C1)–(C2) are **exactly the definition of an independent set in a product**. Every packing of `T^{2d}` is a (C1)–(C2) shear over its own projection (L4). The template constrains nothing. A constant `γ` gives only a finite boost `γ^{1/d_0}`. | Revive only with an **explicit fiber-assignment rule** and a provable `γ_k` bound. The residual compute folds into the Q2 code search (`d=6 ≥ 1,198`, `d=8 ≥ 12,722`, `d=10 ≥ 135,101`). | — |
| **P5.3** | WOUNDED, Track A repairable | Track B: a finite low-covering-radius witness *is* a code, and its rate is read off directly. The covering-radius route needs `d ≥ 90`, which cannot be verified. Moser–Tardos needs dependency degree `≪ 1/p`, but the degree here is `≥ 3^n`. Track A states the equivalence correctly (RESET) but gives **no explicit encoder**. | Track A → **H7** with the three controls listed. Park Track B. | Explicit `Q_H` / `MELODY` encoder at `m = 2, 3`: `ω(Γ_f)` grows like `2^{⌊l/2⌋}`, or net rate `< baseR5`. |

---

## 2. Per-proposal torture tests

### P2.1 — Three Galois projections
- **Verified true:** `λ_0^2 + 2λ_1λ_2 = 7` (`7.000000000000002`; algebraic from `u_1^3 − 2u_1^2 − u_1 + 1 = 0`) (`proved`). Also `P^{(a)}` are projections on codes. The triple trace is real, but that is trivial for real `f` and carries no constraint.
- **Kill point 1 (L1, proved, elementary; numerically confirmed).** `E_t Tr(P^{(1)}_{S+t}P^{(2)}_{S+t}) = |S|^2/7^n` holds for **any** `S`.
  - Each ordered pair contributes `K_{12}^{⊗n}` averaged over translations, which is `7^{-n}·ΣK_{12}^{⊗n} = 7^{-n}`.
  - Checked on random non-independent sets at `n = 2`: `rand10 → 2.040816 = 100/49`; `rand20 → 8.163265 = 400/49`.
  - So "off-DC overlap must grow as `1.5724^n`" is density counting. It cannot separate codes from `G0`.
- **Kill point 2 (L2, numerical + proved structure).** The raw defect `‖G^2 − G‖_F^2/M` with `G = I + W_{u_1}` tracks the `u_1`-weighted conflict degree (`n = 3`: `0.743` vs `wdeg 0.617`; `0.0297` vs `0.088`). By `G0` (stage34 audit L49–72), "almost idempotent ⇒ small" is false. The Lin/Szegő almost-idempotent stability engine is therefore dead unless applied **after** the Vandermonde inversion, exactly as `PHASE_LOSS.md` L62–65 warns.
- **Kill-test Part B.** Maximizing `Tr P` under `0 ⪯ P ⪯ I`, the Toeplitz form and `A|_{B∖0} = 0` is Lovász's dual. It returns `ϑ^n` (Bucket 38). It tests nothing.
- **Outcome-table error.** The "Fail ⇒ Θ = ϑ by extraction" row holds only if the witness is a signed PHASE_LOSS array, where the rate theorem is two-way. Abstract projection triples give nothing.

### P2.2 — GGMT-PFR plus Darmois–Skitovich
- **Quantifier gap.** PFR outputs `I' ⊂ a + H` of relative density `7^{-O(ηn)}`. That is an *independent subset of a coset*, not a linear code. Stage I must bound `α(C_7^{⊠n}[a + H])` at that density. A bound on `Θ_lin` does not feed the PFR step.
- **Decision value.** By the dossier's own calibration, all known good codes have linear Ruzsa distance. Stage I closes a regime that is empty of good codes, and the outcome leaves `Θ` unchanged.
- **Stage II (proved, elementary).** `x + u = y + v` with `u, v ∈ {0,1}^n` gives `x − y ∈ {−1,0,1}^n`. So injectivity of `I ⊕ {0,1}^n` is **equivalent** to independence, and Stage II is the original problem.
- **P2.2-A.** `σ_3(U_7^{umb}) ⪰ 0`. Eigenvalues `(1.274126, 0, 2.862936, 0, 0, 2.862936, 0)` re-verified. The identity is a PSD quadratic form, `≥ 0` for every set (`q*` gives `0.6039^n`). Bucket 38 / Gate 4 applies.

### P2.3 — Nodal interpolation plus 2-adic Sayre
- **L3 (proved, elementary).** For any `f: ℤ_7^n → ℤ`:
  - `F(k)^2 ≡ Σ f(x)^2 ζ^{-2kx} ≡ F(2k) (mod 2)`;
  - `(F*F)(k) = 7^n·\widehat{f^2}(k) ≡ F(k) (mod 2)`, since `7^n` is odd and `f^2 ≡ f mod 2`.
  - So the congruences hold on `G0`, on `S_401` and on every integer vector. They kill only non-integral ghosts.
  - The near-Haar sector statistics on `I_367` confirm that they carry no code-specific signal.
- **Ladder I sentence refuted.** `P(Z_0 = 0) ≥ 0.5528^m` is compatible with `Var(Z_0) = o(m)`, because the atom contributes `≤ 0.5528^m (m/5)^2 → 0`. P2.3-HL concedes this.
- **Side-graph status.** Conj 120.3 (weighted `C_5`) has no implication for `Θ(C_7)` (SYNTHESIS S6 Track W: a gap on `P^*` does not upper-bound `C_7^5`). Per AGENTS rule 3, it is pursued only if the owner asks.

### P3.1 — Crack 2A with char-≠2 / char-7 structure
- **Correct:** the implication statement, the anti-trap clause, and the fact that finite `n = 4` upper witnesses are decisive.
- **L8 (proved).** Thm 144.1 gives `minrk(C̄_7^{*4}) ≤ 19 ⇒ minrk(C̄_7^{*2}[K̄_4]) = 19`. So **SAT on the 192v / 196v subgraph falsifies nothing**. UNSAT gives a finite lower bound, which carries no asymptotic weight. KT-3.1B as written has **no outcome that changes a decision about `Θ`** except a char-7-vs-char-2 *diagnostic*.
- **The decision-changing test is already in KT-3.1A(b).** Audit the exact `F_16` `n = 6` (`87`) and `n = 8` (`365`) fitting patterns for liftability to ℚ / `F_7` / `F_3`, using minor GCDs and exact modular rank. If either pattern lifts to a characteristic `p ≠ 2` with `rank/b ≤ 88` (`n = 6`) or `≤ 392` (`n = 8`), Crack 2A dies in characteristic `p`.
- **Calibration before use (naming risk).** The inequality to implement is the one **valid in every char ≠ 2 and violated by the Fano matroid `F_7`** (representable over `F_2`). Test it on an `F_2` representation of `F_7` (must violate) and an `F_3` representation of `F_7^-` (must satisfy) before any LP use. The dossier's "Non-Fano `F_7^-`" label can easily be swapped with the opposite inequality.

### P3.2 — Tensor spectral point, `[6,85]`, Fritz derivations
- **Leg A.** The functional is plausibly sound and submultiplicative: restriction monotonicity, `⊗`-multiplicativity of `F^θ`, and `⊠`-closure of clique-fitting all hold. "Zero overkill on `C_5`" is misstated: `F ≥ 2.2566 > √5` is soundness, not tightness.
  - **Cheap Gate-1 falsifier (proved, elementary).** Clique-fitting tensors are `⊠`-closed and `α(C_7 ⊠ C̄_7) = 7`. So any explicit clique-fitting `T'` on `C̄_7` with `F^θ(T') = y` forces `Φ_θ(C_7) ≥ 7/y`. **If `y ≤ ϑ̄ = 2.109916`, Leg A can never beat `ϑ` for that `θ`.** Run this on `C̄_7` (triangle cliques only) before any `C_7^{⊠2}` search.
- **Leg B.** Both outcomes (`≥ 176` or `≤ 175` on `C_5^4 ⊠ G_27`) recalibrate Seam S3's test suite only, and neither moves `Θ(C_7)`. Defer.
- **Leg C.** Identical to P5.1 Tier 1 → H2.

### P3.3 — HDX cosystolic expansion plus Bianchi
- The Gate-1 exemption is valid: the `d_7 = ±3` puncture and `U_3 = ∅` on `C̄_7`.
- The **L3.3-HDX dichotomy is the problem restated.** Uniform link expansion over *all* near-optimal codes is a statement about all codes.
- **"Cheeger self-repair" reversed.** A small Cheeger cut means little `π_1`-mass crosses it, so `Σ T_c` barely drops and `H_2^{fiber}` barely rises.
- **Gate 6.** If globally liftable codes are closed under `⊠` (the dossier should verify this), then `α_lift` is supermultiplicative and `Θ_lift = sup`. Finite `α_lift < α` says nothing about `Θ_lift < ϑ`.

### P4.1 — Adjacent-slice transport plus weighted-pentagon pincer
- **L5 (computer-assisted (exact) arithmetic).**
  - `367.549380^{1/5} = 3.2588407546` (the **C23** `d = 700` checkpoint), while `Ocean^5 = 367.5596`.
  - A `P^*` family with rate in `(367.5494, 367.5596)` beats Lean and C23 but **not** Ocean.
  - The corrected Ocean-breaking thresholds are **`367.5596`** (`P^*`) and **`335.5596`** (`P_R`, with `+32`).
- **L7 (proved, elementary).** Every point of `TH(C_5^{⊠m}) ∩ {Σ = 5^{m/2}}` attains the weighted Lovász value. Suppose an inequality holds on that whole face, and the M120 tilting argument consumed only that inequality. Then it would give a weighted capacity bound strictly below a value that TH points attain, which is a contradiction. So the TH-face variance SDP (Kill-Test 4.1A) is **at most a necessary-condition diagnostic**. Booleanity must enter the tilting step.
- **Prong A.** The engine is unspecified. Before any transport inequality is claimed, it must fail on `C_5` at `ρ_5 = 0.02127` (translated random trees, RADIUS L22–42) and evade M86 / B90 / the fixed-axis hiding (POSTERIOR L62–69).

### P4.2 — Complex-`s` zero-freeness around `u_1`
- **L6 (first disputed implication).** The conclusion needs `χ_n(s) = −s Λ_n'(s) ≤ C` for the **ground-state** slope (`β = ∞`). Cauchy's formula on a zero-free disk of the finite-`β_n` partition function bounds `f_n`, not `ln m_n`. At `β_n = γ n ϑ^n` the energy and entropy terms are of the same order, so `f_n ≠ ln m_n + o(1)`.
  - `m_n(s)` is a minimum over the simplex and has genuine kinks at finite `n` (M132 crossover at `s = 0.60`, `n = 5`).
  - At `β = ∞`, L4.2-B is exactly "no level crossing in `[u_1, u_1 + r_0]` for all `n`", which by the Stage 33 Freezing Lemma is a `Θ < ϑ`-strength input (conceded in the dossier's G10).
- **L4.2-A alone (even if true) gives no gap.** `Λ_n` can drop to `0` at `s_c(n) ↓ u_1`.

### P4.3 — Toeplitz-projection spectral-edge compression
- **Re-derived true:** `T_P^2 = T_P` for every tracial representation. Also `‖T_P D T_P‖ ≥ λ_0^n ‖(T_P)_{00}‖ = λ_0^n(λ_0/7)^n ‖ΣP_x‖ ≥ λ_0^n λ/ϑ^n`.
- **L9 (numerical).** For codes, `op/λ_0^n` is bounded below by `M/ϑ^n` and measured barely above it:

  | Code | `op/λ_0^n` | `M/ϑ^n` | Ratio |
  | :--- | ---: | ---: | ---: |
  | `I_3` | `0.972316` | `0.904250` | `1.075` |
  | a verified `I_10` | `0.954102` | `0.908520` | `1.050` |
  | `I_367` (dossier's table) | `0.924208` | `0.913` | `1.012` |

  So L4.3 restricted to codes is the size inequality. No independent lever is identified.
- **Tracial overreach.** L4.3 for all tracial `{P_x}` would prove `Θ_tr(C_7) < ϑ`. If `Θ_tr = ϑ` (open; TRACIAL.md already shows the six-block tracial root equals `ϑ`), L4.3 is false while `Θ < ϑ` could still hold. Restrict to the commutative case.

### P5.1 — Gadget-pair derivations plus mixed-shell codes
- **`δ(η)` trade-off verified (proved to second order in `t`).**
  - The code loss is `δ + (8/25)t^2/(1+Δv)`. It beats the linear `(8/25)t^2` iff `δ < (8/25)t^2 Δv/(1+Δv)`.
  - Naive parallel pairs cost `(η/2)ln(5/2) = 0.458η`.
  - Validity at fixed `t = Θ(1)` (the `P^*` regime) needs a large-deviation, not a quadratic, expansion. Tag: `conjecture` there.
- **Tier 1 feasibility.** Exact ϑ-tightness of `K_42`-based relations needs algebraic-field SDP certificates (`r7_tight_fill.md` L711). A numerical `(★x)` gap is a *diagnostic* of door openness, not a certificate. The Farkas LP must use exactly verified tight relations.
- **Tier 2.** Correct the thresholds to `367.5596` / `335.5596` (L5).

### P5.2 — Multiscale "sudoku" doubling
- **L4 (proved, elementary).** For any packing `P ⊂ T_{3.5}^{2d}`, put `U = π_1(P)` and `W(u) = fiber`.
  - (C1): points with equal first halves need `d_∞(w, w') ≥ 1`.
  - (C2): `u ∼ u'` forces `d_∞(w, w') ≥ 1` across fibers.
  - Both hold automatically, and conversely any (C1)–(C2) system is a packing. **The Plotkin-shear template is universal**, so "Greenfeld–Tao sudoku" names the search space, not a mechanism.
- The `γ*` thresholds are just `⌈Ocean^{2d_0}⌉`. One doubling step reaching `135,101` at `d = 10` is one code, not a tower.

### P5.3 — RESET encoder and covering-radius absorption
- **Track B.** Covering radius is subadditive, so a finite witness bounds its own rate, which can be read off from `|I|` directly. `r_d/d < r_Ocean` needs `d ≥ 90`. Standard Moser–Tardos needs `e p (D+1) ≤ 1`, but here `D ≥ 3^n` while per-hole failure probabilities are not `≤ 3^{-n}` under any stated law. No workable local lemma is stated.
- **Track A.** This is the only Branch-A program in the batch with a proved equivalence (`RESET.md` L22–34) and a complete control set:
  - B131 expanding control;
  - the BOUNDARY L81–93 cyclic-clique control;
  - the `C_5` edgeless control.

  It lacks an explicit encoder.

---

## 3. Claimed identities: verification ledger

| Claim | Status | Note |
| :--- | :--- | :--- |
| P2.1 `λ_0^2 + 2λ_1λ_2 = 7` | `proved` (re-verified) | True |
| P2.1 shift-averaged `Tr(P^{(1)}P^{(2)}) = M^2/7^n` | `proved`; **holds for every set** | No independence content (L1) |
| P2.1 one-edge idempotence break `0.073` | `numerical`, raw defect | `u_1`-weighted, so `G0` defeats it (L2) |
| P2.2 `σ_3`-umbrella eigenvalues | `computer-assisted` (re-verified) | True. PSD, so ghosts pass |
| P2.3 `F(k)^2 ≡ F(2k)`, `(F*F) ≡ F (mod 2)` | `proved` for **all ℤ-valued f** | Integrality only (L3) |
| P4.1 `E_y Var_S(Z_y) = 0.16m` | `proved` for any set with uniform 1-coordinate marginals | Pure counting |
| P4.1 Kraft–LYM on `{0,1,4}^m` | `proved` (`P_3` perfect) | True; insufficient alone (dossier concedes) |
| P4.3 `T_P^2 = T_P`, `λ/ϑ^n ≤ op/‖D‖` | `proved` (re-derived) | True; op pinned to `M/ϑ^n` on codes (L9) |
| P5.1 `δ(η)` criterion | `proved` to `O(t^2)` | Large-`t` regime needs a large-deviation analysis |
| P4.1 / P5.1 Ocean threshold `367.549380` | **`refuted`** | It equals `C23^5`. Ocean needs `> 367.5596` (`P_R > 335.5596`) |

---

## 4. Hybrid programs for Phase 2B (ranked)

| Rank | Program | Sources | Exact repair to execute | Decisive falsifier | Outcome → decision |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **1** | **H1: Crack 2A lift audit** | P3.1 (repaired) | (a) Step 12 `F_16` `n = 6/8` patterns: exact minor-GCD plus modular rank over ℚ, `F_7`, `F_3`. (b) Full-graph (2,401v, not 192v) `n = 4`, `rank ≤ 19` search over ℚ and `F_7`, warm-started from subgraph solutions. (c) Calibrate the char-≠2 matroid inequality on `F_7` / `F_7^-` first. | A lift with `rank/b ≤ ⌊ϑ̄^n⌋` in char `p`. | Lift found: Crack 2A dead in char `p`, and all upper-bound compute leaves Q5a. No lift: only a diagnostic; Crack 2A still needs an all-`n` rigidity theorem in a 1.8% window. |
| **2** | **H2: Gadget-pair derivation door** | P3.2-C ⊕ P5.1-T1 | (i) Confirm finiteness of the Thm BD derivative on every graph in the LP. (ii) Numerical `(★x)` tilt test on `K_42` at `s = 0.02, 0.05, 0.1`. (iii) If the door is open, search *exactly verified* ϑ-tight relations and run a Farkas LP with controls: **`G_27` must not be forced** to `D ≥ 0`; `C_5` trivial. | `(★x)` gap `< 1e-9` on every available gadget. | Farkas closes: `Θ = ϑ` (finite certificate). Door shut: finite Branch A is exhausted and Branch A must be infinite. |
| **3** | **H3: Clique-fitting 4-tensor point** | P3.2-A | Run on `C̄_7` first: minimize `F^θ` over explicit clique-fitting tensors. Then `G_27` (must beat `9` for credibility). Then `C_7^{⊠2}` window `[10.6569, 11.0069)`. Certify only with exact support-functional LPs `ζ^θ`. | `F^θ(T') ≤ 2.109916` on `C̄_7` for some `T'` (kills that `θ`), or `G_27` stuck at `≥ 9`. | A certified `ζ^θ < 11.0069` on `C_7^{⊠2}` proves `Θ < ϑ`. |
| **4** | **H4: Weighted-pentagon lower prong** | P4.1-B(lower) ⊕ P5.1-T2 | Thresholds **`367.5596` / `335.5596`**. First the small-`M` phase test on `C_5[M,1,1,1,M]^{⊠k}`, `M = 2..5`, `k ≤ 6`. Then the balanced-backbone code on `P_R`. | No climb past `(M^2+2M+2)^{1/2}` at `k > M`. | Climb: build a `P_R` family; success moves Ocean toward `3.2589134`. |
| **5** | **H5: Commutative PHASE_LOSS channel coupling** | P2.1 ⊕ P4.3 (commutative) ⊕ P2.3-II | Work on the **signed** PHASE_LOSS domain after Vandermonde inversion. Add the three Galois channels and integrality congruences as constraints. Compute `min D_n/M` at `n = 2, 3`. Drop all raw-Frobenius and convex-relaxation tests. | `min D_n/M` unchanged by the channel constraints. | Growth: a numerical diagnostic of `ϑ/Θ` per the rate theorem (two-way, exact target). |
| **6** | **H6: `Θ_lift(C_7) < ϑ`** | P3.3 Branch 1 | First prove `⊠`-closure of global liftability. Then attack with height-gradient isoperimetry. No finite `α_lift` runs as evidence. | A liftable product-closed family of rate `> 3.2589`. | Proof: a real `C_7`-specific sub-theorem that fixes the HDX branch's target. |
| 7 (optional) | **H7: Explicit RESET encoder** | P5.3-A | Specify one explicit `≥ 3`-input non-expanding `Q_H` / `MELODY` encoder. Run the three controls. | Clique growth like `2^{⌊l/2⌋}`, or net rate `< baseR5`. | Pass: first concrete Branch-A encoder template. |

**Deprioritized (dominated or no implication for `Θ(C_7)`):**
- P2.2 Stage II, P4.1 Prong A and P4.3 tracial: restatements.
- P2.2 Stage I and P4.2 Conj P1: no consequence for `Θ`.
- P2.3 Ladder I, P4.1-B upper and P3.2-B: side-graph.
- P5.2: a universal template.
- P5.3-B: finite witness = code; local lemma unworkable.

---

## 5. New general audit lemmas (reusable traps)

| # | Statement | Tag |
| :--- | :--- | :--- |
| **L1** | Shift-averaged cross-Galois overlaps equal `|S|^2/7^n` for **every** `S`. They are density, not independence. | proved (elementary) + numerical |
| **L2** | The raw projection idempotence defect is `u_1`-weighted, so it inherits `G0` blindness. Only post-inversion residuals (PHASE_LOSS) are unweighted. | proved structure + numerical |
| **L3** | Mod-2 Frobenius–Sayre congruences hold for all ℤ-valued `f`. They encode integrality only. | proved (elementary) |
| **L4** | Plotkin-shear (C1)–(C2) systems over their own projection are exactly all packings of `T^{2d}`. | proved (elementary) |
| **L5** | `367.549380 = C23^5`. The Ocean-breaking thresholds are `367.5596` (`P^*`) and `335.5596` (`P_R`). | computer-assisted (exact arithmetic) |
| **L6** | Finite-`β` zero-freeness does not control kinks of the `β = ∞` ground state `m_n(s)`. | first disputed implication |
| **L7** | An inequality valid on the entire TH face cannot by itself force a capacity below the (weighted) Lovász value. | proved (elementary) |
| **L8** | SAT on a necessary induced subgraph never falsifies a minrank bound. Only a full-graph (or lifted) fitting does. | proved (elementary) |
| **L9** | For codes, `‖T_I D T_I‖/λ_0^n ≥ M/ϑ^n`, measured within `1.2–7.5%` of equality. Spectral-edge compression on codes is the size statement. | proved (lower bound) + numerical |
