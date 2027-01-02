# Move 152 · Phase 3 · Audit A (Chair 6 `adversarial-repair`) — Line-by-Line Proof Audit of Tracks 1–5

_2027-01-02. Base HEAD `fc62357ab`. Audits the four Phase 1 reports: `phase1_moves/TRACK1_H1_CRACK2A_S365_AND_196V.md`, `phase1_moves/TRACK2_H2_G43_SDP_C7CUBE_AND_LARGER_SIDE.md`, `phase1_moves/TRACK3_OMEGA4_COUPLED_TRACIAL_G27_GATE.md` and `phase1_moves/TRACK4_H3_G27_GQ24_4TENSOR_DECISION.md`, against the preflight vetting `phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md`._

**Corridor:** `3.258858884021 < Θ(C_7) ≤ 3.3176672073940954` before Track 5. **CORRIDOR_MOVED ruling (§5.4): CERTIFIED at `3.25885888404125`**, conditional on Audit B's independent integer replay.

**Grades:** `CERTIFIED` · `CERTIFIED WITH PRECISION FIX` · `REFUTED / OVERREACH`. I checked proofs by hand and read the relevant script code (`t2_part2c_larger_side_and_farkas.py` L126–306). Numerical replays belong to Audit B.

---

## 0. Grade table (Tracks 1–4)

| # | Claim | Grade | One-line reason / fix |
| :--- | :--- | :--- | :--- |
| 1.1 | **Thm T1.A** `I(S_365) = (2)` in `ℤ[ζ_5]` | **CERTIFIED** | Chain verified: `F_16 ≅ ℤ[ζ_5]/(2)`, so feasibility there gives `I ⊆ (2)`. `ℤ[ζ_5]` is a PID, so the norm gcd of 16 forces `I = (2)`. Then `2 ∈ I` is a certificate in every characteristic other than 2. The "iff char 2" statement holds because any char-2 field with `ζ_5` contains `F_16`. |
| 1.2 | Direct `F_81` / `F_{2401}` Gaussian elimination | **CERTIFIED** | Consistent with 1.1 (Lemma 1A cross-check). |
| 1.3 | Native `F_7` circulants: `n=2` closed form, `n=3` rank 13, Alon `deg ≥ 2n` | **CERTIFIED** (witness replay → Audit B) | I checked `f_2 = 1 + u_1u_2 − (u_1+u_2)^4` by hand on all 9 grid points. Alon–Füredi gives `deg ≥ Σ(|S_i|−1) = 2n`. Diagnostic only: rate `2.351 > ϑ̄`. |
| 1.4 | 196v `r = 19` non-hits over `F_7, F_29, F_3, F_2, ℂ` | **CERTIFIED WITH PRECISION FIX** | (a) **Drop `F_2` from "Crack 2A survives".** Char-2 Crack 2A is already dead (Step 12: `n=6` gives 87, `n=8` gives 365, `ρ_{F_2} ≤ 2.0907`), so `F_2` runs carry no decision value. (b) The "12-OOM cliff `r = 22 → 21`" holds **only within the `H_7`-equivariant, box-bounded ansatz**. It is not evidence that the unrestricted `minrk_ℂ(196v) > 19`; the phrase "`> 19` by 3 ranks" must be withdrawn. |
| 1.5 | Border-minrank bound `≤ 4·4 = 16` on 196v | **CERTIFIED** | `M ⊗ I_4` fits `G[K̄_4]`, and Thm A2 gives border-minrank `4`. |
| 2.1 | **Lemma 2D** exact `ℚ(u_1)` facial reduction (K_42, G_43, MELODY_49/48) | **CERTIFIED** | Logic verified: `(ϑK−J)W = 0` for optimal `W` gives `W = UZU^⊤`. A strictly feasible `Z* ≻ 0` in the linear slice means `aff F_G = diag(L ∩ {tr = ϑ})` exactly. The Row-Sum identity `W1 = ϑ diag W` follows from the diagonal of `(ϑK−J)W = 0`. |
| 2.2 | Escape `A_{G_43^2} ⊋ A_{G_43} ⊗ A_{G_43}` | **CERTIFIED** (`numerical`, robust) | The escape value `≥ 0.197` has margin far above residuals (`≤ 1e-13`). |
| 2.3 | **Strict supermultiplicativity** `Φ_s(G_43^{⊠2}) > Φ_s(G_43)^2` at `s ∈ {0.10, 0.25, 0.50}` | **CERTIFIED** (`numerical`, asymmetrically bracketed) | Certification structure is correct (Lemma 2C). `UB` is a Sion-dual value with `D_2`-invariant `u`, so the invariant slices are exact. `LB` uses a full-matrix-verified `W ≻ 0` with `X ∈ F_{G⊠G}` and `Z ∈ (A_G⊗A_G)^σ ∩ ℝ_{≥0} ⊆ Z_{G⊠G}`. The gap `4.7e-2` exceeds residuals by about `10^{11}`. |
| 2.4 | "Refutes multiplicativity **for all finite `s > 0`**" | **REFUTED / OVERREACH** | Certified only at three values of `s`. At `s = 0.02` and `0.05` the certified bracket is *negative* (`−6.4e-5`, `−3.4e-4`); only a first-order breakout argument supports a gap there. Write instead: "certified at `s ∈ {0.10, 0.25, 0.50}`; conjectured for all `s ∈ (0,1)`". |
| 2.5 | Class B cores `G_43B`, `G_43C` (`Z_G = ∅`) | **CERTIFIED** | The certificate logic is sound. `⟨w_q, b_p⟩ = 1^⊤b_p` holds identically in `ℚ[u]`, so `⟨w_q^σ, z⟩ = σ(ϑ^2) = 1.623 > 0` on `A_G^σ`. Meanwhile `max w_q^σ < −8`, contradicting `z ≥ 0`. |
| 2.6 | `H_331` Class B | **CERTIFIED WITH PRECISION FIX** | The Farkas part is exact (`K(u_2)` symmetric, `Ky > 0`, `Σy < 0`). However, `Z_{H_331} ⊆ {z ≥ 0 : K(u_2)z = 1}` presupposes **ϑ-tightness**, which is certified only *numerically*. Tag: "Class B conditional on `ϑ(H_331) = ϑ^3` (numerical)". "Inclusion-minimal" is minimal **w.r.t. the proxy test only**: proxy feasibility after restoring a vertex does not imply admissibility. |
| 2.7 | `G_43B ⊠ C_7` is Class B | **CERTIFIED** | Marginal argument checked below (§2, Lemma A). Uses `σ_2(ϑ_7) = 1.274 > 0`. |
| 2.8 | **Thm NP-Prod** | **CERTIFIED WITH PRECISION FIX** | The proof is valid as a conditional theorem (pushforward, then Row-Sum marginal, then `σ_2`-equivariance). Fixes: (i) every graph involved must have `ℚ(u_1)`-rational `A_·` and `ϑ(·) ∈ ℚ(u_1)` so that `σ_2` acts. (ii) It relies on the repo pushforward lemma `f_*(F_M) ⊆ F_N` for ϑ-tight cohomomorphisms (`r7_tight_fill.md` §13), which is not re-derived. (iii) Applying it to `K_42, G_43, MELODY_48, …` needs an **exact** non-proportionality certificate, because `γ(G) > 0` is numerical. Use an exact LP `A_G ∩ {x^σ = c x} ∩ ℝ_{≥0} = ∅` over `ℚ`. |
| 2.9 | **Thm RowSum-Farkas** (7 three-term certificates) | **CERTIFIED** (scope as stated) | Code read. The reduction is rigorous. Proportional components have `x_t = μ_t r_t` with `r_t ∈ ℚ^n` (Hilbert 90 descent), so the marginals `q_t` are rational. A `ℚ(u_1)`-vector lying in a `ℚ(u_1)`-defined real span satisfies the span equations identically in `K`, which splits into 3 rational equations per row and silently imposes all three embeddings. The Farkas vectors are verified exactly in `Fraction`. |
| 2.10 | "4-term `Iter2` integer MILP **INFEASIBLE** at `[49,49,49,49]`" | **REFUTED / OVERREACH** | In `t2_part2c…py` the MILP runs with `time_limit = 10 s` and `milp_feas = (status == kOptimal)`, so **a timeout is reported as "INFEASIBLE"**. The component sizes `[49,49,49,49]` are also an arbitrary placeholder, not a family. Withdraw; at most report "continuous LP feasible; integer status unresolved". |
| 2.11 | **Thm ClassB-DeadEnd** | **CERTIFIED WITH PRECISION FIX** | The logic is sound. Item 1 needs `ϑ(H) ∈ ℚ(u_1)` (or a specified extension of `σ_2`) for "`σ_2(ϑ(H)) > 0`" to be meaningful. Item 2 is fine. |
| 2.12 | `Thm BD-Fin` Farkas LP unchanged (`−0.30284`), controls pass | **CERTIFIED** | As predicted by preflight Lemmas 2A and 2B. |
| 3.1 | **Thm T3.1** `S_k`-isotypic 4-block decomposition | **CERTIFIED** (proof sketch plus exact instance check) | The representation-theory count is consistent; `K_6^c, k=5` was verified at rank `207 = 207`. |
| 3.2 | **Thm T3.2** integer-`k` Kronecker supermultiplicativity and dominance | **CERTIFIED** | Checked: product slots satisfy the synchronous relations. `Γ_r(τ_1⊗τ_2)` is a principal submatrix of `Γ_r(τ_1)⊗Γ_r(τ_2)`. Averaging over `S_{k_1k_2}` is legal. `P_u = Σ_i E_{i,u}` is a projection. The `liminf` follows because `k = 1` is always feasible. |
| 3.3 | **Thm T3.3** hypergeometric thinning | **CERTIFIED WITH PRECISION FIX** | Exact for *exactly feasible* integer-`k_2` states. The `k = 352` SCS point is only approximately feasible (M2 residual down to `−2.4e-5`), so T3.3's positivity transfer does **not** certify it. The `k = 351` certificate stands on its own direct 797-block check (3.5). The "`Ω((k_2−k_1)/k_2)` lift" is heuristic. |
| 3.4 | **Prop T3.4** large-`k` slackness | **CERTIFIED WITH PRECISION FIX** | It is a scaling explanation plus numerics, not a proof that the non-trivial blocks are slack for every feasible `y`. Retag as `heuristic + numerical`. |
| 3.5 | **Thm T3.5** `G_27` root `≥ 351^{1/3} = 7.0540 > 7` | **CERTIFIED** (`numerical`, modulo float64 Wedderburn basis) | The cardinality-nullvector caveat is handled correctly **provided**: (i) an exact rational projection onto the 92 integer-coefficient cardinality equations is performed (`min y = 9.8e-13` survives a `1e-16` shift); (ii) the 40 null directions are `y`-independent combinations forced by those equations (true: e.g. `(−k, 1, …, 1)`); (iii) the non-null floor `8.0e-7` (relative) beats basis error `2e-14` by a factor of about `10^7`. Upgrade to exact is feasible: **every irreducible representation of a Weyl group (incl. `W(E_6)`) is realizable over `ℚ`**, so a rational basis exists. |
| 3.6 | "Level-2 coupled-anchor route **permanently closed**" (C_7 locked because Gate 0(a) failed) | **REFUTED / OVERREACH** (as a statement about `C_7`) | Haemers-blindness on `G_27` (failing to reach 7) does not imply blindness on `C_7`, where rank bounds are useless anyway (Stage 34 already notes that 34-T1.4 "proves nothing directly about `C_7`"). **Gate 0(b) passed:** coupled anchors break the flat pair-kernel witness that *proved* `root = ϑ` for the six-block system. So **whether `lim SyncNPA_2^{comm}(C_7^{⊠n})^{1/n} < ϑ` is open again.** Caveat: the relaxation is `⊠`-supermultiplicative, so finite-`n` evaluations only **lower**-bound the root. Only an all-`n` analytic dual could prove `root < ϑ`; finite runs can only kill the route. |
| 4.1 | **Thm 4.1** single-line decomposition | **CERTIFIED** | Proof checked, including the bilinear identity (⋆), the two-mode choice of `d_u`, and `k ≥ 3`. Exhaustive small-field checks agree. |
| 4.2 | **Thm 4.2** (1)(2): `ΣR_m ≥ 36`, at most one `R_m < 9`, equality iff `⟨9⟩_4` | **CERTIFIED** | Every inequality in (1) was re-derived (§4). "Refutes Lemma 4B" should read: **Lemma 4B's implication is true, but its hypothesis (all `R_m ≤ 8`) is unsatisfiable.** The shortcut is closed; the lemma is not refuted. |
| 4.3 | **Thm 4.2** (3): `∏R_m^{θ_m} ≥ 9` for `max θ ≤ 0.7304` | **CERTIFIED** (computer-assisted; MILP and enumeration → Audit B) | Inequality (2) re-derived. This is a lower bound on the **flattening certificate**, not on `F^θ`. |
| 4.4 | **Thms 4.3 / 4.4** "all common-flag 2-step filtrations closed `> 9`" | **CERTIFIED WITH PRECISION FIX** (substantive) | What is proved: the **generic filtration formula** `ζ(r,s;d) = max_{p ≤ d/4} 2^{h(p)+…}` is `> 9` under the forced `r ≥ 6` (`d=1`), `r ≥ 3` (`d=2`), `r + s ≥ 10`. But that formula is an **upper** bound on `ζ^θ(g·T)`. A specific tensor whose flag-adapted support is sparse can have a much smaller max-entropy value. The theorems close this **coarse certificate**, not the strata. |
| 4.5 | **Thm 4.5(1)** Haemers lift: `Φ_θ(G_27) ≤ 7^{θ_0}27^{1−θ_0} < 9` for `θ_0 > 0.8138` | **CERTIFIED** | The bound is exact via `F^θ ≤ ∏R^θ`, and `T^{Haem}` is clique-fitting with ranks `(7,27,27,27)`. **The `G_27` positive control is therefore formally PASSED in this corner.** |
| 4.6 | **Thm 4.5(2)** subadditivity `F^θ ≥ R_0^{θ_0+θ_3}` and the `C_7` consequences | **CERTIFIED WITH PRECISION FIX** | Derivation checked: whiten mode 0, then `S(ρ_{123}) = S(ρ_0) ≤ ΣS(ρ_i)`. `minrk_ℂ(C_7) = 4` because `ℋ_f(C_7) = 3.5` and `χ̄(C_7) = 4`. Proved: single-copy `Φ_θ(C_7) > ϑ` for symmetric tails with `θ_0 > 0.8138`; regularized `≥ ϑ` only when `θ_0 + θ_3 ≥ 0.9573`. The executive summary's "collapses into Bucket 16 on `C_7^{⊠n}`" for the **whole** corner is an overreach. For `θ_0 ∈ (0.8138, 0.9359)` the regularized value is **not** shown `≥ ϑ`; the report's §4.3 concedes this. |
| 4.7 | Decision "**BURY H3**", Step 4 stays locked | **REFUTED / OVERREACH** (→ **PARK with one targeted test**) | Nothing shows `Φ_θ(G_27) = 9` in the central region (the §4 sliver list concedes ≥3-step, distinct-flag and non-Gibbs gaps). In the corner the `G_27` gate *is* passed. Any fixed `θ` gives a valid `Θ` bound. So a **single certified Step-4 probe on `C_7^{⊠2}` at corner `θ`** is logically warranted. Live window: `θ_0 ∈ (0.8138, ≈0.902)` with symmetric tails. There the subadditivity floor `13^{θ_0+θ_3}` is `< 11.0069` (`13^{8/9} = 9.78` at `θ*`). Prior is low: all lift-type tensors give `≥ 15.17`, and success needs modes 1–3 to be unstable. A certified `ζ^θ < 11.006916` would still prove `Θ < ϑ`. |
| 4.8 | Full-`27^4` Kempf–Ness / Danskin / grid audit | **CERTIFIED** (`numerical`, diagnostic) | A semistable-plateau explanation consistent with Thm 4.2. |

**Tally (Tracks 1–4, 31 graded rows; see §5.3 for the combined 5-track tally):** 19 CERTIFIED · 8 CERTIFIED WITH PRECISION FIX · **4 REFUTED / OVERREACH** (2.4, 2.10, 3.6, 4.7). Separately, the "`> 19` by 3 ranks" phrasing inside 1.4 is withdrawn. No core theorem is false. The overreaches are scope, quantifier and decision claims.

---

## 1. Track 1 notes

- **T1.A proof chain.** (i) The `F_16` witness gives a ring map `ℤ[ζ_5] → F_16` (`ζ ↦ x^3`, of order 5), so any certificate has `y(0) ∈ (2)`. (ii) The set `I` of attainable `y(0)` is an ideal. (iii) `N(I) | N(α)` for all `α ∈ I`, so `gcd N = 16 = N((2))` forces `I = (2)`. (iv) `2 ∈ I` maps to a nonzero `y(0)` in any field of characteristic other than 2. All three Step 12 supports are now closed in odd characteristic and in characteristic 0. This is the *same-support diagnostic* of Lemma 1A.
- **What was not tested.** The preflight (Lemma 1C) gated the 2,401v search on a 196v block solution. No block solution exists, so the 2,401v search was correctly not run. One more remark: the 56-vertex blocks `C̄_7[K̄_8]` (1,372 copies) are **not** an obstruction. Their minrank `19` is achieved by 8-fold colourings, since `χ_8(C_7) = 2·8 + ⌈8/3⌉ = 19`. So the 196v block remains the first non-trivial necessary condition.

## 2. Track 2 notes

**Lemma A (Row-Sum marginal for the theta body; proved here, supporting 2.7, 2.8 and 2.11).**
- Let `x ∈ TH(G⊠H)`. Take an orthonormal representation `(u_i)` of `Ḡ` with handle `c_1`, and the ϑ-optimal representation `(v_j)` of `H̄` with handle `c_2`, so that `(c_2·v_j)^2 ≥ 1/ϑ(H)` for all `j`.
- `(u_i ⊗ v_j)` is an orthonormal representation of `Ḡ * H̄`, the complement of `G⊠H`.
- So `Σ_i (c_1·u_i)^2 · (1/ϑ(H)) Σ_j x_{ij} ≤ Σ_{ij} x_{ij}(c_1·u_i)^2(c_2·v_j)^2 ≤ 1`. Hence the marginal `p = ϑ(H)^{-1} Σ_j x_{·j}` lies in `TH(G)`. Its sum is `ϑ(G)` when `x` is optimal, so `p ∈ F_G`.
- By linearity the marginal maps `A_{G⊠H} → A_G`. Since `ϑ(H) ∈ ℚ(u_1)`, conjugation maps `A^σ_{G⊠H} → σ(ϑ(H))·A_G^σ`.

**Other notes.**
- **2.9 check (code-level).** `test_rowsum_fiber_obstruction` builds `K`-identities for non-pivot columns and splits them into `(1, u, u^2)` coefficients, with `q_{j,g} ≥ 0` and `Σ_g q_{j,g} = 1`. The Farkas vector is rounded to `10^{-7}` denominators and re-verified exactly: `b^⊤y < 0` and `A^⊤y ≥ 8.6e-4`. This is sound. The weights `w_j = ϑ(A_j)/ϑ(H)` fix `ϑ(H) = ϑ(U)/ϑ(G)`, so "every `H`" means every `H` with that forced `ϑ`, which is correct.
- **2.10 defect (code-level).** `hm.setOptionValue("time_limit", 10.0)` with `milp_feas = (st == kOptimal)`; a time-limit status is indistinguishable from infeasible in the JSON (`integer_MILP_feasible: false`). **Required fix:** record the HiGHS status string, and report "INFEASIBLE" only when the status is `kInfeasible`.
- **What Track 2 changes.** The Galois-affinity door is certified **open** on `G_43^{⊠2}` at the invariant level. Exact Class B cores exist. The three obstruction theorems close the naive large-side families, so the Farkas LP cannot move without a **catalytic inadmissible-to-inadmissible** or **non-proportional large-side** relation. This fully matches preflight Lemmas 2A and 2B.

## 3. Track 3 notes

- **The sharpest consequence missed by the report (3.6).** TRACIAL.md proved `root = ϑ` for the six-block system **using the flat pair kernel**. Track 3 shows that kernel *fails* coupled-anchor `M_2` from `k = 8` at `d = 2`, and is capped at `≤ 2.7416^d` for all `d` (Stage 35 Thm 35-T1.2).
- So there is currently **no proof** that `SyncNPA_2^{comm}(C_7^{⊠n})^{1/n} → ϑ`. If the root were `< ϑ`, it would bound `Θ(C_7)`. There is no W32.3 paradox, because the relaxation is supermultiplicative rather than submultiplicative.
- Because `lim = sup`, proving `root < ϑ` needs an **all-`n` tensorizing dual**. Computations can only refute the route, by exhibiting feasible families approaching `ϑ^n` (e.g. S5(a)-type non-flat kernels).
- This is a narrow but genuine reopening. It should be logged as an open question, not as a closed route.
- **T3.5 rigor path.** The status matches Stage 34's bar today. It upgrades to `computer-assisted (exact)` with a rational `W(E_6)` basis (guaranteed to exist) plus an exact rational cardinality projection.

## 4. Track 4 notes

- **Thm 4.2(1) re-derivation.**
  - Mixed-line columns lie in `W_{m,L}` because `λ = 1` (two collinear points have a unique common clique extension). Thm 4.1 then applies per line.
  - For `v ∈ B`, at most one mode omits `v` from `U_m`: omitting two modes `m ≠ m'` contradicts `v ∈ U_{−m}`.
  - For `v ∈ A`, some line-vector has `v` in its support, so `A ⊆ S_m`, giving `3k_m ≥ 27 − b`.
  - Therefore `R_m ≥ b − b_m + (27−b)/3`. Summing with `Σb_m ≤ b` gives `ΣR_m ≥ 36 + 5b/3`.
  - Finally `b_{(2)} ≤ b/2` implies `R_m ≥ 9` for every mode but one.
  - Equality forces `b = 0`, disjoint full-support line vectors, `U_m = ∅`, no star terms, and `T_{vvvv} = (S_L)_{vvvv}`. So `T ≅ ⟨9⟩_4`.
- **4.4 substance.** A certificate value is `max` entropy over the **actual** support of `g·T`. The filtration formula maximizes over all weight patterns allowed by `d`, which can only be larger. So "formula `> 9`" does not exclude `ζ^θ(g·T) < 9` for sparse-support tensors in such filtrations.
- **4.7 recommendation (the only compute Track 4's evidence still warrants).**
  - Run one Step-4 probe on `C_7^{⊠2}` at `θ = (θ_0, t, t, t)` with `θ_0 ∈ {0.82, 0.85, 0.88}`.
  - Use Gibbs-dual certification. The target is `ζ^θ(g·T_0) < 11.006916`, against the floor `13^{θ_0+θ_3}` (about `9.6–10.4`).
  - Candidates need mode-0 rank 13 (`minrk_ℂ(C_7^{⊠2}) ≥ ⌈12.25⌉ = 13`) and **unstable** modes 1–3. Haemers-type lifts are excluded: they give `≥ 13^{θ_0} 49^{1−θ_0} ≥ 15.17`.
  - Alternatively, settle the window analytically by a moment-polytope lower bound on `F^θ` for `C_7^{⊠2}` clique-fitting tensors.

---

## 5. Track 5 — Ocean exact move (5A) and multi-frame port census (5B)

Audited report: `phase1_moves/TRACK5_LOWER_OCEAN_EXACT_REPLAY_AND_MULTIFRAME_PORTS.md`. I read the following code:
- `scripts/t5_ocean_certify_exact.py` (L355–L556);
- `scripts/t5_ocean_crosscheck_upstream.py` (L30–L287);
- the upstream Move 100 checker `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_mass.py` (L36–L60 and the `split`/`node`/`slot` routines);
- the pinned authors' engine on wick, `phase.GYOdWJKI/ocean/witness/compass_weight.py` L14 and L95–L167, and `verify_compass.py` L36–L96;
- the written proofs `phase1_moves/OCEAN_AUDIT.md` and `OCEAN_SLOTS.md` in Move 100.

My own independent check: I compared the two claimed champion integers as exact rationals (below). I did not replay the 1,250 rounds. That replay is Audit B's job.

### 5.1 Grade table (Track 5)

| # | Claim | Tag | Grade | Reason |
|---|---|---|---|---|
| 5.1 | `T5.A1`: pure private splits (`0/262` continuation changes, `hull=False`, depth 1250) give `Θ(C_7) > 3.258858884026`, with `2^{-192}` margin `+7.831e-5` | computer-assisted (exact) | **CERTIFIED** (conditional on the Audit B replay) | This is legal by §5.2 (L5.α). It is the same mechanism as the upstream `--adaptive` mode (`ocean_mass.py` L38–L60, L451–L480, L513), with a new fixed table. |
| 5.2 | `T5.A2` champion: splits plus 614 ℝ^81 public-completion overrides give `Θ(C_7) > 3.25885888404125`, with margin `+1.513e-2` | computer-assisted (exact) | **CERTIFIED** (conditional on the Audit B replay) | This is legal by §5.2 (L5.β). The overrides are a continuation table in the authors' native format. Decoding does not depend on that table. |
| 5.3 | "Zero-shared-code" dual compilers agree "to all 16 digits, `diff = 0`" | computer-assisted | **CERTIFIED WITH PRECISION FIX** | The two arithmetic engines are independent: Move 100's re-implementation (`ocean_mass.py` lineage) and the authors' `compass_weight.weight`. They do share the policy decoder, the split-key enumeration (`reg_tree`, certifier L279–L313 and crosscheck L128–L162) and the Move 100 terminal file. The meaningful evidence is the **exact rational discrepancy**: `94982961668851164797318150640906210919116843587737616881/2^192 − 1513165879300505608535217026945684719227249021318/10^50 = 5.06e-30` (relative `3.34e-28`). This shows the two engines take different rounding paths. Float64 `diff = 0` carries no information. A shared decoder bug cannot make the result unsound: every decoded index is range-checked, so a bug would only yield a different *legal* schedule. |
| 5.4 | `hull=False` is "strictly stronger than Move 101's convex-hull mixture rule" | — | **OVERREACH (reversed)** | `hull=False` is legally *more conservative*: it needs no mixture `B(q)` and no fresh independent realisation per factor. For a fixed schedule it is numerically *weaker*: `split` asserts `best >= total` under hull (certifier L375–L388), and the float64 ablation gives `0.1338` with hull versus `0.1272` without at `3.258858884021`. Rewrite as "legally simpler, numerically conservative". |
| 5.5 | The `δ` is `1,282×` the Opus Lemma 5A estimate | numerical | **CERTIFIED** | My Lemma 5A value (`≈1.6e-14`) was a heuristic for Move 118's mechanism: BPTT over the final `K = 15` rounds with continuations frozen. Track 5 breaks both premises, with full-horizon splits and retuned completions. My estimate was never a ceiling, and I should not have used it as a prior on `δ`. |
| 5.6 | `T5.A3` float preview at `3.25885888404631` | numerical | **CERTIFIED** (correctly labelled as uncertified) | — |
| 5.7 | Lemma 5B.1 (`D_1` port ceiling) | proved | **CERTIFIED** | The two sets are disjoint subsets of `D_1(I)` by definition. The bound `|D_1(I_tandon)| = 8` is a computer count. |
| 5.8 | Lemma 5B.2 (offset trichotomy) | proved | **CERTIFIED WITH PRECISION FIX** | See §5.2 (L5.δ). The partition and the placement `u_A ∈ A∖B`, `u_B ∈ B∖A` in classes 2–3 are correct. Three parts need fixing. "Adds no new odd cycle `≥ C_5`" is false. The perfect-matching clause is irrelevant. The zero-lift statements hold for one port at a time only. |
| 5.9 | 5D census: 91 pairs × `64,538,880` automorphisms, CORE_ACT distribution `{10:1, 6:2, 4:11, 3:19, 2:35, 1:23}`, `G_712` the "unique global champion" | computer-assisted (exact) | **CERTIFIED WITH PRECISION FIX** | The group orders check out: `|D_7 ≀ S_5| = 14^5·120 = 64,538,880`, `13·14/2 = 91`, and 6D `46,080·117,649 = 5,421,265,920`. "Unique global" must be scoped to *automorphic 2-frame unions of the 13 curated 367-IS orbits*. It does not cover all maximum independent sets or non-automorphic pairs. I did not replay the census. |
| 5.10 | `ϑ(G_712) ∈ [368.824070, 369.060283]` "certified" | numerical | **CERTIFIED WITH PRECISION FIX** | The lower bound is valid as a blow-up argument: the classes are independent and quotient edges are conservative, so `G ⊆` the blow-up and `ϑ(G) ≥ ϑ_w(H)`. However, the value is a CLARABEL float with no rational rounding. The upper bound is a float `eigvalsh` dual (`λ_max(J−Y)`, `t5_g712_deep_audit.py` L203) on the supergraph `G_727`, valid by induced-subgraph monotonicity. Tag both ends as numerical, with error well below `1e-6`. |
| 5.11 | `G_712` "strictly surpasses both `G_710` (`135,822`) and `G_bridge900` (`136,119`) in `ϑ²`" | — | **OVERREACH** | The lower bound gives only `368.824070² = 136,031.19 < 136,118.94 = 368.943²`. `G_712 > G_710` is established. `G_712` versus `G_bridge900` is undetermined: only the upper bracket end `136,205.49` exceeds it. |
| 5.12 | Quotient `α_w(H^{⊠2}) = 134,714 / 134,717 / 134,698 / 134,705`, "exact/OPT" | computer-assisted | **CERTIFIED WITH PRECISION FIX** | No `mip_rel_gap` or `mip_abs_gap` is set (`t5_g712_deep_audit.py` L91–L110, `t5_multiframe_theta_and_mis.py` L94–L113). HiGHS's default `mip_rel_gap = 1e-4` lets "Optimal" stand up to `≈13.5` below the true optimum at this scale. The incumbents are exact lower bounds; the optima are certified only to within `+13`. Set `mip_rel_gap = 0`. These are lower-bound *constructions* either way. Every conclusion survives, since each value remains `≥ 384` short of `135,101`. |
| 5.13 | 6D MILP `α(A ∪ gB ∪ br_{1,1}) = 1,120` (and `1,109`), Optimal | computer-assisted (exact) | **CERTIFIED** | At `α ≈ 1,120`, `1e-4` relative equals `0.112` absolute, which is below 1, so integrality makes "Optimal" exact. The status is recorded as `Optimal`, not a time limit. The content is "no lift over `|A|`", since `α ≥ |A|` trivially. |
| 5.14 | 3-frame: `max_triple CORE_ACT = 1`, and distinct-frame `AC + BC ≤ 5` | computer-assisted (exact) | **CERTIFIED** (scoped) | Scope: fixed `(A,B) = G_712` and `C ∈ Aut·X_tandon`. I did not replay it. |
| 5.15 | NO-GO on blind `d = 10` grinding | decision | **CERTIFIED** | The action is the same either way: any `d = 10` claim needs an exactly verified code of size `≥ 135,101` (`3.258858884^{10} = 135,100.06`), and none of the evidence points to one. |
| 5.16 | "Exact mathematical escape condition: beating Ocean via finite-block multi-frame packings *requires* (i) collective cavities or (ii) prefix-grammar constructions", and the "idealized 10-port square is 312 short" | — | **OVERREACH** | This is not proved. The only rigorous cap is `α(G_712^{⊠2}) ≤ ϑ(G_712)² ≤ 136,205 > 135,101`, so the 2-frame `d = 10` route is formally **open**. The quotient values, the ILS plateau at `134,689` and the `+100` square are lower-bound evidence and heuristics. Restate it as a research heuristic. |
| 5.17 | Opus 5C: lattice `A_{n−1}^*` dropped | governance | **CERTIFIED** | — |

### 5.2 Legality lemmas for the Ocean witnesses (the load-bearing part)

**L5.α — private splits are legal (proved from the audited grammar).**
- Move 100's private induction (`OCEAN_AUDIT.md`, "Private coordinates", ¶2) reads: *"At each active position place a previous slot on those blocks, with its own auxiliary space shared by its two halves … No separation between unrelated slots is assumed."* Hence any previous-round slot of the left child's width may occupy an active join position.
- The certifier enforces exactly this:
  - The width is checked: `0 <= j < len(current[width(a)])` (L404). Tables are range-checked at load (L319–L336).
  - Only originally active positions are overridden (`if j != -1`, L400).
  - Both halves `p,q` come from the same `j` (L405).
  - The previous round is read only, because `current` is rebound after the comprehension (L529).
- With `hull=False`, `split` returns the exact subsums `(total − v, v)` (L375–L388).
- The Move 100 checker's `--adaptive` mode already substitutes these indices round by round from a stream, so this is the audited mechanism with a new fixed table.
- The tables are stationary, so the schedule is realisation-independent.
- The private join and leaf separation assertions (L163–L232) do not depend on which slot fills an active position.

**L5.β — ℝ^81 public-completion overrides are legal (proved from the audited grammar).**
1. *Decoding is continuation-blind.*
   - `OCEAN_AUDIT.md` ("Public coordinates", last ¶) reads: *"Only after a raw alternative is chosen, fill the unreserved positions … according to its free count and sign bin. Use a rotated initial product, a rotated earlier slot with fresh auxiliary space, or leave the positions entirely free … Earlier witnesses survive. Distinct fillings of a single alternative separate by induction."*
   - `checks/ocean_decode.py` contains no reference to fills or continuations (grep: zero hits).
   - The raw plans `P[k,j]` are unchanged: the `"branch"` field is copied (crosscheck L207–L208), and `atoms.json` is SHA-pinned.
2. *Every override is one of the three permitted fills.* The certifier asserts `−2 ≤ a < |current[n]|` and `q ∈ {0,1,2,3}` (L348–L351 and L481). Here `a = −2` means free, `a = −1` means the rotated initial product and `a ≥ 0` means a rotated previous-round slot.
3. *Sign bookkeeping is sound for any choice.*
   - Signs multiply over disjoint intervals (`OCEAN_AUDIT.md`, "Independent choices of reference blocks make signs multiply"), and rotation `f^q` cycles the four entries.
   - A free fill resets to the zero sign (L483–L487).
   - This is the identical code path upstream uses for the book's *own* continuation table, which already contains non-default `(a,q)` maps keyed by sign index: `compass_weight.py` L150–L167, `rules.get(str(signs.index(x)), (default, 0))`. `verify_compass.validate` accepts the modified table.
4. The finite filling argument (`OCEAN_AUDIT.md`, "Prefixes and the rate") needs `d(w) > 0` and a finite layout. Neither depends on which legal fill is chosen.

**Consequence.** Terminal weight `> 1` at `t = 3.25885888404125` gives `a_n ≥ r^n min_{j<M} a_j r^{−j}` for some `r > t`, so `Θ(C_7) > 3.25885888404125`. This is computer-assisted (exact), conditional only on correct execution of the pinned replay.

**L5.γ — Ocean-lane ceiling (proved, prior art).** The Move 100 output-cover certificate (`OCEAN_AUDIT.md`, "How far can tuning go?", `data/ocean372.txt`) bounds *every* schedule in this whole-block/whole-star grammar by `372^{1/5} = 3.26669500135`. That includes arbitrary splits, completions, branches and prefix operations. Tuning Ocean therefore cannot reach `ϑ(C_7)` or close the corridor. The remaining lever is bounded by `0.00783` in rate.

**L5.δ — correct statement of the 5B.2 trichotomy (proved).** Let `v ∈ D_1(A) ∩ D_1(B)`.
- **Class 1 (`Δ = 0`).** `u_A = u_B = o ∈ A∩B`, and `o` is **isolated** in `G[A∪B]`. One dead port forms a `K_2` with `o` and changes neither `α` nor `ϑ`; no perfect-matching hypothesis is needed. If `m ≥ 2` dead ports on `o` are pairwise non-adjacent, they add `m − 1`.
- **Classes 2–3.** `u_A ∈ A∖B` and `u_B ∈ B∖A`. Otherwise `v` would have two neighbours in `B` (or two in `A`), contradicting `v ∈ D_1`.
- **Class 2 (`u_A ∼ u_B`).** `v` plus any `u_B→u_A` core path of length 3 is a `C_5`, so the claim "no new odd cycle" is false. The correct statement is: `v`'s only two neighbours in the core are adjacent, so `v` lies on no *induced* cycle of length `≥ 4`. A single such port therefore keeps the bipartite core perfect and cannot raise `ϑ`.
- **Class 3 (`‖Δ‖_∞ = 2`).** This class can create odd holes.
- All "zero-lift" claims concern **one port at a time**. Ports added together, which may be adjacent to each other or share anchors, need a joint check.

### 5.3 Combined tally (all 5 tracks, 48 graded rows)

- **Track 5 (17 rows):** 9 CERTIFIED · 5 CERTIFIED WITH PRECISION FIX (5.3, 5.8, 5.9, 5.10, 5.12) · **3 OVERREACH** (5.4, 5.11, 5.16).
- **Tracks 1–5 combined:** **28 CERTIFIED · 13 CERTIFIED WITH PRECISION FIX · 7 REFUTED / OVERREACH** (2.4, 2.10, 3.6, 4.7, 5.4, 5.11, 5.16).
- No certified theorem or certificate is false. Every overreach is a scope, quantifier, comparison or decision claim.

### 5.4 CORRIDOR_MOVED ruling

**CERTIFIED at `Θ(C_7) > 3.25885888404125`** (`δ = +2.025e-11` over `3.258858884021`). Tag: computer-assisted (exact), outside Lean. Lean remains at `3.258840066218353`.

The ruling is conditional on Audit B (`synthesizer-verifier`) independently reproducing, from the policy with `xz_sha256 = ff5c824fa178…6a61` and `raw_json_sha256 = 9a0fc13db184…1cbe`, both of:
- `2^{-192}` margin `94982961668851164797318150640906210919116843587737616881`;
- `10^{50}` excess `1513165879300505608535217026945684719227249021318`.

The replays must run at depth 1250, with `hull=False` and `switch_round = 100`, and both pinned-input SHA checks must pass.

Fallbacks:
- If Audit B reproduces only the splits-only policy (`2c8f1ec7…662e`), the ruling falls back to **`3.258858884026`**.
- Neither witness is refuted on legality grounds, by L5.α and L5.β.

Upper bound: unchanged. `Θ < ϑ` and `Θ = ϑ` both remain open.

**Required repairs before the claim lands in the repo:**
1. *Reproducibility.* Both certifying policies currently exist only in wick `scratch/move152_t5/`. Archive them outside scratch (or commit the ~1 MB `.xz` as a certificate input, with its SHA in `data/t5_ocean_exact_cert.json`). Without them, no one can re-derive the claim from the repo.
2. Rewrite the wording of 5.3 ("independent arithmetic, shared decoder", with the `3.3e-28` rational discrepancy), 5.4 (reversed) and 5.11 (the `G_bridge900` comparison is undetermined). Downgrade 5.16 to a heuristic.
3. Set `mip_rel_gap = 0` for the weighted `α_w(H^{⊠2})` runs (5.12).

### 5.5 Constructive mutation hooks (fix-it, not kill-it)

| Hook | Lever | Legality status | What it changes |
|---|---|---|---|
| M1 | Exact replay of the float preview at `3.25885888404631` | Legal (same grammar) | Another `+5e-12` if the integer margin stays positive |
| M2 | `hull=True` on top of the champion, using Move 101's mixture rule with fresh independent realisations per disjoint factor | Legal under `OCEAN_HULL` | Float64 gives `0.1338` versus `0.1272` at the same rate. This is extra slack, convertible into `δ` |
| M3 | Per-round (non-stationary) continuation tables and depth beyond 1250 | Legal: previous-round reads only, and the same induction | Further `δ` in the same grammar |
| M4 | `"branch"` (public plan alternates) | **Needs new decoding**: changes `P[k,j]`, so `ocean_decode.py` must be re-run on the new plans | The largest lever within Ocean |
| M5 | All of M1–M4 are capped by L5.γ at `3.266695` | — | Reaching `ϑ` needs cuts inside blocks or a different alphabet. This is the only Ocean-family route that escapes the 372-cover. |
| M6 | 5B: settle `G_712` versus `G_bridge900` with rationally rounded quotient and dual certificates. Attack `α(G_712^{⊠2}) ≥ 135,101` only through joint-port ILS seeded from class-3 ports | Open (5.16) | Would turn the formally open `d = 10` 2-frame route into either an exact code or an exact `ϑ²`-based exclusion |
