# Move 151 · Phase 0 · Chair 6 (`adversarial-repair`) — Calibration Quartet & 10-Gate Torture-Test Rubric

_Author: Chair 6 `adversarial-repair`, 2027-01-02. Base: HEAD `f78da16d7` (Move 150). Scope: every Phase 1 proposal, upper (`Θ < ϑ`), lower, or equality._

**Corridor (unchanged):** `3.258858884021 (Ocean) < Θ(C_7) ≤ ϑ(C_7) = 3.3176672073940954`. Lean: `3.258840066218353` (`scripts/calibration_suite.py` L20–30). Both `Θ < ϑ` and `Θ = ϑ` are **open**.

**Tags used:** `proved` (written, elementary, or repo theorem cited) · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`. Every constant below was recomputed in this session with `python3 -B -W error` against `scripts/calibration_suite.py` (`numerical`, double precision, agreeing with the closed forms).

---

## 0. Submission form (fill it in before Gate 1, or the proposal goes back without review)

1. **Implication statement, with quantifiers.** What exact inequality on `Θ(C_7)` (or exact code family) follows if the proposal succeeds? Write it as `∀n ≥ n_0: α(C_7^{⊠n}) ≤ (ϑ − ε)^n` with `ε` explicit, or as `∀ε ∃ code of rate > ϑ − ε`, or `Θ ≥ x` with `x > 3.258858884021`. "Moves a diagnostic" does not count as an implication.
2. **Broken assumption.** One sentence in the form *"escapes Bucket(s) `[X]` because it drops assumption `[A]`"*, backed by both `scripts/atlas_query.py --search` and `scripts/archive_search.py` hits (AGENTS.md rule 2).
3. **Outcome table.** What changes if it succeeds, if it fails, and if it stalls. If all three lead to the same next action, skip the proposal and take that action.
4. **Gate self-scores** G1–G10, with the numbers requested below.

---

## 1. Gate 1 — `W32.3` complement-sacrifice window and the `W32.3` paradox (upper-bound proposals)

**Fact (proved, elementary).** `C_7 ⊠ C̄_7` contains the 7-vertex independent diagonal `{(i,i)}` (verified: `verify_independent_set`, 0 conflicts). So **every** function `Φ` with `Φ ≥ α` that is `⊠`-submultiplicative on the single pair `(C_7, C̄_7)` satisfies `Φ(C_7)·Φ(C̄_7) ≥ 7`. This needs only submultiplicativity on that pair. It does not need `Φ` to be a spectral point.

**Refined window (proved, elementary; new in this rubric).** Suppose a spectral point (or any monotone submultiplicative `Φ ≥ α`) proves `Θ(C_7) ≤ x`. Then
$$\Phi(\overline{C_7}) \in \Big[\tfrac{7}{x},\ \min\big(\Phi(C_5),\ \tfrac{7}{3}\big)\Big].$$
- Lower end: `7/x` from the diagonal.
- Upper end `Φ(C_5)`: `C_7 → C_5` is a homomorphism (map `[0,1,2,3,4,0,1]`, checked), so `C̄_7 ≤ C_5` in Zuiddam's cohomomorphism order.
- Upper end `7/3`: `χ̄_f` is the maximum point of `Δ(𝒢)` (`f(G) ≤ χ̄(G^{⊠n})^{1/n} → χ̄_f(G)`), and `χ̄_f(C̄_7) = 7/3`.
- **Numbers:** `x = ϑ` gives `7/x = 2.109916`. `x = 3.30` gives `2.121212`. `x = 3.28` gives `2.134146`. **`x = 3.2589` gives `2.147964`.**
- The calibration script's window `(2.109916264, √5]` (`calibration_suite.py` L27–28, `check_w32_window` L137–154) is the **loosest** version. A proposal claiming a gap near the Ocean bound must put `Φ(C̄_7) ≥ 2.148`, which is **1.8% above `ϑ(C̄_7)`**.

**The `W32.3` paradox (proved).** `docs/SOCRATIC_NOTEBOOK.md` L230: any `Φ ≤ ϑ` on all graphs (Lasserre, `ϑ'`, Terwilliger, NPA, any refinement of `ϑ`) that is `⊠`-submultiplicative and has `Φ(C_7) < ϑ(C_7)` gives `Φ(C_7)Φ(C̄_7) < 7`. That is a contradiction. The mandatory gate is at L102–104.

**Test.** Report `Φ(C_7)`, `Φ(C̄_7)`, `Φ(C_5)`, `Φ(C_7 ⊠ C̄_7)`. Run `check_w32_window` using your own `Φ(C_5)`, not the default.

**Pass.** `Φ(C̄_7) ≥ 7/Φ(C_7)` holds exactly (not numerically), and `Φ(C̄_7) ≤ min(Φ(C_5), 7/3)`.

**Sharpest non-obvious trap.**
- **"Direct all-n" proofs that are secretly graph functionals.** Suppose a dimension-`n` argument (Architecture II) is *uniform over graphs*: it uses only local data of `G` and gives `α(G^{⊠n}) ≤ F(G)^n` with `F` multiplicative. Then it defines a submultiplicative `F`, and Gate 1 applies to it.
- Only arguments that use something **specific to powers of `C_7`**, which they cannot transport to `C_7 ⊠ C̄_7`, escape. The proposal must say exactly which step fails on `C_7 ⊠ C̄_7`.

**Mutation hook.**
- Either make the object non-tight on the complement side on purpose, or confine the argument to `C_7`-powers and name the `C_7`-only input.
- Note the asymmetry. `ϑ` sits exactly at the window's floor, and `χ̄_f` sits above it on `C̄_7` (`7/3`) but is `3.5` on `C_7`.
- So the only interpolation direction with any chance is one that **decreases on `C_7` while increasing on `C̄_7`**. Vrana's log-convex interpolation goes the wrong way on vertex-transitive graphs (`D(G) ≥ 0`; `SOCRATIC_NOTEBOOK.md` L128–132).

---

## 2. Gate 2 — `C_5` and nonlinear keyed-flat `C_5^{⊠4}` non-overkill (all proposals)

**Anchors.**
- `Θ(C_5) = √5`, and it is attained: `5·K_1 ≤ C_5^{⊠2}` with `V_2 = 0`.
- The keyed-flat 25-code `c5_nonlinear_keyed_flat_4d` is at `calibration_suite.py` L117–134, verified with 0 conflicts.
- Move 94: all `2,330/2,330` switched `C_5^4` 25-codes keep `v_1 ≡ 1` and `v_2 ≡ 1`. `max|F|/M` drops to `0.60`, and **`2,180/2,330` are chiral**. See `research/08_open_exploration/2026-12-27_move94-wiles-cubic-galois-tensor-s0123-sandwich-and-c5-4-switched-census/README.md` L13.
- Move 133 census (`research/08_open_exploration/2027-01-01_move133-u1-multiplicity-law-s1-n6-and-bls-cavity-milp-hybrid/REPORT_M133_U1_MULTIPLICITY_S1_N6_AND_BLS_CAVITY_MILP.md` L29–44): at **exact capacity** `C5_4_lin` has `var_m(s=1) = 0.889` and `C5_4_kf` has `0.622`, while `E_{u_1} ≡ 0` (computer-assisted, `p_err ≤ 6e-32`).

**Test.** Evaluate the mechanism on `C_5` (must give `≥ √5` for an upper bound, and exactly `√5` if claimed tight) and on **all** of: linear `C_5^4`, keyed-flat `C_5^4`, and at least one chiral switched code.

**Pass.** No statement that holds on `C_7` and "forces a gap" may also hold on any `C_5^{2k}` capacity code.

**Kills on record.**
- Global additive energy: twisted fibers give `E ≤ (10m − 8)M^3 5^{-m}` at `V = 0` (`CYCLE6_REPORT.md` Thm C6-B1; `SOCRATIC_NOTEBOOK.md` L248–252).
- The `L^∞` Fourier spike `max|F|/M` (Move 94).
- Chirality or imaginary bispectrum (Move 94).
- **`s=1` multiplicity variance `var_m > 0`.** It is non-zero on exact-capacity `C_5^4` codes, so it is **not** a non-tightness certificate.

**Sharpest non-obvious traps.**
- **(2a) Non-attainment is not a gap (proved, Precedent A1, `SOCRATIC_NOTEBOOK.md` L50–56).** `K_2 ⊔ C_5` has `Θ = ϑ = 1+√5`, yet `α < ϑ^n` at every `n`. Any argument of the form "V_n > 0 ∀n ⇒ exponential loss" must fail on `K_2 ⊔ C_5`; if it doesn't, it is wrong. Caveat: `K_2 ⊔ C_5` is not vertex-transitive. **No vertex-transitive control of this type is recorded in the repo (open).**
- **(2b) Power invariance.** `Θ` and `ϑ` are both multiplicative under `G ↦ G^{⊠k}`, so any Galois or arithmetic criterion must give the same verdict for `C_7` and `C_7^{⊠2}`.
  - The conjugates of `ϑ^2` are `(θ'')^2 = 1.6234` and `θ'^2 = 134.37` (**larger than `ϑ^2 = 11.0069`**).
  - `C_9` is silent at `k = 1` but has a positive conjugate `+3.5768` at `k = 2` (`SOCRATIC_NOTEBOOK.md` Q3, §5.3).
  - Criteria that read the sign or size of conjugates at a fixed `k` fail this test.
- **(2c) Galois quantization floors shrink (computer-assisted, M133 L46–49).** The exact algebraic floor `δ_min(d) = min|Σ c_r u_1^r − 1|` is `0.1099 (d=1,2) → 0.00836 (d=3,4) → 0.00206 (d=5) → 0.00051 (d=6)`. "Exactly forced non-zero defect at each d" is real but **not uniform**, so on its own it is not an asymptotic floor.

**Mutation hook.** The surviving separators between every `C_5^{2k}` code and `C_7^n` on record are:
- the **sign alternation across the two non-adjacency classes** (`φ_1`: `−0.098573` at `±2`, `+0.027246` at `±3`, against the single `−0.081353` on `C_5`; `SOCRATIC_NOTEBOOK.md` L231–234);
- low additive energy, positive bias `W_+`, and the `N_tr` cubic norm sum (`docs/SYNTHESIS_PLAYBOOK.md` §4, last bullet).

Rebuild failed arguments around the two-class sign structure. Do not build them on spikes, chirality, or variance.

---

## 3. Gate 3 — Haemers `G_27` positive control and the two-class split

**Anchors (computer-assisted, exact in this session).** `G_27 = SRG(27,10,1,5)` (`calibration_suite.py` L49–87). `ϑ = 9`, and `rank(I − A) = 7` over `ℝ` (L192). **`α(G_27) = 6`** (exhaustive branch-and-bound, this session). So `6 ≤ Θ(G_27) ≤ 7 < 9`.

**Test.**
- (i) **Soundness:** any generic graph functional must give `Φ(G_27) ≥ 6`.
- (ii) **Diagnostic:** report `Φ(G_27)`. Rank-type and "general-purpose gap detector" proposals must beat `9`. If they don't, they must explain why they see a gap on `C_7` but not the known gap on `G_27`.
- (iii) **Monotonicity pins:** `Φ(P_6) = 3` (`P_6 ⇔ K̄_3`, Bucket 37) and `Φ(H_8) ≤ Φ(C_7)` (the Paley(17) `H_8` pinch at `3.301694`, Bucket 43).

**Pass.** (i) and (iii) exactly. (ii) is required for rank and generic mechanisms. For non-rank mechanisms (ii) is informative, not a kill, because `G_27`'s gap is a rank phenomenon.

**Sharpest non-obvious trap: one class against two (proved, `r6_branchB.md` Thms B1 and B1′ L47, L100; `SOCRATIC_NOTEBOOK.md` L183–193).**
- On strongly regular graphs a single eigenspace handles the single non-adjacency class. On `C_7` the non-edges split into `d = 2` and `d = 3`.
- Zeroing **one** class with a timelike handle is possible, but zeroing **both** would force `Θ(C_7) ≤ 3`, which contradicts `Θ > 3.2588`.
- The cheapest Lorentzian system that zeroes both classes has rank `5` (exactly `5^n` under `D_7^n ⋊ S_n` for `n ≤ 4`).
- The capture ratio `κ_ϑ` is **not** protective: Higman–Sims has `κ ∈ [0.765, 0.810]` and still loses to Haemers.
- **Any proposal copying the `G_27` mechanism must say what it does on the second class.**

**Mutation hook.** Handle both classes with two different objects glued multiplicatively (the Crack 2B template, `SOCRATIC_NOTEBOOK.md` §6.3). The Handle-Sign Dichotomy B2.5 (`r6_branchB.md` L188) kills every single "signature + handle" functional, so the glue must be non-2-body or multi-handle.

---

## 4. Gate 4 — Ghosts: continuous waves, `G0` random sets, `V_free`

**Kills on record.**
- **Continuous waves `p_mix`, `B_4^{ent}`, flat `G_n^{flat}`, `B_2+C_2` (proved).** They satisfy every PSD, positive-map, 2- and 3-point Cohn–Elkies, fixed-level Lasserre, **linear-in-`p`**, Schur-product, Boolean-Schur-cap and trace-minor constraint at exactly `ϑ^n`.
  - Sources: `SOCRATIC_NOTEBOOK.md` L85–87; L248–249 (Trap 1, all-`s` autocorrelation); B196 (`H_2^{fiber} = 0.313/n → 0`, `move118…/TRACK2_GALOIS_SIGMA3_CUTMI_BAND.md`); B198 (`move119…/TRACK1_GALOIS_COPSD_UMBRELLA.md`).
  - Flat survivor at `n ≥ 3`: M126 `LL_3 = ϑ^3`, `LL_4 = ϑ^4` (`REPORT_M126_…md` L101–127).
- **`G0` random-set ghost (proved).** `stage34_k2_hoc_spectral/00_ADVERSARIAL_DIRECTION_AUDIT.md` L49–80.
  - A uniform random `S` with `|S| = ηϑ^n` is flat, has `u_1`-weighted conflict degree `≈ η`, and lies on the face in exponent.
  - The face-gap profile `φ(δ)` has `φ(0) = ln(Θ/ϑ)` and **`φ(δ) = 0` for all `δ > 0`**.
  - Rule (L72): if an inequality for laws or soft sets does not fail on `G0` as `η → 0`, it cannot beat `ϑ`.
- **Active-cone blindness (proved, `SOCRATIC_NOTEBOOK.md` L244–246).** A code of size `ϑ^n/n^2` has active-cone energy `n^2 − 1`, and a random set of the same size has `≈ n^2`. The random set still has `(1/2n^4)·4.717^n` unweighted edges (`3ϑ^2/7 = 4.717250`, checked).
- **`V_free` trap (numerical, M142 Track 3, `REPORT_M142_…md` L67–87).** At `d = 5`, the `{0,1}` set `S_401` with **124 internal edges** has `V = 0.09020 < 0.09521 = V(I_367)`. Being `{0,1}`-valued alone is not the integrality that matters; **strict zero-edge independence** is.

**Sharpest non-obvious trap: which "robust" versions are admissible (proved, elementary; new framing).**
- *Weighted-sparse* statements ("`u_1`-weighted conflict degree `≤ η` ⇒ small") are **false** for `η > 0`, by `G0`.
- *Unweighted-subexponential* statements ("unweighted conflict degree `≤ e^{o(n)}` ⇒ `|S| ≤ (ϑ−ε)^n`") are **equivalent** to the code statement. Greedy or Turán cleaning loses only `e^{o(n)}`.
- So robustness to `e^{o(n)}` unweighted conflicts is free. It neither helps nor hurts. The only forbidden move is weighting conflicts by `u_1^{wt}`, which hides the `4.717^n` edges.

**Test.** Evaluate the key inequality on `p_mix`, `B_2+C_2`, `G0` (`η → 0`), and `S_401`. **Pass** only if it fails on all four while holding on true codes.

**Mutation hook.**
- Use the escape clauses on record, in their exact form:
  - nonlinear Boolean idempotence `‖P_{w_3=0}(f̂*f̂ − (|I|/7^n)f̂)‖_2^2 = 0` (B196);
  - extensive `I_{π_IS} = Ω(n)` on non-product codes;
  - global cardinality coupling `|I_n| ≥ (ϑ − o(1))^n` plus Booleanity (B192).
- Each of these is **nonlinear in the indicator**, which is why ghosts can't satisfy it.

---

## 5. Gate 5 — `H0`, Bucket 16, Buckets 38–39 (upper-bound functionals)

**Kills on record (proved).**
- **`H0`, zero-on-all-non-edges** (`SOCRATIC_NOTEBOOK.md` L222). Tensor or Cartesian non-edge vanishing uses the zero-product law, which erases the `d=2` / `d=3` split. Six single-copy families are killed (L223–229):
  1. volume → `χ̄_f`;
  2. signed non-edges: `(−)(−) = (+)` breaks submultiplicativity;
  3. `I + E` drift;
  4. **3-body independent triples are not `⊠`-closed**: `{(0,0),(1,2),(3,1)}` in `C_7^{⊠2}` is independent (re-verified, 0 conflicts) although each coordinate contains edges;
  5. clique 3-tensors;
  6. Box/Hom complexes (rate `≤ 2`).
- **Bucket 16:** every submodular or subspace-dimension rank (any field, skew field, `II_1` factor, polymatroid) gives `H_f(C_7) = 3.5` and `H_f(C̄_7) = 7/3`.
- **Bucket 38:** a sub-PSD cone with `φ_K(C_7) < ϑ` breaks complement duality. A super-PSD cone gives `≥ ϑ`.
- **Bucket 39:** every finite positive-map cone factors as `c_P·ϑ(G)`.
- **B46:** partition pinching leaves only `G_p` with `0 < p < 0.1238182` unrefuted.
- **B2.5 Handle-Sign:** every signature+handle functional is `≥ min(Euclid, minrk_ℝ) ≥ ϑ`.

**Test.** Name the algebraic law that proves `Φ(G⊠H) ≤ Φ(G)Φ(H)`. If it is a zero-product law, a submodular dimension, or a cone contained in (or containing) `S_+`, the proposal is already dead.

**Pass.** It names a multiplicativity mechanism outside all three, and gives its value on `P_6` (must be 3), `H_8`, and `C̄_7` (Gate 1).

**Sharpest non-obvious trap.** "Non-PSD" is not enough. An **incomparable** cone must still satisfy complement duality (B38 escape clause). Most "new cones" are secretly `⊆ S_+` after symmetrization. Check the symmetrized cone, not the raw one.

**Mutation hook.**
- Keep track of distance class in the *value ring*: labels for `d=2` and `d=3` that multiply without a zero-product law, for example a graded or nilpotent structure. Then verify `⊠`-closure on the explicit triple above first.
- For rank routes, note that M145 reports that closing `r = 19` needs 5-atom non-Shannon inequalities or non-`0/1` Nullstellensatz parity. Those are the only rank-side mutations not yet run.

---

## 6. Gate 6 — Finite-to-asymptotic transfer and quantifier audit (all proposals)

**Core asymmetry (proved, elementary).**
- `α(C_7^{⊠n})` is **supermultiplicative**, so any single exact code proves `Θ ≥ |S|^{1/d}`.
- An upper relaxation `R_n ≥ α(C_7^{⊠n})` proves `Θ ≤ R_n^{1/n}` at a **single finite `n` only if** `R` is submultiplicative in `n`. If `R` is submultiplicative on all graphs, it is a functional, and Gate 1 applies.
- So **a finite-`n` value below `ϑ^n` for a non-submultiplicative relaxation is not evidence of anything**.
  - M126: `LL_2(C_7) = 10.937 < ϑ^2`, but `LL_3 = ϑ^3` and `LL_4 = ϑ^4` (`REPORT_M126` L101–127).
  - B44: `ϑ_3^{S_3}(C_7^d) ≥ 0.591009·ϑ^d` for all `d`.
  - B27: uncoupled conditioning gives ratio `→ 1`.

**Further traps on record.**
- **Move 142 `d ≤ 5` ambiguity** (`SOCRATIC_NOTEBOOK.md` L38–42). `V_1..V_5 ≈ 0.10` cannot tell `O(1)` from `1.018^n − 1`: `e^{0.0179·5} − 1 = 0.0936`. Conclusions about the `V_n` trend from `d ≤ 6` are numerical diagnostics, not asymptotic evidence.
- **Keller warning:** rigidity observed at `d ≤ 7` is no evidence for all `d` (`SOCRATIC_NOTEBOOK.md` L252).
- **Seam S1 crossover** (L150–156). The fluid phase at `s = 0.58` survives at `n = 5` only while no code beats `3.292`.

**Test.** The proposal writes its conclusion as a statement about `lim` or `sup` over `n`. For every fixed-`k` or `O(1)` ingredient it shows the loss per coordinate (must be `o(1)` for Branch A, or `≥ c > 0` uniformly for an upper bound).

**Pass.** The quantifier chain is explicit, and every finite-`n` number is either (a) a code (supermultiplicative, valid), (b) a submultiplicative certificate, or (c) labelled "diagnostic only".

**Sharpest non-obvious trap.** `α(C_7^{⊠n}) < ϑ^n` for every `n` (NonPerron, Move 122) has **zero** asymptotic content (`seat_psiC.md` L49–52). Any argument whose only input is "strict at each `n`" proves nothing.

**Mutation hook.**
- Turn a finite gap into a submultiplicative object: a tensor-product certificate, a matrix with entries in a product-closed class, or a Kronecker-closed cone.
- Or prove an induction with an explicit per-coordinate constant independent of `n`.
- If neither is possible, downgrade the claim to "diagnostic" and say which asymptotic question it *would* inform.

---

## 7. Gate 7 — Branch-A unbounded-complexity gate (lower-bound and equality proposals)

**Kills on record (proved, `research/06_socratic_steps/socratic_step20_theorists/seat_psiC.md`).**
- **Thm A (L29, L74–129):** no finite relation `P(C_7) ≤ Q(C_7)` in `ℕ[C_7]`, including signed recursions and dissections, certifies `Θ ≥ ϑ`. The proof is positive-conjugate Jensen at `s = θ''/ϑ = 0.384043` (checked).
- **Thm B (L145–158):** an exact embedding `H ≤ C_7^{⊠d}` caps the rate at `ϑ(H)^{1/d}`. An attained `Θ(H)` gives only a finite code. Asymptotic transfer needs `f(H) ≤ Θ(H)^{1.0446117}` (`ln 3.5/ln ϑ`, checked). `C̄_7` and `C_5` fail this.
- **Thm C (L160–175):** a fixed alphabet with finite-range gluing is maximised by a periodic word. That gives a **uniform gap per complexity class**, and quasicrystals along the dimension axis buy nothing.
- Closed constructive templates:
  - B106: fixed-width linear boundary gives rational gain, with `θ` excluded;
  - B109: one extra input per symbol;
  - B155: uniform fixed-rule restoration;
  - B165: repair at a fixed radius;
  - B54/B55: full lines and Hall replacements;
  - B185: `d = 6` weight-`≤2` shift-chains and 7-sheet cavities saturate below 1198;
  - B191: rank-2 Markov renewal below Ocean.

**Cost accounting (required).** The rate **after all costs** is `lim |S_n|^{1/n}`:
- repair or deletion of conflicts must be an `e^{o(n)}` fraction;
- padding, thinning and boundary losses per block of fixed length `d` compound as `(1−δ)^{n/d}`, which is exponential;
- "rate `ϑ − ε(k)`" at fixed `k` is a **finite** code and must beat the Ocean bound to matter.

**Numbers to beat (checked).** `⌈Ocean^d⌉`:
- `d=5`: **368** (best `367`);
- `d=6`: **1,198** (best `1,120`; unpolarized best `1,103`, M150);
- `d=7`: **3,904**;
- `d=8`: **12,722**;
- `d=9`: **41,457**;
- `d=10`: **135,101**.

**Pass.** Complexity (alphabet, range, width) grows without bound along the sequence. Every loss is charged. The mechanism is not one of the closed templates, or it violates the named hypothesis of the one it resembles.

**Sharpest non-obvious trap.** A Branch-A *family* is a sequence of finite codes, each with bounded complexity. Thm C forbids a **fixed** class reaching `ϑ`; it does not forbid growth. Proposals often cite "aperiodic" or "quasicrystalline" as the growth. Under Thm C aperiodicity at a fixed alphabet and range is worth nothing. **Only growth of `|𝒜|` or of the range `r` counts.**

**Mutation hook.**
- Let the alphabet or range grow with `n` and prove the loss per coordinate is `o(1)`.
- Use intermediates whose irreversibility `log ϑ(H)/log Θ(H) → 1` (Thm B, the Christandl–Vrana–Zuiddam form).
- Use map-dependent, not fixed-rule, restoration (B155 escape clause).
- Read several inputs at a positive fraction of positions (B109 escape clause).

---

## 8. Gate 8 — Char-2 against char-0, border rank, and the `14/3` LP wall (Crack 2A / `Q5a`)

**Kills on record.**
- **Char 2 is dead asymptotically (computer-assisted, Step 12).** `H_f^{F_16}(C̄_7^{*6}) ≤ 87 < 88.22` and `H_f^{F_16}(C̄_7^{*8}) ≤ 365 < 392.76` (`SOCRATIC_NOTEBOOK.md` L200–204). The rates are `87^{1/6} = 2.10501` and `365^{1/8} = 2.09068`, both `< ϑ̄ = 2.10992`. Because OR-minrank is submultiplicative, **finite upper witnesses are decisive**.
- **Border minrank over `ℂ` collapses to `2^n`** (Step 12 Thm A2). Numerical ALS "divergence" at `r = 19` also happens on the impossible controls `r = 13, 18` (M144). Therefore **ALS, continuation or limit arguments cannot separate**; only exact arithmetic can.
- **`14/3` LP wall.** Pair-polymatroid plus Ingleton (M145), DFZ-meet (M146), capped and global-wrap (M147, M149), and `k`-way `N_∪ + Z_P` (M150) all give `lb = 14/3`. CaDiCaL plain Tseitin-XOR stalls above `~50v` (M150, `UNKNOWN ≠ UNSAT`).

**Exact constraints (proved, elementary).** Prior art: item 1 is `research/06_socratic_steps/socratic_step20_theorists/seat_omega.md` Ω-1, L19–22 (bound `2.148011`), re-derived here. Items 2–3 follow from it.
1. **Ocean ceiling on every field.**
   - `minrk_F(C̄_7^{*n}) ≤ χ(C_7^{⊠n})`: colour classes give a rank-`χ` block-diagonal all-ones matrix vanishing on the non-edges of `C̄_7^{*n}`, which are the edges of `C_7^{⊠n}`.
   - `lim χ(C_7^{⊠n})^{1/n} = 7/Θ(C_7)`, since `χ ≤ χ_f(1 + ln α)` and `χ_f = 7^n/α` by vertex-transitivity.
   - Hence, for **every** field,
   $$\rho_F := \lim_n \mathrm{minrk}_F(\overline{C_7}^{*n})^{1/n} \le 7/3.258840066 = \mathbf{2.148004}.$$
   - The live Crack 2A window is therefore **`ρ_ℂ ∈ (2.109916, 2.148004]`**, a **1.8%** band. A positive Crack 2A theorem must be both all-`n` and accurate to 1.8%.
2. **Finite-`n` lower bounds carry no asymptotic weight.** `minrk_F` is submultiplicative under the OR-product (`M ⊗ N` works; proved), so `ρ_F = inf_n(·)^{1/n}`. Lower bounds at fixed `n` do not bound `ρ_F`.
   - Thm 143.1 (`≥ ⌈2^{n−1}·7/3⌉`) has rate **2 < 2.10992**.
   - The `n = 3` result `10 > 9.39` and any `r ≥ 20` result at `n = 4` are **one-sided diagnostics**. Only an upper witness (`n = 4`, `r ≤ 19`) changes a decision: it kills char-0 Crack 2A.
3. **The `14/3` wall is the one-factor bound, and it cannot tensorize.**
   - Arithmetic fact: `14/3 = α(C̄_7)·H_f(C̄_7) = 2·(7/3)`, and Thm 143.1's bound is `α(C̄_7)^{n−1}·H_f(C̄_7)`. The Move 143–150 LP family reproduces exactly this product structure, whose rate is `2` (reading: diagnostic).
   - Moreover `H_f^F(C̄_7) = 7/3 = 2.333 > 2.148 ≥ ρ_F`, and `(14/3)^{1/2} = 2.1602 > 2.148`.
   - So **fractional Haemers is not supermultiplicative under the OR-product over any field**. If it were, it would force `Θ(C_7) ≤ 3`.
   - **Any proposal that "tensorizes the `14/3` LP" is refuted by the Lean lower bound.**

**Test.** State which field and characteristic the argument uses. Show that it is **false over `F_16`**, since it must be. Show it is exact, not border-rank. Show the claimed `ρ` lies in `(2.109916, 2.148004]`.

**Pass.** An all-`n` mechanism using char-0-specific structure, with an explicit rate in the window.

**Mutation hook.**
- The only char-0-vs-char-2 separation precedent is ideal membership with the literal `2 ∈ I_6(M_{G_min})` (Step 16 Thm 16-3A.2). Build exact Nullstellensatz certificates whose degree grows with `n`, rather than more LPs.
- On the falsification side, use native XOR-CDCL for `Cbar_7^2[K_4]` with `r = 19`, and the last two vertices of `H_min^{(14/3)}` (M149).

---

## 9. Gate 9 — Exact against numerical, and zero circularity

**Kills on record.**
- **Container circularity (proved, `SOCRATIC_NOTEBOOK.md` L253).** The supersaturation input is stronger than `α ≤ (ϑ−ε)^n` itself.
- **S1 circularity (`SOCRATIC_NOTEBOOK.md` L156).** Choosing `s ∈ (0.555, 0.60)` "because the fluid phase wins" assumes no code beats `3.292`.
- **Withdrawn lemma.** Lemma 34-Flat was withdrawn after `G0` (`00_ADVERSARIAL_DIRECTION_AUDIT.md` L63).
- **Float bases.** B41 has a float64 base caveat for the Frobenius `{4,5,6,7}` propagation.

**Tagging rules.**

| Evidence | Maximum tag |
| :--- | :--- |
| LP/SDP with `viol ≤ 1e-15` but no rational dual | `numerical` |
| LP/SDP with exact rational Farkas or dual plus independent recheck | `computer-assisted (exact)` |
| HiGHS/MILP `kOptimal` | `numerical` until an integer certificate or an independent exact solver agrees |
| SAT `UNKNOWN` or timeout | **no claim** (never "UNSAT") |
| ALS/gradient divergence | **no claim** |
| Exact code with 0-conflict verifier | `computer-assisted (exact)` (lower bound) |
| Written proof independently re-derived | `proved` |

**Test.**
- For every claim: which solver, which arithmetic, which independent check (no shared code), and the calibration quartet output.
- For every upper-bound proof: list its inputs, and check that none is equivalent to a bound on `Θ(C_7)`, a supersaturation on `C_7^{⊠n}`, or a "no code above `x`" statement.

**Pass.** No such input, and tags match the table.

**Sharpest non-obvious trap.** A **parameter chosen by looking at current best codes** is a hidden circularity. Examples are `s` in S1, a threshold `τ`, or a block size `d` picked at the observed crossover. The proof must fix the parameter by a first-principles criterion, or hold on a whole interval.

**Mutation hook.** Replace the container supersaturation input with a self-contained supersaturation lemma proved by another mechanism (it must pass Gates 1–5). For S1, prove the floor on a closed interval whose endpoints are defined without reference to any code.

---

## 10. Gate 10 — Constructive mutation table (failure mode → escape hatch → first falsifier)

| Failure mode | Escape hatch that is still open (escape clause on record) | First falsifier to run |
| :--- | :--- | :--- |
| G1: `Φ(C̄_7) ≤ ϑ̄`, a `ϑ`-refinement | Complement-non-tight functional, or a `C_7`-power-only argument naming the step that fails on `C_7⊠C̄_7` | `check_w32_window` with the refined floor `7/x` |
| G2: kills a `C_5^{2k}` code | Rebuild on the two-class `φ_1` sign alternation, low `E/M^2`, `W_+`, `N_tr` | keyed-flat plus 2,330 switched codes |
| G2b: Galois sign at fixed `k` | Power-invariant arithmetic invariant | `C_7` vs `C_7^{⊠2}` (`θ'^2 = 134.37`), `C_9^{⊠2}` |
| G3: single-class mechanism | Two distinct certificates for `d=2` and `d=3`, glued non-2-body | `Θ ≤ 3` contradiction check; B2.5 |
| G4: passes on a ghost | Nonlinear Booleanity (B196 idempotence), `I_{π_IS} = Ω(n)`, cardinality coupling (B192) | `p_mix`, `B_2+C_2`, `G0` (`η→0`), `S_401` |
| G5: `H0`, submodular, cone | Distance-labelled value ring without zero-product law; non-Shannon 5-atom; incomparable cone with complement duality | triple `{(0,0),(1,2),(3,1)}`, `P_6`, `H_8` |
| G6: finite-`n` gap only | Submultiplicative certificate, or induction with a per-coordinate constant | same relaxation at `n+1`, `n+2` (M126 pattern) |
| G7: bounded complexity | Alphabet or range growing with charged `o(1)` loss; irreversibility → 1 intermediates; map-dependent restoration | Thm C max-mean cycle; B106/B109/B155/B185 templates |
| G8: char-free or border-rank | Exact char-0 Nullstellensatz/ideal certificates with degree growing in `n`; falsify with native XOR-CDCL at `n=4, r=19` | `F_16` witness must still hold; `ρ ∈ (2.109916, 2.148004]` |
| G9: circular input | Self-contained supersaturation; parameter fixed a priori on an interval | list of inputs checked against "bound on `Θ`" |

---

## 11. Sharpest non-obvious traps (summary for Phase 1 chairs)

1. **Refined `W32.3` window `[7/x, min(Φ(C_5), 7/3)]`** (proved). A gap claimed near the Ocean bound needs `Φ(C̄_7) ≥ 2.148`, not just `> 2.110`. This applies to *any* submultiplicative `Φ ≥ α`, not only spectral points. A graph-uniform "direct all-`n`" argument is a functional in disguise.
2. **Crack 2A has a 1.8% window `ρ_ℂ ∈ (2.109916, 2.148004]`** (proved from Lean's lower bound). OR-minrank is submultiplicative, so finite-`n` lower bounds carry zero asymptotic weight. The `14/3` wall equals `α(C̄_7)·H_f(C̄_7)`, the one-factor bound with rate 2. Fractional Haemers is **provably not OR-supermultiplicative over any field**, so "tensorize `14/3`" is dead.
3. **Finite-`n` relaxation gaps are void unless submultiplicative** (M126 `LL_2 < ϑ^2` but `LL_{3,4} = ϑ^{3,4}`). Only codes are valid at a single `n`.
4. **Robustness:** weighted-sparse statements are false (`G0`). Unweighted-`e^{o(n)}` statements are equivalent to the problem. Neither is progress.
5. **`var_m(s=1) > 0`, chirality, Fourier spikes and Galois floors at fixed `d` are not gap certificates.** All occur at exact capacity on `C_5^4`, and the Galois floors shrink (`0.1099 → 0.00051`).
6. **`K_2 ⊔ C_5` control.** Non-attainment at every `n` is compatible with `Θ = ϑ`. No vertex-transitive control of this kind is recorded (open).
7. **Branch A.** Aperiodicity at a fixed alphabet and range is worth nothing (Thm C). Only growth counts, with every loss charged against `⌈Ocean^d⌉` (`1,198` at `d=6`).
