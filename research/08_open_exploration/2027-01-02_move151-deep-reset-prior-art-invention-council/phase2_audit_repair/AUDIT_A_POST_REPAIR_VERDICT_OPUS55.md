# Move 151 · Phase 2C · Chair 6 (`adversarial-repair`) — Post-Repair Verdict and Locked Phase 3 Kill-Test Specification

_2027-01-02. Base HEAD `f78da16d7`. Audits the four Phase 2B dossiers: `REPAIR_CHAIR2_ADDITIVE_HARMONIC.md`, `REPAIR_CHAIR3_ALGEBRAIC_TOPOLOGICAL.md`, `REPAIR_CHAIR4_STATPHYS_QUANTUM_INFO.md` and `REPAIR_CHAIR5_EQUALITY_ARCHITECT.md`._

**Corridor (unchanged):** `3.258858884021 (Ocean) < Θ(C_7) ≤ ϑ = 3.3176672073940954`.

**Verdict tags:** `CERTIFIED` · `CERTIFIED WITH FIX` · `REFUTED`. Evidence tags remain `proved` / `computer-assisted (exact)` / `numerical`.

**Independent checks run this session** (single-threaded, `python3 -B -W error`, zero shared code with the chairs). Scripts are in the conversation scratch directory:
- `chk_phase2c.py` covers H1.1, the `K_42` system plus `ϑ(K_42)`, Prop H4.1, the Prop 2.1 umbrella, and `T_MDS`.
- `chk_h52.py` covers Thm H5-2 at `n = 3`.

---

## 1. Verdict table for every new Phase 2B claim

| Claim | Owner | Verdict | Independent evidence / required fix |
| :--- | :--- | :--- | :--- |
| **Thm H1.1** (7-subspace char-≠2 inequality) | Ch3 | **CERTIFIED** | Six-line proof re-derived step by step: the Step 5 identity and the Step 6 injectivity of `g ↦ 2g` both use char ≠ 2. Exact calibration: margin `−1` over `F_2` (Fano), `0` over `F_3, F_5, F_7` (non-Fano). Random stress test (1,500 configurations per `p`, including planted 7-point configurations): **min margin `0` for `p = 3, 5, 7` and `−1` for `p = 2`**. Use it as a diagnostic only (finite `n`). |
| **KT-H1** lift-audit specification | Ch3 | **CERTIFIED WITH FIX** | (i) A char-0 kill needs an **exact `ℚ(ζ_5)` solution**. Feasibility mod `p ∈ {11, 31, 41, 61}` is evidence only; infeasibility mod `p` may mean a bad prime. Reconstruct rationally and verify on all `3^n` points. (ii) Infeasibility on the **same support `S`** is diagnostic; only a verified solution kills. (iii) The `n = 8` system (`6561 × 365`, or `26244 × 1460` after expanding `F_{2401}`) and the full 2,401v `n = 4` search go to **`wick`** (local dense `N ≤ 500` rule). (iv) Circulant rank `= |supp c|` requires `p ≠ 5`; the listed characteristics satisfy this. |
| Ch3 §4.3 finiteness bound `D(G) ≥ ϑ ln(α/ϑ)` | Ch3 | **CERTIFIED WITH FIX** | The step `ln F_t ≥ (1−t)ln ϑ + t ln α(G)` needs `F_1(G, P*) ≥ α(G)`, which is unjustified for the ϑ-optimal `P*`. It is superseded by BD-Fin, which uses `F_1(G, P) ≥ 1`. |
| **Thm BD-Fin** | Ch5 | **CERTIFIED** | Checked: `1 ≤ ϑ(G,P), F_1(G,P) ≤ |V|` from type classes. A supremum of affine functions with slopes in `[−ln|V|, ln|V|]` is convex and Lipschitz, so the right derivative is finite. Leibniz follows from `F_t(G⊠H) = F_t(G)F_t(H)` for all `t`, and monotonicity from equality at `t = 0`. The vertex-transitive formula uses Aut-invariance plus concavity in `P` (Vrana, Prop. 3.2, as cited). The Thm BD corollary is now unconditional. |
| `D_Haemers(G_27) = 9 ln(7/9)` | Ch5 | **CERTIFIED WITH FIX** | Write **`D_Haemers(G_27) = 9 ln(ℋ_f^{F_2}(G_27)/9) ≤ 9 ln(7/9) < 0`**. Equality holds only if `ℋ_f^{F_2}(G_27) = 7`; the negative control needs only `< 0`. `D_Haemers(C_7) = ϑ ln(3.5/ϑ) > 0` is correct (Bucket 16). |
| **Prop H2.1** (`K_42 = C_7^{⊠2} ∖ Δ_7`) | Ch5 | **CERTIFIED** | Recomputed: `p(u_1) = (0.427016, 0.084576, 0.274616)`; residual `0.0` on all 49 rows; `14Σp = 11.0069157 = ϑ^2`. `p(u_2) = (0.040503, 0.062980, 0.012474) > 0`. Orbit determinants `2.064846` and `1158.788342`. Closed forms match. **`ϑ(K_42) = 11.00691583`** (CLARABEL) `= ϑ^2` to `1.3e-7`. |
| **Thm R12-Sym** | Ch5 | **CERTIFIED** | Each step re-derived: `ϑK_G − J ⪰ 0` together with the TH-face equality forces `(ϑK_G − J)x = 0`, hence `K_G x = 1`. Galois conjugation of the `ℚ(u_1)`-linear system is valid. Orbit averaging uses joint concavity of `Σ X^{1−s}Z^s`. Uniqueness follows from invertibility of `M_G ⊗ M_H`. The theorem is a genuine narrowing of the R12 door. |
| H2 Class A sieve ("orbit-rank-deficient") | Ch5 | **CERTIFIED WITH FIX** | `K(u_1) = (I + u_1A)^{⊗2}` has rank `25`, so **every principal submatrix on `> 25` vertices is singular**. For trivial-Aut cores (42–46v) the "rank-deficient" test therefore passes automatically and discriminates nothing. The discriminating computation is `Φ_s(G⊠G)` on `|V|^2 ≈ 1,764` variables, which goes to `wick` unless a nontrivial Aut keeps `#orbits^2 ≤ 400` *and* leaves the orbit matrix singular. **`Φ_s` must use the true SDP optimal face `F_G` and `A_G = aff(F_G)`, not the proxy `{x ≥ 0 : K_G x = 1}`.** A proxy-based "strict supermultiplicativity" is unsound and can produce false positives. |
| H2 Class B (`{z ≥ 0 : K_G(u_2) z = 1}` infeasible) | Ch5 | **CERTIFIED** (direction) | Since `A_G ⊆ {K_G x = 1}`, infeasibility implies `Z_G = ∅`, so the inference direction is sound. The Farkas vector must be verified in `ℚ(u)/(u^3 − 2u^2 − u + 1)` with signs evaluated at `u_2` by interval arithmetic. Feasibility proves nothing. |
| **Prop H3.1** (`C̄_7` anchor) | Ch3 | **CERTIFIED** (conditional) | Combinatorics verified: every `d = 2` edge `{i, i+2}` has a vertex `i+1` non-adjacent to both; no `d = 3` edge has one. `minrk(C̄_7) ≥ ⌈ℋ_f⌉ = ⌈7/3⌉ = 3`. The `1 + √2` floor rests on **M111 Lemma E / 4-qubit EPR floor** (repo-proved, not re-derived here). |
| KT-H3 order and kill rule | Ch3 | **CERTIFIED WITH FIX** | The kill direction is correct: `ζ^θ(g·T') ≥ F^θ(T')`, so a *certified upper bound* `≤ 2.109916264` on `C̄_7` kills that `θ`. **Fix:** evaluating `ζ^θ` on a fixed support is a **concave max-entropy program, not an LP**. The exact certificate is the Gibbs dual: for any rational `w_i`, `Σθ_i H(P_i) ≤ Σθ_i log_2 Σ_a 2^{w_i(a)} − min_{x ∈ supp} Σθ_i w_i(x_i)`, evaluated with interval logs. |
| **Corrected Ocean thresholds** | Ch4/Ch5 | **CERTIFIED** | `Ocean^5 = 367.5596037686`, `C23^5 = 367.5493800750` (root `3.2588407546`), `Lean^5 = 367.5489917960`. `P_R`: `> 335.5596037686` (with `+32`). |
| **Prop H4.1** (`(M+1)^3 + 2M`) | Ch5/Ch4 | **CERTIFIED** | `S_3` has **0 conflicts** in `C_5^{⊠3}`. `w(S_3) = M^3 + 3M^2 + 5M + 1` holds for `M = 1..5, 10, 327, 359`. It beats `k = 2` iff `M ≥ 4` (`M = 3`: `4.121285 < 4.123106`). **Scale caveat:** at `P_R`-scale `M = 327` the gain over `M + 1` is `0.0020` (`328.002026` vs `328.001524`). |
| **Thm H5-1** | Ch2 | **CERTIFIED** | `Σf = ϑ^n ∉ ℚ`, because the conjugate `|θ'| = 11.59 ≠ ϑ` rules out `ϑ^n ∈ ℚ`. `D(1_S) = 2|E(S)|` (ordered pairs). |
| **Thm H5-2** | Ch2 | **CERTIFIED** | Recomputed at `n = 3`: `max|A|` on `(B_1 ∪ B_2 ∪ B_4)∖0` `= 1.8e-14`; `‖Kf − 1‖_∞ = 2.1e-15`; `Σf^2 = M` exactly; **`1 + D/M = 4.931219`**; ratio `4.456252`, matching the table. The `n ≤ 2` infeasibility argument (each vector misses one nonzero class) is correct. |
| **Thm H5-3** | Ch2 | **CERTIFIED WITH FIX** (scope) | The pseudo-moment computation `(β_7^{−1/2} − 1)^2 M = 0.0905 M` is correct. It addresses the relaxation **without** `Kf = 1` and the Fourier cap; with those constraints imposed, S5(a) feasibility is not shown. The burial does not depend on H5-3 (H5-2 suffices). |
| **Thm H5-4** | Ch2 | **CERTIFIED** | Sandwich verified: `M/ϑ^n ≤ e^{−nH_2}` by Cauchy–Schwarz on `‖K1_I‖^2`. `op ≤ λ_0^n` because `Φ_1` is an isometry on codes and `D_λ ⪯ λ_0^n`. |
| **Prop 2.1** (umbrella refutes tracial L4.3) | Ch4 | **CERTIFIED** | Recomputed: `v_x·v_{x±1} ≤ 5.3e-16`; `eig(ΣP_x) = (ϑ, 1.8411664, 1.8411664)`. The tensor powers give `op/‖D‖ = 1` for all `n`. **Scope:** this refutes the *operator-norm* L4.3 only and says nothing about `Θ_tr` (here `λ = (7/3)^n`). |
| **Prop 2.2** (`T_f|0⟩ = |0⟩` on the signed domain) | Ch4 | **CERTIFIED WITH FIX** | The argument gives **`op/λ_0^n ≥ 1`**, not `≡ 1`. `T_f` is not a contraction (the dossier's eigenvalue `1.1208`). The conclusion (no compression) is unchanged. |
| Prop 2.x Proof 3 (commutative op ⇔ size) | Ch4 | **CERTIFIED** (sketch) | Uses `π_w(k) ≤ (λ(k)/λ_0^n)(M/ϑ^n)` (Cauchy–Schwarz) plus greedy filling. The exponential-decay equivalence is elementary. |
| **Thm H6.1 / H6.2** (`Θ_lift ≡ Θ`) | Ch3 | **CERTIFIED** | Single-parity-check codes verified: `T_MDS(I_3, L=3)` (`n=3, |C|=9`), `T_MDS(I_3, L=4)` (`n=4, |C|=27`) and `T_MDS(I_10, L=2)` (`n=4, |C|=10`) are all independent with **max box occupancy `1`**. So `U_3 = ∅` and liftability holds vacuously; the rate tends to `α_n^{1/n}`. **H6 is dead:** the liftability notion is degenerate on codes with no 3-occupied boxes. |
| **H7 burial** (Weil-degree wall) | Ch5 | **CERTIFIED** as a resource decision; *not* an impossibility theorem | The `5.5536^m` / `4.7308^m` degrees are heuristic equidistribution counts. The explicit `m = 2` encoders (degree `36.0–41.9` vs random `41.56`; rate `≤ 2.856`) are `computer-assisted` data. H7 is parked, not refuted. |

No Phase 2B claim is **REFUTED**. Three statements need wording fixes: Prop 2.2 (`≥ 1`), `D_Haemers(G_27)` (`≤`), and Chair 3's finiteness bound (superseded). Two specifications need soundness fixes before Phase 3 runs: H2 Class A (true face and cost) and KT-H3 (Gibbs-dual certificate).

---

## 2. Final audit-survived roster

| Rank | Program | Status | What a run can decide | What it cannot decide |
| :--- | :--- | :--- | :--- | :--- |
| **1** | **H1: Crack 2A lift audit** | SURVIVES (with KT-H1 fixes) | **Kill** Crack 2A in char `p` with one verified fitting. | A "no lift" outcome leaves `Θ` unchanged. The positive side still needs all-`n` rigidity in a 1.8% window. |
| **2** | **H3: 4-tensor spectral point** | SURVIVES (with Gibbs-dual fix) | A `C̄_7` witness kills a `θ` in milliseconds. A certified `ζ^θ < 11.006916` on `C_7^{⊠2}` **proves `Θ < ϑ`**. | Failure to find witnesses proves nothing. |
| **3** | **H2: gadget-pair Fritz derivation door** | SURVIVES (with Class A fix) | An exact Farkas certificate over exactly verified tight relations **proves `Θ = ϑ`**. Class B finds inadmissible cores cheaply. | A negative outcome is uninformative about `Θ`; it closes only the tested gadgets. |
| **4** | **H4: weighted-pentagon lower prong** | SURVIVES as a **diagnostic-first** program | A verified `P_R` code with `w^{1/k} > 335.5596037686` moves Ocean toward `3.2589134`. | Small-`M` data cannot reach `P_R` scale (see the η law below). |

**Sharpened H4 pass metric (computer-assisted arithmetic).** Define the gap-capture fraction `η := (rate − α_w)/(ϑ_w − α_w)`.
- Ocean needs **`η ≥ 0.9508` on `P*`** (`0.5596/0.5885`) and **`η ≥ 0.9480` on `P_R`** (`0.5596/0.5903`).
- Archive bests are `26.6%` (`P*`, M140) and `28.8%` (`P_R`, M141).
- The dossier's `C_5[M,1,1,1,M]` data show η falling with `M` at fixed `k = 4`: `0.733, 0.685, 0.629, 0.424` for `M = 3, 4, 5, 10`. At `M = 327`, `k = 3` gives `η ≈ 0.012`.
- **So `P_R` grinding at `k ≤ 8` cannot reach 95%.** H4 moves Ocean only through an explicit product-closed all-`k` family.
- Stage 1's job is to extract the scaling law `η(M, k)` against `k/M`. That is a diagnostic extrapolation (Gate 6).

**Stop-list (zero Phase 3 compute):** H5 (all legs), H6, H7, P2.2, P2.3-I, P3.2-B, P4.1-A, P4.1-B upper, P4.2 (Conj P1 footnote only), P4.3 tracial, P5.2, P5.3-B.

---

## 3. Locked Phase 3 checklist for `synthesizer-verifier`

**Rules for every run.**
- Zero shared code with the chairs' scripts.
- `OMP_NUM_THREADS=1 … python3 -B -W error`; `CUDA_VISIBLE_DEVICES=""`.
- Dense float64 matrices stay `N ≤ 500` locally. **Anything larger runs on `wick`** (`/home/callard/shannon`, `.venv/bin/python`, `TMPDIR=/home/callard/shannon/scratch`).
- Tag every outcome `computer-assisted (exact)` only if exact arithmetic verified it; otherwise tag it `numerical`.

### 3.0 Five-second exact receipts (run first; any mismatch halts Phase 3 and is reported)

| # | Check | Required exact value |
| :--- | :--- | :--- |
| R1 | Thm H1.1 on `F_7` / `F_7^-` | margin `−1` (`F_2`), `0` (`F_3, F_5, F_7`); ≥1,000 random configurations per `p ≠ 2` with min margin `0` |
| R2 | Thm H6.2 `T_MDS` | `(I_3, L=3)`, `(I_3, L=4)`, `(I_10, L=2)`: independent, max box occupancy `1` |
| R3 | Prop 2.1 umbrella | `max|v_x·v_{x±1}| < 1e-14`; `eig ΣP_x = (ϑ, (7−ϑ)/2, (7−ϑ)/2)`; `‖T_P D T_P‖/λ_0^n = 1 ± 1e-12` at `n = 1, 2` |
| R4 | Thm H5-2, `n = 3` | `max|A|` on the 3-channel union `< 1e-12`; `‖Kf − 1‖_∞ < 1e-12`; `Σf^2 = ϑ^3`; `1 + D/M = 4.931219 ± 1e-6` |
| R5 | Prop H4.1 | `S_3` has 0 conflicts; `w = (M+1)^3 + 2M` for `M = 1..10` (exact integers); beats `√(M^2+2M+2)` iff `M ≥ 4` |
| R6 | Prop H2.1 | Orbit system exact in `ℚ[u]/(u^3−2u^2−u+1)`; `p(u_1), p(u_2) > 0`; `14Σp = ϑ^2`; `det M(u_1) = 2.064846…`, `det M(u_2) = 1158.788…`; `ϑ(K_42) = ϑ^2 ± 1e-6` |
| R7 | Thresholds | `Ocean^5 = 367.5596037686`, `C23^5 = 367.5493800750`, `Lean^5 = 367.5489917960` |

### 3.1 KT-H1 (Rank 1)
- **KT-H1a (local for `n = 6`; `wick` for `n = 8`).**
  - Rebuild the `F_16` supports `S_87` (`n = 6`) and `S_365` (`n = 8`) from `research/06_socratic_steps/socratic_step12_triad/track_a/`, checking them first over `F_16` on all `3^n` points.
  - Solve `V(S) c = e_0` over `F_11, F_31, F_41, F_61` (char-0 evidence), `F_81` and `F_{2401}`.
  - **KILL (char `p`)** iff an exact solution is found *and verified*:
    - char 3 or 7: exact `F_81` / `F_{2401}` arithmetic on all `3^n` points;
    - char 0: rational reconstruction to `ℚ(ζ_5)` plus exact verification on all `3^n` points.
  - The rank is then `≤ |S| ≤ ⌊ϑ̄^n⌋` (`88` for `n = 6`, `392` for `n = 8`). Otherwise the result is **DIAGNOSTIC**; record the obstruction primes.
  - Check 2 (expanded supports `|S| ≤ 88` / `≤ 392`) uses the same kill rule.
- **KT-H1b.** Diagnostic only: does an H1.1 violation occur inside the `F_2`-restricted Step 12 witness? This has no implication for `Θ`.
- **KT-H1c (`wick`).**
  - **KILL** iff a rank-`≤ 19` fitting of the **full** `C̄_7^{*4}` is exactly verified over `F_7`, or over `ℚ` via `F_29` plus reconstruction.
  - Verification covers all `2401 × 2401` entries: nonzero diagonal, and zero on every edge of `C_7^{⊠4}`.
  - Subgraph (192v / 196v) results are **not** reportable as kills.

### 3.2 KT-H3 (Rank 2; strict order, halt on kill)
1. **`C̄_7`.** Families 1A and 1B over `θ_unif` and the listed `θ` grid. **KILL `θ`** iff a Gibbs-dual-certified bound `ζ^θ(g·T') ≤ 2.109916264` exists, with clique-fitting re-verified (every nonzero entry's four indices pairwise equal or adjacent in `C̄_7`; all diagonal entries nonzero).
2. **`G_27`.** **HALT H3 (credibility)** iff no certified value `< 9` is found within the budget. Report this as "failed positive control", not as impossibility.
3. **`C_5`, `C_5^{⊠2}`.** Any certified value `< √5` or `< 5` signals an **implementation BUG**; halt.
4. **`C_7^{⊠2}`.** **BREAKTHROUGH** iff a Gibbs-dual-certified `ζ^θ(g·T_0) < 11.006916` holds, with independent re-verification of clique-fitting on all 49 diagonals and all nonzero entries. This would prove `Θ ≤ ζ^{1/2} < ϑ`; escalate to Lean immediately.

### 3.3 KT-H2 (Rank 3)
- **Stage 1:** receipt R6 plus exact block-circulant PSD verification of `Y* ∈ TH(K_42)`.
- **Stage 2 (Class B, cheap).**
  - For each candidate core `G` (asymmetric deletions of `C_7^{⊠2}`, 1–7-vertex deletions of `Q_H` and `MELODY`), first certify `ϑ(G) = ` host value (SDP `±1e-7`, then exact dual if claimed).
  - Then solve the LP `{z ≥ 0 : K_G(u_2) z = 1}`. **POSITIVE** iff infeasible with a Farkas vector verified in `ℚ(u)` and signs checked at `u_2` by interval arithmetic.
- **Stage 2 (Class A).** Compute `Φ_s` with the **true SDP face `F_G`** (never the proxy `{K_G x = 1}`). Run locally only if `#orbits^2 ≤ 400`; otherwise use `wick`. Report strict supermultiplicativity only if the gap is `> 1e-5` *and* survives a dual-solver cross-check.
- **Stage 3.**
  - Farkas LP over relations each **exactly** certified as cohomomorphisms and ϑ-tight.
  - **ABORT** if the `G_27` control is forced to `D(G_27) ≥ 0`, or if `C_5` is not forced to `D(C_5) ≥ 0`.
  - **PROOF OF `Θ = ϑ`** iff an exact rational Farkas vector forces `D(C_7) ≥ 0` with both controls passing. Negative outcomes close the tested gadgets only.

### 3.4 KT-H4 (Rank 4)
- **Stage 1A.** Exact MILP for `α_w(C_5[2,1,1,1,2]^{⊠4})` (625v, clique constraints, `mip_rel_gap = 0`). Report `100` or `≥ 101` with the exact witness.
- **Stage 1B.** Exact `k = 4` for `M = 3, 4, 5`; `k = 5, 6` heuristic (label `numerical` unless proven optimal). Report the table `η(M, k)` and `|p_0 − p_4|`.
- **Gate to Stage 2.** `η(M, k)` increases with `k` toward `≥ 0.95` for `M = 2` and `M = 3`, **and** an explicit transferable rule is stated. Otherwise **close H4** as a non-Ocean route and record the weighted-`C_5` data.
- **Stage 2 (only if gated).**
  - **CORRIDOR MOVE** iff a verified independent set `S ⊂ P_R^{⊠k}` (exact big-int weights, zero conflicts under the heavy-pair labelling) has `w(S)^{1/k} > 335.5596037686`, equivalently `η ≥ 0.948`.
  - Also independently re-verify the Thm D2 chain `P_R ≤ R[w] ≤ G_678 ≤ G_710 − 32K_1 ≤ C_7^{⊠5}` (`r3_dual_prover.md` L144–160), including the `+32` step, before any corridor claim.
