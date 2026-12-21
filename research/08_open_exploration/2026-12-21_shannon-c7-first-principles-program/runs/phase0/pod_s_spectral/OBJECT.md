# Pod S OBJECT — the formal candidate, its laws, evaluation target, and exact missing lemma

**Pod:** `c7-pod-s` (lead `c7-pod-s`, workers `c7-s-w1..w5`). **Tree:** `tree-6be26c8968d658d3`;
**shared task:** `task-46`. **Phase:** 0 (definition-first). All work is under
`runs/phase0/pod_s_spectral/`.

This file states the Pod S candidate that survived Phase 0 in a fully formal
shape, after (i) the weighted-C5/type-adaptive route was audited and its
recorded "strict gap ⇒ Θ(C7)<θ" implication was found not established (see
`BLOCKER.md` §A and `LEDGER.md` S0a), (ii) the explicit convex-corner
deformations and norm/rank-fitting candidates were killed by exact witnesses
(`LEDGER.md`), and (iii) the graph-limit/asymptotic-spectrum closure
construction was proved as a general theorem.

---

## 1. Main candidate: the asymptotic-spectrum (Fekete) closure `F_ρ`, instantiated at level-2 Lasserre `ρ_2`

### 1.1 General object

Let `ρ : {finite simple graphs} → R_{>= 0}` be a graph parameter. Define

```
F_ρ(G) := lim_{n→∞} ρ(G^{⊠n})^{1/n}          (existence proved below under (H3)),
```

where `⊠` is the strong product.

**Closure Theorem (proved; w2, `w2_graphlimit_corner/submission.md` §3.1).**
Assume:

- **(H1)** `ρ(K1)=1`, `ρ(K̄_m)=m` for all `m≥1` (and `ρ(K_n)=1`);
- **(H2)** cohomomorphism monotonicity: `G ≤_c H ⇒ ρ(G) ≤ ρ(H)`, where
  `G ≤_c H` means there is a graph homomorphism `H̄ → Ḡ`;
- **(H3)** bounded submultiplicativity: there is a constant `C≥1` with
  `ρ(G⊠H) ≤ C ρ(G) ρ(H)` for all finite graphs `G,H`;
- **(H4)** validity: `ρ(G) ≥ α(G)` for all `G`.

Then for every finite graph `G`:

1. the limit `F_ρ(G)` exists and equals `inf_n (C ρ(G^{⊠n}))^{1/n}` (Fekete on
   `b_n = C ρ(G^{⊠n})`, submultiplicative by (H3));
2. `F_ρ(G) ≥ α(G)` and in fact `F_ρ(G) ≥ Θ(G)`;
3. `F_ρ` is cohomomorphism-monotone (`G ≤_c H ⇒ F_ρ(G) ≤ F_ρ(H)`): strong
   products of homomorphisms of complements are homomorphisms of complements
   (Lemma 3.2 of w2);
4. `F_ρ` is strong-product submultiplicative: `F_ρ(G⊠H) ≤ F_ρ(G) F_ρ(H)`;
5. `F_ρ(K1)=1`, `F_ρ(K_n)=1`, `F_ρ(K̄_m)=m`;
6. for every `n` and every `C` as in (H3),
   `F_ρ(G) ≤ C^{1/n} ρ(G^{⊠n})^{1/n}`; in particular if
   `C ρ(G^{⊠n}) < θ(G)^n` for some `n`, then
   `Θ(G) ≤ F_ρ(G) < θ(G)`;
7. if in addition `F_ρ(G⊔H)=F_ρ(G)+F_ρ(H)`, then `F_ρ` is a spectral point
   (`F_ρ ∈ Δ(𝒢)`); without additivity, `F_ρ` is still a valid all-`n`
   submultiplicative upper bound on `Θ`, and Zuiddam duality supplies a genuine
   spectral point `f∈Δ(𝒢)` with `f(G)≤F_ρ(G)`.

This is a *new all-`n` multiplicative bound mechanism*: it converts any
non-multiplicative one-shot upper bound `ρ` (for example a fixed-level SOS /
Lasserre / SDP relaxation) into a legitimate asymptotic bound. It is a
graph-limit/asymptotic-spectrum construction in the sense of Vrana–Zuiddam; the
"spectral point" is obtained as a Fekete/limit point rather than as a conic
level.

### 1.2 Concrete instantiation `ρ = ρ_2` (level-2 Lasserre / degree-4 SOS)

For a finite graph `G`, let `ρ_2(G)` be the level-2 Lasserre (degree-4 SOS)
upper bound on `α(G)`:

```
ρ_2(G) = max { μ(∅) : μ is a degree-4 pseudo-distribution on {0,1}^{V(G)}
               with μ(∅)=1, μ(x_v²)=μ(x_v), μ(x_u x_v)=0 for uv∈E(G) },
```

equivalently the SDP over the moment matrix `M` indexed by subsets `S⊆V(G)` of
size `≤2`, `M_{S,T}=μ(S∪T)` (`0` if `S∪T` contains an edge), `M≽0`, maximizing
`Σ_v μ({v})` (implemented and calibrated in `w2_graphlimit_corner/scripts/02_candidate_corners.py`,
`03_calibration_exact.py`; outputs `02_candidate_corners.json`,
`03_calibration_exact.json`). This is a polynomial-size SDP in `|V(G)|`.

**Concrete candidate object:** `F_2(G) := lim_n ρ_2(G^{⊠n})^{1/n}`.

- **Domain:** all finite simple graphs (no unproved normalization needed).
- **Values at small graphs [numerical + exact anchors]:** `ρ_2(C5)=2.00000002`,
  `ρ_2(C7)=2.999999996` (exact `α` values 2 and 3); `ρ_2(K̄_n)=n`, `ρ_2(K_n)=1`,
  `ρ_2(C4)=2`, `ρ_2(C6)=3`, `ρ_2(P3)=2` (w2 outputs). `α(C7^2)=10`, `α(C5^2)=5`,
  `α(C5^4)=25`, `α(G27)=6` exact (w5/w4).
- **Normalization (H1):** `F_2(K1)=1`, `F_2(K̄_m)=m`, `F_2(K_n)=1`; proved from
  the same for `ρ_2` (standard; numerically verified on tested cases).
- **Monotonicity (H2):** *assumed/empirically verified*: `ρ_2` cohom-monotone on
  all 201 ordered cohom-comparable pairs of graphs ≤5 vertices tested (w2);
  a general proof is part of the missing lemma.
- **Submultiplicativity (H3) + constant:** *unproved*. Note the exact constraint
  `C ≥ ρ_2(C5^2)/ρ_2(C5)^2 ≥ 5/4 = 1.25` from `α(C5^2)=5`, `ρ_2(C5)=2`
  (w2). With `C≥1.25`, the recorded finite-level values give
  `F_2(C7) ≤ C·ρ_2(C7)=3C ≥3.75  > θ` at `n=1`, and at the recorded level-2
  `+` value on `C7^4` (`≥114.630277`, root `3.272087`) one gets
  `1.25^{1/4}·3.272087 ≈3.4598 > θ`. Hence the recorded finite-level data
  alone are quantitatively insufficient; only genuine asymptotic control
  (`liminf_n ρ_2(C7^n)^{1/n} < θ · lim ...` depending on `C`) can certify the
  window.
- **Validity (H4):** standard `ρ_2(G) ≥ α(G)` for the Lasserre hierarchy
  (every independent-set indicator distribution is feasible).
- **Evaluation target:** prove `F_2(C7) < θ(C7)=3.3176672073940954` (or even that
  the right-hand side in (6) is `<θ` for some `n`). If achieved with `F_2`
  additive, `F_2∈Δ(𝒢)` is a new spectral point in the W32.3 window; if not
  additive, Zuiddam already yields such a point.
- **Exact missing lemma:** see `BLOCKER.md` §B.1: prove (H2) and (H3) for `ρ_2`
  (with some constant `C`), and establish `liminf_n ρ_2(C7^{⊠n})^{1/n}<θ`
  (quantitatively, enough to beat `C^{1/n}`). This is the one unproved input.
- **Honest expectation:** the prior record says fixed-degree duality/SOS
  hierarchies converge to `θ` on `C7` (constant-degree positivity/SOS ceiling);
  so `F_2(C7)=θ` is a plausible obstruction. The closure mechanism is only as
  strong as the input `ρ`; we record it as the formal Phase-0 candidate, not as
  numerical evidence for a drop. A newly invented `ρ` with a genuine asymptotic
  strict drop is the real requirement (see §3 alternates and `LEDGER.md`).

---

## 2. Laws in the language of the task

| Law | Statement for `F_ρ` (resp. `F_2`) | Status |
| --- | --- | --- |
| normalization/closure | `F_ρ(G) ≥ α(G)`, `F_ρ(G) ≥ Θ(G)`; `F_ρ(K1)=1`, `F_ρ(K̄_m)=m`, `F_ρ(K_n)=1` | proved from (H1),(H4) + Fekete |
| monotonicity | cohomomorphism order: `G ≤_c H ⇒ F_ρ(G) ≤ F_ρ(H)` | proved from (H2); for `ρ_2` (H2) itself open (tested 201 pairs) |
| multiplicativity | submultiplicative `F_ρ(G⊠H) ≤ F_ρ(G)F_ρ(H)`; spectral point if `F_ρ` additive | submultiplicativity proved from (H3); exact multiplicativity/additivity open |
| evaluation target | `F_ρ(C7) < θ(C7)` via `C^{1/n}ρ(G^{⊠n})^{1/n}<θ` for one `n` | open; missing lemma below |
| calibration | C5 `ρ_2(C5)=α(C5)=2` and `F_ρ(C5)≥Θ(C5)=√5`; G27: `rho_2`/theta corner gives 9>7 (fails quality gate; rank-7 Haemers attains 7); C7 finite ladder `3,10,33`; W32.3 window `xy≥7`, `y≤min(c,7/3)` automatic for any submultiplicative cohom-monotone `F` | exact/numerical anchors in `CALIBRATION.md` |

**Exact missing lemma (single most important):** *For `ρ=ρ_2`, prove (H2) and
(H3) with a constant `C`, and prove `liminf_{n→∞} ρ_2(C7^{⊠n})^{1/n}<θ(C7)` (with
enough margin to absorb `C^{1/n}`); equivalently produce an explicit `n` and a
certified upper bound `ρ_2(C7^{⊠n}) < θ^n / C`.* See `BLOCKER.md`.

---

## 3. Alternates and why they are not the main OBJECT

- **Typed pin functional `F_pin(G,P)=min(F_θ(G,P), F_{H_f^{F2}}(G,P))`**
  (w1, `w1_weighted_c5/`): a theta-pinned type-adaptive fractional-Haemers
  refinement. Proved: valid all-`n` type-class upper bound, exact uniform-C5
  pin `F_pin(C5,U)=log√5`, concavity/monotonicity, `f_pin(G27)≤7<9`,
  `f_pin≥Θ`, `f_pin≤θ`. Missing (E): a full-support `P` with
  `F_{H_f^{F2}}(C5,P)<λ(C5,P)` (candidate `p*`; at least `1.066e-4` nats for the
  C23 margin), plus tensor subadditivity for the pointwise min. **Any
  `f≤θ` pointwise (e.g. `f_pin`) cannot have `f(C7)<θ` by W32.3**; and the
  weighted-pentagon gap does **not** imply `Θ(C7)<θ` without a new reduction
  (`BLOCKER.md` §A). So `F_pin` is a weighted-C5 candidate, not the `C7`
  engine.
- **Angle-threshold / leaky theta corner `C_t`** (w2, lead): killed; C5
  over-kill for every `t>0`, `C3` fails at `K̄2` (`max(x1+x2)=1+t>1`).
- **Noncommutative/free-skew-field rank `H_nc`** (w4): proved `H_nc=H` (ordinary
  minrank) and its fractional/blow-up version `=H_f`; values `H_nc(C5)=3`,
  `H_nc(C7)=4`, `H_f(C5)=5/2`, `H_f(C7)=7/2`; killed (`>θ`).
- **Matrix-norm fitting / nuclear / factorization** (w4): for every unitarily
  invariant Kronecker-multiplicative norm `F(G)=‖I_n‖≥n`; nuclear fitting gives
  `n` exactly (`5` on C5, `7` on C7); nonmultiplicativity witnesses exact;
  killed.
- **PSD sign-rank/box** (w4): exact `r_+(C7^2)∈[10,11]` (integer rank-10
  certificate), `Φ_Box(C7)=3`, `Φ_Box(C7^2)≥10>9` nonmultiplicative; fails
  G27 gate (`Φ_Box(G27)≈9`); only conditional even-power inequality
  `1+r_+(C7^{2k})≤11^k` would give `Θ≤√11<θ`, no all-n engine (Pod A's track).
- **Two-replica / entangled test-state entropy `B_n(P,U)`** (w3): a genuinely
  new finite-level upper bound; proved exactly collapses to Marton's
  `λ(C5,P)` (Theorem W3-1), so it cannot beat `λ` asymptotically; Rényi-`k`
  family dominated by `k=∞`; killed as strict-gap engine.
- **Recorded weighted-C5 strict-gap reduction**: `BLOCKER.md` §A — not
  established; the Step-19 letter inequality has the opposite direction.

## 4. Files / evidence map

- General closure theorem + `ρ_2` calibration: `w2_graphlimit_corner/submission.md`
  §3.1, `scripts/01–04,06`, `outputs/01_framework_window.json`,
  `02_candidate_corners.json`, `03_calibration_exact.json`,
  `04_monotonicity_submult.json`, `06_pullback_lp.json`.
- Weighted-C5 exact anchors, `F_pin`, Schrijver/θ′/type-class kills, Bridge-A
  audit: `w1_weighted_c5/submission.md`, `outputs/summary.json`, `01–06_*.json`.
- Entropy/type collapse theorem: `w3_entropy_type/README.md` §2,
  `submission.md`, `outputs/01–03_*.json`.
- New-parameter kills (`H_nc`, norms, sign-rank): `w4_beyond_closed/submission.md`,
  `outputs/ledger.json`, `calibration.json`, `exact_witnesses.json`, etc.
- Exact calibration certificates / verifier: `w5_calibration/outputs/exact_calibration.json`,
  `certificates.md`, `prior_art.md`, `scripts/verify_candidate.py`.
- Lead probes: `lead/scripts/window_exact.py` → `lead/outputs/window_exact.json`;
  `lead/scripts/test_qt.py` → `lead/outputs/test_qt_outputs.json` (killed);
  `lead/scripts/leak_corner.py` (leaky-corner probe, killed analytically in
  `LEDGER.md` S9).
