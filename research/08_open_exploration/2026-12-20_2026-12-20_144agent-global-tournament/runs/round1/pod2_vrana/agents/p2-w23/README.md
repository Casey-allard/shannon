# p2-w23 — Independent duplicate audit, gate verifier, and kill ledger

| Field | Value |
| :--- | :--- |
| Agent | `p2-w23` (subteam `audit_kill_ledger`) |
| Pod | `pod2_vrana` |
| Status | audit complete; `is_candidate=false`; no new spectral point claimed |
| Gate mirrored | `checks/verify_candidate.py` **GATE_VERSION 2026-12-20-v5** (14 finite Species-2 keys, gate0 lower bounds, strict target margin `1e-9`) |
| Deliverables | `audit_gate.py`, `script.py`, `output.json`, `submission.json`, `README.md` (+ `output_v3_snapshot.json` for the pre-v5 comparison) |

**Bottom line.** Of the 22 ROSTER mechanisms (w01–w22), **16 are closed/duplicate** of Master
Obstruction Map Buckets 1–28 (or of already-killed mechanisms in the 2026-12-20 curvature-asymmetry
campaign), **3 are legitimate conditional new twists** (w01, w05, w09), and **3 are unclear** (w03,
w16, w17). The clean-room verifier `audit_gate.py` mirrors the v5 14-key Species-2 gate, the gate0
known-lower-bound checks, strict `1e-9` margins, exact rational margin arithmetic, independent
α-validity screens, and the lead's stronger `1e-6` rounding-safe margin screen. The runtime scan,
kill ledger and all exact numbers are in `output.json`; the scan rescans the filesystem on every
invocation.

---

## 1. Duplicate-audit summary (ROSTER w01–w22 vs Buckets 1–28)

Counts (machine-readable under `duplicate_audit.counts` in `output.json`):

| Metric | Count |
| :--- | ---: |
| Roster assignments audited | 22 |
| `closed_duplicate` | **16** |
| `legitimate_new_twist` (conditional) | **3** |
| `unclear` | **3** |
| Buckets audited | 28 |
| Buckets with ≥1 direct roster mechanism | 26 |
| Buckets with no direct roster mechanism | 2 (Buckets **11**, **12**) |
| Roster→bucket links | 73 |

**Flagged duplicates (16):** `p2-w02`, `p2-w04`, `p2-w06`, `p2-w07`, `p2-w08`, `p2-w10`, `p2-w11`,
`p2-w12`, `p2-w13`, `p2-w14`, `p2-w15`, `p2-w18`, `p2-w19`, `p2-w20`, `p2-w21`, `p2-w22`.

**Legitimate new twists (3, each conditional on a concrete proof obligation):** `p2-w01`
(twisted/graded non-Kronecker composition on anti-blocking cones — must not reduce to a scalar
3-tensor functor of Buckets 14/24), `p2-w05` (fixed-gadget compositions — must prove strong-product
submultiplicativity; generic join/lex/Mycielski fails Gate 1), `p2-w09` (non-coboundary
skew-splitting perturbation of θ on the Vrana axioms — any gauge coboundary is Bucket 3; prior
Cycle 9/11 blocked one-sided convex-corner deformations).

**Unclear (3):** `p2-w03` (pyramid-cap variants are already Bucket 1 / exp104–105b; only a genuinely
new diagonal-cancelling orbit-asymmetric cut would be new), `p2-w16` (fraction-graph/circulant
limit perturbation overlaps Buckets 3, 9, 18, 27), `p2-w17` (non-convex cone unions conflict with
Vrana's convex-corner correspondence; convexification returns to Buckets 1/10/24).

### 1.1 Roster table

| Worker | Subteam | Mechanism (ROSTER) | Verdict | Closest buckets |
| :--- | :--- | :--- | :--- | :--- |
| p2-w01 | twisted_tensor | Twisted/graded non-Kronecker tensor composition on anti-blocking cones | **legitimate_new_twist** | 6, 14, 24 |
| p2-w02 | poset_closure | Minimal-poset {K2,P6,C5,C7,Cbar7,C9,Pet} P1–P4 linear/SDP closure | closed_duplicate | 3, 27 |
| p2-w03 | antiblocking_cuts | STAB(G)° base cone + orbit-asymmetric multiplicative cuts (pyramid-cap variants) | **unclear** | 1, 14 |
| p2-w04 | vertex_weighted | Orbit/vertex-weighted theta with local homomorphism-count weights | closed_duplicate | 3, 17, 21 |
| p2-w05 | gadget_composition | Fixed-gadget graph compositions (join, disjoint union, lexicographic, Mycielski) | **legitimate_new_twist** | 4, 7, 28 |
| p2-w06 | hom_invariants | Homomorphism-count / flag-density multiplicative invariants | closed_duplicate | 6, 19, 22 |
| p2-w07 | spectral_radius | Spectral/inertia asymmetric bounds (Hoffman, Cvetković, energy) | closed_duplicate | 3, 9, 13, 23 |
| p2-w08 | renyi_entropy | Rényi-order-q / entropy-regularized fractional-cover functionals | closed_duplicate | 3, 7, 24 |
| p2-w09 | coboundary_twist | Asymmetric skew-splitting / coboundary perturbations of θ on Vrana axioms | **legitimate_new_twist** | 3, 10, 24 |
| p2-w10 | weighted_clique_cover | Weighted fractional clique covers + odd-hole/clique LP closures | closed_duplicate | 1, 8 |
| p2-w11 | magnetic_fourier | Complex / magnetic-phase Fourier PSD cone symbols on circulant graphs | closed_duplicate | 3, 5, 9, 22 |
| p2-w12 | asymmetric_norms | Non-self-dual operator/Banach tensor-norm dual families on fitting matrices | closed_duplicate | 2, 4, 13, 15, 23, 24 |
| p2-w13 | tropical | Tropical / max-plus spectral and clique-cover functionals | closed_duplicate | 1, 10, 28 |
| p2-w14 | polynomial_cones | Asymmetric slot-weighted degree-3/4 polynomial cones (non-SOS) | closed_duplicate | 6, 24, 27 |
| p2-w15 | hybrid_envelope | Obstruction table for known bounds + min/max/geometric hybrids | closed_duplicate | 1, 3, 7 |
| p2-w16 | graph_limits | Fraction-graph / circulant limit perturbation of θ and its dual corner | **unclear** | 3, 9, 18, 27 |
| p2-w17 | nonconvex_union | Unions/intersections of anti-blocking cones and non-convex tensor closure | **unclear** | 1, 5, 10, 24 |
| p2-w18 | poset_stress | C9/Pet/P6 co-homomorphism stress tests and P3/P4 violations | closed_duplicate | 3, 14, 27 |
| p2-w19 | orbit_sdp | Strong-product orbit-level SDP/LP feasibility of an asymmetric value point | closed_duplicate | 3, 20, 25, 26, 27 |
| p2-w20 | rank_asymmetry | Asymmetric field-weighted / multiset-rank Haemers variants + duplicate audit | closed_duplicate | 2, 8, 16, 23, 28 |
| p2-w21 | entropic_channel | Channel/entropy optimization with graph-dependent cost tilts | closed_duplicate | 3, 7, 17 |
| p2-w22 | lagrangian | Fractional Motzkin–Straus / Lagrangian and complement-Lagrangian functionals | closed_duplicate | 1, 9 |

Full per-worker reasons with exact Bucket IDs and map quotations are in
`output.json → duplicate_audit.assignments`.

### 1.2 Key duplicate reasons (exact Bucket IDs)

- **w02 (3, 27):** scalar P1–P4 cone on the 11-graph poset is already computed in map §4/§5
  Target (b) (exp90); it is nonempty in the beating window. Any SDP lift is a Hilbert PSD
  relaxation (Bucket 3, auto-rejected) or fixed-level Lasserre/Terwilliger (Bucket 27).
- **w04 (3, 17, 21):** vertex-weighted θ is PSD/Hilbert (Bucket 3, symmetrizes to θ; transitive
  uniform optimum = vartheta); weighted Fourier/Bohr/G-Parseval variants are Buckets 17/21.
- **w06 (6, 19, 22):** hom counts multiply under categorical product, not strong product; flag
  engines are degree-3/4 polynomial/SOS cones (Bucket 6); prior `MS-W1-6 (P4-H2.v1)` retired
  signed finite Hom^∘ polynomials and Hashimoto/p-Motzkin–Straus.
- **w07 (3, 9, 13, 23):** Hoffman ratio bound on C7 equals vartheta exactly (3.3176672074);
  Cvetković inertia/energy carry no new cancellation; non-Hermitian spectral radius fails Gate 1
  (cycle8 Thm B8.2); Schatten pinching/quasi-norm are Buckets 13/23 (locked ≥3.5).
- **w08 (3, 7, 24):** classical channel/chain-rule (Bucket 7; Shannon+Zhang–Yeung+Ingleton →
  rate 3.5, Ingleton-valid edge-cover polymatroid); Rényi θ_α is the entanglement-assisted
  continuum (Bucket 3; θ_α ≥ θ); Vrana E_α^QR ≥ θ (cycle23 Thm B23.2).
- **w10 (1, 8):** weighted fractional clique cover is χ̄_f (Bucket 1, =3.5 on C7); exact φ_OH
  already killed (C5=2<√5; C5²=25/4>4; all-n collapse (7/2)^n).
- **w11 (3, 5, 9, 22):** Hermitian magnetic Fourier symbols remain Hilbert PSD (Bucket 3), optimal
  θ dual entrywise nonnegative; non-Hermitian cases enter Krein Bucket 5 (packing 1.038992 at
  (3,1)); phase/3-point functionals are Bucket 22.
- **w12 (2, 4, 13, 15, 23, 24):** union of sealed norm families — Ando ℓ_p (Bucket 4; H₂
  ‖H₂^{⊗2}‖_{∞→1}=8>4), asymmetric ℓ_p→ℓ_q (Bucket 15; min at I_n → C7=7),
  Schatten pinching/quasi-norm (Buckets 13/23), cone-Bessel 50.25≫1 (Bucket 24), Haemers
  (Bucket 2).
- **w13 (1, 10, 28):** signed tropical hyperfield rank rk_TS(I4)≤3 fails Gate 1 (Bucket 28);
  tropical/max-plus is nonnegative idempotent semiring → χ̄_f=3.5 or ||T||_π≥7.
- **w14 (6, 24, 27):** exactly Bucket 6's higher-degree polynomial/tensor closures: raw cubic
  Gårding ψ₃(C7)=3.018, C5² ratio 0.6412; K_{3,SOS} min −725,220; K_{4,SOS} min(real) −7.65×10⁷;
  diagonal-positivity vs slot-misalignment dichotomy covers slot weights; Bucket 24 forces 0–1
  scalar 3-tensor functors.
- **w15 (1, 3, 7):** obstruction table = master map; log-convex mixtures of above-θ spectral points
  stay ≥θ; min destroys submultiplicativity, max stays ≥θ; complement-reflection F_t explicitly
  passes the scalar window but fails K̄₂ (2^{1−t}<2) and P6 (3^{1−t}2^t<3).
- **w18 (3, 14, 27):** stress-test only; map §4 already gives the exact Vrana affine-cone signature
  on {C5,C7,C̄7,C9,C̄9,C11,C̄11,Pet,P̄et} and universal P6 values.
- **w19 (3, 20, 25, 26, 27):** finite orbit SDP = auto-rejected fixed-level family; RLT-2/Shor
  saturates Φ_d=1.000000 for d≥4 (Buckets 20/25); UOR frame + all 2-point cuts saturate
  Φ₄=Φ₅=Φ₆=1.000000 (Bucket 26); Terwilliger ratio 0.9043→0.9321→0.9620→1.0000 (Bucket 27).
- **w20 (2, 8, 16, 23, 28):** H_f^F(C7)=7/2 over every field/division ring/II₁ factor (Buckets
  2/16); Bukh–Cox minrk_F(C7²)≥12.25→13 and catalytic Haemers ≥3.5 (Bucket 28); char-p slice
  rank (6,6,7) on C7 (Bucket 8); Schatten quasi-norm ≥3.5 (Bucket 23).
- **w21 (3, 7, 17):** classical channel/entropy = Bucket 7 (capacity ≥log χ̄_f; multi-letter
  Shannon/ZY/Ingleton →3.5); nonclassical Rényi/E_α are Buckets 3/23; codim-1 Bohr bias loses
  constant factor ≥1/7 (Bucket 17).
- **w22 (1, 9):** Motzkin–Straus/Lagrangian = Bucket 9 (N(e)^{⊗d} saddle, Λ_neg=+0.6726,
  1.9594^d headroom; fixed-order E₁=O(d)); cycle24 Thm B24.1 retired non-PSD Motzkin–Straus
  homotopies/K^{(0)}/K^{(1)}/Horn/P₁⊗N; p-Motzkin–Straus fails W32/G1/G2.

### 1.3 Bucket-by-bucket audit (Buckets 1–28)

All 28 rows audited; full closure text and numeric witnesses are in
`output.json → duplicate_audit.buckets`.

| Bucket | Name | Roster mechanisms | Closure / duplicate risk (map) |
|---:|---|---|---|
| 1 | Volume / Nonnegative Packing | w03,w10,w13,w15,w17,w22 | nonneg weights → χ̄_f=n/2; C7=3.5; entrywise-nonneg X_th closes Delsarte LP |
| 2 | GL-Invariant / Rank / Haemers / CVZ | w12,w20 | H_f^F(C7)=3.5 all char; P3 F=5.5934; nullcone floors; EA-only 2026 continuum |
| 3 | Hilbert-Space / PSD / Orthogonal Rep | w02,w04,w07,w08,w09,w11,w15,w16,w18,w19,w21 | θ_α≥θ; Φ₃≥θ; θ_RT,p derivative 0 at p=2; contractive ℓ₂ projections Hermitian→θ |
| 4 | Banach-Space / Operator-Norm Extensions | w05,w12 | Ando ℓ_p→disjoint blocks χ̄_f; oblique→≥3.5; p>q breaks ⊠ on H₂: 8>4 |
| 5 | Krein-Space α=0 Relaxation | w11,w17 | packing violated at (3,1) 1.038992, (3,3) 1.045595, (4,2) 1.096490 |
| 6 | Higher-Degree Polynomial & Tensor Cones | w01,w06,w14 | ψ₃(C7)=3.018; C5² ratio 0.6412; K_{3,SOS}/K_{4,SOS} negative; slot-misalignment dichotomy |
| 7 | Entropic / Chain-Rule / Non-Shannon | w05,w08,w15,w21 | channel cap ≥log χ̄_f; Shannon+ZY+Ingleton on C7² ≤10.5 →3.5; forest subgraphs |
| 8 | Characteristic-p P₃ Slice Rank | w10,w20 | circulant min flatten (6,6,7) C7; minrk_F(C7)=4; Sawin–Tao 3.0567<3.25884 |
| 9 | Fourier Hypercontractivity & Motzkin–Straus N(e)^{⊗d} Saddle | w07,w11,w16,w22 | Λ_neg=+0.6726 (1.9594^d); E₁=O(d) vs 2.11^d; pure Parseval insufficient |
| 10 | Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm | w09,w13,w17 | θ′=θ=θ⁺; X_th entrywise ≥0; DNN*/PPT* fail ⊗; ‖T‖_π≥7 |
| 11 | Croot–Lev–Pach / Tao Polynomial Slice-Rank on F₇^d | — | 3-var F7 first feasible D=10 → Γ₇(10/3)=7.0; 2-var D₂=4 → Γ₇(2)=6.156205 |
| 12 | Low-Order (U²) Cauchy–Schwarz Additive Energy | — | C7^d E_add 0.704→0.494→0.246; U³ 0.407→0.161→0.0273; L4 bound (3/7)^d<1 vacuous |
| 13 | Schatten-p Pinching & ℓ_p-Bessel (p<2) | w07,w12,w20 | pinching p≥1 in TH(Ḡ); C5 b1²=4.665<5 deficit .335; C7 b1²=9.217<10 deficit .783 |
| 14 | Clique 3-Tensor Functor T_G^(3)(c) | w01,w03,w18 | rank 7; F=7.000000 (C5=5.0); edges can't cancel diagonal |
| 15 | Asymmetric ℓ_p→ℓ_q (p>q) & Biorthogonal Lovász | w12 | min at I_n → C5=5,C7=7; biorthogonal handles force u_i=v_i |
| 16 | Fractional / Non-Commutative Haemers H_f^F | w20 | H_f(C7)=7/2, C9=9/2, H_f(C̄7)≥7/3 over every field/div. ring/II₁; locked 3.5 |
| 17 | Single-Kernel L^{2q} Hölder & Codim-1 Bohr vartheta_bias | w04,w21 | Hölder ≤flat baseline (q=∞ 0.999992×); γ=0.68 ratio 1.0 d=1..3; codim-1 loss ≥1/7 |
| 18 | Multi-Mode Bohr-Set Dichotomy | w16 | r=2 bias 3.244/3.181 per dim; d=4 M=95 max|x̂|=0.2987,L4=.6389; b=1 mass 63.4→24.2% |
| 19 | 2^d-Cube Hole-Counting / Parity Defect | w06 | |U|≥7^{d−1}; α(C7²)=10; (2θ/7)^d=(0.947905)^d→0, can't beat 3.5 |
| 20 | ℓ∞ & Degree-2 / Shor Optimal-Face Booleanity | w19 | max x₀ 0.6039→0.7888→1.0; SDP 0.5932 at θ →1.0 at ρ=3.26; Shor ratio 1.0 |
| 21 | Pure g-Parseval Water-Filling | w04 | Φ₁≤0.506041; Φ₂≤1.5225 (>1 by .5225), Φ₃≤8.3857; rate 6.2526 vs 2.1099 (2.96×) |
| 22 | Naive 3-Point S₃-Efficiency & B₀-Leakage | w06,w11 | Φ³ .250→.202→.169; d=7 code eff .1003, S3_abs 10× surplus; B₀ (5/7)^d→0 |
| 23 | Non-Convex Schatten-p Quasi-Norm (0<p<1) | w07,w12,w20 | C5 min 3.348; C7 k1 5.166, k2 5.006; theorem lower ≥3.5>θ all p>0 |
| 24 | Non-Self-Dual Cone-Bessel & Scalar 3-Tensor Functors | w01,w08,w09,w12,w14,w17 | cone-Bessel ratio 50.25≫1; only Clique3 F=7.0 and P3 F=6.349/6.366; 0–1 scalar |
| 25 | Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero | w19 | Φ₁≤.6039, Φ₂≤.7677 (Q(s)), Φ₃≤.9782; +C×C .5060/.6711/.9394; +edge=0 infeasible d≤3; all 1.0 d≥4 |
| 26 | UOR Degree-4 Frame Superoperator & 2-Point Cuts | w19 | 7/λ_max(G^{∘2})=4.3318; uniform .7659^d→0; d=4 fiber sums below bounds; Φ₄=Φ₅=Φ₆=1.0 |
| 27 | Fixed-Level Terwilliger / Lasserre-k | w02,w14,w16,w18,w19 | θ₃(C7)=3, C7²=10.259283, C7³=35.127881; ratios .9043→.9321→.9620→1.0; 1−O(k(3/7)^d)→1 |
| 28 | C7² Rank-11 / Catalytic Haemers, UPB, Signed Tropical, Lee–Yang | w05,w13,w20 | minrk_F(C7²)≥12.25→13; rk_TS(I4)≤3; Z real-rooted min|r|=.07315; catalytic Haemers ≥3.5 |

Buckets **11** and **12** have no direct ROSTER assignment; they are included for completeness and
are not reachable by any listed worker mechanism without first changing the mechanism type.

---

## 2. Independent verifier `audit_gate.py` (clean-room, gate v5)

`audit_gate.py` uses only the Python standard library and never imports candidate evaluators or the
shared gate. It runs each candidate's declared evaluator as a subprocess with
`CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, `python3 -B -W error`, 60 s timeout, cwd =
evaluator directory, then checks:

1. **Manifest metadata completeness:** `candidate_id`, `claim` (≥20 chars), `definitions` (≥20),
   `source.pod`/`source.agent`, `novelty` object, `closest_buckets` (nonempty, ints 1..28),
   `why_not_any_closed_bucket` (≥40 chars), `prior_art_queries` (nonempty strings), species, and a
   runnable `script` file.
2. **Runtime:** exit 0, no timeout, one JSON object on stdout, `output.species=="species2"`,
   `output.candidate_id` absent or matching.
3. **All 14 v5 finite keys:** `Kbar_2`, `Kbar_3`, `Kbar_4`, `P3`, `C4`, `P6`, `C9`, `Pet`, `C5`,
   `C7`, `Cbar7`, `C5_sq`, `C7_sq`, `C7_x_Cbar7` (v4's 12-key P3/C4/P6 contract is a subset; a
   candidate missing C9 or Pet fails v5).
4. **gate0 known lower bounds (v5):** `C5_sq ≥ 5`, `C7 ≥ 3.258840066218353` (certified Lean
   Θ(C7) lower), `C7_sq ≥ 10`, `C7_x_Cbar7 ≥ 7`, `P3 ≥ 2`, `C4 ≥ 2`, `P6 ≥ 3`, `C9 ≥ 4`,
   `Pet ≥ 4` (each `−1e-12`, exact rational margin recorded; id `gate0.known_lower_bound.*`).
5. **Gate 1:** `Kbar_m ≥ m − 1e-12` for m=2,3,4 and
   `C5_sq ≤ C5·C5 + 1e-12`, `C7_sq ≤ C7·C7 + 1e-12`,
   `C7_x_Cbar7 ≤ C7·Cbar7 + 1e-12`.
6. **Gate 2:** `C5 ≥ sqrt(5) − 1e-12`.
7. **Gate 3 (v5 strict margin `STRICT_MARGIN=1e-9`):**
   `C7 < vartheta(C7) − 1e-9` and `Cbar7 > 7/vartheta(C7) + 1e-9`
   (note: on this macOS/Python 3.15 build `7*cos(pi/7)/(1+cos(pi/7))` evaluates to
   `3.317667207394096`; the audit uses the gate's own formula).
8. **Complement duality:** `C7·Cbar7 ≥ 7 − 1e-9`.
9. **Exact rational margin arithmetic:** every margin/product is recomputed with
   `fractions.Fraction(float)`; the exact-rational verdict is compared to the float gate verdict;
   the exact excess/deficit is stored as a rational and a 24-digit decimal
   (`audit.exact_margin_arithmetic`).
10. **Independent α-validity screen:** `value(G) ≥ α(G)` for all 14 graphs with exact α:
    `Kbar_m=m; P3=2; C4=2; P6=3; C9=4; Pet=4; C5=2; C7=3; Cbar7=2; C5_sq=5; C7_sq=10; C7_x_Cbar7=7`
    (the nine original α values were independently verified by a HiGHS 0–1 MILP).
11. **Advisory d=700 check:** records `C7 − 3.2588407547461085` (audited checkpoint).
12. **Lead rounding-safe margin screen:** `vartheta(C7) − C7 > 1e-6` and
    `Cbar7 − vartheta(Cbar7) > 1e-6` (`safe_margin.C7_strict`, `safe_margin.Cbar7_strict`).
    A candidate with C7 within 1e-6 of vartheta (including equality/rounded equality) is a
    **rounding false positive KILL**, with the exact margin recorded
    (`is_rounding_false_positive=true`).
13. **Lead flag:** `p2_w12_nonhermitian_hyperbolic_pencil` is hard-killed regardless of arithmetic
    (`lead.flag.rounding_false_positive`).

`gate_equivalent_passed` uses only the re-implemented shared-gate checks; `audit_passed` additionally
requires the independent α/Θ-lower and lead safe-margin screens. The scanner discovers
`<pod_root>/agents/*/candidates/*` (primary) and `<pod_root>/candidates/*` (lead mirrors), sorted
deterministically, and compares scopes; stale mirrors are reported in
`candidate_scan.scan.scope_mismatches`. Every run rescans the filesystem (no cache).

### Exact commands (run from pod root)

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana

# rebuild output.json (audit + kill ledger + candidate scan)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error agents/p2-w23/script.py > agents/p2-w23/output.json

# or run the independent verifier alone (exit 0 iff no audited candidate failed)
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error agents/p2-w23/audit_gate.py --json-out agents/p2-w23/gate_audit.json
```

From the agent directory, `python3 -B -W error script.py` and `python3 -B -W error audit_gate.py`
work too (pod root is derived from `__file__`). Use `--pod-root` to point elsewhere. No timestamps or
elapsed runtimes are emitted, so repeated runs on the same candidate tree are byte-identical.

---

## 3. Runtime candidate scan (v5 snapshot)

The scan was rerun after gate v5; numbers below are from the captured `output.json`. Re-running the
command after more candidates appear refreshes all counts and lists.

**Snapshot counts (latest captured `output.json`).**

- Candidate directories found: **97** (agent primary + pod mirrors); with manifest **96**;
  incomplete directories without manifest: **1** (`agents/p2-w06/candidates/P2-W06-TURAN-CLIQUE-BOUND-02`,
  work-in-progress, not counted as a candidate or kill).
- Unique candidate ids: **92**.
- v5 formal-gate passers (`gate_equivalent_passed`) and audit passers: **19 unique ids**.
- Distinct candidates failing the audit: **73**; plus **2 stale pod-level mirrors**
  (`candidates/P2-W01-BUDGETRAY`, `candidates/P2-W01-DIAGTWIST`) that fail v5 while their
  agent-scope originals pass (scope mismatches reported in the scan). Unique failed ids including
  stale mirrors = 75.
- Of the 19 v5 passers, **16 are self-refuted or finite value-system feasibility controls only**
  (see §4.2 and `kill_ledger.gate_passing_but_refuted_controls`), and **3 remain provisional
  gate passers** after rounding/refutation screening:
  - `P2-W02-POSET-CLOSURE-01` — finitely-presented partial Vrana-type functional on the order-≤13
    closure (finite partial; no global spectral point proof; ROSTER w02 closed_duplicate risk);
  - `P2-W04-CLOSEDWALK-FCC` — closed-walk weighted fractional-clique-cover corner (finite-gate
    only; global strong-product submultiplicativity unproved; ROSTER w04/Bucket 1 duplicate risk);
  - `P2-W22-MS-QUAD-47` — asymmetric quadratic Motzkin–Straus tilt at `c=4/7` (finite-gate only;
    global submultiplicativity unproved; ROSTER w22/Bucket 9 duplicate risk).
  **None is a proved Vrana spectral point.**

**All 19 v5 passers (safe margins > 1e-6 in every case):**

| Candidate | C7 | vartheta−C7 margin | Cbar7 | Disposition |
|---|---:|---:|---:|---|
| P2-W01-BUDGETRAY | 3.3000000000 | 0.0176672 | 2.1300000000 | refuted control (P3 mismatch 0.456106 bits) |
| P2-W01-DIAGTWIST | 3.3000000000 | 0.0176672 | 2.1300000000 | refuted control (non-associative; non-Aut) |
| P2-W02-POSET-CLOSURE-01 | 3.3000000000 | 0.0176672 | 2.2500000000 | **provisional** (finite partial; unproved global) |
| P2-W03-CLIQUE-OH-CUTS | 3.2877703013 | 0.0298969 | 2.1291025097 | refuted control (co-hom contravariance K2≤Cbar7) |
| P2-W03-THETA-GEOM-CAP | 3.2588407547 | 0.0588265 | 2.1480030867 | refuted control (C5×C5 tensor closure; co-hom) |
| P2-W04-CLOSEDWALK-FCC | 3.2786022621 | 0.0390649 | 2.4062548822 | **provisional** (finite-gate only) |
| P2-W06-LOOPED-HOM-MONOMIAL-V5-02 | 3.3165940226 | 0.00107318 | 3.1378604898 | refuted control (C6: 2.84279<3) |
| P2-W06-LOOPED-HOM-MONOMIAL-V6-03 | 3.2830176966 | 0.0346495 | 2.9551571257 | refuted control (C6: 2.81402<3) |
| P2-W09-GATE-MIRAGE-ALPHAOMEGA | 3.2908720335 | 0.0267952 | 2.1270957755 | refuted control (P2/P3/P4 residuals) |
| P2-W10-004 | 3.2700000000 | 0.0476672 | 2.3333333333 | refuted control (K4⊔C5 validity) |
| P2-W15-CHIBARF-RATIO-T016 | 3.2801480258 | 0.0375192 | 2.4897250375 | refuted control (C9² validity) |
| P2-W15-THETA-RATIO-T004 | 3.2642932710 | 0.0533739 | 2.1444151670 | refuted control (C9² validity) |
| P2-W15-THETA-REFLECT-T097 | 3.2729230307 | 0.0447442 | 2.1387609591 | refuted control (C13² validity) |
| P2-W17-BULGE-THRESH | 3.2894736842 | 0.0281935 | 2.1280000000 | refuted control (Kronecker closure C2) |
| P2-W17-RAW-UNION | 3.2894736842 | 0.0281935 | 2.1280000000 | refuted control (non-convex gap 0.0021603 nats) |
| P2-W18-POSET-FEAS-01 | 3.2900000000 | 0.0276672 | 2.1500000000 | refuted control (finite feasibility witness only) |
| P2-W19-WINDOW-POINT | 3.3000000000 | 0.0176672 | 2.1212121212 | refuted control (finite value-system witness only) |
| P2-W21-ENTROPY-MIXTURE-T0081 | 3.3089074086 | 0.0087598 | 2.1346661512 | refuted control (K2 P1/P4/positivity) |
| P2-W22-MS-QUAD-47 | 3.2950819672 | 0.0225852 | 2.2950819672 | **provisional** (finite-gate only) |

**Most frequent runtime failure checks** (over 73 dynamic kills):
`gate3.C7_below_vartheta` 36, `safe_margin.C7_strict` 36, `gate0.known_lower_bound.C7` 23,
`independent.theta_lower.C7` 23, `gate1.submultiplicative.C7_sq` 22,
`gate3.Cbar7_above_vartheta` 20, `safe_margin.Cbar7_strict` 20,
`gate1.submultiplicative.C7_x_Cbar7` 20, `gate1.submultiplicative.C5_sq` 19,
`gate0.known_lower_bound.P6` 14, `gate2.C5` 12, `gate0.known_lower_bound.P3` 12,
`complement_duality.C7_Cbar7` 11. Full per-candidate records are in
`candidate_scan.candidates` and `kill_ledger.dynamic`.

**Notable runtime kills caught by the independent lower-bound checks (not by the 9-graph v1
gate):** `P2-W22-MS-QUAD-060` (C7=101/31=3.258064516 < certified Θ(C7) lower 3.2588400662,
deficit 0.0007755501); `P2-W13-MAXPLUS-DEGC` and `P2-W15-*` hybrids with C7 below the certified
Θ lower bound; many old-schema candidates missing `P3/C4/P6/C9/Pet` now fail v5.

---

## 4. Kill ledger

Full machine-readable entries are in `output.json → kill_ledger`. Static entries carry exact
rational arithmetic where possible; runtime candidates carry their failed check ids and margins.
Prior-campaign and map values quoted in static entries are labelled with their sources.

### 4.1 Static prior kills (15 entries)

| Kill id | Failed check / witness | Exact smallest falsifying witness |
| :--- | :--- | :--- |
| `curvature.rank_homotopy_fa` | `gate1.submultiplicative.C5_sq` at a=2/5 | C5=25/11, C5_sq=125/22 > (25/11)²=625/121; **excess 125/242 = 0.5165289256**; also C7_sq excess 52675/111616 = 0.4719305476 and C7×C̄7 excess 245/512 = 0.478515625. For all a>0: C5² excess a/(4+a)²; C7² numerator 1911a+490a²; cross 49a |
| `curvature.theta_controlled_repair` | `gate1.submultiplicative.C7_cube_sq` | sample (λ,μ)=(0.18,0.01): a(C7³)=1.2037>1, a(C7⁶)=2.946>1 ⇒ f=α; **1109 > 33²=1089, excess 20** on C7³⊠C7³ |
| `curvature.odd_hole_clique_LP_phi_OH` | `gate2.C5` | φ(C5)=2 < √5; **deficit √5−2 = 0.2360679775**; also C5² 25/4>4 excess 2.25, C7² 49/4>9 excess 3.25, cross 49/6>7 excess 7/6; all-n collapse (7/2)^n |
| `curvature.fractional_biclique_cover_phi_rect` | `gate3.C7_below_vartheta` | φ(C7)=7; **excess 7−vartheta(C7) = 3.6823327926**; not spectral: P4=3>2=K̄₂ (co-hom monotonicity excess 1) |
| `curvature.complement_reflection_mixture_Ft` | `gate1.validity.Kbar_2` | t=0.01: f(K̄₂)=2^{0.99}=1.9861849909, **deficit 0.0138150091**; P6=2.9878606738<3 deficit 0.0121393262; holds for every t>0 |
| `curvature.local_perfect_saturation_Cloc` | `gate2.C5` | f(C5)=2<√5 deficit 0.2360679775; C7=3<3.2588400662 deficit 0.2588400662; C5² C2 mass 5/4>1 excess 1/4 |
| `lead_flagged.p2_w12_nonhermitian_hyperbolic_pencil` | `lead.flag.rounding_false_positive` | C7 within 1e-6 of vartheta: root/lead flagged rounding false positive KILL; exact margin from runtime candidate when present |
| `map.bucket05_krein_alpha0` | packing at (3,1) | 1.038992>1 **excess 0.038992**; (3,3)=1.045595; (4,2)=1.096490 |
| `map.bucket13_lp_bessel_p_lt_2` | `gate2.C5` | C5 b1²=4.665<5 **deficit 0.335**; C7 b1²=9.217<10 deficit 0.783; op1²=1.325<1.403=op2 |
| `map.bucket14_clique3_tensor_functor` | `gate3.C7_below_vartheta` | F=7.000000; **excess 3.6823327926** over vartheta(C7); C5 F=5.0 |
| `map.bucket23_schatten_quasi_norm` | `gate3.C7_below_vartheta` | theorem lock ≥3.5; **excess 0.1823327926**; numeric C5 3.348, C7 k1 5.166, k2 5.006 |
| `map.bucket28_signed_tropical_rank` | `gate1.validity.Kbar_4` | rk_TS(I4)≤3 < 4, **deficit ≥1** |
| `map.bucket21_g_parseval_waterfill` | `optimal_face.Phi_d_lt_1.d2` | Φ₂≤1.5225>1 **excess 0.5225**; Φ₃≤8.3857; asymptotic rate 6.2526 vs 2.1099 (2.9634×) |
| `map.bucket25_rlt2_shor_edgezero` | `optimal_face.Phi_d_lt_1.d4` | base/ +C×C / +edge=0 all saturate **Φ₄=Φ₅=Φ₆=1.000000**, strict gap 0; base Φ₁=.6039, Φ₂=.7677, Φ₃=.9782 |
| `map.bucket27_fixed_level_terwilliger` | `optimal_face.Phi_d_lt_1.asymptotic` | ratio 0.9043→0.9321→0.9620→1.0000; **asymptotic gap 0**; θ₃(C7²)=10.259283, C7³=35.127881 |

### 4.2 Runtime kills and gate-passing-but-refuted controls

Every runtime candidate that fails any audit check is emitted in `kill_ledger.dynamic` with
`failed_check_ids` and `exact_witness` (exact rational margin/deficit for every failed inequality).
Candidates that pass the numeric v5 gate but are self-refuted (or are finite value-system
feasibility witnesses only) are emitted in `kill_ledger.gate_passing_but_refuted_controls`; these
are **not** provisional survivors. **Runtime kill summary:** 73 distinct failed runtime candidates (plus 2 stale pod mirrors),
each with its smallest failed check id and exact numeric margin in `kill_ledger.dynamic`. The
16 audit-passing self-refuted/control v5 passers are:

- **P2-W01-BUDGETRAY**: P3/disjoint-union mismatch 0.456106 bits on C5⊔K1 (Buckets 1,3).
- **P2-W01-DIAGTWIST**: non-associativity exact factor-rho witness on C7³; non-Aut(C7²)-invariance (Buckets 1,6,24).
- **P2-W03-CLIQUE-OH-CUTS**: co-homomorphism contravariance violation at K2≤Cbar7 (Buckets 1,10).
- **P2-W03-THETA-GEOM-CAP**: C5×C5 global tensor closure fails; co-hom contravariance K2≤Cbar7; C7=3.2588407547 equals d=700 audited checkpoint, 6.88e-7 above certified Lean lower (Buckets 1,3).
- **P2-W06-LOOPED-HOM-MONOMIAL-V5-02**: C6 φ=2.8427948765 < 3, deficit 0.1572051235 (Buckets 6,7).
- **P2-W06-LOOPED-HOM-MONOMIAL-V6-03**: C6 φ=2.8140151685 < 3, deficit 0.1859848314 (Buckets 6,7).
- **P2-W09-GATE-MIRAGE-ALPHAOMEGA**: P2 residual +0.00304006 bits on C7×C7; P3 residual −0.01415037 bits on C7⊔K1; P4 residual +0.01169925 bits at C5≤C7 point mass (Buckets 3,10).
- **P2-W10-004**: K4⊔C5 validity φ=2.8551 < 3, deficit 0.1449 (Bucket 1).
- **P2-W15-CHIBARF-RATIO-T016**: C9² validity: φ(C9)=4.027613 < √18=4.242641, deficit 0.215028 (Buckets 1,3).
- **P2-W15-THETA-RATIO-T004**: C9² validity: φ(C9)=4.240863 < √18, deficit 0.001778 (Buckets 3,9).
- **P2-W15-THETA-REFLECT-T097**: C13² validity: φ(C13)=6.18719 < √39=6.244998, deficit 0.057808 (Bucket 3).
- **P2-W17-BULGE-THRESH**: Kronecker closure C2 fails on explicit fiber witnesses (Buckets 1,24).
- **P2-W17-RAW-UNION**: raw union non-convex, strict convexification gap 0.0021603 nats; H−F_union non-concave (Buckets 1,24).
- **P2-W18-POSET-FEAS-01**: finite 11-graph value-system feasibility witness only; no cone family/global P1–P4 closure (Buckets 3,27).
- **P2-W19-WINDOW-POINT**: finite 14-value multiplicative-system feasibility witness only; no constructed cone/spectral point (Buckets 3,20,25,27).
- **P2-W21-ENTROPY-MIXTURE-T0081**: K2 P1 concavity/P4/positivity failure (Buckets 3,7).

Full manifests/claims are the source of the self-refutations; this audit independently verified the
v5 gate arithmetic, the α/Θ-lower validity screens and safe margins for every candidate, not the
candidates' external counterexample computations.

---

## 5. Gate-version transition (pre-v5 snapshot → v5)

`output_v3_snapshot.json` is the prior audit run (before v5; 9-key schema plus the auditor's α and
Θ-lower screens). `output.json → version_transition_vs_v3_snapshot` records:

The snapshot was taken when the shared gate was still `2026-12-20-v1` (9 keys, 55 unique ids,
16 audit passers / 23 formal-gate passers under that schema). Under v5:

- **Previous audit passers that now fail v5 (7):** `P2-W04-DEG-FCC`,
  `P2-W05-MONO-COMP-ARTIFACT`, `P2-W08-RENYI-DUAL-Q132`, `P2-W08-TSALLIS-PCC-108`,
  `P2-W10-003`, `P2-W13-TROP-CCPOWER`, `P2-W21-CLIQUESIZE-TILT-S0081`.
- **Previous formal-gate passers that now fail v5 (13):** the seven above plus
  `P2-W07-DEGPLUS1-NULLITY`, `P2-W13-MAXPLUS-DEG`, `P2-W13-MAXPLUS-DEGC`,
  `P2-W15-CHIF-CHIBARF-GEO-T025`, `P2-W15-THETA-REFLECT-T090`, `P2-W22-MS-QUAD-060`.
  Typical causes: missing `P3/C4/P6/C9/Pet`, `gate0` lower-bound violations (especially
  `gate0.known_lower_bound.C7` / `P3`), or strict-margin `<1e-9`.
- **New passers since the snapshot (10):** `P2-W02-POSET-CLOSURE-01`, `P2-W04-CLOSEDWALK-FCC`,
  `P2-W06-LOOPED-HOM-MONOMIAL-V5-02`, `P2-W06-LOOPED-HOM-MONOMIAL-V6-03`,
  `P2-W09-GATE-MIRAGE-ALPHAOMEGA`, `P2-W17-BULGE-THRESH`, `P2-W17-RAW-UNION`,
  `P2-W18-POSET-FEAS-01`, `P2-W19-WINDOW-POINT`, `P2-W22-MS-QUAD-47` (most are self-refuted
  controls; see §3).
- **Stale pod mirrors:** `candidates/P2-W01-BUDGETRAY` and `candidates/P2-W01-DIAGTWIST` still
  emit only the old 9 keys (`output.values_present`/`output.values_finite` fail v5), while the
  agent-scope copies pass with 14 keys. The lead should refresh those mirrors.

The required 14-key v5 evaluator output is
`Kbar_2,Kbar_3,Kbar_4,P3,C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7`; any candidate missing
`P3`,`C4`,`P6` (v4) or `C9`,`Pet` (v5) fails `output.values_present` and `output.values_finite`.

---

## 6. What is proved, what is only numerical

- **Proved / exact arithmetic (this audit):** the duplicate-audit verdicts are map-based; the
  static rank-homotopy, odd-hole, rectangle-cover, reflection-mixture and local-saturation
  witnesses are exact rational computations. Gate/margin checks are computed exactly on the
  reported IEEE-754 values. The α-values were independently confirmed by HiGHS 0–1 MILP.
- **Numerical / candidate-reported:** candidate claims of spectrality, tensor closure, co-hom
  monotonicity, and their own counterexamples (e.g. C6=2.814<3, C9²=18, C13²=39) are taken from
  their manifests/evaluators and labelled as candidate-reported. Gate passing is **necessary, not
  sufficient**: none of the v5 passers is a proved Vrana spectral point.
- **Not proved here:** no new Θ(C7) upper bound, no corridor movement. The only remaining
  provisional gate passers are finite-gate candidates with unproved global strong-product
  submultiplicativity, and their mechanisms carry explicit duplicate-risk flags (see
  `kill_ledger.provisional_survivor_notes`).
- **Protected paths untouched.** Only files in this agent directory were written; no `__pycache__`,
  no commit/push, no other pod read.

## 7. Files

- [`audit_gate.py`](audit_gate.py) — clean-room Species-2 v5 verifier, rescanning `agents/*/candidates/*`
  and pod mirrors (stdlib only).
- [`script.py`](script.py) — runs the independent verifier, builds the Buckets 1–28 duplicate audit
  and the static/dynamic kill ledger, prints deterministic JSON.
- [`output.json`](output.json) — exact captured output of `script.py` (source of all counts/numbers).
- [`output_v3_snapshot.json`](output_v3_snapshot.json) — pre-v5 audit snapshot used for transition
  comparison.
- [`submission.json`](submission.json) — machine-readable submission metadata.
