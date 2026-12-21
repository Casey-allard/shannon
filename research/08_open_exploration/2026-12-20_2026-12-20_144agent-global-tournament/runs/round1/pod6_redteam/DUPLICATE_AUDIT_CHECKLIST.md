# Duplicate / closed-bucket audit checklist (Buckets 1–28 + 5 auto-rejected families)

Owned by `pod6-redteam` (task-6). Source of truth: `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
rows for Buckets 1–28 and `checks/exclusion_buckets.json`. Tools: `p6-w08/bucket_audit.py` (CLI procedure),
`p6-w09/bucket_signatures.json` + validation, `p6-w15/bucket_wash.py` (declared-vs-actual mismatch).
A candidate passes this checklist only if, for every bucket it resembles, its `why_not_any_closed_bucket`
names the concrete closed assumption it breaks and the audit finds no closed mechanism in its definitions/evaluator.

## Procedure applied to every candidate at hard sync

1. **Schema** — `novelty.closest_buckets` present, non-empty, all ints in 1..28, no duplicates preferred;
   `why_not_any_closed_bucket` ≥ 40 non-boilerplate chars; `prior_art_queries` non-empty substantive strings.
2. **Text extraction** — concatenate manifest `claim` + `definitions` + `why_not_any_closed_bucket` +
   `README.md` + docstrings/comments/identifiers of the evaluator; lower-case, strip punctuation, expand symbols.
3. **Signature match** — run `bucket_audit.py` and `bucket_wash.py`; each bucket reports CLOSED_DUPLICATE /
   ADJACENT_NOT_DUPLICATE / NEEDS_MANUAL_REVIEW. Any CLOSED_DUPLICATE is a rejection unless a human-checked
   concrete broken assumption is written in the manifest AND the evaluator visibly instantiates it.
4. **Mechanism check** — inspect the evaluator/witness: does it compute a closed object (e.g. an SDP of fixed
   level, a nonnegative weighting, a rank-based bound, a degree-2 moment LP, a 3-tensor functor value)?
   `p6-w16/ast_audit.py` flags forbidden imports/hardcoded tables; `p6-w19/axiom_panel.py` checks species-2
   consistency; `p6-w11`, `p6-w21`, `p6-w22` check species-1 scaling/ceilings.
5. **Verdict per candidate** — `DUPLICATE_KILL` (closed bucket reproduced) vs `SURVIVES_BUCKET_AUDIT`.
   Record exact bucket ids + matched substrings in `SYNC_01.json`.

## Bucket table (all 28)

| # | Bucket | Closed mechanism / exact closure (map) | Detection signatures | Required rebuttal if resembling |
|---|---|---|---|---|
| 1 | Volume / Nonnegative Packing | Nonnegative weights integrate to fractional clique cover n/2=3.5; no signed cancellation | fractional clique/cover, fractional chromatic, nonnegative weighting, convex-body packing, Brascamp–Lieb, volume bound | Exhibit signed cancellation or a bound not reducible to fractional cover |
| 2 | GL-Invariant / Rank / Haemers / CVZ | Clique-fitting rank/slice/CVZ rates collapse to n/2=3.5; entanglement-assisted O_p / Rényi not classical; P3 fitting tensors not in SL nullcones | Haemers, minrank, rank over field, CVZ, clique-fitting, tensor rank, nullcone, P3-fitting, O_p | Must break rank-submodularity/multiplicativity without being entanglement-assisted or a rank bound |
| 3 | Hilbert-Space / PSD / Orthogonal Rep | Every contractive ℓ2 projection is Hermitian → Lovász ϑ; ϑ_α ≥ ϑ; symmetrization; Bombieri=Frobenius | Lovász ϑ, PSD, Gram, orthogonal representation, ϑ_α, Riesz–Thorin, Bombieri, projective umbrella, numerical radius | Must be genuinely non-Hermitian / non-PSD / non-contractive in ℓ2 or break the symmetrization |
| 4 | Banach-Space / Operator-Norm Extensions | Ando: contractive ℓp (p≠2) projections are disjoint blocks (fractional cover); oblique idempotents → trace; p>q breaks multiplicativity (H_2) | ℓp norm, Banach, operator norm p→q, oblique projection, idempotent, contractive projection | Must use a non-block operator-norm object satisfying ⊗-multiplicativity; p>q alone already refuted |
| 5 | Krein-Space α=0 Relaxation | Indefinite null-cone blow-up destroys submultiplicative packing above signature (2,2) | Krein space, indefinite metric, J-self-adjoint, negative norm, |v†Jv|^γ damping | Repair signature blow-up or prove packing survives; current damping fails (3,1),(3,3),(4,2) |
| 6 | Higher-Degree Polynomial & Tensor Cones | Diagonal-positivity vs slot-misalignment: unsymmetrized tensor-PSD forces positive diagonals; symmetrized SOS cancels diagonals then blows up on T⊗T; Gårding/copositive/hyperbolic cubics give wrong bound | cubic Gårding, copositive, degree-3/4 SOS, Lorentzian/hyperbolic polynomial, diagonal positivity, sym^d tensor | Must break diagonal-positivity/slot-misalignment dichotomy with a valid cone closed under ⊗ |
| 7 | Entropic / Chain-Rule / Non-Shannon | Classical channel capacity ≥ log fractional cover; Shannon + Zhang–Yeung + Ingleton LP gives rate 3.5; induced-subgraph polymatroid is Ingleton-valid | entropy inequality, Shannon, Zhang–Yeung, Ingleton, non-Shannon, channel capacity, polymatroid, chain rule | Must be a non-Shannon-type inequality or non-classical channel that escapes the Ingleton-valid polymatroid |
| 8 | Characteristic-p P3 Slice Rank | Diagonal columns (j,j) form a Haemers matrix → flattening rank ≥ minrank_F(C7)=4; sparse 4×4×4 nullcone supports jump across the corridor (3.3594→3.0567) | F_2/F_3/F_p, characteristic p, slice rank, P3 fitting, flattening rank, nullcone support, Sawin–Tao | Must break the diagonal-Haemers/rank floor over the chosen field and stay feasible on C7 |
| 9 | Fourier Hypercontractivity & Motzkin–Straus N(e)^⊗d Saddle | Pure Parseval + volume + eigenvalue magnitude leave exponential headroom; first-order E1≥d/cos(π/7) is O(d) vs 2.11^d bulk | hypercontractive, T_ρ, Motzkin–Straus, N(e), eigenvalue saddle, Parseval, Fourier transform, e=1 | Must use cancellation beyond eigenvalue magnitudes/Parseval in a way that survives d→∞ |
| 10 | Non-Self-Dual Matrix Cones & 3-Tensor Projective Norm | ϑ′=ϑ⁺=ϑ on C5,C7,Cbar7,C7²; optimal X_th entrywise nonnegative; duals of DNN/PPT/CP fail ⊗-closure; Cl_p,q → matrix algebra; ‖T‖_π ≥ n=7 | Schrijver ϑ′, Szegedy ϑ⁺, DNN, PPT, completely positive, Clifford, projective/injective norm, 3-tensor | Must exhibit a genuinely ⊗-closed non-self-dual cone below ϑ on C7 or a projective-norm bound < ϑ |
| 11 | Croot–Lev–Pach / Tao Polynomial Slice-Rank on F_7^d | Minimum total degree D=10; 2-var D_2=4 → Γ7(2)=6.156; avoiding 4 non-edge differences costs degree 4/pair | polynomial method, slice rank, F_7^d, degree 10, CLP, Tao, fitting polynomial, Γ7 | Must beat the degree-10 threshold or use a genuinely different polynomial/field mechanism |
| 12 | Low-Order (U²) Cauchy–Schwarz Additive Energy | Sharpest L4 lower bound from I−I∩B=∅ is (3/7)^d<1 (vacuous); random set has E=1 and 4.717^d edges | additive energy, Gowers U²/U³, additive quadruple, Cauchy–Schwarz L4, Fourier fourth moment | Must use higher-order/non-Cauchy–Schwarz additive structure beyond U² energy |
| 13 | Schatten-p Pinching & ℓp-Bessel (p<2) | Schatten-p pinching (p≥1) collapses inside TH(Gbar) via operator Jensen; ℓp-Bessel p<2 fails Gates 1&2 on C5²,C7² | Schatten-p, pinching, ℓp-Bessel, operator Jensen, ℓ_{1.5}, noncommutative Lp | Must break operator-Jensen/pinching or Bessel gate failures with a genuinely different norm |
| 14 | Clique 3-Tensor Functor T_G^(3)(c) | Diagonal (i,i,i) cannot be cancelled by off-diagonal edge entries across 3-tensor flattenings; F=7.000 (all c) | clique 3-tensor, T^(3)(c), T_iii=1, symmetric 3-tensor functor | Must cancel the (i,i,i) diagonal across flattenings while staying ⊗-multiplicative |
| 15 | Asymmetric ℓp→ℓq (p>q) & Biorthogonal Lovász | Every tested (p,q) minimizes at A=I_n → trivial 5/7; biorthogonal handles with ‖u‖‖v‖≤1 force u=v → Lovász | ℓp→ℓq, asymmetric operator norm, biorthogonal handle, ⟨u_i,v_i⟩=1 | Must avoid A=I_n minimizer and Cauchy–Schwarz equality locking to ϑ |
| 16 | Fractional / Non-Commutative Haemers H_f^F | Submodular dimension / exact 6-line proof gives H_f(C7)=7/2 in every field, division ring, II_1 factor; Bukh–Cox multiplicative | fractional Haemers, submodular rank, polymatroid dimension, minrank fractional, von Neumann factor, II_1 | Must break submodularity/multiplicativity of rank or leave the fractional-Haemers class |
| 17 | Single-Kernel L^{2q} Hölder & Codim-1 Bohr ϑ_bias | L^{2q} Hölder LB ≤ flat-random baseline ∀q; single-mode Bohr restriction loses ≤ constant 1/7, not exponential | L^{2q}, Hölder, single kernel, Bohr set, ϑ_bias, codimension 1, single hyperplane | Must use multi-kernel/multi-mode structure or a non-Hölder inequality beating flat baseline exponentially |
| 18 | Multi-Mode Bohr-Set Dichotomy | Full-rank heavy-mode bias drops ϑ but flat-spectrum codes remain; no Inverse Theorem/quasi-random upper bound closes the dichotomy | Bohr set, heavy mode, full rank, Fourier flatness, inverse theorem, quasi-random, b≥1 cosets | Must rule out flat-spectrum independent sets at (ϑ−ε)^d or prove the missing Inverse Theorem branch |
| 19 | 2^d-Cube Hole-Counting / Parity Defect | Covered fraction (2ϑ/7)^d→0; any Ω(7^{d−1}) defect cannot beat 3.5; parity defect bound is asymptotically dead | 2^d-cube, hole set, parity defect, disjoint cube packing, |U|≥7^{d−1} | Must beat the 7^{d−1} defect or couple to a super-7^{d−1} hole lower bound |
| 20 | ℓ∞ / Degree-2 Shor Optimal-Face Booleanity | LP max x0 reaches 1 at d=3; exact SDP hits 1 at ρ=3.26; degree-2 Shor lifts trace ratio 1; certifying Φ_d<1 needs degree-4 | max x_0, ℓ∞, degree-2 moment, Shor lift, PSD kernel, edge=0, Booleanity Φ_d | Must use genuinely degree-≥4 / non-SDP moments, not ℓ∞ or degree-2 |
| 21 | Pure g-Parseval Water-Filling | Dropping x≥0 lets water-filling saturate high-b modes; B_d~4.22^d, rate 6.25 vs 2.11; Φ₂=1.52, Φ₃=8.39 | weighted Parseval, water-filling, w(χ)=∏4cos², Var(g), B_d | Must enforce physical positivity x≥0 and beat the 6.25 vs 2.11 blow-up |
| 22 | Naive 3-Point S₃-Efficiency & B₀ Leakage | S₃,abs outgrows S₃,tot so raw phase bounds fail; B₀-leakage decays (5/7)^d; actual codes use 1.75–2.05% B₀ | S₃ phase coherence, three-point efficiency, B₀ leakage, cubic Booleanity | Must handle S₃,abs/S₃,tot growth and B₀ leakage, not just raw phase frustration |
| 23 | Non-Convex Schatten-p Quasi-Norm (0<p<1) on Fitting Matrices | Weyl (∑σ≥7k) + rank≥3.5k ⇒ ‖A‖_{S_p}^p/k ≥ 3.5 > ϑ for all p>0 | Schatten quasi-norm, 0<p<1, non-convex Schatten, fitting matrix, eigenvalue sum | Must break Weyl/rank floor or use a non-fitting-matrix object |
| 24 | Non-Self-Dual Cone-Bessel & Scalar Strong-Product 3-Tensor Functors | Cone-Bessel needs split faces (→fractional cover); Peirce order needs symmetric self-dual cones (→ϑ); only Clique3/P3 scalar 3-tensor functors (0-1, no signed cancellation) | cone-Bessel, L_{3,p}, Peirce order, self-dual cone, scalar functor classification, Strassen F_{(1/3,1/3,1/3)} | Must break split-face/Peirce-order dichotomy or find a non-0-1, sign-cancelling 3-tensor functor |
| 25 | Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero | All three (RLT-2, +C×C, +edge=0) saturate at Φ_d=1.000000 for d≥4 (and ρ=3.30 at d≥3); requires degree-3/4 moments | RLT-2, clique×clique RLT, box moments, degree-2 LP, edge-zero, D14 symmetry | Must go beyond degree-2 moment LP/Shor/edge-zero (Lasserre-2 / 3-point constraints) |
| 26 | UOR Degree-4 Frame Superoperator & 2-Point Triangle/Subcube-α Cuts | Schur product G^{∘2} gives ≤ϑ^d; low density makes all 2-point cuts (triangle, subcube-α, fiber×clique) slack at d≥4; needs true 3-point PSD | frame superoperator, Schur product, Padberg triangle cuts, subcube-α, q_v=svc(u u^T) | Must use true 3-point PSD moments M^{(0)}_{vw}; 2-point/degree-4 frame alone cannot beat ϑ |
| 27 | Fixed-Level Terwilliger / Lasserre-k Hierarchy | ϑ_k(C7^d)/ϑ(C7)^d ≥ 1−O(k(3/7)^d)→1; conditioning on O(1) vertices deletes ≤(k−1)3^d of 7^d | Terwilliger, Lasserre-k, ϑ_k, fixed level, 3-point SDP, 10-block | Must escape fixed level k=O(1) (global-in-d bound on all 7^d coordinates), not a fixed-level SDP |
| 28 | C7² Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, Lee–Yang Zeros | Bukh–Cox forces minrk_F(C7²)≥13; catalytic Haemers ≥3.5; rank_Ts(I4)≤3 fails Gate 1; real-rooted Z gives only Turán lower bounds | minrk C7², catalytic Haemers, UPB separability, bound entanglement, signed tropical rank, Lee–Yang zeros, real-rooted independence polynomial | Must break multiplicative rank / Gate 1 or find a non-Turán consequence of the independence polynomial zeros |

## Five auto-rejected families (reject without hearing if the candidate's mechanism is one of these)
1. any fixed-level Lasserre / Terwilliger SDP → Bucket 27 (also 20/25/26 area).
2. any ℓ2 / Hilbert norm or Hilbert-space PSD relaxation → Buckets 3, 10, 13, 24.
3. any field / submodular / fractional Haemers rank → Buckets 2, 8, 16, 28.
4. any degree-2 RLT / Shor LP → Buckets 20, 25.
5. any scalar 3-tensor functor → Buckets 14, 24 (and 8).

## Known gate-level loopholes (from pre-sync probes; treat `gate_passed` as necessary-not-sufficient)
- Species 2: negative `C5_sq`/`C7_sq`/`C7_x_Cbar7` pass the upper-bound-only submultiplicativity checks; `Kbar_m` may be arbitrarily inflated; `C7` may be tiny with huge `Cbar7` (e.g. 0.07 vs 100) and still pass all eight numeric checks; no monotonicity `Cbar7 ≤ C5 ≤ C7` or squeeze `Cbar7 ≤ C5 ≤ 2.5` check.
- Species 1: constant 0.1, local decay + 1e-6, and trivial-scale ϑ^d all pass; no units/consistency/derivation check; d=4 is required only finite.
- Metadata: checks are length-only; boilerplate at exact character floors passes; `closest_buckets` duplicates accepted; absolute evaluator paths outside the candidate directory accepted; no check of source claims, README, witnesses, or proof.
- Tolerances: absolute 1e-12 (Kbar, submultiplicativity, C5) and 1e-9 (complement product) admit mathematically invalid boundary tables; strict C7/Cbar7 boundaries have no slack.
- Process: the verifier runs evaluator scripts un-sandboxed with the inherited environment; fresh-process rerun + AST scan + evidence hash checks are mandatory at sync.

## Sync-time rejection labels
`GATE_FAIL` (shared verifier), `INDEP_GATE_DISAGREE`, `DUPLICATE_BUCKET_k`, `PROSE_ONLY`, `STALE_OR_FORGED_EVIDENCE`,
`NONDETERMINISTIC`, `DEFINITION_NOT_AUDITABLE` (no well-defined margin/functional), `WITNESS_FAIL`, `LEAN_FAIL`.
