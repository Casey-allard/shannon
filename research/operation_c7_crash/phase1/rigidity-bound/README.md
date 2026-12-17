# OPERATION C₇ CRASH — Phase 1 · seat `rigidity-bound` (task-45): the R-column

**Seat:** rigidity-bound · **Date:** 2026-12-16 · **Anchor:** origin/main c247351 · wick CPU only · no commits.
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Files (all in this dir):** `r0_bounds.py|json`, `delsarte_lp_n2.py|json`, `delsarte_lp_sym_n2.py|json`,
`level1_moment.py|json|_M.npy`, `las2_extract_tight.py`, `las2_yopt.npy`, `las2_orbkeys.json`, `flat_defect_las2.json`,
`exact_code_moments.py|json`, `three_point_compare.py`, `three_point_sdp_fixed.json`, `thetacebias_level1.py|json`,
`misc_checks.py|json`, `final980_stats.py|json`, `theta_face_map_check.py|json`.
Tags: [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

## 0. One screen

1. **(a) [Proved + Numerical] R0 cannot yield an n-uniform lower bound on ε.** The identity is one scalar equality;
   its LP relaxation has the exact optimum ε_min(n)=δ_n/(λ₀^{n−1}λ₁), δ_n=1−M/θⁿ (attained by an explicit feasible p),
   and ε_min=O((θ/7)ⁿ)→0 for every M≤θⁿ. Actual ε (d=2→7: .0675,.0600,.0686,.0582,.0383,.0204) is 2.6→18.2×
   this floor and decaying. The **full Delsarte LP optimum is θⁿ-tight with Fourier support in Z_n (ε=0;
   max N̂ on Z_n^c = 1.1e−14)** — so no convex/linear argument from the identity can force ε>0.
2. **(b) Flat-extension defect.** Level-2 Lasserre optimizer (signed, 10.0127610): rank M₁=50, rank M₂≈798
   (no clean spectral gap; plateau 10⁻⁸…10⁻⁶) ⇒ defect ≈748. Exact 10-codes: point mass rank 1=1, defect 0;
   translation-orbit uniform measure 49=49, defect 0. The defect separates only trivially (Curto–Fialkow: flat
   ⇒ realizing measure ⇒ value ≤α=10; the value gap forces non-flatness). No canonical integer rank; no n-uniform
   quantitative form. The level-1 θ-optimal moment matrix (rank 25 centre; rank-9 umbrella exists) has **no**
   level-2 PSD extension at all (Las₂=10.0128 < θ²=11.0069).
3. **(c) Bias is a clean equality-case separator; 3-point counts and complement are not.** [Numerical] Over the
   *whole* θ-optimal face (level-1 SDP), max_{ℓ≠0}|p̂(ℓ)| ≤ **0.500** (attained at character type (3,3); (2,3): .4096;
   (1,3): .2075; all other types 0), while **every** d=2 optimum has M∈{.7115 (392), .7406 (392), .7741 (196)}.
   Exact optima lie strictly outside the θ-face bias range (by 42%). 3-point counts and difference supports differ
   from the level-2 / θ-LP pseudo-objects too, but only through the already-known finite-n value gap.
4. **(d) R-column verdict.** R0 is a stability identity with no teeth: the identity-only LP is sharp and exponential,
   the convex relaxation allows ε=0, and empirical ε decays. Precise failure note in §5; fold the R-column into
   the bias (non-type) programme — the only surviving equality statistic — and into IDel.

## 1. Setup and the R0 identity (restated)

θ=7cos(π/7)/(1+cos(π/7)), c=1/(2cos(π/7)), F=I+cA(C₇), λ_k=1+2c cos(2πk/7): λ₀=7/θ=2.109916, λ₁=1.692021,
λ₂=0.753020, λ_{±3}=0; L(k)=∏λ_{k_i}; Z_n={0}∪{k: some k_i∈{±3}}; D(k)=L(k)/λ₀ⁿ∈[0,1] (D(0)=1, D=0 on
Z_n\{0}). For independent C⊂Z₇ⁿ, M=|C|, Ŝ(k)=Σ_{x∈C}ω^{k·x}, p(k)=|Ŝ(k)|²/(7ⁿM) (a probability; p(0)=M/7ⁿ),
ε=Σ_{k∉Z_n}p(k):
  [Proved] θⁿ−M=θⁿQ(C), Q=Σ_{k∉Z_n}L(k)p(k)=1−M/θⁿ=:δ, and Σ_k L(k)p(k)=1, i.e. E_p[D]=θⁿ/7ⁿ, p(0)=M/7ⁿ.
Verified on all 980 d=2 optima and d=3..7 witnesses (|Q−δ|<1e−15; identity error <1e−15).
**The only constraints the identity + p≥0, Σp=1 impose on p are the two linear moment conditions above.**

## 2. (a) The identity-alone bound is exact and exponentially small

**Proposition 1 [Proved].** Let p be any probability on Z₇ⁿ with p(0)=M/7ⁿ and Σ_k L(k)p(k)=1. Then
  ε(p) ≥ δ / L_max,  L_max=λ₀^{n−1}λ₁, i.e. ε ≥ δ·(θ/7)^{n−1}/λ₁ = (θⁿ−M)/(θ·7^{n−1}λ₁).
The bound is attained: put mass δ/L_max on the two characters ±e₁ (D=d₁), remainder 1−p(0)−δ/L_max on any
k∈Z_n\{0} (D=0).  *Proof.* 1−λ₀ⁿp(0)=Σ_{k∉Z}L(k)p(k)≤L_max ε. Attainment is a direct check (n=2: .02562≤.7959). ∎

Numerical confirmation (HiGHS LP, n=2, M=10, `misc_checks.py`): min ε=0.0256245579456844 = formula
0.02562455794568437; optimal p: p(0)=.204082, p(0,1)=.025625, p(0,3)=.770294.

**Table 1 — ε, δ, the LP floor, ratio (all known near-optimal codes).** θ=3.317667, Λ:=Q/ε.
| d | code | M | δ=1−M/θ^d | ε | Λ | ε_min (Prop.1) | ε/ε_min |
|---|---|---|---|---|---|---|---|
| 1 | {0,2,4} | 3 | .09575 | .09058 | 1.057 | .05659 | 1.60 |
| 2 | 980 optima (min) | 10 | .09152 | .06746 | 1.356 | .02562 | 2.63 |
| 2 | 980 optima (avg) | 10 | .09152 | .07228 | 1.27 | .02562 | 2.82 |
| 3 | witness | 33 | .09632 | .06005 | 1.604 | .01279 | 4.70 |
| 4 | witness | 108 | .10856 | .06864 | 1.582 | .006831 | 10.05 |
| 5 | witness | 367 | .08693 | .05819 | 1.494 | .002593 | 22.44 |
| 6 | seed 1109 | 1109 | .16836 | .03832 | 4.393 | .002380 | 16.11 |
| 6 | wa 1109 | 1109 | .16836 | .04394 | 3.832 | .002380 | 18.46 |
| 7 | 3686 | 3686 | .16685 | .02037 | 8.191 | .001118 | 18.22 |

Reading: δ is O(1) (.087–.168) and does not shrink; ε falls .0675→.0204; Λ rises 1.36→8.19 (the out-of-Z mass
moves to higher-L frequencies). ε/ε_min rises 2.6→18.2: the LP floor becomes increasingly irrelevant.

**Why no inequality from the identity alone can beat Prop.1.** It is the exact optimum of the identity-only LP,
and the attainment point is a feasible vector for the only constraints available; with M=⌊θⁿ⌋, δ≤1, so
ε_min≤(θ/7)^{n−1}/λ₁→0 (θ/7=0.4739<1). No constant, not even an n-uniform c>0 lower bound, follows.
Other attempts (all negative):
- first-moment/Markov: identical to Prop.1;
- Cauchy–Schwarz: δ²≤ε·Σ_{k∉Z}L²p≤ε·L_max δ ⇒ the same ε≥δ/L_max;
- product codes C^{×m}: Q(C^{×m})=1−(M/θⁿ)^m and ε(C^{×m})=(ε+p(0))^m−p(0)^m; identities in (M,ε) only;
- Galois/norm: θ is an algebraic integer with θ³+7θ²−49θ+49=0 (conjugates 1.2741, −11.5918); |N(θⁿ−M)|≥1
  gives only δ≥θ^{−3n}, exponentially weaker;
- convex relaxation: the Delsarte LP optimum is θ^n with Fourier support in Z_n (symmetric n=2 solve:
  max_{k∉Z}N̂=1.1e−14, ε=0) — any LP/convex argument permits ε=0;
- direction check: ε≥c would only give δ≤c·L_max (vacuous for c≪1). The quantity that must be small is Q=ΣLp,
  not ε; ε's own bound never contradicts near-extremality.

## 3. (b) Flat-extension defect at n=2

State space: degree-≤1 monomials ∅ + 49 vertices; degree-≤2 adds 980 independent pairs (1030 states).
M₂(y) is 1030×1030, entries y_{S∪T}; M₁ = top-left 50×50 block. Level-2 Lasserre SDP solved with the Stage-38
V₄-irrep/B₂-orbit code (CLARABEL, 1e−9), formula-rebuilt full vertex M₂, eigendecomposed (`las2_extract_tight.py`).

**Table 2.**
| object | rank M₁ | rank M₂ | defect | note |
|---|---|---|---|---|
| level-2 Lasserre opt (signed, 10.0127610) | 50 (min eig 2.9e−5) | ≈798 (plateau 1e−8..1e−6) | ≈748 | no spectral gap |
| level-2 y₂,y₃≥0 (10.0121129) | 50 | 798 | 748 | same picture |
| level-2 all≥0 (10.0085967) | 50 | ~830 | ~780 | same picture |
| level-1 θ-SDP optimum (θ²=11.0069) | 25 | no level-2 extension | ∞ | Las₂<θ² ⇒ no M₂≽0 extension |
| exact 10-code, indicator (point mass) | 1 | 1 | 0 | flat |
| exact 10-code, uniform on its 49 translates | 49 | 49 | 0 | flat |
| uniform over all 980 optima | 49 | 851 | 802 | not a code measure |

- Level-1 θ optimum: 50×50 level-1 moment matrix (`level1_M.npy`) has rank 25 cleanly (25th eig .252, 26th 2e−13);
  a rank-9 product-umbrella θ-optimum also exists (Phase 0). From any θ-optimal trace-one X, y=θ²diagX, Y=θ²X
  gives a level-1 optimal M whose diagonal law is diag X (verified: X1=θ²diagX to 1e−15; M≽0; `theta_face_map_check.py`).
- Exact codes: code-as-independent-set point mass gives M₁=M₂ rank 1; a translation-uniform measure (49 atoms)
  is flat (49=49).
- **Verdict:** defect separates (0 vs ≈748) but only in the direction forced by value>α via Curto–Fialkow
  (flat extension ⇒ realizing measure ⇒ E|X|≤α). There is no clean integer rank at level 2 (smooth eigenvalue
  tail: 866 at 1e−9, 798 at 1e−8..1e−6, 782 at 1e−5, 732 at 1e−4), no canonical value (optimizer-dependent),
  and no n-uniform quantitative statement. Not usable as an equality-case inequality.

## 4. (c) Other equality-case statistics: bias works; 3-point and complement do not

### 4.1 Bias — the one clean separator [Numerical]
For a probability p on Z₇² (diagonal of a θ-optimal X, equivalently y/θ² in the level-1 optimal face),
M(p)=max_{ℓ≠0}|p̂(ℓ)|. Maximising Re(e^{−iφ}p̂(ℓ)) over the level-1 θ-optimal face (SDP, 1e−8), all 9 character
types (B₂-orbits), cos and sin:

| type | (1,0),(2,0),(3,0) | (1,1),(1,2),(2,2) | (1,3) | (2,3) | (3,3) |
|---|---|---|---|---|---|
| max |p̂| over θ-face | ≈0 (≤3e−6) | ≈0 (≤2e−6) | 0.20754 | 0.40959 | 0.50000 |

Thus sup over the θ-optimal face of M = **0.500** (type (3,3)). The zero types agree with the theta-face affine-hull
theorem (20-dim, support only on t with ≥2 nonzero coords and some ±3 coord). All 980 exact optima have
M∈{.7115,.7406,.7741}; d=4..7 witnesses .674–.692 (one wa6 witness .5274). **Bias separates the θ-face from
every exact optimum.** Centre of the θ-face: uniform diagonal (bias 0). Caveat: n=2 only; the conditional-SDP
consequence is the bias-sdp seat's task.

### 4.2 3-point counts do not separate independently [Numerical]
T_C(d₁,d₂)=#{c∈C: c,c+d₁,c+d₂∈C}, ΣT=M³=1000. Level-2 SDP gives N₃(d₁,d₂)=49·y_{0,d₁,d₂}, ΣN₃=1003.95.
- mean over 980 optima T̄ vs N₃: correlation 0.99915; max|T̄−N₃|=0.101; T̄ nonzero on 1129/2401 configs, N₃ on 1333;
  per-code 3-point support 475–547 (mean 515.8); N₃ max 10.0128 vs exact max T=10.
- the level-2 optimizer fits the 3-point profile to its (slightly higher) value; mismatches are the value gap only.
  No universal 3-point inequality separating exact from θ-face was found (level 2 already encodes all 3-point data).

### 4.3 Complement / difference support [Numerical]
|C−C| = 29 (196 codes), 31 (392), 33 (392) (complement sizes 20,18,16). The B₂-symmetrised θ-tight Delsarte LP
(value 11.006915699, ε=0, support 25) has a very different orbit profile: (0,2) .8019 vs .27; (0,3) .3569 vs .03;
(2,2) .6431 vs .08; (2,3) .2862 vs .16; (3,3) .1274 vs .25; (1,2) 0 vs .375; (1,3) 0 vs .275 (exact = mean over 980 optima; the three classes have slightly different
orbit profiles, e.g. (0,2) .30/.25/.25). This is the known LP gap at n=2, support 25 vs 31.4 mean.
The 980 optima also split exactly into three (bias, ε, support) classes:
(0.7115, .06746, 33):392 | (0.7406, .06849, 31):392 | (0.7741, .08954, 29):196; corr(bias,ε)=0.857.
Complement/support is a third view of the same 3-class structure, not a new constraint.

## 5. Precise 'why the R-column fails' note

Assume Θ=θ and let C_n be near-extremal (M_n=θ^{n−o(n)}), so δ_n→0. R0 gives δ_n=Σ_{k∉Z_n}L(k)p_n(k).
The route needs an n-uniform statement about the RHS. We showed:
- (R1) the identity as a linear constraint on p has the sharp relaxation ε_n≥δ_n/(λ₀^{n−1}λ₁)=δ_n(θ/7)^{n−1}/λ₁→0;
  no ε lower bound follows from the identity alone;
- (R2) the whole convex envelope (Delsarte LP with full Fourier positivity) has optimum θ^n supported in Z_n
  (ε=0), so no convex inequality gives ε>0 — any ε>0 must use integrality/nonconvex structure;
- (R3) empirically ε decays (.0675→.0204), δ stays O(1) (.09→.17), Λ=Q/ε grows (1.36→8.19); no sign of an
  n-uniform ε-floor; data are consistent with ε~e^{−.24n};
- (R4) nonconvex equality statistics: bias separates cleanly (θ-face ≤.500 vs exact ≥.7115) but belongs to the
  bias programme, not to R0; 3-point counts and difference support are encoded by the level-2 SDP/θ-LP and
  reflect only the finite-n/gap; the flat-extension defect is non-canonical and forced by the value gap.

**Conclusion.** R0 is a stability identity, not an inequality. It cannot yield an n-uniform ε lower bound;
the R-column as an ε-rigidity route fails. The only surviving R-type content is the bias separation
(.5 vs .7115) and the integrality programme (IDel). Do not fund further ε-rigidity from R0.

## 6. Calibration, honesty, repro

- C₅² θ-tight exact code: ε=0 (1.6e−33); R0 consistent — any stability statement must allow this equality case.
  C₅: θ=√5=2.236. G₂₇: no moment-matrix claim made (n=2 thresholds only); W32.3 untouched.
- [Proved]: Prop.1 and the θ-optimal-X→level-1-M correspondence. [Numerical]: everything else. No corridor move.
- Reproduce: `CUDA_VISIBLE_DEVICES="" /home/callard/shannon/.venv/bin/python -B <script>.py` in this dir; data:
  `.../socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt`, `external/c7_proof_bundle/certificates/witness_k*.json`,
  `.../stage12/plan_a1_cont_md/seeds/seed_d*.txt`.
- Caveats: level-2 ranks depend on SDP optimizer/threshold (no spectral gap); bias max is over the n=2 level-1
  θ-optimal face (mapped to θ-SDP diagonals); all numbers n=2 unless stated.

## 7. Handoff

- For the bias-SDP seat: sup over θ-optimal diagonals M(p)=0.500 at type (3,3) (0.4096 (2,3), 0.2075 (1,3));
  every known near-extremal code has M≥.674 (n=4–7; one n=6 witness .5274). So bias>0.5 is a genuine
  exclusion from the θ-face, and any bias-conditioned θ SDP with b>.5 is conjecturally safe.
- For the R-column/IDel: the only nonconvex teeth visible at n=2 are bias and integer difference counts (IDel),
  not the out-of-Z_n mass; the ε-column should be retired.
- Open: is there an n-uniform lower bound on ε at all? Data say no (decay ~e^{−.24n}); no proof in either direction.
