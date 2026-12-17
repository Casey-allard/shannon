# OPERATION C₇ CRASH — Phase 1 · seat `bias-sdp` (task-43)

**Anchor:** origin/main c247351 (Phase 0 synthesis + errata) · 2026-12-16 · wick, CPU only, no commits.
**Question.** Condition the n=2 θ-SDP on the observed Bragg bias: does the θ bound drop below
θ²=11.006915699018? Do the rank-9 n=2 θ optimum / all θ-optimal SDP solutions attain the observed
bias (.7115/.7406/.7741)? If the naive conditioning is vacuous, which relaxation works? Can a
Bias-Dichotomy be proved, or do unbiased near-optimal families exist?

Tags: [Proved] = exact argument; [Numerical] = SDP/computation (dual-solver checked where possible);
[Idea]/[Conjecture] otherwise. No corridor move.

## 0. One screen

1. [Numerical] **The diagonal-bias-conditioned θ SDP is NOT vacuous.** At the smallest observed d=2
   bias δ=.7115, BC_diag(ℓ=(1,3),δ)=**10.53544** < θ²=11.00692 (max over all 48 ℓ and the scanned phases:
   10.68493, at orbit (3,3), phase π/7). It is strictly stronger than the orbit-averaged Delsarte LP
   (blind up to δ=.7406; 10.414 at .7741). It does not reach α₂=10: relaxation gap .535.
2. [Numerical] **No θ-optimal SDP solution attains the observed bias.** Max diagonal bias over the
   whole θ-optimal face is **0.50054** (orbit (3,3)); in the observed orbit (1,3) it is 0.20789.
   The rank-9 tensor-product optimum X₁⊗X₁ has uniform diagonal → diag bias 0 and Gram bias 0 at (1,3).
   The θ-face Fourier-support theorem (stage26) predicts exactly the 3 orbits we see: (1,3),(2,3),(3,3).
3. [Numerical] The Gram/“|Σψℓ(x)z_x|²” constraint is **blind** at δ=.7115 on (1,3) (value θ²; max face
   Gram ratio .69202 → amplitude .832). Combined diag+Gram = diag-only (10.53544). The diagonal
   constraint is the binding one; the naive LP / Gram lifts are not.
4. [Numerical] d=3 (49-block kerℓ symmetry reduction; SCS reproduces θ³=36.517283 to 4e−13): the known
   33-code has top orbit (1,1,3) and bias .70767; BC_diag((1,1,3),.7077)=36.2405<θ³. But max over
   the 19 orbits at δ=.7077 is θ³ (orbits (2,2,3),(2,3,3) blind) ⇒ bias alone does not cut at d=3.
   At d=2 bias alone does: max over orbits 10.6849<θ².
5. [Numerical] At d=2 the Bias-Dichotomy is true exhaustively (all 980 10-codes: M∈{.7115,.7406,.7741}),
   but the SDP cannot prove it (10.535>10). Bias is multiplicative, M(C×D)=M(C)M(D), so powers of any
   biased code are unbiased at the same rate (367-code d=5: rate 3.25787, M .674→0). Hence unbiased
   'near-optimal' families exist relative to the best known constructions; a BDC must be rate-relative.

## 1. Formulations (n=2; G=C₇^⊠2 has 49 vertices, x~y ⇔ x−y∈{0,±1}²\{0})

θ(G)=max{⟨J,X⟩ : X≽0, tr X=1, X_xy=0 (x~y)} = 11.006915699018 = θ²  [Numerical; matches record].
For a code C, X=1_C1_Cᵀ/|C| is feasible with objective |C|. Put p:=diag X (a probability law),
φℓ(x)=ω^{ℓ·x}, ω=e^{2πi/7}. The bias of C is M(C)=max_{ℓ≠0}|⟨φℓ,p_C⟩|.

**BC_diag(ℓ,δ)** := max over c∈[0,π/7] of
  max{⟨J,X⟩ : X≽0, tr X=1, X_xy=0 (x~y), Re(e^{−ic}⟨φℓ,diag X⟩) ≥ δ}.
Translation x→x+t sends the phase by ω^{ℓ·t}; negation conjugates it; hence c∈[0,π/7] suffices.
[Proved] If C has |⟨φℓ,p_C⟩|≥δ then X=1_C1_Cᵀ/|C| is feasible for a phase c=arg⟨φℓ,p_C⟩, so |C|≤BC_diag(ℓ,δ).

**BC_gram(ℓ,δ)**: the same with the bias constraint replaced by ψℓ*Xψℓ ≥ δ²⟨J,X⟩ where (ψℓ)_x=φℓ(x).
For X=Gram(z), ψℓ*Xψℓ = |Σ_x ψℓ(x) z_x|²; for codes it equals |Ŝ(ℓ)|²/|C|. Also valid (same X=1_C1_Cᵀ/|C|).

Orbits of nonzero characters under D₇≀S₂ (translations, sign flips, coordinate swap), 9 reps:
(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3). Census: **all 980 d=2 optima have top character
in orbit (1,3), always a ± pair** (ties=2; `census_top.py`). This agrees with fresh-eyes FE-2 and is why
ℓ=(1,3) is the observed top mode used throughout.

## 2. Bias of θ-optimal SDP solutions — the observed bias is not attained on the θ-face  [Numerical]

Max diagonal bias max_c Re(e^{−ic}⟨φℓ,diag X⟩) over the θ-optimal face {X: ⟨J,X⟩=θ², trX=1, X_xy=0}:

| orbit | (0,1) | (0,2) | (0,3) | (1,1) | (1,2) | (1,3) | (2,2) | (2,3) | (3,3) |
|---|---|---|---|---|---|---|---|---|---|
| max diag bias | .0001 | .0001 | .0002 | .0001 | .0002 | **.2079** | .0002 | .4098 | **.5005** |

Only (1,3),(2,3),(3,3) are nonzero — exactly the frequencies allowed by the stage26 θ-face theorem
(t≠0 needs ≥2 nonzero coordinates and some coordinate in S={±3}). A phase scan for (3,3),(2,3) has
phase 0 maximal (values fall →.5002/.4090 at phase π/7); for (1,3) the max over phases is .20789.
**Hence max over all θ-optimal X and all ℓ is 0.50054 < .7115.**

Gram bias ψℓ*Xψℓ/⟨J,X⟩ over the θ-optimal face: (0,3) .55496, (1,3) .69202, (2,3) .69202, (3,3) .55496,
all other orbits ~1e−8. Max amplitude = √.69202 = .8319, so BC_gram is blind for δ ≤ .8319.

The two explicit θ-optimal points: the rank-9 tensor product X₁⊗X₁ (X₁ = n=1 optimum, diag 1/7) has
diag uniform → diag bias 0, and Gram bias (1,3)=0 (its Gram peaks are (3,3)=.308, (0,3)=.555); the
CLARABEL rank-25 optimum has diag 1/49 → diag bias 0. So neither the rank-9 optimum nor any θ-optimal
SDP solution attains the observed bias .7115–.7741. (Translation-averaging any optimum gives a uniform-
diagonal optimum: diagonal bias 0 is always available; the max is .5005.)

## 3. Diagonal-bias-conditioned θ SDP at d=2 (ℓ=(1,3), phase 0 unless stated)

δ:      0     .2    .3      .4      .5      .6      .65     .7      .7115   .7306
BC: 11.0069 11.0069 10.9973 10.9526 10.8645 10.7328 10.6509 10.5583 10.5354 10.4962
δ:     .7406 .755  .7741  .8      .85     .9      1
BC: 10.4749 10.4435 10.3922 10.2468 9.7122 8.8592 7.0000

θ² is returned for δ≤.20789 (the face max at (1,3)); a strict cut starts immediately above it.
Phase scan at δ=.7115, c=0→π/7: 10.5354, 10.5349, 10.5333, ..., 10.4177 (monotone decreasing; c=0
is the max). All-orbit values at δ=.7115, phase 0: (0,1) 8.105, (0,2) 8.840, (0,3) 10.045, (1,1) 8.440,
(1,2) 9.067, (1,3) 10.535, (2,2) 9.189, (2,3) 10.435, (3,3) 10.639. Phase scans of the two largest,
(3,3) and (2,3), give maxima 10.6849 (at c=π/7) and 10.4479; 3-point phase scans of the other six
orbits have maxima ≤10.045 (10.045 (0,3), 9.329 (2,2), 9.154 (1,2), 9.116 (0,2), 8.440 (1,1), 8.105 (0,1)).
Therefore:

  [Numerical] any independent C⊂C₇² with M(C)≥.7115 has |C| ≤ 10.6849 < θ²=11.0069.

Conditioned on the observed top orbit (1,3) the bound is 10.5354. This strictly beats the orbit-
averaged Delsarte LP (science-patterns: its (1,3) orbit stays θ² until δ>.7406; 10.414 at δ=.7741,
vs our SDP 10.4749 at .7406 and 10.3922 at .7741).

## 4. The Gram / Fourier-slice constraint is blind where the observed bias lives

At δ=.7115, BC_gram (phase-free; ψℓ*Xψℓ is real for X≽0) equals θ² on orbits (0,3),(1,3),(2,3),(3,3)
and cuts the others: (0,1) 6.075, (0,2) 8.085, (1,1) 6.666, (1,2) 8.534, (2,2) 9.750.
Adding both diag and Gram constraints at (1,3),δ=.7115 gives 10.53544 = diag-only: the diag-optimal X
has Gram ratio .52387 ≥ δ²=.50612. (These four are exactly the orbits with nonzero θ-face Gram peak;
the θ-face support theorem allows (1,3),(2,3),(3,3) for diagonals, and (0,3) has Gram peak .555 too.
The quadratic slice condition has a 'θ-face peak' up to amplitude .832.)
→ for the observed orbit the diagonal (linear-in-p) constraint is the right relaxation; the quadratic
|Σψℓ(x)z_x|² lift adds nothing. This is a clean negative for the 'moment/SOS' route at level 1+Gram.

## 5. d=3: symmetry reduction, the 33-code, and the orbit obstruction  [Numerical]

Reduction (`reduced_sdp.py`, `d3_bias_sdp.py`): fix ℓ and phase c. The SDP is invariant under
G=kerℓ≅Z₇² (49 translations); averaging and Fourier-transforming G block-diagonalises X into 49
Hermitian 7×7 blocks M_s (X_{(a,u),(b,v)}=Y_ab(v−u), a=ℓ·x, u=x with one coordinate dropped).
Constraints: Σ_{s,a}M_s[a,a]=1; M_s≽0; edge Σ_s M_s[a,a+ℓ·δ]ω^{s·t_δ}=0 for every δ∈F and a; bias
Σ_a cos(2πa/7−c)Σ_s M_s[a,a]≥δ; objective 49·Σ_ab M_0[a,b]. Validation: the d=2 reduction reproduces
11.00692 / 10.53544; d=3 at δ=0 gives **36.5172832689 = θ³** to 4e−13 (SCS eps 1e−8). CLARABEL was
inaccurate here (36.52–36.53, optimal_inaccurate); SCS is used for d=3.  (F=±1³\{0}, |F|=26, and
δ~−δ halves the edge constraints to 13 without changing the value.)

The known d=3 optimum: `stage25_theta_c7/primal/c7_d3_chiral_best.json` = 33 independent triples.
Its spectrum: max |Ŝ|=23.3531 → **M=.70767**, at ℓ=(1,1,3) and −ℓ (phase arg=2.0573 rad; effective
c₀=.26215 after mod 2π/7); next values .6816, .5402, ... (Parseval check 11319 ✓).
BC_diag((1,1,3),δ=.7077) over c: 0→36.2405, .2244→36.1878, c₀=.2621→36.1688, .4488→36.0904
(the 33-code is feasible at c₀, and 36.17≥33 ✓). Max over the sampled phases = 36.2405 < θ³=36.5173.

All 19 character orbits at δ=.7077, phase 0 (BC, sorted; phase-0 only except (1,1,3)):
(0,0,1) 26.995 | (0,0,2) 29.404 | (0,0,3) 33.351 | (0,1,1) 28.105 | (0,1,2) 30.162 | (0,1,3) 34.978
(0,2,2) 30.573 | (0,2,3) 34.683 | (0,3,3) 35.358 | (1,1,1) 29.206 | (1,1,2) 31.792 | (1,1,3) 36.240
(1,2,2) 32.284 | (1,2,3) 36.320 | (1,3,3) 36.363 | (2,2,2) 33.758 | (2,2,3) 36.5173 | (2,3,3) 36.5173
(3,3,3) 35.844.   Max = θ³ (blind at (2,2,3),(2,3,3)).

Preliminary θ-face max diagonal bias at d=3 (phase 0, SCS optimal_inaccurate, indicative only):
(1,1,3) .508, (2,2,3) .744, (2,3,3) .735, (1,2,3) .644, (1,3,3) .637 — consistent with the above
(the two blind orbits have face max ≥.7077; the observed (1,1,3) does not).
**Conclusion d=3:** conditioning on the *observed top orbit* (1,1,3) cuts θ³ (→36.24); conditioning on
the bias alone does not (max over orbits = θ³). Any d=3 bias-dichotomy would also need an orbit claim.

## 6. Bias-Dichotomy tests and unbiased families

- d=2 (exhaustive, 980 optima): M∈{.7115 (392), .7406 (392), .7741 (196)}; min .7115; top orbit (1,3).
  So the Bias-Dichotomy holds at d=2 *if* 'near-extremal'=size 10. The SDP cannot certify it: at
  δ=.7115 BC=10.535>10; the gap .535 is the obstruction to a bias-price proof at n=2.
- d=3: the known 33-code has M=.7077 (same range as d=2, not lower) — no sign of bias vanishing at
  the optimum; a census of 33-codes was not done (only this witness checked).
- [Proved] M(C×D)=M(C)M(D) (Fourier factorises: Ŝ_{C×D}(ℓ,ℓ′)=Ŝ_C(ℓ)Ŝ_D(ℓ′)). Hence C^{⊗k} is
  unbiased (M→0) at the same rate |C|^{1/n}. The record d=5 367-code (M=.674) gives unbiased families
  of rate 367^{1/5}=3.25787 (and ≤ the 3.25884 corridor from d=700). So **unbiased near-optimal
  families exist relative to the best known lower bound**; a BDC can only hold in the rate→θ regime
  (|C|≥(θ−ε)ⁿ), where no family is currently known. Products also show that a naive uniform-in-n
  'near-extremal ⇒ M≥δ' is false for rates below θ−ε.
- A BC-derived upper bound (sanity): the SDP curve crosses 10 only near δ≈.82 (for orbit (1,3):
  BC(.8)=10.247, BC(.85)=9.712); the observed max bias is .7741. So the relaxation is a factor-
  consistent but loose price: a sharp Bias-Dichotomy needs integrality beyond SDP.

## 7. What is proved / caveats

- [Proved, trivial] BC_diag/BC_gram are valid upper bounds for codes with |⟨φℓ,p_C⟩|≥δ (X=1_C1_Cᵀ/|C|).
- [Numerical] all tables: SDP values from CLARABEL (d=2; tol 1e−10) and SCS eps 1e−8 (d=3), with the d=2
  reduction cross-checked against the full 49×49 SDP (agreement to ~3e−6 in d=2) and θ³ to 4e−13.
  Phase maxima are over gridded scans (15 points d=2 (1,3), 9 points (3,3)/(2,3), 5 points face max,
  4 points d=3); smooth unimodal curves make a finer interior peak unlikely but not excluded.
- Bias values: d=2 from the 980-optimum census (fresh-eyes file); d=3 from the stage25 33-code witness.
- The θ-face support theorem and the d=2 LP values are quoted from stage26/science-patterns, not re-derived.
- Not proved: any Bias-Dichotomy; any n-uniform bias-conditioned bound; any corridor move.

## 8. Files / repro (all in this dir; run with CUDA_VISIBLE_DEVICES="" and the repo .venv)

`RESULTS.json` = consolidated numbers. Scripts→results: `census_top.py` (top orbits of 980);
`probe_face_bias.py` (rank-9/θ-opt bias); `face_max_diag_allorbits_d2.py` + `face_max_diag_phase_otherorbits.py`
(θ-face max bias); `gram_face_and_combined.py` (Gram face max, combined SDP); `bc_diag_curve.py` (δ curve);
`bc_diag_scan.py` (phase scan .7115); `bc_diag_allorbits.py`; `bc_phase_otherorbits.py`; `bc_gram_all.py`;
`face_max_bias2.py`; `reduced_sdp.py` (kerℓ reduction, d=2 validation); `d3_bias_sdp.py` (d=3 solver +
`d3_bc_phase_probe.json`); `d3_allorbits.py`; `d3_face_max.py`; `d3_bias3.py` (33-code spectrum);
`make_results.py` → RESULTS.json.  Reproduce e.g.:
`CUDA_VISIBLE_DEVICES="" .venv/bin/python -B bc_diag_curve.py` (d=2 δ-curve) and
`CUDA_VISIBLE_DEVICES="" .venv/bin/python -B d3_allorbits.py` (d=3 orbit table, ~2 min).

## 9. Cross-pollination

Confirms/extends fresh-eyes FE-2 (bias census), science-patterns §3-A (LP blind), proof-architect2
W7/S2B (R-column), and the other Phase-1 seat's bias separator (θ-face max .500 vs optima .7115–.7741,
reproduced independently here at .50054 over all orbits). New: the first bias-conditioned θ-SDP cut
(10.535 at d=2, 36.24 at d=3 for the observed orbit), the diagonal-vs-Gram comparison (diag binds), and
the d=3 all-orbit obstruction. The θ-face prefers orbit (3,3) (max .5005) while actual optima put their
top character in (1,3) (max .2079) — a mismatch worth a follow-up: the θ-face's largest bias directions
are not the physical ones. No corridor move.