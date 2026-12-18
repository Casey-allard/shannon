# Wave 1 seat `geometry-fourier` — Fourier / packing harmonic analysis (task-18)

**Seat:** geometry-fourier · 2026-12-16 · wick `/home/callard/shannon` @ `110162c` · CPU only, ≤8 threads
**Seat dir:** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/geometry_fourier/`
**Cards:** H22-006 (pass-band leakage / signed-Fourier BCK certificate) · H22-007 (quantised 2026 sign-uncertainty: no-go)
**Corridor (unchanged):** 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954; α₂=10, α₃=33, α₁=3.

## 0. One-screen verdict

- **H22-006 — tested; survived the first test; not promoted.** The exact discrete Fourier formulation yields
  a new identity (Σ_ξ ĥ(ξ)p_S(ξ)=1 with ĥ=⊗(1−λ_k/λ_min) the product Lovász dual) and hence a
  **pass-band leakage bound P_pass(S) ≥ (θ/7)^d for every independent set** [Proved]. This is *not* a
  Delsarte-relaxation consequence: the θ-optimal inner distribution has P_pass=0, and the linear
  relaxation gives only 1.021–1.027×(θ/7)^d. The signed (BCK) dual with slack −ε on the ±3 null cone
  turns it into a bound <θ^d for every n, with exact first-order law M'(0)/M(0)=1−(θ/7)^d (verified
  to <6e−11 for d=1..5,7 and G27). **But the quantitative gain is tiny and shrinking**: using exact
  P_max at d=1,2 (enumerated) and the best witnesses at d=3..7 the relaxed bound is 3.143 (α=3),
  10.729 (α=10), 35.91, 118.91, 396.71, 4416.31 — ratios to θ^d = .947, .975, .983, .981, .987, .998.
  No exponential gain: would need a uniform gap δ_d=P_pass−(θ/7)^d (observed .045,.069,.050,.063,
  .056,.019,.022 at d=1,2,3,4,5,7,10; not proved, and it is shrinking at d=7,10).
- **H22-007 — refuted as an import route.** The discrete ±1 sign-uncertainty LP (Chebyshev grading) is
  feasible for (r₁,r₂) iff r₁,r₂≥1 (or one radius =3), identically for d=1 and d=2: the quantised
  sign-uncertainty radius is pinned at 1 and cannot carry the Euclidean √d/π scaling (A_σ(d)~√d/π).
  No quantisation of the 2026 sign-uncertainty constant improves C₇'s Fourier bound.
- **No running jobs; no large temp files.** All runs finished synchronously. Corridor unchanged; no new
  theorem decides Θ(C₇).

## 1. Exact discrete Fourier formulation (θ is the ±3 shell)

G=ℤ₇^d, ω=e^{2πi/7}, f̂(ξ)=Σ_x f(x)ω^{−ξ·x}. Independent S⊂C₇^d: differences avoid B∖0, B={−1,0,1}^d.
Put M=|S|, p_S(ξ):=|1_Ŝ(ξ)|²/(7^d M) (Σ_ξ p_S=1, Parseval); its inverse Fourier is w(x)=|S∩(S−x)|/M
(w(0)=1, w|_E=0, w≥0). The Lovász dual is the product h=h₁^{⊗d}: h₁(0)=1, h₁(±1)=c=1/(2cos(π/7)),
h₁(±2)=h₁(±3)=0. Then h(0)=1, h=0 on every non-edge, and
  ĥ(ξ)=∏_i ĥ₁(ξ_i),  ĥ₁(k)=1−λ_k/λ_min,  λ_k=2cos(2πk/7), λ_min=−1.8019377;
  ĥ₁(0)=2.109916, ĥ₁(±1)=1.69198, ĥ₁(±2)=0.75299, ĥ₁(±3)=0;  ĥ(0)=(7/θ)^d.
Pass band P_d:={ξ: all ξ_i∈{0,±1,±2}}; null cone N_d:={ξ: ∃i ξ_i=±3} (the ±3 shell) = {ξ: ĥ(ξ)=0}.

**IDENTITY (I) [Proved].** For every independent S:  Σ_ξ ĥ(ξ) p_S(ξ) = 1.
  Proof: M·h(0)=Σ_{x,y∈S}h(x−y)=(1/7^d)Σ_ξ ĥ(ξ)|1_Ŝ(ξ)|² (h=0 on non-edges, h(0)=1); divide by M.
  (verified numerically to 1e−15 on d=1,2,5: w1_verify_identity.py).

**COROLLARY (II) [Proved].**  P_pass(S):=Σ_{ξ∈P_d} p_S(ξ) ≥ 1/ĥ(0) = (θ/7)^d.
  Proof: 1=Σ_{P_d}ĥ p ≤ ĥ(0)P_pass. Equality requires p_S=δ₀, i.e. S=G (not independent). So strict.

**Why this is not Delsarte-linear.** The Delsarte LP optimum is θ^d and (complementary slackness) its
optimal inner distribution a* has Fourier support in N_d, i.e. P_pass(a*)=0. Hence no Delsarte/LP dual
can imply (II): it uses exact independence (h>0 on edges). Consistent check: minimizing P_pass over
{p≥0: Σp=1, Σĥp=1, p(0)=ρ(θ/7)^d (ρ=α_d/θ^d)} gives only 1.024,1.023,1.024,1.027,1.021 × (θ/7)^d
for d=1..5 (w1_passband_linear_lp.py) — the observed excess is genuinely nonlinear/integrality.

**Signed (BCK) dual.** Allow f̂≥−ε on N_d (f̂≥0 on P_d), f(0)=1, f≤0 on non-edges. Then for every
independent S:  |S| ≤ 7^d(1+εP_null(S))/f̂(0),  P_null=1−P_pass. Define
  M(ε)=max{f̂(0): f(0)=1, f≤0 on non-edges, f̂≥0 on P_d, f̂≥−ε on N_d},  V_d(ε,P)=7^d(1+εP)/M(ε).
  [Proved] |S| ≤ V_d(ε,P_null(S));  V_d(0,·)=θ^d, M(0)=7^d/θ^d.
  [Numerical, <6e−11] **M'(0)/M(0) = 1−1/ĥ(0) = 1−(θ/7)^d** (type LP; d=1..5,7; G27: 2/3=1−1/3).
  Hence d/dε V_d(0,P_null)<0  ⟺  P_null<1−(θ/7)^d  ⟺  P_pass>(θ/7)^d, which holds strictly by (II).
  So for every fixed d the BCK relaxation gives some bound <θ^d (but see §3: the gain is tiny).

## 2. Hypothesis card H22-006 — pass-band leakage / BCK signed-Fourier certificate

```
H22-006 pass-band leakage / BCK certificate        State: tested (survived; not promoted)
Claim: For every independent S⊂C₇^d, P_pass(S)≥(θ/7)^d [proved]; the excess δ_d=P_pass−(θ/7)^d
  is large enough that the signed BCK relaxation (f̂≥−ε on the ±3 null cone) yields a bound
  ≤(θ−c)^d for all large d [open: needs a uniform δ_d; first test says the gain shrinks].
Type: structural lemma + certificate inequality (new Fourier identity; not a spectral point)
Assumption broken: 'the θ/Delsarte pseudo-law is optimal and 2-point power-spectrum data cannot
  distinguish a code from it'. (I)/(II) is a 2-point identity valid for actual independent sets; the
  θ-optimal inner distribution violates it (P_pass=0) and the linear relaxation cannot reproduce it.
Nearest prior: Stage 37 Thm BCK-PassBand (02_OPENAI_WHOLE_CUBE_AND_PHASE_SHIFT.md:225-235) + BCK
  probe; Stage 19 0.4808 per-coordinate cap (K7 kill, dilution); W21.3 2-point power-spectrum
  barrier; P25.2a CE-torus collapse; Thm 17.2 Chebotarev support floor.
Why not sealed: (II) is not a consequence of the 2-point linear relaxation (θ-optimal a* has
  P_pass=0); the record's 0.4808 cap is a per-coordinate marginal (dilutes), P_pass is global;
  W21.3's ghost violates (I)/(II) because it is not an actual code.
Path to Θ(C₇): (1) prove P_pass(S)≥(θ/7)^d+δ (uniform) or ≥c^d with c>θ/7 for all large codes;
  (2) insert P_max=1−P_pass into V_d(ε,P); (3) show min_ε V_d(ε,1−P_pass) ≤ (θ−c')^d.
First test: type-space LP for M(ε) on C₇^d d=1..5,7; exact enumeration of P_max over all independent
  sets at d=1 (29 sets) and d=2 (1,796,859 sets); local search d=3; witness stats d=4,5,7,10; C5, G27.
  Success: uniform δ_d>0 (non-decaying) or V^{1/d}<θ. Kill: δ_d→0 or V^{1/d}→θ.
Calibration: C5 (G1): slope=1−(θ/5)^d exact (d=1,2); P_null(opt)=0.6 (d=1), 0.8=1−(θ/5)² (d=2,
  exact boundary); V_d(ε)=√5^d for all ε (no spurious gain). G27: P_max=0.5 (all 72 max IS),
  threshold 2/3, slope 2/3 exact, BCK bound 9→7.5 (>Haemers 7, no over-kill). W32.3: N/A (not a
  multiplicative spectral point). G0: passes — (I) uses exact independence (h>0 on edges): random
  10-set in C₇² has E[Σĥp]≈1.65≠1, so conflict-bearing soft sets violate (I); no conic attack.
Result / evidence: §3.
```

## 3. First-test numbers (all files in the seat dir)

### 3a. Pass-band leakage profile of the exact optima / champions (`w1_fourier_stats.py`, `w1_stats_d7.py`, `w1_stats_d10.py`)

| d | M | P_pass | (θ/7)^d | ratio | P_pass^{1/d} | δ_d | P_null |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 0.519151 | 0.473952 | 1.095 | 0.5192 | 0.045200 | 0.480849 |
| 2 | 10 | 0.293624 | 0.224631 | 1.307 | 0.5419 | 0.068993 | 0.706376 |
| 3 | 33 | 0.156259 | 0.106464 | 1.468 | 0.5386 | 0.049795 | 0.843741 |
| 4 | 108 | 0.113619 | 0.050459 | 2.252 | 0.5806 | 0.063160 | 0.886381 |
| 5 | 367 | 0.080021 | 0.023915 | 3.346 | 0.6034 | 0.056106 | 0.919979 |
| 7 | 3686 | 0.024845 | 0.005372 | 4.625 | 0.5899 | 0.019473 | 0.975155 |
| 10 | 134753 | 0.023044 | 0.000572 | 40.29 | 0.6859 | 0.022472 | 0.976957 |

d=10 is the gadget witness `witness_k10_134753_gadget.json` (B5×B5 + boundary; rfftn, float32, M=134753).
Witnesses d=2..5,7 from `external/c7_proof_bundle/certificates/witness_k*.json`; independence-verified.

### 3b. Exact P_max over all independent sets, and the signed bound V

- d=1: P_max=0.480849 (attained by the optimal 3-set); threshold 1−(θ/7)=0.526048.
  Enumeration over all 29 independent sets (matches Stage 37 `max_p_orb_all_IS`).
- d=2: exhaustive over all **1,796,859** independent sets (`w1_passband_extreme.py`, 10.8 s):
  max P_null is 0.730483 at |S|=9; max by size k=1..10: .4898, .6170, .6383, .7125, .7068, .7217,
  .7205, .7286, .7305, .7285. Threshold 1−(θ/7)²=0.775369. min P_pass=0.269517 (ratio 1.20).
  ⇒ the BCK criterion holds for **all** independent sets at d=2 (not just for optima).
- d=3: local search (sim. ann., 6 restarts, 8k steps) best P_null=0.855069 at |S|=32
  (exact 33-code: 0.843741); threshold 0.893536 — no violation found (`w1_passband_search.py`).
- d=4,5,7,10: only the exhibited optimum/champion values of 3a (P_null all < threshold
  .94954, .97608, .99463, .99943). P_max over all sets at these d is unknown.

| d | P used | θ^d | best V_d | V_d/θ^d | ε* |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.480849 (exact P_max) | 3.317667 | 3.143178 | 0.9474 | 3.0 |
| 2 | 0.730483 (exact P_max) | 11.006916 | 10.728631 | 0.9747 | 1.0 |
| 3 | 0.855069 (search) | 36.517283 | 35.912 | 0.9834 | 0.7 |
| 4 | 0.886381 (108-witness) | 121.152193 | 118.907 | 0.9815 | 0.5 |
| 5 | 0.919979 (367-witness) | 401.942659 | 396.710 | 0.9870 | 0.3 |
| 7 | 0.975155 (3686-witness) | 4424.149 | 4416.313 | 0.9982 | 0.1 |

For d≥3 the P used is a *lower bound* on P_max (a witness value), so these V are optimistic; d=1,2 are exact.
The gain 1−V/θ^d: .0526, .0253, .0166, .0185, .0130, .0018 — **shrinking**. No exponential separation.
d=10 was not LP-scored (286 types; stopped per lead's converge call).

### 3c. Calibration quartet

- **C5 (G1) — PASS, boundary exact.** Corrected q=5 type LP (`w1_bck_pmax.py`): slope 0.552786=1−(θ/5) and
  0.8=1−(θ/5)² exactly; P_null(opt)=0.6 (d=1) and 0.8 (d=2, linear 5-code) = exactly the threshold at
  d=2; V_d(ε,P)=θ^d=(√5)^d for every ε (no spurious improvement; 0.6>0.5528 at d=1). G1 intact.
- **G27 — PASS, no over-kill.** G27=SRG(27,10,1,5), eigs −5(6),1(20),10(1), θ=9, ĥ(0)=3, P_max=0.5 exact
  over all 2764 independent sets (all 72 six-sets P_null=0.5), threshold 2/3; slope 2/3 exact;
  BCK bound 9→7.5 (ε=3) — below θ=9, still above Haemers 7 (`w1_g27_calibration.py`).
- **W32.3 — N/A.** V_d is not a multiplicative spectral point (h is a Delsarte dual, not f∈Δ(𝒢)); no
  window constraint applies. Checks: on C5 equality, on C7 all bounds ≥ α.
- **G0 — passes (uses exact zero conflict).** (I) is derived from h=0 on non-edges, h>0 on edges.
  A random 10-set in C₇² has E[Σĥp]≈1.65 (not 1); any set with conflicts violates (I).
  A random set also has P_pass≈(5/7)^d≫(θ/7)^d, so (II) alone does not separate; (I) does.
  So the mechanism is not a soft/conic inequality in disguise.

## 4. Novelty vs prior (archive_search on wick: 12+ queries; terms in §1 transcript)

Nearest prior: Stage 37 Thm BCK-PassBand (the signed relaxation and its criterion, stated there in
terms of P_max(N_n)); Stage 37 BCK probe (minimal negative cores; pass-band dual remarks); Stage 19
round8 0.4808 per-coordinate spectral marginal cap and the dilution kill; W21.3; P25.2a; Thm 17.2;
Cycle 4 theta-face affine hull (p̂ support in Z_n). The record does NOT contain:
(i) the identity Σĥp=1 and its corollary P_pass≥(θ/7)^d (both proved here); (ii) the exact P_max
enumerations d=1,2 and G27, d=3 search; (iii) the slope law M'(0)/M(0)=1−1/ĥ(0) to 1e−10;
(iv) the pass-band profile for 10/33/108/367 and the d=7,10 witnesses; (v) the linear-LP 1.024×
check and the G0 random-set check; (vi) the sign-uncertainty LP no-go table; (vii) BCK bound 7.5 on G27.
These are new to the record; whether the two-line identity is new mathematics is not claimed.

## 5. Verdict and next step (H22-006)

- The identity and corollary are real and passed C5/G27; the signed relaxation strictly improves θ^d at
  every d tested, but the improvement is shrinking and cannot be called a route to Θ<ϑ yet.
- **What would upgrade it:** a proof of a uniform excess δ_d (e.g. P_pass≥(θ/7)^d+c, or ≥c^d c>θ/7)
  for large codes, or the asymptotic analysis of V_d(ε,1−P_pass). **What kills it:** exhibiting
  large codes with δ_d→0 (then the BCK gain is subexponential), or proving V_d^{1/d}→θ always.
- Concrete next probe: d=10 type LP (286 types); search codes minimizing P_pass at d=4..6 (we only
  know champion values); prove δ_d>0 from (I) plus low-weight-mass collapse (wt1 mass 4.9e−2→1.4e−4
  for d=2..5).

## 6. Hypothesis card H22-007 — quantised sign-uncertainty / restriction constants: no-go

```
H22-007 quantised sign-uncertainty constant        State: refuted (as an import route)
Claim: on ℤ₇^d with the Chebyshev grading, the discrete ±1 sign-uncertainty LP (f(0)≤0, f̂(0)≤0,
  f≥0 outside Chebyshev ball r₁, f̂≥0 outside ball r₂) is feasible iff r₁,r₂≥1 (or one radius=3),
  identically for d=1 and d=2. The quantised radius is pinned at 1, not ~√d/π.
Type: exact computation / no-go structural lemma
Assumption broken: 'the Euclidean sign-uncertainty constant A_σ(d)~√d/π (OpenAI Ch.1) can be
  sampled/quantised on ℤ₇^d to improve the C₇ Fourier bound'. The discrete radius grading has only
  values 0..3 for every d, so it cannot carry the √d scaling.
Nearest prior: OpenAI Ten Advances Ch.1 (lim A_±(d)/√d=1/π); Cohn–Gonçalves (2019); BCK (2010);
  Stage 37 BCK probe (BCK negative cores, min core 3/7 at d=1, 9/49 at d=2 — all 2-point);
  CE-TORUS/P25.2a; W21.3; sign-uncertainty II (arXiv:2611.08224).
Why not sealed: the quantisation question was not tested before (Stage 37 tested BCK negative
  cores but not the Chebyshev last-sign-change constant).
Path to Θ(C₇): none — this is a no-go card (closes the quantised-sign-uncertainty import).
First test: type-space LP over f on ℤ₇^d, d=1,2, for all (r₁,r₂)∈{0,1,2,3}² (`w1_sign_uncertainty_lp.py`):
  f̂(0)=−1 normalisation; feasibility = LP. Success (for the import) would be a d-dependent gap;
  kill = trivial/uniform feasibility table.
Calibration: same LP is trivial on both d=1 and d=2 (table identical); no C5/G27 needed since
  the claim is a universal no-go on the grading (Chebyshev radius max is 3 for every d).
Result / evidence: feasible (r₁,r₂) table, d=1 = d=2:
   r₁=0: only r₂=3;  r₁=1: r₂=1,2,3;  r₁=2: r₂=1,2,3;  r₁=3: all r₂.
  ⇒ min symmetric radius =1 (d=1,2); no d-scaling. The Euclidean constant has no quantised tooth.
  (Also: any discrete sign-uncertainty function g with ĝ=−g, g(0)=0 must have r(g)=1: δ₀-dual gives
  g=1−δ₀; r(g)<1 impossible. So A_− is exactly 1 for every d.)
```

## 7. Files (all in this seat dir; scripts rerunnable; JSON results match text)

- `w1_fourier_stats.py` → `w1_fourier_stats.json`: exact Fourier/passband profile d=1..5 (d=1 set S={(0),(2),(4)}).
- `w1_verify_identity.py`: identity (I) check (d=1,2,5; =1 to 1e−15).
- `w1_bck_type_lp.py` → `w1_bck_type_lp.json`: type LP M(ε), slope, V at measured P_null, d=1..5.
- `w1_bck_pmax.py` → `w1_bck_pmax.json`: exact P_max bounds d=1,2; corrected C5 calibration (slope, V).
- `w1_passband_extreme.py` → `w1_passband_extreme.json`: linear 343-code d=5; exhaustive d=2 enumeration.
- `w1_passband_search.py` → `w1_passband_search.json`: d=3 local search for max P_null.
- `w1_passband_linear_lp.py` → `w1_passband_linear_lp.json`: linear-relaxation min P_pass (1.021–1.027×threshold).
- `w1_v_scan.py` → `w1_v_scan.json`: V scan at P=1, threshold, measured.
- `w1_g27_calibration.py` → `w1_g27_calibration.json`: G27 exact P_max, slope, BCK bound 7.5.
- `w1_sign_uncertainty_lp.py` → `w1_sign_uncertainty_lp.json`: H22-007 no-go LP table.
- `w1_stats_d7.py` → `w1_stats_d7.json`; `w1_d7_type_lp.py` → `w1_d7_type_lp.json`.
- `w1_stats_d10.py` → `w1_stats_d10.json` (d=10 rfftn).

Reproducibility: all runs on wick, CUDA_VISIBLE_DEVICES empty, .venv/bin/python -B, ≤8 workers for the
d=10 FFT. No writes outside this seat dir; no commits; no ELF binaries left; no background jobs.

Note on the 343-code (d=5): the explicit linear code G=[I₃|[[2,1],[-1,2];(3,-3)]] of size 343 has
P_pass=1/7=0.142857 (P_null=0.857143), i.e. ratio 5.97×threshold — another 5-d code above threshold.
