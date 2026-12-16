# Step 22 · Round 4 follow-up — spectral_architect: G27 positive control for H22-015 + affineness gap

Seat: spectral_architect (task-15) · anchor 110162c · 2026-12-16 · wrote only this seat dir.
New: w4_*.py, results/w4_g27_final.json. ROUND3_DEEP.md / ROUND2_CROSS.md / README.md untouched.
CPU only, <=8 threads; no commits; **no running jobs** (all runs finished synchronously).

## 0. Bottom line

- **Task A — G27 positive control: PASS.** Natural G27 analogue of the mixed-Lovász–Motzkin
  family (L27 = I + 0.2 A27, Q27 = I + A27) gives: Ψ_{1,0}=9=ϑ(G27), **Ψ_{1,1}=6=α(G27) ≤7**,
  Ψ_{2,0}=81=ϑ², **Ψ_{2,1}=54.000 (root 7.348)**, **Ψ_{2,2}=36 (root 6)**. All nontrivial values
  are <9=ϑ, the θ=1 endpoint is exactly α=6 (≤7, Haemers-compatible); no over-kill, no value
  above ϑ; α≤Ψ. So the analogue passes "≤7 or at least <9".
- **Task B — all-d affineness: no proof; the exact gap is isolated.** A sufficient pair is
  (L) k↦logΨ_{d,k} convex at every fixed d (log-concavity of the energy in k) and
  (E) lim_d Ψ_{d,d}^{1/d}=Θ. L holds numerically for d=4,5 (complete tables) but **fails at d=6
  on best-found values** (at k=4: 1221.59² > 1227.87·1202.26; at k=5: 1202.26² > 1221.59·1109):
  either L is false or (6,5)/(6,6) are suboptimal (would need Ψ_{6,5}≥1215 and/or Ψ_{6,6}≥1183).
  E holds for d≤3 (Ψ_{d,d}=α_d=3,10,33) and Ψ_{4,4}=108, Ψ_{5,5}=367, Ψ_{6,6}=1109 equal the
  known code lower bounds only. So L+E are exactly what is missing.
- b_obs update: max b_obs = −0.018190 ((5,5), Ψ=367) vs floor −0.017890 (gap 3e−4); still
  consistent (b∈[−0.01789,0]); no contradiction; finite-d lower bounds cannot refute.
- **Task C — card addendum: H22-015 survives the controls** (G27 now done, G0/G1 earlier,
  W32.3 n/a); affineness still open; no corridor move.

## 1. Task A — G27 positive control (details)

**Object.** G27 = complement of Schläfli = SRG(27,10,1,5); spectrum 10¹, 1²⁰, (−5)⁶;
α(G27)=6 (re-enumerated: exactly **72** maximum independent sets, matches the record),
ϑ(G27)=9, Θ(G27)≤7 (Haemers: rank(I − A27) = 7; note I−A has 20 zero eigenvalues).

**Analogue (our definition; G27 is not C7-cyclic).** For C7 the mixed kernel is
L = I+u1A (u1=1/(2cos π/7)) chosen so that min_p pᵀLp = 1/ϑ; Q=I+A. For G27 we take
  L27 = I + a A27 with a=0.2 chosen from the uniform value (1+10a)/27 = 1/9 = 1/ϑ(G27);
  Q27 = I + A27;  M_{d,k}=L27^{⊗(d−k)}⊗Q27^{⊗k};  Ψ_{d,k}=1/min_{p∈Δ} pᵀ M_{d,k} p.
A scan over a∈[0,0.5] (w4_g27_scan.py) gives the Motzkin–Straus bound 1/min pᵀ(I+aA)p:
27, 18, 13.5, 10.8, 9.64, **9.0 at a=0.2**, 8.50, 8.0, 7.68, … (values below 9 are valid bounds,
must stay ≥α=6; a careless FW multistart can miss the independent-set minima at a≥0.4, so all
final d=1,2 runs were seeded with the 72 max independent sets — without them Ψ_{1,1} came out
5.99 instead of 6).

**Values** (w4_g27_control2.py; FW + KKT support solve, IS-seeded multistart, 40+ starts):

| d,k | Ψ_{d,k}(G27) | root | reference |
|---|---:|---:|---|
| 1,0 | 9.000000 | 9 | =ϑ(G27) |
| 1,1 | **6.000000** | 6 | =α(G27); ≤7 ✓ |
| 2,0 | 81.000000 | 9 | =ϑ² |
| 2,1 | 53.999997 | 7.348469 | <9 ✓; =√(9·6) (chord with Θ=α) |
| 2,2 | 36.000000 | 6 | =α²; ≤7 ✓ |

**Verdict: PASS.** (i) ≤7: at θ=1 the analogue returns exactly α=6 ≤7 both at d=1
(Ψ_{1,1}=6) and d=2 (Ψ_{2,2}^{1/2}=6); the Haemers bound 7 is not violated. (ii) <9: all
nontrivial values beat ϑ=9 (roots 9 → 7.348 / 6). (iii) consistency α≤Ψ≤ϑ^d holds; no value
exceeds ϑ. Caveats: the analogue rests on our choice a=0.2 (the θ-attaining member); d≥3 not
computed (27³=19683); the values are best-found local KKT (multistart seeded with IS), not
certified global. The G27 θ=1 endpoint = α (rather than the Haemers 7) is consistent with the
mixed family being a "θ-side" family, not a Haemers-type point.

## 2. Task B — all-d affineness argument: what would suffice and what is missing

Let f(θ)=lim_{k/d→θ} (1/d)logΨ_{d,k}. Known: f(0)=logϑ; f(1)=logΘ_mix(1)≥logΘ;
f(θ) ≥ chord_Θ(θ):=(1−θ)logϑ+θlogΘ (tensor-product lower bound); f(θ)≤logϑ.
"Affine" means f(θ)=(1−θ)logϑ+θlogΘ_mix(1) (in particular Θ_mix(1)=Θ would give the chord).

**Sufficient lemma pair.**
  (L) For every fixed d, k ↦ logΨ_{d,k} is convex on k=0..d
      (equivalently the energy λ_{d,k}=1/Ψ_{d,k} is log-concave in k).
  (E) lim_d Ψ_{d,d}^{1/d} = Θ (or at least Ψ_{d,d}^{1/d}→Θ, i.e. Ψ_{d,d}=α_d).
If L holds: h_d(θ)=(1/d)logΨ_{d,θd} ≤ (1−θ)logϑ + θ(1/d)logΨ_{d,d}; deduce
f(θ)≤(1−θ)logϑ+θlogΘ using E. With the theorem lower bound f≥chord_Θ this forces
f=chord_Θ → affineness. (If E is only known as liminf/limsup, apply to subsequences.)
**What is missing: exactly a proof of L (an interpolation/Hölder inequality for the quadratic
minima) and of E (Ψ_{d,d}→α_d or a direct upper bound f(1)≤logΘ).** No proof of L attempted
beyond testing; without E even L gives only f≤chord through f(1)=logΘ_mix(1) which could exceed
logΘ.

**Numerical tests (complete tables; w4_affine_stats.py).**
- d=4 (complete, k=0..4): slopes of logΨ: k0→1 −0.04192, 1→2 −0.03910, 2→3 −0.02012,
  3→4 −0.01364 — increasing → convex. d=5 (k=0..5): −0.05120, −0.02343, −0.00767, −0.00513,
  −0.00329 — increasing → convex.
- **d=6 fails**: slopes −0.05143, −0.02344, −0.00767, −0.00513, **−0.01595, −0.08074**.
  At k=4 a convex sequence needs Ψ_{6,4}² ≤ Ψ_{6,3}Ψ_{6,5}: 1221.59²=1.492e6 > 1227.87·1202.26
  =1.476e6. At k=5: Ψ_{6,5}²=1.445e6 > Ψ_{6,4}Ψ_{6,6}=1221.59·1109=1.354e6. With our lower
  bounds (valid: any p is a lower bound on Ψ) this refutes L **unless some d=6 value is
  suboptimal**: restoring convexity at k=4 would need e.g. Ψ_{6,5}≥1215.0 (we have 1202.26,
  1.1% up) or Ψ_{6,3} higher; at k=5 need Ψ_{6,6}≥1183 (we only have 1109 from the 1109-code).
  So L is either false or our (6,5)/(6,6) are not optimal — not resolved this round.
- Endpoint E: exact small d: Ψ_{1,1}=3=α₁, Ψ_{2,2}=10=α₂, Ψ_{3,3}=33=α₃ (subset enumeration
  for d=1; local search for d=2,3). New: Ψ_{4,4}=108, Ψ_{5,5}=367, Ψ_{6,6}=1109 — exactly the
  record lower bounds for α_d from the seed codes (not proofs of equality; α₄∈[108,114]).
  So E is plausible but unproved; no upper-bound mechanism for f(1) was found.
- Updated slope/consistency: max b_obs=−0.018190 at (5,5) (vs floor −0.017890), i.e. 3e−4 from
  the floor; all values still consistent with affine (b∈[−0.017890,0]); a positive b_obs is
  impossible (Ψ≤ϑ^d). Finite-d lower bounds cannot refute affineness: they only give lower
  bounds on f; being below chord is consistency, not evidence.

**What would settle it:** (i) prove L and E (or a direct f≤chord upper bound); (ii) find a
genuine deviation: a value above the affine line at the true endpoint (not just above chord_lo).
The d=6 convexity failure is the sharpest current hint that (L), hence affineness, may be false.

## 3. Task C — card addendum: does H22-015 survive?

H22-015 (mixed Lovász–Motzkin Θ_mix(θ), mixed-kernel family with Θ(C7)≤Θ_mix(θ)≤ϑ;
Θ(C7)<ϑ ⇔ ∃θ Θ_mix(θ)<ϑ) **survives the calibration controls**:
- **G27: PASS** (this round; analogue: θ=1 endpoint = α(G27)=6≤7, all values <9; no over-kill).
- **G0: PASS** (earlier, analytic: flat uniform measure gives Ψ=ϑ^{d−k}(7/3)^k≥ϑ^d, trivial bound;
  bound requires M=0 on non-edges, i.e. exact zero conflict).
- **G1 C5: PASS** (record: Ψ_{d,k}(C5)=5^{d/2}; not re-run).
- **W32.3: n/a** (all-d upper-bound family, not a multiplicative spectral point).
- Status: remains an open all-d family / affineness question (not a spectral point; no corridor
  move). No new deviation; no promotion. Suggested ledger line: H22-015 controls complete
  (G27 pass); affineness open; L+E missing.

## 4. Files (this round)

w4_g27_inspect.py (load G27, spectrum), w4_g27_scan.py (scan a for I+aA; theta at a=0.2),
w4_g27_control.py (first pass; label bug + missed IS ⇒ not used), w4_g27_control2.py (final:
IS-enumerated seeds, d=1,2 values), w4_diag.py ((4,4),(5,5),(6,6) boundary values),
w4_affine_stats.py (convexity slopes, b_obs), w4_save_final.py → results/w4_g27_final.json.
Prior Round-3 files (w3_*.py, results/w3_best_*.json, results/w3_best_6_3.json, ROUND3_DEEP.md)
unchanged. No running jobs; no commits.
