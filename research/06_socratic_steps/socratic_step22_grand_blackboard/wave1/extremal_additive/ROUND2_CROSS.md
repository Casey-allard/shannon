# Step 22 — Round 2 cross-pollination: seat `extremal-additive` (task-21)

**Date:** 2026-12-16 · **Anchor:** Round-1 anchor `110162c`; current wick HEAD `ddfe10f` (lead Round-1 commit) · **Seat:** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/`
**Read:** `ROUND1_SYNTHESIS.md`, the other 7 Wave-1 `README.md` files (all 8 incl. own), ledgers. Only this seat dir written; no commits; no running jobs.
**Tags:** [Proved] / [Numerical] / [Idea] / [Refuted]. All new scripts/results: `r2_*` in this dir.

## 0. One-screen

- **Best attack (A1): H22-006's 'not Delsarte-linear' claim is false.** The pass-band bound P_pass ≥ (θ/7)^d
  is a consequence of the Delsarte/Q-ψ type-LP itself: its optimum has P_pass = (θ/7)^d exactly (not 0),
  and min P_pass over the whole type-LP feasible set is exactly (θ/7)^d for d=1..4. Their '1.021–1.027×'
  linear-LP number comes from a strictly weaker LP. H22-006 should be demoted to 'LP-tight + integrality gap'.
- **Best fusion (F1): pass-band × OA strength/type-LP is negative.** With OA strength T imposed in the
  Q-ψ type-LP, min P_pass/(θ/7)^d = 1.000000 at every cell d=2..5, T=0..Tmax(d): OA strength does NOT raise
  the pass-band floor. (The only residual H22-006 content is the strict excess for *actual* codes.)
- **Additive-decomposable 588 → construction: does not lift.** The 33/108/367 witnesses have no S=A+B
  (exhaustive: |A|≤5 at d=3; |A|≤3 at d=4,5); the three Aut(d=2) classes have *identical* OA chi² (2.4; 39.0) and
  only differ in additive invariants; P_pass–E₊ correlation is inconsistent (positive d=2–4, negative d=5).
  Downgrade the 588 finding to a d=2 finite curiosity.
- **Own cards unchanged:** H22-016, H22-018 stay tested/refuted (no Round-2 rescue).
- **Top-3 ranking (whole Round-1 board, after this attack):** 1. H22-repTQ-1 (tracial n=4);
  2. H22-CH-2 (E=std frame-profile at C7²); 3. H22-001 (weighted-pentagon fixed-type gap). Runner-up: H22-015.

## 1. Attacks

### A1 (major) — H22-006: the pass-band inequality is Delsarte-LP-implied; the LP optimum has P_pass = (θ/7)^d, not 0

*Target:* `geometry_fourier/README.md` §1 ('Why this is not Delsarte-linear'), §0, and `w1_passband_linear_lp.py`.
The README says: 'The Delsarte LP optimum is θ^d and (complementary slackness) its optimal inner distribution
a* has Fourier support in N_d, i.e. P_pass(a*)=0. Hence no Delsarte/LP dual can imply (II)'; and cites
'the linear relaxation gives only 1.021–1.027×(θ/7)^d' as proof that (II) is genuinely nonlinear/integrality.

**Check (same LP as Q-ψ, `qpsi_lib.build_K/edge_mask`, T=0: a_i0=1, a_edge=0, a≥0, φa≥0 for m≠i0):**

| d | LP max M | P_pass(a*) | (θ/7)^d | min P_pass over LP feasible | ratio |
|---:|---:|---:|---:|---:|---:|
| 1 | 3.317667 | 0.473952 | 0.473952 | 0.473952 | 1.000000 |
| 2 | 11.006916 | 0.224631 | 0.224631 | 0.224631 | 1.000000 |
| 3 | 36.517283 | 0.106464 | 0.106464 | 0.106464 | 1.000000 |
| 4 | 121.152193 | 0.050459 | 0.050459 | 0.050459 | 1.000000 |

- `P_pass(a*) = (θ/7)^d` exactly at the LP optimum (all d=1..4): the zero frequency is in the pass band and
  carries p(0) = M/7^d = (θ/7)^d; complementary slackness only kills the *nonzero* pass-band frequencies.
  E.g. d=1: a_opt = [0.713792, 1.603875, 0, 1] (types (0,0,0,1),(0,0,1,0),(0,1,0,0),(1,0,0,0)),
  X = 1.841166 at the ±3 shell, 3.317667 at m=0, 0 elsewhere ⇒ P_pass = 3.317667/7 = 0.473952.
  d=2: X nonzero only at m=0 (11.006916) and at 3 types with a ±3 coordinate + one type (0,0,1,1)=2.4493.
- **min P_pass over the entire Delsarte-LP feasible set = (θ/7)^d exactly** (d=1..4; LP optimum attained).
  So (II) is a Farkas consequence of the LP constraints, not a nonlinear/integrality statement.
- **Analytic reason (one line):** identity (I) is the Fourier form of the dual certificate h = h₁^{⊗d}
  (h₁(0)=1, h₁(±1)=c, h₁(±2)=h₁(±3)=0). Every LP-feasible a has a_i0=1 and a_edge=0, hence
  Σ_t h_t a_t = 1 = Σ_m ĥ_m p_m by Parseval; with ĥ_m ≤ ĥ(0) on the pass band this IS (II).
  It does not use 0/1 integrality at all.
- Their `w1_passband_linear_lp.py` minimises P_pass over a *weaker* LP: p≥0, Σp=1, Σĥp=1, p(0)=ρ(θ/7)^d
  with ρ=α_d/θ^d∈[0.89,0.91]; it drops a≥0-consistency, a_edge=0 and φa≥0 (and fixes p(0) at an actual-code
  value, whereas the LP optimum has p(0)=threshold, ρ=1). Replacing it by the real Delsarte LP gives ratio 1.000.
- Also wrong: 'equality requires p_S=δ₀, i.e. S=G'. Equality needs only M=θ^d (p supported on {0}∪null cone);
  their own C5 gate attains equality at d=2 (P_null=0.8=1−(θ/5)²). For C7 equality is excluded only because
  θ^d is not an integer (numerically θ^d ∉ N for d≤10).

**Consequence.** H22-006's 'assumption escape' is gone: (I)/(II) are a Delsarte LP consequence, tight at the
LP optimum. What remains is only the *strict* inequality P_pass > (θ/7)^d for actual codes (a nonlinearity/
integrality gap), and the BCK relaxation built on it. Recommend: demote H22-006 from 'survived-first-test' to
'LP-tight + integrality gap' ([Idea]); its δ_d question is unchanged but no longer 'not Delsarte-linear'.
Files: `r2_attack_passband.py`, `r2_attack_passband_result.json`.

### A2 — H22-006: the BCK '<θ^d for every n' statement is only certified at d≤2 (and a d=3 search)

*Target:* `geometry_fourier/README.md` §0 ('the signed (BCK) dual ... turns it into a bound <θ^d for every n'),
§3b/§3c. V_d(ε,P)=7^d(1+εP)/M(ε) is increasing in P and valid only for sets whose P_null(S)=P. Therefore an
all-set bound <θ^d needs P_max < 1−(θ/7)^d. That is proved only at d=1 (exhaustive 29 sets) and d=2
(exhaustive 1,796,859 sets: P_max=0.730483 < threshold 0.775369); d=3 is a local-search number (0.855069 <
0.893536, no exhaustive proof); d≥4 they plug the witness's P_null (P_max unknown). So the 'for every n'
claim needs the missing P_max bound; their own d=2 max-by-size sequence (0.7286,0.7305,0.7285 at k=8..10)
sits only 0.045 below threshold.

### A3 — rep_tracial_quantum: the Aitken 'threshold 3.3126' is not a bound; n=3 was not re-verified

*Target:* `rep_tracial_quantum/README.md` H22-repTQ-1 ('Success: root_4 < 3.3126 (Aitken line)'), §3.
The seat recomputed n=1,2 (10.30136962) but takes n=3=35.24365683 from Stage 29 without re-solving; the
n=2 correction (4×10⁻⁶ relative) already moved Aitken 3.312577→3.312586. Aitken extrapolation from 3 points
is not a bound: a sequence r_n↗ϑ with 1/log n approach fits n=1..3 and gives r_4>3.3126 while L_NC=ϑ.
Use 'root_4 < ϑ and certified upper bound for L_NC < ϑ' instead of the Aitken threshold; quote
L_NC∈[3.278639,3.317667] as limsup. No error found in the SDP values themselves.

**Other cross-checks (numbers reproduced, no error found).** geometry_fourier witness P_pass values match
ours (d=2: 0.293624; d=3: 0.156259; d=4: 0.113619; d=5: 0.080021). type_lp_beyond idempotence-CS witness
ratios =1 at m=0 and ≥1 elsewhere (reproduced min 1.0000 for all four witnesses). wildcard_translator
14-clique cover verified: covers all 49 vertices, all blocks are K4-cliques, rank(BBᵀ)=14; C5² cover 8. The
wildcard H(C7)=4 block matrix is a valid fitting matrix. stat_mech chirality 384/980 c=0 and 4
negation-invariant reproduced exactly from our 980 enumeration.

## 2. Fusions

### F1 — pass-band × OA strength / Q-ψ type-LP (H22-006 × H22-002/003 × Q-ψ)   [tested, negative]

```
Claim: imposing OA strength T (φ_m(a)=0 for all wt(m)≤T) in the Delsarte type-LP raises the minimum
  pass-band mass strictly above (θ/7)^d, i.e. min_{a∈Q-ψ(d,T)} P_pass(a) > (θ/7)^d. If true, OA-strength
  would supply the uniform excess δ_d H22-006 needs.
Type: structural lemma / exact LP (cross-question).
Assumption broken: 'OA-strength / nonlinear marginal conditions add pass-band leakage beyond the Delsarte LP'.
Nearest prior: H22-006 (geometry_fourier §1–3); Q-ψ strength-blind d≤12 (STEP21_SYNTHESIS §1.1); H22-002/003.
Why not sealed: never posed; type-LP + pass-band functionals were not combined.
First test: for each Q-ψ cell (d,T), d=2..5, T=0..Tmax(d) (Tmax=1,1,2,3): solve min P_pass over the optimal
  face (a_i0=1, a_edge=0, a≥0, φa≥0, φ_m(a)=0 for wt(m)≤T, Σa=θ^d).
Calibration: q=7 only (C5 analog not run); W32.3 n/a; no inequality asserted for actual codes (LP statement).
Result: min P_pass/(θ/7)^d = 1.000000 at EVERY cell: d=2 T=0,1; d=3 T=0,1; d=4 T=0,1,2; d=5 T=0,1,2,3.
  OA strength does not raise the pass-band floor. Negative.
```

After A1 this is unsurprising: the same dual-certificate identity gives P_pass ≥ (θ/7)^d at every T optimum.
Files: `r2_oa_passband.py`, `r2_oa_passband_result.json`.

### F2 — additive-decomposable 588 → construction, OA profile, pass-band (H22-016 × H22-017/H22-022 × H22-006)   [tested, negative]

Cross-question: does the d=2 additive-decomposable class lift to d≥3 (some 33/108/367 optimum = A+B), or
show up in an OA/pass-band statistic? Tested four ways:

| class | codes | \|S+S\| | \|S·S\| | E₊ | P_pass | chi1 | chi2 | decomposable |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 0 | 392 | 29 | 35 | 470 | 0.272567 | 2.4 | 39.0 | yes |
| 1 | 392 | 31 | 35 | 454 | 0.271537 | 2.4 | 39.0 | no |
| 2 | 196 | 29 | 31 | 494 | 0.293624 | 2.4 | 39.0 | yes |

(P_pass threshold at d=2 = 0.224631; chi1/chi2 are t=1,t=2 projection chi² = 2.4 / 39.0, null≈1 per cell.)

(a) **Construction lift: NO (exhaustive via overlap prefilter).** Exact witnesses: d=3 (33): no S=A+B
    for 2≤|A|≤5; d=4 (108): none for 2≤|A|≤3; d=5 (367): none for 2≤|A|≤3. Method: necessary overlap
    filter |S∩(S−d)|≥⌈k/r⌉ then maximal candidate M=∩(S−d), all translation-normalised A; details in
    r2_decomp_exhaustive_corrected.json. (d=2 example: S=B∪(B+(1,2)), |B|=6, two translates of a 6-set.)
(b) **OA profile: blind to the split.** All three Aut classes have identical t≤2 chi² (2.4, 39.0; exact OA
    strength 0 for all since 7∤10). OA statistics cannot distinguish the 3 classes.
(c) **Pass-band vs additive energy: no consistent correlation.** d=2: E₊ 494→P_pass .2936, 470→.2726,
    454→.2715 (positive); d=3 alternate witnesses: 8573→.156259, 9241→.163906 (positive); d=4: 257460→.113619,
    259104→.115502 (positive); d=5: 6745647→.080021, 6696983→.080301, 6627039→.080601 (negative: lower E₊,
    higher P_pass). No monotone law; the d=5 differences are tiny (≤0.3%).
(d) **Conclusion.** The 588-decomposable class is a d=2 finite curiosity, not a construction principle and
    not visible to OA or pass-band statistics. It is a finer invariant than OA only because it is additive.

Files: `r2_fusion_tests.py/.json`, `r2_class_passband.json`, `r2_passband_energy_corr.py/.json`,
`r2_decomp33_r45.py`, `r2_decomp_notes.json`.

## 3. Updated own card / disposition, and highest-value follow-up

- **H22-016 (sum–product) — unchanged: tested, no route.** Round-2 additions: the additive-decomposable
  structure does not lift (F2a), OA is blind to it (F2b), pass-band leakage is not a function of additive
  energy (F2c). No new bound; keep [Numerical] structural datum only.
- **H22-018 (Stepanov–Bombieri) — unchanged: refuted as a finite-field import.** No Round-2 rescue.
- **Cross-card correction:** H22-006 should be re-tagged: the pass-band inequality is Delsarte-LP-tight
  (A1); only the actual-code excess δ_d=P_pass−(θ/7)^d is non-LP. H22-006's other numbers (P_max d=1,2;
  G27; C5 slopes; witness table) reproduce.
- **Highest-value next step after Round 2 (my vote):** realise the tracial n=4 datum (H22-repTQ-1; the
  B4/Wedderburn reduction is ready and the whole corridor hinges on L_NC<ϑ) and the E=std frame-profile
  certificate at C7² (H22-CH-2). H22-006 as re-tagged is an integrality-gap question only, and F1 shows
  the type-LP/OA route at its LP level is closed. H22-016/018 are dead as routes.

**One-line top-3 ranking:** 1. H22-repTQ-1 (tracial n=4) · 2. H22-CH-2 (E=std frame-profile at C7²) ·
3. H22-001 (weighted-pentagon fixed-type gap); runner-up H22-015 (mixed-LM affineness).

## 4. Files added this round (seat dir; no commits)

| file | content |
|---|---|
| `r2_attack_passband.py/.json` | A1: Delsarte LP optimum has P_pass=(θ/7)^d; min over LP feasible = threshold (d=1..4) |
| `r2_oa_passband.py/.json` | F1: OA strength T does not raise the pass-band floor (d=2..5, all T) |
| `r2_fusion_tests.py/.json` | F2a,b: d=3–5 decomposability + d=2 class invariants |
| `r2_class_passband.json` | corrected per-class P_pass/chi² table |
| `r2_passband_energy_corr.py/.json` | F2c: alternate 33/108/367 witnesses, E₊ vs P_pass |
| `r2_decomp_exhaustive_corrected.py/.json`, `r2_decomp_notes.json` | exhaustive abs(A)=2..5 (d=3), abs(A)≤3 (d=4,5) decomp tests; summary |
