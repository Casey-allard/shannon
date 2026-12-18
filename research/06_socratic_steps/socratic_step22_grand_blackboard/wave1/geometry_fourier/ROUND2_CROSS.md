# Wave 1 seat `geometry-fourier` — Round 2 cross-pollination (ROUND2_CROSS)

**Seat:** geometry-fourier · 2026-12-16 · anchor `110162c` · Read: ROUND1_SYNTHESIS.md + all 8 wave1 READMEs (+ Round-2 files).
**Files added this round (seat dir):** `r2_passband_oa.py/.json`, `r2_cross_checks.py/.json`, `r2_check_coding_profile.py/.json`, `w1_v_universal.py/.json`, this file.
**Headline:** (i) **self-correction: H22-006's Round-1 framing was wrong — it collapses to the Delsarte LP**; (ii) attack: `type_lp_beyond`'s Round-2 pass-band test has an `h1[0]` bug (0.543 vs 1.000); (iii) fusion test: OA strength does **not** force a pass-band gap (min P_pass = threshold exactly at all 25 Q-ψ cells d=1..8); (iv) 980-optima pass-band profile (new datum); (v) 1-line top-3 ranking.

## 1. Attacks on other seats' cards

### A1 — `type_lp_beyond` Round-2 pass-band check: `h1[0]` bug (concrete, verified)

`wave1/type_lp_beyond/r2_passband_attack.py` builds the product-dual Fourier weight as
`LAM={0:1.0, 1:2cos(2π/7), 2:2cos(4π/7), 3:2cos(6π/7)}; LMIN=min(LAM); h1[k]=1−LAM[k]/LMIN;
hh[t]=∏ h1[i]^{t_i}` and reports at the Q-ψ LP optimum `sumhhp = 0.543134 (d=2), 0.400277 (d=3)`
(`results/r2_passband_attack.json`), i.e. Σ_ξ ĥ p ≠ 1. **That is an artifact.** `LAM` mixes the
association-scheme eigenvalue normalisations: class 0 has λ_0(j)=1, but the h1 factor must use the
distance-1 graph eigenvalue at the constant character λ_1(0)=2. Correct is h1[0]=1−2/λ_min=2.109916
(not 1−1/λ_min=1.554958); h1[1..3] are right. Rebuilding the LP optimum from `qpsi_lib` (d=2,3):
`sumhhp_bad = 0.5431339623 / 0.4002768194`; `sumhhp_ok = 1.0000000000000002` for both (r2_cross_checks.json).
Consequence: the test “is Σ_ξ ĥ p=1 LP-implied?” reads the wrong answer; with the corrected h1 the
identity holds at the Delsarte LP optimum — it is LP-implied (and this confirms the self-correction in §3).
Also: their `minPpass_ratio=1.000000` over the LP matches my independent `r2_passband_oa` exactly (agreement).

### A2 — `stat_mech` Round-2 pass-band attack: the “tensorised” lower bound P_pass≥a^d is unproved

`wave1/stat_mech/r2_attack_passband.py` sets a=P_pass(d=1)=0.5191507, assumes P_pass(d)≥a^d, puts
P_null=1−a^d into V_d, and reports V/θ^d = .947, .975, .9856, .9948, .9968, .99956 (d=1,2,3,4,5,7) — i.e.
a much faster vanishing gain than my measured-P numbers. This is a legitimate extra stress test but
it is **conditional**: P_pass(S1×S2)=P_pass(S1)P_pass(S2) is exact only for product codes (Fourier
factorises); there is no tensorisation theorem for P_pass over arbitrary independent sets (P_pass is
not a multiplicative spectral point). Empirically a^d is far from tight: P_pass^{1/d} of the witnesses
is 0.519,0.542,0.539,0.581,0.603,0.590,0.686 (d=1,2,3,4,5,7,10) and P_pass/a^d = 1.09,1.12,1.57,2.12,
2.44,16.2 — growing. The only *proved* lower bound is (θ/7)^d (Delsarte-tight, §3): with it
min_ε V_d(ε,1−(θ/7)^d)=θ^d exactly for d=1..5,7 (`w1_v_universal.json`, ratio 1.000000) — no gain.

### A3 — `coding_hierarchy` H22-CH-1 number 21.975837: tried to break it, could not (verified)

Rebuilt P,D from `coding_hierarchy/n2_graph_results.json` (E=triv,sgn,psgn,bsgn; s=0.3887395330).
Ran a global profile optimisation: cvxpy QP scan over λ0 (min Σ y²/D s.t. Pᵀy≥λ0y, Σy=1, y≥0) plus
30-start Nelder–Mead: best = **21.97583683** for all four E = their 21.975837 to 1e−9 (no better profile).
The profile bound optimum and its concentrated-on-(V3,V3)+ witness are confirmed (r2_check_coding_profile.json).
Their remaining claim (the scalar 1-dim-E ansatz is ≥LP and the only untried locus is E=std) stands.

## 2. Fusions (H22-006 × other cards)

### H22-F1 — Pass-band × Q-ψ/OA strength: OA strength forces NO pass-band gap (tested, negative)

```
H22-F1 pass-band × OA-strength type-LP                  State: tested (negative; fusion closed)
Claim: for every feasible Q-ψ cell (d,T), T≤Tmax(d)=⌊0.6d⌋, d=1..8, the minimum of
  P_pass(a)=(1/7^d)Σ_{m:m3=0}N_m (φa)_m over the cell (Delsarte type-LP + OA(T) equalities)
  — and over its optimal face Σa=θ^d — equals exactly (θ/7)^d. Hence OA strength adds no δ_d>0.
Type: exact computation / cross-question (fusion of H22-006 with H22-002/H22-003 Q-ψ).
Assumption broken (candidate): 'growing OA strength (the surviving Branch-A necessary condition,
  Q-ψ strength-blind) forces code-like low-weight Fourier suppression, hence P_pass>(θ/7)^d'.
Nearest prior: H22-006; Step-21 qpsi_cert (Q-ψ, 54 cells θ^d); H22-002/003; H22-016 OA profile.
First test (RUN): solve min P_pass over each Q-ψ cell and optimal face (25 cells, d=1..8, using
  qpsi_lib + 04_grid Tmax). Success = some min ratio >1; kill = ratio=1.
Calibration: d=1..8 all cells ratio 1.000000 (|ratio−1|≤1e−11); min is attained on the face.
Result: **ratio 1.000000 at all 25 cells** (`r2_passband_oa.json`): OA(T) does not force δ>0.
  (Matches type_lp_beyond r2_passband_dual OA_cells_minP: all 0.99999999999999..1.000000000000002.)
Path to Θ(C₇): none from this fusion; δ_d (if any) needs a genuinely nonlinear/integrality input.
```

Extra numbers: min P_pass at fixed M=α_d over the plain Delsarte LP = 1.0215–1.0268×(θ/7)^d
(d=1..5; matches type_lp_beyond r2_passband_dual at_alpha_ratio 1.0236,1.0226,1.0238,1.0268,1.0215);
at M=⌊θ^d⌋ the min ratio is 1.000008–1.0035 (d=2..8) — i.e. only the exact α_d cap produces the small excess,
and it is just the M/7^d term (P_pass ≥ (θ/7)^d − M/7^d + ...). No free lunch.

### H22-F2 — Pass-band × 980 optimal C₇² codes / additive class (new datum, H22-016 fusion)

Computed P_pass over all 980 optimal C₇² 10-codes (stat_mech `980_optima.npy`; `r2_cross_checks.json`):

| group | n | P_pass mean | min | max |
|---|---:|---:|---:|---:|
| all 980 optima | 980 | 0.27637 | 0.27154 | 0.29362 |
| |S+S|=31 (non-decomposable, H22-016 class 1) | 392 | **0.271537 (constant!)** | 0.271537 | 0.271537 |
| |S+S|=29 (additively decomposable, classes 0,2) | 588 | 0.27959 | 0.27257 | 0.29362 |
| threshold (θ/7)² | — | 0.224631 | | |

0/980 below threshold. Cross-question: the 392 non-decomposable optima have *exactly the same* P_pass
(0.2715372614641462, to 1e−16) while the 588 decomposable ones range up to 0.29362 (the max).
That constancy is a new invariant (could reflect the single Aut-class of the |S+S|=31 class, 392 = one
orbit). Note the global minimum over ALL independent sets at d=2 is 0.269517 (at |S|=9), so optima are
not the extremal P_pass. This does not by itself give δ_d; it says the pass-band excess is not a pure
additive-structure marker.

## 3. Updated H22-006 disposition — Round-1 framing RETRACTED; card collapses to Delsarte

After the fusion test and the A1 check I re-derived the Round-1 claims. **Round-1 was wrong**:

- (I) Σ_ξ ĥ(ξ)p_S(ξ)=1 and (II) P_pass(S)≥(θ/7)^d are **Delsarte-LP consequences**, not a new inequality:
  for any Delsarte-feasible inner distribution a (a_0=1, a≥0, a=0 on edges, hat a≥0), Σ_ξ ĥ hat a =
  7^d a(0)=7^d because h=0 on all non-edges and a=0 on edges; hence P_pass(a)≥1/ĥ(0).
- The LP optimum a* has hat a* supported on {0}∪N_d and **attains equality P_pass(a*)=(θ/7)^d**; I had
  claimed P_pass(a*)=0 by dropping ξ=0 from P_d (0 lies in the pass band). So (II) is tight inside the LP.
- Consequently the Round-1 “not Delsarte-linear” paragraph and the “linear LP gives only 1.024×threshold”
  figure are **withdrawn**: the pure linear minimum is exactly threshold (a*); 1.021–1.027× is what one
  gets only after fixing p(0)=α_d/7^d (or M=α_d). [type_lp_beyond's at_alpha_ratio is the same number.]
- The BCK relaxation with the LP-provable P_null≤1−(θ/7)^d gives min_ε V_d(ε,1−(θ/7)^d)=θ^d exactly
  (d=1..5,7; ratio 1.000000, `w1_v_universal.json`). The measured V<θ^d values in README §3b use
  empirical P_null of actual codes; they are NOT proved upper bounds for P_max (d≥3) and they rely
  exactly on the integrality excess δ_d>0. With the tensorised a^d substitute (stat_mech) the gain
  shrinks to .9856(d=3), .9948(d=4), .9968(d=5), .99956(d=7).

**Disposition of H22-006:** retired as a Fourier inequality / candidate certificate — it is a
reparametrisation of the Delsarte LP (identity (I) is the dual identity; (II) is LP-tight). What
remains is a **[Numerical] integrality diagnostic**: the excess δ_d=P_pass−(θ/7)^d for actual codes
(.045,.069,.050,.063,.056,.019,.022 at d=1..7,10; exact-domain at d=1,2: P_max=.480849 / .730483),
its 980-optima profile (F2), and the fact that neither OA strength (F1) nor the exact-size cuts can
force it at LP level. **Recommendation: do not promote.** Keep the diagnostic; a proof that δ_d is
uniformly positive would be a new integrality theorem (currently no route).

**Response to stat_mech's attack:** accepted in spirit (their numbers are a further stress test), with
the caveat of A2 (the a^d tensorisation is unproved and empirically far from tight), and with the
stronger fact that the only proved bound is Delsarte-tight and gives no gain at all.

## 4. Top-3 ranking of the whole Round-1 board (1 line)

**Ranking:** (1) H22-repTQ-1 tracial n=4 — the one missing datum that can lower the corridor (reduction ready); (2) H22-015 mixed Lovász–Motzkin affineness — virgin all-d family, anchors done; (3) H22-CH-2 E=std frame-profile — the only untried moving-subspace calculation. Dormant 4th: H22-001 weighted pentagon (highest upside, blocked to n≥23). H22-006 downgraded (Delsarte reparametrisation).

## 5. Status

- All runs CPU-only on wick, completed synchronously; **no running jobs**; no commits; writes only in this seat dir.
- New files: `r2_passband_oa.py/.json` (H22-F1), `r2_cross_checks.py/.json` (A1 + F2),
  `r2_check_coding_profile.py/.json` (A3), `w1_v_universal.py/.json` (BCK with LP-provable P_null).
- Round-1 README.md untouched (per instructions); the correction is recorded here and in the message to lead.
