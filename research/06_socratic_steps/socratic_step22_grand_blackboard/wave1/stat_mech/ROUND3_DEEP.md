# Step 22 — Round 3 deep dive (seat `stat_mech`): H22-023 7-loop holonomy profile

**Seat:** stat_mech · 2026-12-16 · anchor `110162c` · CPU only, ≤8 threads.
**Files (this dir):** `r3_holo_d2_all.py`, `r3_holo_345.py`, `r3_holo_d2_test.py`, `r3_holo_d2_inspect.py`,
`r3_holo_mixture.py`, `r3_holo_mixture_randavg.py`, `r3_holo_gamma_qubo.py`, `r3_mask_diag.py`, `r3_sink_dbg.py`,
`r3_p21_ineq.py`, `r3_p21_corollaries.py`, `r3_p21_table2.py`, `r3_summary.py`; results
`r3_holonomy_profile.json`, `r3_holonomy_profile_345.json`, `r3_holonomy_mixture_randavg.json`,
`r3_holonomy_gamma_qubo.json`, `r3_holonomy_summary.json`. No running jobs (a slow QUBO script was killed and
replaced by a vectorised one). No commits; writes only here.

## 0. TL;DR

- The Stage-27 P2.1–P2.3 objects **can** be reconstructed from the record (`stage27.../round3_blueprint/`,
  `stage26_theta_c7/dual/cycle3_box_gluing/SLACK_HOLONOMY.md`, `.../cycle3_gluing_census/ROUTING_ENERGY.md`,
  Stage-41 `m3_probe3_domino_holonomy_audit.py`), **but one definitional choice is not canonical**: the
  'inclusion-maximal independent set extension' Y_r of U_r (see §1C). Γ_n is therefore only defined once a
  convention is fixed (we use the greedy lexicographic extension of `check_slack_holonomy.py`).
- **Holonomy profile computed.** Exact for d=2 and d=3: **Γ₁ = 1/3 = d₁** (all 980 C₇² optima × 2 axes;
  unique 3-cycle loop) and **Γ₂ = 0.4 = d₂** (33-code, all 3 axes; a legal loop with 4 = 7a−2M odd cycles,
  so the P2.1 bound is SATURATED). Lower bounds for the champions: d=4 (108-code, a=33) Γ₃ ≥ 0.34005
  (spectral LB of a random-averaged legal-matching kernel), best single loop 0.2727; d=5 (367-code,
  a=108) Γ₄ ≥ 0.14125, best single loop 0.0926. Trivial upper bounds: Γ₃ ≤ d₃ = 0.45455, Γ₄ ≤ d₄ = 0.20370.
- **No violation of the Stage-27 inequality.** For N=1..5 the amortised quantity
  Q_N = (1/N)Σ_{n<N}Γ_n + (2ϑ/98)Var_N(d) is 1.000, 0.674, 0.584, 0.523, 0.448 (using Γ lower bounds),
  still above 7−2ϑ = 0.3646656. This is NOT a violation: P2.1 implies only a **limsup** bound
  (limsup_N Q_N ≤ 0.3647 if Θ=ϑ), so finite-N values (dominated by d₀=1) are unconstrained. The sequence
  is decreasing; no data-based case for a limsup violation. Also verified the proved finite-N inequality
  (1/N)log α_N ≤ log((7−d̄_N)/2) − Var_N(d)/98 for N=1..8 with the record α's (margins ≈ −1.5e−4).
- So the holonomy route is **not refuted and not advanced**: Γ saturates d at n=1,2 and reaches ~0.75 d₃ /
  ~0.69 d₄ at the champions with our atlases. Quantitatively it leaves the same task as before: prove an
  amortised lower bound on Γ_n (or λ_min) of the right size; no new constraint on Θ follows.

## 1. Exact Stage-27 definitions, as reconstructed (with the gaps)

### 1A. The definitions (verbatim sources)

From `PROGRAM2_DOMINO_HOLONOMY_AND_PROGRAM4_G1.md` §1.2/§1.3 (Thm P2.1–P2.3):
for an exact maximiser I_{n+1} ⊆ C₇^{⊠(n+1)} (|I_{n+1}|=α_{n+1}), each axis j, each r∈ℤ₇:
- raw suffix section C_r^{(j)} = {x_{-j} : (x_j=r, x_{-j}) ∈ I_{n+1}}; U_r^{(j)} = C_r ⊔ C_{r+1} (independent);
  slack e_r = α_n − |U_r|, with Σ_r e_r = 7α_n − 2α_{n+1} = d_n α_n;
- extend U_r to an inclusion-maximal independent set Y_r^{(j)} ⊂ C₇^{⊠n}, pad with b_r=α_n−|Y_r| dummies to a=α_n;
- legal bijection f_r: Y_r → Y_{r+1}: fixes every shared real vertex; real→real only between confusable pairs
  (allowing equality); dummy assignments unrestricted;
- ℒ_n^{(j)} = all legal 7-loop holonomies P = f₆∘⋯∘f₀ on the a labels; K ∈ conv(ℒ_n^{(j)});
  Γ(K) = min_{σ∈{±1}^a} [1/2 + (1/(2a))σᵀKσ] ≥ (1+λ_min(K_sym))/2;
  Γ_n^{(j)} = max_{K∈conv(ℒ)} Γ(K), Γ_n = max_j Γ_n^{(j)};
- d_n = 7−2α_{n+1}/α_n; Thm P2.1: for every N≥1,
  (1/N)log α_N = (1/N)Σ_{n<N} log r_n ≤ log((7−d̄_N)/2) − Var_N(d)/98, d_n ≥ Γ_n ≥ (1+λ_min(K_n,sym))/2;
  hence if Θ=ϑ: limsup_N [ (1/N)Σ_{n<N} Γ_n + (2ϑ/98)Var_N(d) ] ≤ 7−2ϑ = 0.3646655852, and
  liminf_N (1/N)Σ λ_min(K_n,sym) ≤ 13−4ϑ = −0.2706688296 for every choice of legal mixtures.

### 1B. Immediate consequences used in the test

- Γ(P) for a single permutation P is exactly (#odd cycles of P)/a (the 1/2 + (1/2a)σᵀPσ min); this is the
  `ROUTING_ENERGY` / `SLACK_HOLONOMY` odd-cycle certificate (≤ D = 7a−2M = d_n a).
- Γ is concave in K, so max_K min_σ = min_σ max_K over conv(ℒ) (finite minimax).
- For fixed K, any σ gives an upper bound 1/2+(1/(2a))σᵀKσ; the spectral bound (1+λ_min(K_sym))/2 is a lower bound.

### 1C. What is NOT uniquely specified (must be reported)

1. **Maximal-extension choice.** The blueprint says 'extend each U_r to an inclusion-maximal independent set'
   but not which. Different extensions give different Y_r (hence different legal masks and different Γ).
   `check_slack_holonomy.py` uses a greedy extension in lexicographic universe order; we used the same.
   **Stage-41 `m3_probe3_domino_holonomy_audit.py` did NOT extend at all** — it used raw U_r + dummy slots
   ('slots 0..|U_r|−1 real, rest dummy'). Its 'spec_lb' numbers (d4: 0.3370, d5: 0.1467 with a₄=108) are for
   that other atlas and are not directly the blueprint's Γ_n. (They are close to ours, §2.)
2. ℒ_n^{(j)} includes all legal 7-loops for the chosen bags; Γ_n is a max over conv(ℒ), not the value of one
   Sinkhorn/random mixture. Stage-41 only evaluated one mixture per axis (spectral LB), not the max.
3. 'Exact maximisers' are known only for n+1 ≤ 3 (α₁=3, α₂=10, α₃=33 exact). α₄∈[108,114], α₅∈[367,399]
   (Lean); the 108/367 codes are record champions, not proven maximisers. Hence d₃, d₄ (which use α₄, α₅)
   and the Γ₃, Γ₄ values are conditional on the record values (a=α₃=33 and a=α₄=108 were used for the
   d=4 and d=5 atlases, so the d=5 atlas presumes α₄=108).

## 2. The holonomy profile (computed)

All bags: greedy lexicographic maximal extension of U_r, pad to a; legal masks as in §1A; σ_dom for the dom
cochain: −1 on C_r, +1 on C_{r+1}, +1 on the rest. a=α_{d−1}.

| d (code, M, a) | axis bags | best #odd / D | single-loop Γ | mixture LB (spec) | mixture UB (σ, our K) | d_n |
|---|---|---:|---:|---:|---:|---:|
| 2 (980 optima, 10, 3) | all 3 (1960 (code,axis) cases) | 1/1 | **1/3 = 0.333333** | exact | — | 0.333333 |
| 3 (33-code, 33, 10) | [9,9,10,9,10,10,9] etc (3 axes) | 4/4 each | **0.4** | exact | — | 0.4 |
| 4 (108-code, 108, 33) | [31,31,31,30,31,31,31] (ax0), others 30–31 | 7,7,7,9 /15 | 0.2121,0.2121,0.2121,0.2727 | **0.34005** (ax0) | 0.36467 | 0.454545 |
| 5 (367-code, 367, 108) | [107,105,106,107,105,101,105] (ax0), others 101–107 | 6,6,10,4,6 /22 | 0.0556,.0556,.0926,.0370,.0556 | **0.14125** (ax3) | 0.18492 | 0.203704 |

- **d=2 (exact, all 980 optima):** after the extension every bag has size 3=a; there is exactly ONE legal
  7-loop per (code,axis) (a 3-cycle, odd=1), so Γ = 1/3 exactly for all 1960 cases. The P2.1 inequality is
  TIGHT: Γ₁ = d₁ = 1/3 — no loss is discarded at n=1.
- **d=3 (Lean witness33, all 3 axes):** random legal-loop search (3000 trials/axis) found 4 odd cycles for
  EVERY axis (D=4=7a−2M): Γ₂ = 4/10 = 0.4 = d₂ exactly (also confirms `check_slack_holonomy.py`'s axis-0
  (1,1,1,7) certificate). So the P2.1 bound is TIGHT again at n=2. (Stage-41's Sinkhorn mixture for the raw
  atlas got only 0.2279.)
- **d=4 (108-champion, a=33): D=15, d₃=0.45455.** Best single legal loop: 9 odd (axis 3; cycle lengths
  [1,1,1,1,3,3,3,3,8,9]) → Γ≥0.2727. Best mixture found: average of 200 random legal bijections per layer
  (K = S₀⋯S₆ ∈ conv(ℒ)), λ_min(K_sym) gives spec LB **0.34005** (axis 0); the QUBO local-search value of
  min_σ σᵀKσ for that K gives the matching upper bound 0.36467. So for our atlas Γ₃ ∈ [0.340, 0.365] (≤ d₃).
- **d=5 (367-champion, a=108): D=22, d₄=0.20370.** Best single loop 10 odd (axis 2) → 0.0926; random-avg
  mixture (R=60) spec LB **0.14125** (axis 3), QUBO UB 0.18492; so Γ₄ ∈ [0.141, 0.185] (≤ d₄).
  (Stage-41 raw atlas: spec 0.1467, dom 0.1909–0.1924; ours: spec 0.1413, dom/σ 0.185.)
  Note: Sinkhorn scaling does NOT converge on the extended masks (no total support; error stalls ~0.6);
  random-averaged matchings are used instead (`r3_holo_mixture_randavg.py`).

## 3. Testing the Stage-27 inequality

### 3A. What 'violation' can mean

The proved finite-N statement is the P2.1 inequality (1/N)logα_N ≤ log((7−d̄_N)/2) − Var_N(d)/98;
the Γ/λ_min inequalities are its **limsup** consequences. Therefore NO value of Q_N at a finite N can
disprove Θ=ϑ: a 'violation' must be a limsup violation (infinitely many N, or an asymptotic average > 0.3647).
With exact maximisers only known up to n=3 (champions 4,5 conditional), the honest test is: compute Q_N for
N≤5 and check whether it is consistent with a limsup ≤0.3647 (it is) and whether the proved finite-N
inequality actually holds on the record sequence (it does).

### 3B. Numbers (Γ from §2 lower bounds; d from record α = [1,3,10,33,108,367])

| N | mean Γ (LB) | Var_N(d) | (2ϑ/98)Var | Q_N | Q_N with Γ≤d_n | 7−2ϑ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.00000 | 0.000000 | 0 | 1.00000 | 1.00000 | 0.36467 |
| 2 | 0.66667 | 0.111111 | 0.007523 | 0.67419 | 0.67419 | 0.36467 |
| 3 | 0.57778 | 0.089877 | 0.006086 | 0.58386 | 0.58386 | 0.36467 |
| 4 | 0.51835 | 0.070255 | 0.004757 | 0.52310 | 0.55173 | 0.36467 |
| 5 | 0.44293 | 0.075057 | 0.005082 | 0.44801 | 0.48340 | 0.36467 |

Q_N = (1/N)Σ_{n<N}Γ_n + (2ϑ/98)Var_N(d), 2ϑ/98 = 0.06770735; Γ = (1, 1/3, 0.4, 0.34005, 0.14125)^(LB).
All N≤5 values exceed 0.3647 because d₀=1 (n=0: the 3-code, Γ₀=d₀=1) and d₁..d₄ are 0.33–0.45; the sequence
is decreasing (1 → 0.674 → 0.584 → 0.523 → 0.448). No violation; also no evidence for one.

### 3C. Sanity check of the proved finite-N inequality (independent re-computation)

With α₀..α₈ = 1,3,10,33,108,367,1109,3686,12143 (record values; α₄, α₅ conditional): LHS−RHS =
0 (N=1), −2.53e−4 (2), −1.97e−4 (3), −1.53e−4 (4), −1.47e−4 (5), −1.94e−4 (6), −1.75e−4 (7), −1.55e−4 (8).
The proved inequality holds with a small margin at every N≤8. (At N=4 the margin is only 1.5e−4: a
record α₄≈119 would already violate N=4; α₄≤114 is safe.) No contradiction with the records.

### 3D. Verdict on the flux-gap question

- **No violation.** The holonomy profile is consistent with Θ=ϑ; it also cannot exclude Θ<ϑ.
- Γ_n saturates d_n at n=1,2 (the inequality is tight there), is ≈0.75·d₃ at n=3 and ≈0.69·d₄ at n=4
(lower bounds; true Γ_n could be closer to d_n). So the profile leaves no slack to exploit at n≤2 and a
growing gap at n=3,4 that only a genuine asymptotic argument (P2-M/P2-S1..S3) can close.
- Quantitatively: the running Q_N must fall to ≤0.3647 eventually; from N=5 (Q=0.448, meanΓ=0.443) it must
drop by ~19%. The present data do not force that or contradict it.
- The tested object is the blueprint's Γ_n (max over conv(ℒ)); the actual `λ_min` form is weaker and
consistent: our best random-avg λ_min are −0.5 (n=1), −0.66 (n=2, from spec 0.17), −0.32 (n=3), −0.72 (n=4),
mean ≈ −0.55 ≤ −0.27067.

## 4. Files and provenance (key numbers)

- `r3_holo_d2_all.py` → `r3_holonomy_profile.json`: 1960 exact d=2 holonomy computations (Γ=1/3, nloops=1).
- `r3_holo_345.py` → `r3_holonomy_profile_345.json`: bags/masks/best odd for d=3,4,5.
- `r3_holo_mixture_randavg.py` → `r3_holonomy_mixture_randavg.json`: random-averaged K, spec LB, dom UB.
- `r3_holo_gamma_qubo.py` → `r3_holonomy_gamma_qubo.json`: σ/QUBO upper bound for those K (fixed diagonal bug).
- `r3_p21_table2.py` → finite-N P2.1 table; `r3_summary.py` → `r3_holonomy_summary.json` (Q_N table).
- Sources read: `stage27.../round3_blueprint/PROGRAM2_DOMINO_HOLONOMY_AND_PROGRAM4_G1.md` §1.2–1.3;
  `stage26.../cycle3_box_gluing/SLACK_HOLONOMY.md`; `.../cycle3_gluing_census/ROUTING_ENERGY.md`;
  `stage41.../phase1_moves/scripts/m3_probe3_domino_holonomy_audit.py` (pre-existing audit, raw-U atlas);
  `stage26.../check_slack_holonomy.py` (greedy-extension convention used here).

## 5. Deferred: H22-011 (SDPI)

Not executed. After the Round-2 retraction of H22-006 (pass-band = Delsarte LP) no concrete SDPI candidate
functional emerged; priority remains low. Status unchanged: raised, untested.
