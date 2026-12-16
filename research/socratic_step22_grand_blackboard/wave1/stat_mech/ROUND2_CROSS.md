# Wave 1 seat `stat_mech` — Round 2 cross-pollination (`ROUND2_CROSS.md`)

**Seat:** stat_mech · 2026-12-16 · anchor `110162c` · Read: `ROUND1_SYNTHESIS.md`, all 8 Wave-1 READMEs, `geometry_fourier/ROUND2_CROSS.md`.
**New files (this dir):** `r2_attack_passband.py`/`_results.json`, `r2_verify_additive.py`, `r2_verify_additive2.py`,
`r2_thermo_passband.py`/`_results.json`, `r2_thermo_passband_d1.py`/`_results.json`, `r2_check_mixedlm.py`, `r2_check_pmemo.py`,
`r2_check_theta_mix.py`. **Job status:** `r2_check_theta_mix.py` (pid 921191, checking H22-015 d=3,k=2 anchors) was still running
at the wrap-up (14 min CPU, no output) and was killed; no result used. No other job running; no commits; writes only here.

## 1. Attacks on other seats' cards

### A1 — geometry_fourier H22-006 (reply to their A2): the product-code bound is a rigorous ceiling on any BCK gain, not a tensorisation assumption

geometry_fourier's ROUND2_CROSS A2 says my `a^d` computation assumes `P_pass(S)≥a^d` for general S (unproved). It does not:
the argument uses only ONE exhibited code. Let A be the optimal d=1 3-set, a=P_pass(A)=0.5191507295693043. The product
A^d ⊂ C7^d is an independent set and Fourier factorises over products, so **P_pass(A^d)=a^d exactly**. Hence
**P_max(d) := max_{independent S} P_null(S) ≥ 1−a^d**. Since V_d(ε,P)=7^d(1+εP)/M(ε) is strictly increasing in P,
any BCK bound must satisfy, for every ε, V_d(ε,P_max) ≥ V_d(ε,1−a^d), so
  min_ε V_d(ε,P_max) ≥ min_ε V_d(ε,1−a^d) = 3.143178, 10.728629, 35.991160, 120.524757, 400.655919, 4422.220831
  at d=1,2,3,4,5,7 (ratios to θ^d: 0.947406, 0.974717, 0.985592, 0.994821, 0.996799, 0.999564).
(recomputed with their own `w1_bck_type_lp.max_fhat0` and the full ε grid.) So the BCK gain is *forced* to be
≤ 5.3%, 2.5%, 1.44%, 0.52%, 0.32%, 0.044% — the shrinking is a theorem from one valid code, not a witness accident.
Their §3b 'best V_d' values (118.907 at d=4, 396.710 at d=5, 4416.313 at d=7; ratios .9815/.9870/.9982) are NOT bounds on α:
they would need P_max equal to the champion's P_null, which the product code refutes (P_null(A^d)=.92736/.96229/.98984
vs champion .88638/.91998/.97516 at d=4,5,7). Their reply 'a^d far from tight' (witness P_pass^{1/d}=.542…686) does not
weaken this: witnesses are lower bounds on P_max; only a larger P_null tightens the BCK bound.
Points of agreement: their retraction is correct (see A2), and the only surviving content of H22-006 is δ_d>0.

### A2 — geometry_fourier H22-006 Round-1: the claim 'the θ-optimal inner distribution has P_pass(a*)=0' is false; the retraction is correct

For any probability vector p_S one has p_S(0)=M/7^d. At the Delsarte LP optimum M=θ^d, so P_pass(a*)=(θ/7)^d exactly
(matches the d=1 threshold 0.473952), NOT 0. The correct Round-1 statement would have been 'the *non-zero-frequency*
pass-band mass is 0'. I re-derived the retraction's key step independently: for any a with a(0)=1, a=0 on edge types,
  Σ_ξ ĥ(ξ) â(ξ) = 7^d Σ_x h(x) a(x) = 7^d a(0) = 7^d  (h=0 on non-edges, h(0)=1)
and â≥0 (LP constraint) gives P_pass(a)≥1/ĥ(0). So (I) is LP-implied and (II) is LP-tight. Confirmed: H22-006 collapses
to the Delsarte LP; no new Fourier inequality. (The d=1 LP optimum P_pass can be read also from my exact d=1 path:
at the θ-law (s=u₁) P_pass=0.61883=p_S(0) — all pass-band mass at ξ=0, consistent with 'support in {0}∪N_d'.)

### A3 — coding_hierarchy H22-CH-2 (E=std frame-profile): the 'only untried locus' claim is under-supported

(i) Their n=1 negative 'best W-family bound 3.384043 > θ' is a 972-point grid scan of valid c on the 4-simplex
(their `05_n1_Wscan.py`), not a continuous optimisation: it says 'not found', not 'the family cannot reach θ'. So
'the only untried locus is E=std at n=2' is stronger than the evidence.
(ii) Hidden assumption: the honeycomb Thm 6.4 frame-profile certificate uses the SAME 2-point coordinate data
t(x,y)=½(f(d1)+f(d2)) as the scalar moving-subspace bound (their own H22-CH-1 caveat: 'scalar two-point PSD kernel;
only lever is D_eff/d_E and the gap λ−s'). Replacing scalars by multiplicity-2 matrices adds dual variables but no new
constraint about C7 (no 3-point moment, no exact-independence information beyond the threshold). Before calling it
the one live moving-subspace calculation, one should say what new information it carries; the scalar ansatz's gap is
a factor 2 (21.976 vs 11.0069), and at n=2 the LP is already the full θ² SDP.
(iii) 'G27: NOT RUN' for both H22-CH cards leaves the calibration quartet incomplete; a candidate <11.0069 would still
need the G27 control (≤7) and an n-uniform family (a finite-n=2 number alone is only a datum).
No numeric refutation is claimed; status: first test still not concretely specified (T_e must be built).

### A4 — independent verifications (all passed; no discrepancy found)

- `extremal_additive` 980-code claims: reproduced exactly from our own 980 enumeration. Under the full
  Aut(C7²)=D7≀S2⋉Z7² (generators: translations, per-coordinate reflections, swap) there are 3 orbits of sizes
  392/392/196 with (|S+S|,E₊) = (31,454)/(29,470)/(29,494); |S+S| distribution {29:588, 31:392};
  E₊ distribution {454:392,470:392,494:196}. 30/30 sampled |S+S|=29 codes admit S=B∪(B+d) for some d≠0;
  0/10 sampled |S+S|=31 codes do. (A first run with an incomplete group gave 6 orbits — my error, fixed.)
- `geometry_fourier` 980-optima P_pass profile: mean 0.27636657, min 0.27153726 (392 codes, exactly constant),
  max 0.29362375 (196) — exact match. Exactly 3 distinct values = the 3 Aut classes (196:.293624, 392:.272567, 392:.271537).
- `spectral_architect` H22-015 anchor: independent projected gradient (49-dim, 250 starts) gives
  min pᵀ(L_{u1}⊗W_1)p = 0.096921133421, i.e. Ψ_{2,1}(C7;1)=10.317667207394 = 7+θ (support 14), and Ψ_{2,1}(C5)=5 exactly.
  (d=3,k=2 anchor check was killed at wrap-up, no result.)
- `wildcard_translator` one-shot Haemers H(C7)=4 and H(C5)=3: verified (clique partitions {0},{1,2},{3,4},{5,6} and
  {0,1},{2,3},{4}); H(C7)≥H_f=3.5 rounds to 4; valid.
- `rep_tracial_quantum` B4-Wedderburn svec dims: sum d_i m_i(m_i+1)/2 over the listed blocks reproduces 49,597 (anchored),
  53,700 (bordered), total 103,297. Arithmetic correct.

## 2. Fusion

### H22-SM-F1 — θ-dual energy ratio & pass-band weight as coupling-constant order parameters (H22-006 × H22-008 / Thm R30-1)

```
H22-SM-F1  θ-dual energy ratio R(p) and pass-band weight P_pass(p) as thermodynamic order parameters   State: tested (d=1 exact first test)
Claim (exact, one sentence): along the Stage-30 coupling-constant family p_s (minimiser of pᵀW_s^{⊗d}p), the θ-dual
  energy ratio R_d(p):=pᵀh_d p/Σp² (h_d = product Lovász dual, h_d(x)=∏h₁(x_i), h₁(0)=1,h₁(±1)=u₁ else 0) and the
  pass-band weight P_pass(p):=Σ_{ξ∈P_d}|p̂(ξ)|²/(7^d Σp²) are order parameters: constant on the Lovász liquid, jumping
  at the first-order freezing transition, with R=1 exactly for every uniform code (s=1) and R>1 on the path.
  Sharp cross-question: does R_d(p_s) (or P_pass(p_s)) admit an n-uniform bound transforming via Thm R30-1 into Λ∞>0?
Type: structural lemma / cross-question (fusion of H22-006 with H22-008 + Stage-30 Thm R30-1).
Assumption broken: 'the only thermodynamic order parameter of the coupling path is the conflict Λ_n(s)'; R and
  P_pass are independent functionals of p_s; R=1 is an exact code identity, not an LP inequality.
Nearest prior: Stage 30 Thm R30-1 (Λ_n, χ_n); Stage 28 Thm 3A.1; geometry_fourier H22-006 (θ-dual h, Σĥp_S=1).
Path to Θ(C₇): (1) prove an n-uniform lower bound for R_d(p_s) (or P_pass(p_s)) on s∈(u₁,s_c); (2) insert in Thm R30-1's
  integral ∫Λ ds/s; (3) get log(ϑ/Θ)>0. Status: no such inequality; this is a sharp question, not a route yet.
First test (RUN, d=1 exact active-set over all 127 supports): p_s, R, P_pass, Λ for s∈[u₁,1]:
  R: 1.30568 (u₁, supp {0,1,2,3,5}) → 1.26637 (s=.615) → jump 1.15312 (s=.62) → 1.00000 (s=1, 3-code)
  P_pass: 0.61883 → 0.60069 → jump 0.55391 → 0.51915 (= the exact 3-code P_pass)
  Λ: 0.4682 → 0.4558 → jump 0.2921 → 0 (same s_c=0.618034; P_pass stays > (θ/7)=0.473952 everywhere).
Calibration: boundary exact at s=1: R=1.00000, P_pass=0.5191507=P_pass(optimal 3-set). G1 not run (not a spectral point);
  W32.3/G27/G0 N/A. d=2 profile (r2_thermo_passband_results.json) was computed with a projected-gradient optimiser that
  misses the certified 9K1+K4 crystal for s≥0.7 (1/E below the certified value) → not used; d=1 is exact.
Result: jump of R and P_pass at the freezing transition confirmed at d=1; both decrease inside phases; no linkage to
  Λ or to δ_d found in this sitting. Honest status: cross-question only. Kill: if R_d(p_s) is bounded by a trivial
  LP identity (no independent content).
```

Second fusion candidate (not run): **H22-015 mixed Lovász–Motzkin × H22-001 weighted pentagon** — define the weighted
mixed kernel on the weighted pentagon P* (replace L_{u1},W_1 by their weighted versions w_i; Θ_mix,w(θ)) and test whether
Θ_mix,w(θ)<λ(C5,p*)=0.141752 at some θ. That would prove the weighted-pentagon gap C(C5,p*)<λ(p*) via H22-015's mechanism.
Not tested; flagged for Round 3.

## 3. My cards after Round 2 — updated disposition

- **H22-008 (1RSB annealed–quenched bridge): refuted, unchanged.** Nobody challenged the numbers: gap_n=(α_n−(7/3)ⁿ)/(2n)
  = 0.3333/1.1389/3.3827; D_n=(7/3)ⁿ/2 at α=1. The pass-band retraction does not revive it; if anything the
  'integrality excess' δ_d is the same object as the non-trivial part of the gap (both vanish for LP pseudo-laws).
- **H22-010 (RG): refuted, unchanged.**
- **H22-011 (SDPI): still unexecuted; DEPRIORITISE.** After geometry_fourier's retraction (pass-band = Delsarte LP),
  the 'nonlinear SDPI vs conic walls' motivation lost its concrete candidate functional; no new inequality emerged.
- **H22-023 (7-loop holonomy): still raised (unexecuted).** Remains the only untouched physics door from my seat; needs
  Stage-27 P2 objects built on exact maximisers (d=2 980 codes, d=3), which was out of this sitting.
- **Physics-route verdict after Round 2:** no live physics route from this seat. The only surviving thermodynamic gate
  is the record's own Λ∞(u₁⁺)>0 / χ_n non-degeneracy (Stage 30; not a card here), plus H22-023. H22-006 is retired as a
  Delsarte reparametrisation (their retraction; accepted).
- **Highest-value follow-up:** solve H22-repTQ-1 (tracial n=4) and H22-015 affineness; if one wants a physics door,
  H22-023 is the only one left (build the 7-loop holonomy value on the 980 C7² optima first).

## 4. Top-3 ranking of the whole Round-1 board (1 line)

**1) H22-repTQ-1 tracial n=4** (only missing datum that can lower the corridor; B4-Wedderburn reduction ready) ·
**2) H22-015 mixed Lovász–Motzkin affineness** (virgin all-d family; anchors verified here) ·
**3) H22-CH-2 E=std frame-profile** (last untried moving-subspace calculation; must first specify T_e).
Dormant 4th: H22-001 weighted pentagon (highest upside, blocked to n≥23). H22-006/H22-008/H22-010 closed.
