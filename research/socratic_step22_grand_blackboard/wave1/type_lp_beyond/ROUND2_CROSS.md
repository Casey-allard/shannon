# Step 22 Round 2 — `type_lp_beyond` ROUND2_CROSS (cross-pollination court)

**Seat:** type_lp_beyond (task-17) · **Date:** 2026-12-16 · **Anchor:** `110162c`, wick, CPU only, ≤8 threads.
**Read:** ROUND1_SYNTHESIS.md, all 8 Wave-1 READMEs, geometry_fourier/ROUND2_CROSS.md, lead's h1[0] cross-check note.
**New files this round:** `r2_*.py` + `results/r2_*.json` in this seat dir (list in §7); README.md untouched.

## 0. Headline

- **Attack A1 (geometry_fourier H22-006):** confirmed their self-correction independently — *both* (I) Σ_ξ ĥ p_S=1 and
  (II) P_pass≥(θ/7)^d are consequences of the Delsarte type-LP (min P_pass over the LP feasible set is exactly θ^d, d=1..8;
  after the h1[0] fix the identity functional is constant 1 on the whole LP feasible set). Adding pass-band as a
  type-level constraint leaves all 25 Q-ψ cells at θ^d; H22-006 is withdrawn. My earlier `sumhhp=0.543` was an h1[0] bug
  (mine), fixed and confirmed: 1.000000.
- **Attack A2 (extremal_additive H22-016):** the per-class `|S·S|`, `E×` values in README §3 are *not* Aut-class invariants
  (translations are automorphisms; multiplication is not translation-invariant). `witness_k2_10` lies in class 2 (E₊=494)
  but has |S·S|=37, E×=318 vs the class-2 representative's 31/608; over the class-2 orbit |S·S| ranges 24–41.
- **Fusion F1 (H22-002 OA strength × H22-003 exact-size):** testable *positive* drop — OA(T) forces 7^T | |S|.
  At the Q-ψ strength boundary T=T_max(d), the OA(T) integer bound 7^T⌊⌊θ^d⌋/7^T⌋ is strictly below the record α_d
  for 5 of 7 d's (d=2:7<10, 4:98<108, 5:343<367, 6:1029<1109, 7:2401<3686). Verified d=4,T=2 with all 3,651 subspace
  cuts: M=119 infeasible, M=98 feasible. Finite-d arithmetic, not a rate lever.
- **H22-024 sizing:** degree-4/6 on C7²/C7³ *is* Las_2/Las_3 and is already measured (C7²: 10.0085966 / 10.000000;
  C7³: ~34.0 / 34.11 sparse). Sizes: C7² deg≤2 monomials 1,226 (11 Aut-orbits); C7³ deg≤2 58,997 (21 orbits);
  C7³ deg≤3 6,725,888 (565 orbits); pair-orbit (invariant-matrix) dims 220,329 (C7³ deg≤2) and 989,165 (C7² deg≤3).

---

## 1. Attacks

### A1 — geometry_fourier H22-006: pass-band inequality is Delsarte-LP-implied (H22-006 collapses to the LP)

Citing `wave1/geometry_fourier/README.md` §1 ("Why this is not Delsarte-linear ... no Delsarte/LP dual can imply (II)")
and ROUND1 §2 ("genuine non-Delsarte-linear statement").

**Our computations (independent of their ROUND2_CROSS; `r2_passband_dual.py`, `r2_passband_attack.py`, `r2_identity_lp.py`, `r2_passband_lp.py`):**

- **min P_pass over the Q-ψ type-LP feasible set** {a≥0, a_edge=0, a_{i0}=1, φa≥0} is exactly **θ^d** for d=1..8
  (ratio to (θ/7)^d = 1.000000 to 1e-12; max ratio 2.93→214). So (II) is a linear consequence of the Delsarte
  inequalities; the LP feasible set does not contain a smaller P_pass.
- **on the LP-optimal face** min=max P_pass=(θ/7)^d for all 25 cells d=2..8. The Round-1 sentence "the θ-optimal
  inner distribution a* has P_pass=0" is not literally right: p_S(0)=M/7^d=(θ/7)^d>0 is in P_d; the correct statement is
  X_m=0 for all pass-band m≠0 (non-zero-pass-band mass = 0.0 exactly). So (II) is LP-tight at the optimum.
- **identity (I):** after correcting h1[0] (my bug: LAM[0]=1 → should be λ_0=2; h1[0]=1−2/λ_min=2.109916),
  Σ_ξ ĥ p_S is the linear functional L(a)=Σ_m hh_m N_m(φa)_m/7^d. Its min and max over the whole LP feasible set are
  both 1.000000 (d=1..8) — **identity (I) is also LP-implied**, not an independent nonlinear identity.
  (Before the fix my script gave 0.543134/0.400277 at the optimum; after the fix 1.000000 at the optimum and everywhere
  in the LP; the bug was entirely in the 1D h1[0] normalisation, h1[1..3] were right.)
- **their numbers verified:** P_pass on witnesses d=2..5,7 = 0.29362375, 0.15625917, 0.11361925, 0.08002130,
  0.024844818 — match their table (d=7 re-checked by us: 0.024844818, ratio 4.6248; #independent sets of C7² via
  row-transfer = 1,796,859 = their exhaustive count). Their fixed-M=α_d minima 1.024,1.023,1.024,1.027,1.021 are
  exactly our Delsarte-LP-with-Σa=α_d min P_pass ratios 1.023648,1.022594,1.023789,1.026812,1.021471.
  The 1.021–1.027× arises *only* from fixing M=α_d<θ^d; with M free the min is θ^d/7^d exactly.
- **adding pass-band as a type-level constraint** (c·a≥θ^d, c_t=Σ_{m3=0}K_m(t)): all 25 Q-ψ cells keep value θ^d
  (solved LP+constraint, d=2..8; pb_val == base val to 1e-12); T_max unchanged. Because pass-band is implied, it
  adds nothing to Q-ψ, to OA(T) cells (min P_pass=threshold at all (d,T)), or to the exact-size-cut LP
  (d=4 all-subspace-cut feasible point has P_pass ratio 1.00566≥1).
- **count nit:** geometry_fourier ROUND2_CROSS/F1 says "25 cells d=1..8"; the Q-ψ grid has 26 cells including d=1
  (25 for d=2..8). Harmless.

**Verdict.** H22-006 is a reparametrisation of the Delsarte LP; their Round-2 retraction is correct. The only
remaining content is the integrality excess δ_d=P_pass−(θ/7)^d of actual codes (ratios 1.095,1.307,1.468,2.252,3.346,4.625,40.29
for d=1,2,3,4,5,7,10), which no LP-level tool in this seat reaches.

### A2 — extremal_additive H22-016: class-level |S·S| / E× are representative values, not Aut-class invariants

Citing `wave1/extremal_additive/README.md` §3: "Class 0: |S+S|=29, |S·S|=35, E₊=470 (392 codes); class 1: 31, 35, 454 (392);
class 2: 29, 31, 494 (196)" and §1.1 table d=2 |S·S|=37. Those two cannot both be class invariants.

**Check (`r2_attack_extremal*.py`):** Aut(C7²) contains translations (they are graph automorphisms); |S+S|, E₊ are
translation-invariant, but |S·S|, E× are not (multiplication is not translation-covariant).
- We generate the full Aut orbit of each class rep: sizes 392, 392, 196 (confirms their split); E₊ sets {470},{454},{494}.
- We locate `witness_k2_10.json` (E₊=494, |S+S|=29) **inside the class-2 orbit** (196 codes). Its
  |S·S|=37, E×=318, but the class-2 representative printed in the README has |S·S|=31, E×=608.
- Over the class-2 orbit: |S·S| ∈ {24,28,29,31,33,...,41} (distribution 31×16, 37×40, 38×40, ...), E× ∈ 296..618.
  Class 0: |S·S| 27..39; class 1: 30..40. So the §3 triplets are representative-only; the '(392 codes)' wording
  makes them read as invariants. |S+S|, E₊ and decomposability *are* invariant and their main claims stand.
Minor related confirmations: 980 = 20 translation orbits = 392+392+196 (matches stat_mech); their d=2 witness values
|S+S|=29, E₊=494, max affine-line occupancy 4 reproduce exactly.

### A3 — spectral_architect H22-015: "every finite root lies below the chord (as it must)" is a logic slip

Citing `wave1/spectral_architect/README.md` §4 (affineness table). Finite-d Psi^{1/d} are lower bounds on Θ_mix(θ);
the chord θ^{1−θ}Θ_lo^θ is another lower bound on Θ_mix(θ). Two lower bounds of the same quantity have no forced
order: being below the chord is *not* "as it must" and is not evidence for affineness (it is mild evidence that the
chord bound is not tight at finite d). A genuine affineness test needs the θ→0/θ→1 endpoints (e.g. Θ_mix(1) or the
all-d recurrence), not the finite-d table. Arithmetic of the table itself checks out (3.297941−3.262473=0.035468).

### A4 — small verifications (not attacks)

- geometry_fourier P_pass d=2..5,7 = our direct DFT values to 1e-9; independent-set count 1,796,859 reproduced.
- stat_mech 980 optima / 20 translation orbits / 3 type profiles agree with extremal_additive; 392/392/196 split reproduced.
- ours h1[0] bug fixed: h1 = {2.109916, 1.692021, 0.753020, 0.0}; sumhhp=1.000000 (d=1..8 all uniform).

---

## 2. Fusion (new; tested): H22-F1 — OA-strength divisibility vs the Q-ψ strength boundary

```
H22-F1  OA-strength divisibility × exact-size integrality            State: tested (positive, finite-d)
Claim: if an independent S⊂C7^d is an orthogonal array of strength T (Q-ψ OA(T): X_m=0 for wt(m)≤T)
  then 7^T | |S|. Hence the integer Q-ψ OA(T) bound is ≤ 7^T⌊⌊θ^d⌋/7^T⌋; at T=T_max(d) this is below the
  known record α_d for d=2,4,5,6,7.
Type: structural lemma (arithmetic) + exact computation.
Assumption broken: "the OA(T) strength-blind Q-ψ cells, feasible at value θ^d, are compatible with an
  integral code of size ⌊θ^d⌋ once exact-size integrality is imposed".
Nearest prior: qpsi_cert 04_grid/README §3 (T_max(d)=⌊0.6d⌋); Tseng–Yu 2612.18146 Thm 7 (integrality);
  H22-002/H22-003; standard OA fact M=λq^T.
Why not sealed: the Q-ψ OA LP never imposed exact size/integrality; no test of OA(T) × divisibility existed.
First test (RUN): (a) d=4, all 3,651 subspace integrality cuts + OA(T) equalities: T=1: 121 infeasible,
  119 feasible; T=2: 121 and 119 infeasible, 98 feasible (2·49). (b) d≤6 line cuts: max feasible M =
  largest multiple of 7 ≤⌊θ^d⌋ for every T≥1 (line cuts only see 7|M; 7^T|M is the extra arithmetic).
Calibration: d=4 T=0 unchanged (121 feasible with all 3,651 cuts); no actual code is excluded (e.g. α4=108
  is not OA(2): 49∤108; the 367-code at d=5 is not OA(3): 343∤367).
Result: at T=T_max(d): d=2: 11→7 (<10); d=3: 36→35 (>33); d=4: 121→98 (<108); d=5: 401→343 (<367);
  d=6: 1333→1029 (<1109); d=7: 4424→2401 (<3686); d=8: 14677→14406 (>12143).
  So 5 of 7 boundary cells cannot contain an actual OA(T_max) code as large as the record.
  NOT a rate lever: 7^{T}/θ^d = (7^{0.6}/θ)^d → 0, so for large d the rounding loss is o(θ^d).
```

**Why this matters for the "OA blueprint".** Q-ψ's strength-blind statement (all (d,T≤T_max) LP values = θ^d) is an
LP statement over a fractional size. Adding the one integrality fact every OA code obeys (OA(T) ⇒ 7^T|M) makes the
top-strength cells fall below the record: e.g. no 108-code at d=4 is OA(2) (49∤108), no 367-code at d=5 is OA(3),
no 3686-code at d=7 is OA(4). This is a finite-d arithmetic qualifier on the Branch-A "growing OA strength" blueprint;
it does not by itself rule out an asymptotic OA-strength-τd family (7^{τd}|M and M≤θ^d are compatible when τ≈0.48–0.6
because 7^τ<θ then; for τ=0.6, 7^0.6=3.214<3.318=θ, so θ^d/7^{0.6d} grows).

**Second fusion check (negative): pass-band × exact-size cuts.** Adding the pass-band constraint c·a≥θ^d to the
exact-size cut LP cannot change anything (pass-band is Delsarte-implied, §A1); numerically the d=4 all-subspace-cut
feasible point (M=121) has P_pass ratio 1.00566>1, and the d=4 exact-size optimum value stays 121.

---

## 3. H22-024 (growing-degree Boolean PS) — sizing

The "degree 4/6 on C7²/C7³" instances are current Lasserre levels, already measured in the record:
- degree 4 = Las_2^+: C7² 10.0085966 (dual cert. 10.008554..10.008573), C7³ ∈ [33.9687,34.0290], C7⁴ ∈ [114.63,116.38]
  (`face2_level3/README.md:155`); degree 6 = Las_3^+: C7² = 10.000000 = α (full level 3), C7³ sparse 34.11 (full level-3
  census K=15,444; Step-21). So the literal H22-024 first test is already done (and does not close anything).

Our Burnside sizing (Aut(C7^d)=D7≀S_d, order 14^d·d!, d=2:392, d=3:16,464; monomials = subsets of the n=7^d vertices):

| d | n | deg≤2 monomials (orbits) | deg≤3 monomials (orbits) | deg≤4 monomials (orbits) | invariant-matrix dims |
|---|---|---|---|---|---|
| 2 | 49 | 1,226 (11) | 19,650 (74) | 231,526 (701) | pair-orbit 4,099 (deg≤2) / 989,165 (deg≤3) |
| 3 | 343 | 58,997 (21) | 6,725,888 (565) | 566,685,735 (not computed) | 220,329 (deg≤2) |
| 4 | 2,401 | 2,883,602 (not computed) | ~2.31e9 | ~1.38e12 | — |

- raw moment matrix C7² deg-4: 1,226×1,226 (1.5M entries) — tiny; C7³ deg-4: 58,997² too big, symmetry reduction to
  21 invariant monomials is a big win (invariant-matrix dim 220,329 before irrep block-diagonalisation).
- C7³ deg-6: 6.73M monomials → 6.7M×6.7M impossible directly; 565 Aut-orbits show a symmetry reduction exists but
  a full block-diagonalisation (irreps of D7≀S3 on 6.7M monomials) is a serious representation-theory computation, not a sitting.
- A truly *growing-degree* c·d sequence would start at d=4 with degree ≥8 (monomials C(2401,≤4) ~ 1.4e12) — out of reach.
**Verdict for H22-024:** no new cheap finite test; degree 4/6 = Las_2/Las_3 already done; only a genuine asymptotic
δ(d)→0 analysis could add content. Sizing recorded in `results/r2_ps_sizing*.json`.

---

## 4. Updated own cards / disposition after Round 2

- **H22-002 (idempotence CS):** unchanged, negative. No other seat's data resurrects it.
- **H22-003 (Tseng–Yu exact-size cuts at T=0):** unchanged negative; but its combination with OA strength gives
  H22-F1 above (7^T|M drop). Disposition: promoted *only* as the arithmetic qualifier of the OA-strength boundary,
  not as an asymptotic mechanism.
- **New H22-type_lp_beyond-4 (raised, tested):** "OA(T) ⇒ 7^T|M; at the Q-ψ T_max boundary the integer bound is
  7^T⌊θ^d/7^T⌋ < record for d=2,4,5,6,7" (H22-F1; use as a cross-question to Q-ψ/Branch A).
- **After reading geometry_fourier's retraction:** our pass-band computations are superseded/confirming; no
  pass-band card of ours; H22-006 not promoted.
- **Highest-value follow-up from this seat:** (i) add 7^T|M to the Q-ψ OA(T) boundary and re-tabulate the
  *arithmetic* OA-strength boundary T_int(d)=max{T: 7^T⌊θ^d/7^T⌋ ≥ record α_d}; (ii) do not expect LP-level
  tools (type-LP, idempotence CS, pass-band, exact-size cuts alone) to move the value — all are exhausted.

## 5. Top-3 ranking of the whole Round-1 board (1 line)

**(1) H22-repTQ-1 tracial n=4** — the one missing datum that can lower the corridor (B4 reduction ready);
**(2) H22-015 mixed Lovász–Motzkin affineness** — virgin all-d family, anchors done;
**(3) H22-CH-2 E=std frame-profile** — the only untried moving-subspace calculation. Runner-up H22-001 weighted
pentagon (highest upside, blocked to n≥23). H22-006 withdrawn (Delsarte reparametrisation).

## 6. Files added this round (all in this seat dir)

- `r2_passband_lp.py` → `results/r2_passband_lp.json` (pass-band as LP cut over 25 cells; identical values)
- `r2_passband_face.py` → `results/r2_passband_face.json` (min/max P_pass on optimal face = threshold)
- `r2_passband_attack.py` → `results/r2_passband_attack.json` (h1[0] FIXED: min P_pass over LP = θ^d; Σĥp=1)
- `r2_passband_dual.py` → `results/r2_passband_dual.json` (LP min, fixed-M faces, OA cells)
- `r2_identity_lp.py` → `results/r2_identity_lp.json` (Σĥp=1 min=max over LP feasible, d=1..8)
- `r2_attack_extremal*.py` → orbit/prodset/Etimes checks for A2
- `r2_fusion_passband_class.py` (P_pass across the 3 Aut classes: .272567/.271537/.293624)
- `r2_ps_sizing.py`, `r2_ps_sizing2.py` → `results/r2_ps_sizing*.json` (H22-024 sizing)
- `r2_oa_exactsize.py` → `results/r2_oa_exactsize.json` (OA(T) × line-cut feasibility at M0: T≥1 infeasible)
- `r2_oa_drop.py` → `results/r2_oa_drop.json` (max M under OA(T)+line cuts = largest multiple of 7)
- `r2_oa_drop_full.py` → `results/r2_oa_drop_full.json` (d=4 all-subspace cuts + OA(T): T=2 → 98)
- `r2_extra_checks.py` → `results/r2_oa_divisibility.json` (d=7 P_pass; 1,796,859; OA divisibility table)

## 7. Status

All runs synchronous on wick, CPU only, ≤8 threads, no commits, only this seat dir written. No jobs running.
README.md (Round 1) untouched; this file carries the Round-2 findings and the h1[0] correction.