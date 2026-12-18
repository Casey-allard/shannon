# Round 6 · archive_synth — what the old record still owes the Round-5 board

Seat archive_synth (task-23) · 2026-12-16 · anchor 40f205e · CPU only, no commits.
Read: ROUND1–5 syntheses, BLACKBOARD, HYPOTHESIS/KILL/ASSUMPTION ledgers.
Searched: Stages 1–41 + Socratic 1–21 + notes via `scripts/archive_search.py`, git log, /mnt/nvme2tb.
New files this dir: `il_proxy_n3.py`, `il_n3_y.npy`, `il_n3_k3mask.npy`, `il_proxy_result.json`, this README.
Corridor unchanged: 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.
Path convention: bare state filenames are in `research/06_socratic_steps/socratic_step22_grand_blackboard/`; other paths are repo-root relative.

## 0. What is new here (one screen)

- **L1 [Proved] α(U_lowe_K6) ≤ 370, not 377.** Stage-19 Track-M θ certificate for U_lowe_K6 is θ∈[370.287679,370.353273];
  α≤⌊θ⌋ closes the CP-SAT bracket 367..377 to **367..370** (the CP-SAT gap 377→370 shrinks by 7).
- **L2 [Numerical] first execution of the unexecuted `ILas₂` door.** On the n=3 Las₂⁺ near-optimum, 371/406
  three-point orbit moments are 0<y₃<1/343: the r10 integrality proxy has teeth at n=3 (integrality is not vacuous).
- **L3 [Proved] gates for the pending tracial n=4 answer.** Any valid Tracial_NC(C7⁴) must be in [108, 121.1522] and
  ≥ TN2²=106.118 (S29-A1.5 supermultiplicativity); TN4 expected 118.8–119.1. Lowest-level companion never computed: Tracial-NPA₂.
- **L4/L5/L6/L7/L8** (below) are archive links for mixed-LM, weighted pentagon, entropy/SDPI, θ-ceiling d=4 and char-7.

## 1. Cross-links old → current → new test

### L1 — α(U_lowe_K6) ≤ 370 from the old Stage-19 θ certificate (not used by Step 22)
- **Old.** Track M certified θ(U_lowe_K6) ∈ [370.287679, 370.353273]
  (`research/06_socratic_steps/socratic_step19_blackboard/track_m/RESULTS.json:3682-3683`; independent re-check
  `track_m/logs/cert_check.log:12`: theta_UB_checked=370.3532731161073; `TRACK_M_REPORT.md:8` says every
  theta interval is a certified pair). α≤⌊θ⌋ ⇒ **α(U_lowe_K6)≤370**; also U_lowe_K7≤373, U_lowe_K8≤377
  (`cert_check.log:13-14`).
- **Current.** Round 3–5 carry only the CP-SAT bracket [367,377] (`ROUND3_SYNTHESIS.md:12`, `ROUND5_SYNTHESIS.md:23`,
  `socratic_step21_breakthrough/multiframe_alpha/results/alpha_K6_cut.json:10-11`); Round-5 card is blank ('—').
- **Why unused.** The Step-21 multiframe-alpha notes never cite Track M's θ interval (no 'theta' hit), and the
  Stage-19 and Stage-21 records were never joined.
- **New test.** Treat [367,370] as the record; only 368, 369, 370 could beat C23 (368^{1/5}=3.25964).
  Re-run the CP-SAT cardinality decision for |S|≥368, or add a θ/Schrijver-style cut. I re-ran
  `v_cert_check.py theta_m2/U_lowe_K6_cert.npz` today: same θ interval (see §4).

### L2 — Integral Lasserre `ILas₂` (r10, Step 19): an unexecuted all-n door, first proxy executed here
- **Old.** `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r10_integral_lasserre.md:47-56` defines
  ILas_k = translation-invariant Las_k points with |Γ|y_S∈Z≥0; proves α≤ILas≤Las and supermultiplicativity ⇒
  L∞(ILas_k)=sup_n ILas_k(C7^n)^{1/n} exists, Θ≤L∞(ILas₂)≤L∞(Las₂). **Conjecture IL:** L∞(ILas₂)<ϑ ⇒ Θ<ϑ
  (`:64-70`); cheap proxy at `:72-77`.
- **Current.** No mention of 'ILas' / 'integral Lasserre' anywhere in Steps 20–22 (grep = 0 hits). The nearest
  live items are unrelated: H22-003 exact-size cuts on the type-LP, and the θ-ceiling.
- **Immediate [Proved].** Σ_v y_v = 7^n y_0 is an integer; with Las₂⁺(C7²)=10.0085966
  (`stage41.../00_HISTORY_CHECK_STAGE41.md:55`) ⇒ **ILas₂(C7²)=10=α**. From Stage 41: ILas₂(C7³)≤⌊34.0290⌋=34,
  ILas₂(C7⁴)≤⌊116.37658⌋=116 (`STAGE41_REPORT.md:64`: [33.9687,34.0290], [114.63044,116.37658]).
- **First test executed (this seat) [Numerical].** `il_proxy_n3.py` re-ran the Stage-41 C7³ engine
  (signed=False, 1200 ADMM iters; raw obj 34.0375 vs certified [33.9687,34.0290]) and read all 406 k=3 orbit
  moments: **371/406 are positive and <1/343** (threshold 7^{-3}=0.002915; min 6.0e−7, median 8.23e−4;
  35 ≥1/343; max 5.79e−3). So the unconstrained Las₂⁺ optimum **violates** the necessary integrality condition
  y₃=0 or y₃≥7^{-n}: the r10 proxy has teeth at n=3. (ADMM tol 1e−8; uniqueness of the optimum not tested.)
- **New test.** Decide whether *every* n=3 optimum violates: solve ILas₂(C7³)∈{33,34} (integer program on the
  406 k=3 orbit values). If ILas₂(C7³)=33, the IL door is live and strong; if 34, still alive.

### L3 — Tracial n=4: Stage-29 supermultiplicativity gates the pending answer; Tracial-NPA₂ companion
- **Old.** `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_a_tracial/S29_A_TRACIAL_SPECTRUM.md:133-137`
  Thm S29-A1.5: Tracial_NC(A⊠B) ≥ product; `:107-110` n=1,2,3 values; `:117` duality product 0.857→0.870→0.923;
  `:81` Tracial-NPA₂(C7²)=10.067017 vs Tracial_NC 10.301370.
- **Current.** Round 5 cites A1.5 only as a caveat; no number from it is used. Pending solve:
  `ROUND6_BRIEF.md:6-11`; `wave1/rep_tracial_quantum/ROUND5_TRAcial.md:58` expects root 3.301–3.304 / TN4 118.8–119.1.
- **Gates for the pending value [Proved].** Any valid TN4 must satisfy
  **max(108, TN2²=106.118216, 3·TN3=105.730966) ≤ TN4 ≤ ϑ⁴=121.152193** (108 = known C7⁴ code;
  TN2=10.30136962, TN3=35.24365523 from `:107-110`). A result below 108 is necessarily a solver artefact.
  Predicted window 118.8–119.1 is inside it.
- **New test.** Add these two-sided checks to the n=4 result script; separately compute Tracial-NPA₂(C7³) with the
  existing B3 engine (the degree-2 hierarchy was only done at n=2; `:81`) as a cheaper companion sequence.
  The covering Tracial_NC≤ϑ^n ceiling is quoted in Round 5 (`ROUND5_TRAcial.md:41`); n=2,3 table S29 :106-110.

### L4 — Mixed LM: the old universal upper bound `Θ_mix(θ) ≤ (7/2)^{1−θ}Θ^θ` and the no-DNN lemma
- **Old.** Thm U21-2a (`research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/CYCLE21_UR1PP_REPORT.md:53-59`):
  Ψ(L_{u1}^{⊗r}⊗Q_G) ≤ (q/2)^r α(G), hence **Θ_mix(θ) ≤ min(ϑ, (7/2)^{1−θ}Θ^θ)** and
  Ψ_{d,k} ≥ ϑ^{d−k}α(C7^k); `:51` no PSD+nonneg (DNN) dual can see any gap (⟨X_Lov^⊗d,M_{d,k}⟩≡1);
  Hoeffding sandwich `:43-45` / `CYCLE21_QUORUM_BLACKBOARD.md:28-34`.
- **Current.** Round 5 uses only the chord lower bound plus empirical (L_int)+(E′) (`wave1/spectral_architect/ROUND5_NOTE.md:18-33,55-81`);
  it cites U21-1/2 but never uses the upper-bound inequality. No source states that supermultiplicativity
  Ψ_{d1+d2,k1+k2}≥Ψ_{d1,k1}Ψ_{d2,k2} makes θ↦logΘ_mix(θ) **concave**, so 'affineness' is exactly equality in
  the known chord bound (current text asks for 'upper bound f≤chord or strict concavity', ROUND3_DEEP.md:129).
- **New test.** Use the U21-2a line as a second benchmark: at θ=1/2 it is vacuous (3.388>ϑ) but becomes
  non-trivial for θ>0.82; any affineness proof must also show why the (7/2)-line is not attained near θ→0.
  Cheap check: test concavity of the finite-d θ-table (the table is the concavity witness) before more KKT runs.

### L5 — Weighted pentagon: Step-19's zone-uniform ceiling is absent from Step 22
- **Old.** `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r5_ceiling.md:62` Thm U1 (multi-zone pattern codes
  capped by ∏ϑ_w of zone graphs); `:136-137` zone-uniform ceiling closes no H6 zone length; `:155-169` what is
  decided: ALL P* pattern-class families are closed for every k; the only open door is **blocked patterns**
  (domain walls inside gaps) at zone length M≥4 (total length ≥8), not computed (`:167-169`).
- **Current.** Weighted pentagon 'parked' (`ROUND5_SYNTHESIS.md:25`); the Step-21/22 card is type-refined
  fractional Haemers (H22-001), a different object. Grep for 'zone-uniform' / 'r5_ceiling' in Steps 20–22 = 0 hits.
- **New test.** Blocked P*² at M=2,3,4 (M≥3 has >28k level-2 superpatterns: not cheap); first re-read the
  Step-19 closure theorem before calling the weighted-pentagon route only a type-Haemers question.

### L6 — Entropy/SDPI: exact 1D SDPI spectrum exists and Door 5 was never executed
- **Old.** `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md:36-41`:
  exact 1D SDPI spectrum s*(U_{0,1})=cos²(π/7)=0.811745, s*(B)=0.658930, s*(U_{0,1,2,3})=0.315638,
  s*(T_{1/8})=0.022213; `:47-55` 16× stop-band super-contraction. `stage38_full_frontier_attack/01_STAGE38_QUORUM_BLUEPRINT.md:153-166`
  Door 5 (EPnI) is 100% unexecuted; `PROBLEM_ANATOMY_PHYSICS.md:127-132` H4 gives an unrun first test.
- **Current.** H22-011 formally deferred (`wave1/stat_mech/ROUND3_DEEP.md:159-162`); H22-011 ledger:17 raised/not executed.
- **New test.** Run the H4 calibration: any candidate nonlinear entropy-power inequality must saturate on C5 and
  be checked against the exact s* constants above and the exact d=2 optimizer (9K1+K4 crystal, 505/49).

### L7 — θ-ceiling d=4: the old 35-orbit scheme and the B4 engine are already on disk
- **Old.** `research/02_discovery_stages/stage16/wedge2_d4/c2_diagnose.py:23-50` `build_orbit_system(7,4)` enumerates exactly the
  35 |·|-orbits of Z7⁴ and their Fourier kernel K (called at `:58`); `stage41.../m1_c7_fft_wedderburn_engine.py:1-20`
  has an exact B4-orbit FFT/Wedderburn engine on C7⁴ (183 lossless blocks, ~4,800 pair orbits).
- **Current.** d=4 'breaks' because 35 dense 2401² matrices and 2401³ diagonalisation (`wave1/coding_hierarchy/ROUND5_NOTE.md:20`;
  `ROUND5_SYNTHESIS.md:8`).
- **New test [Idea].** For a commutative scheme the eigenmatrix comes from the 35-dim intersection numbers, not from
  a 2401³ eigendecomposition: verify d=4 commutativity via structure constants (Stage 19 did 190/190 pairs at d=3),
  build the 35×35 eigenmatrix, then the cutting-plane SDP is the same size as d=3 (20 vars).
  Exact-rational P,N template exists (Stage 35 zero-float big-int Gershgorin:
  `stage35_chiral_flux_sos_exact/phase2_track1/S35_1_SOS_SEAL_AND_WE6_RATIONAL.md:45-53`).

### L8 — char-7: the n=2 fractional-Haemers bracket Step 22 does not quote
- **Old.** Cycle 22, all fields: H_f^F(C7²) ≥ **89/8 = 11.125** (`c7_new_math/cycle22/sift/cycle22_sift.md:57`)
  and ≥797/72 (`c7_new_math/cycle22/algebra/cycle22_algebra.md:76`); Lean: minrank(C7²) ≥ 12 over every field
  (`ShannonC7/MinrankLower.lean:2273-2280`).
- **Current.** char7 ROUND5_NOTE quotes only the target H_f(C7²)≤35966/2937=12.245829 (`:26-29`); no mention of
  89/8 or 12 (grep).
- **New test.** Record the honest bracket **[11.125, 12.2458]** (9.9% gap) and the Lean lower bound; these
  field-independent bounds cannot be raised by char-7 specificity, so they are a check on M2 feasibility.

## 2. Underused doors (beyond the cross-links)
- **Stage 41 `A41-1` leakage bound never computed**; the 114.63044 lower end and Cor A41-4 rest on it
  (`socratic_step21_breakthrough/00_REVIEW/STATE_SYNTHESIS.md:104-109`). Smallest rigorousity gap on record.
- **r14 orientation-parity route**: only small-n measurement; exponential-scale version untested
  (`socratic_step19_blackboard/blackboard/r14_parity_route.md:79-83`).
- **Entanglement-assisted Θ*(C7) vs ϑ**: 'never pursued' (`STATE_SYNTHESIS.md:130`).
- **r10 ILas₂ integer program** and **weighted pentagon blocked patterns** (L2, L5).

## 3. Ranked next list from archive synthesis
1. **L1 (0 compute).** Correct the ledger to α(U_lowe_K6)∈[367,370] (and K7≤373, K8≤377); the only question left
   is a cardinality decision on 368/369/370.
2. **L2.** Follow the completed proxy: is n=3's Las₂⁺ optimum unique? Solve ILas₂(C7³)∈{33,34}. This is the
   main new all-n door this mining found.
3. **L3.** Add the tracial n=4 gates (108 ≤ TN4 ≤ 121.1522, TN4≥TN2²=106.118) to the result read-out now;
   compute Tracial-NPA₂(C7³) as the cheaper companion.
4. **L7.** θ-ceiling d=4 via 35-type intersection numbers (avoid 2401³); template for exact rational P,N exists.
5. **L4.** Put the U21-2a upper bound and the concavity framing into the mixed-LM record; check finite-d
   θ-table concavity.
6. **L8.** Quote the n=2 char-7 bracket [11.125,12.2458].
7. **L6.** Entropy/SDPI calibration run (H4) if budget allows.
8. **L5.** Weighted pentagon: read the Step-19 zone-ceiling labels before any new type-Haemers work.

## 4. Verification log (what actually ran)
- `ssh wick; .venv/bin/python -B v_cert_check.py theta_m2/U_lowe_K6_cert.npz` →
  `theta_LB_checked=370.28767932495265`, `theta_UB_checked=370.3532731161073` (independent checker, same as log).
- `il_proxy_n3.py` (this dir) → raw C7³ Las₂⁺ obj 34.0374695; 406 k=3 orbit vars; 371 positive and <1/343;
  min 6.007e−7; median 8.228e−4; max 5.789e−3; 35 ≥1/343. Arrays saved `il_n3_y.npy`, `il_n3_k3mask.npy`;
  summary `il_proxy_result.json`.
- Gate arithmetic: ϑ⁴=121.152193205; TN2²=106.118216048; 3·TN3=105.73096569; 368^{1/5}=3.2596394;
  floor θ: K3 367, K4 367, K5 368, K6 370, K7 373, K8 377; floor Las₂⁺: n=2 10, n=3 34, n=4 116.
- No other computations; no commits; no solver processes touched; CPU only.