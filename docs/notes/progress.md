# Orchestrator Progress (`orchestrator_r2`)

## Current Status
Last visited: 2026-11-27T06:09:45Z

- [x] Record Sentinel crash-recovery dispatch in `DISPATCH.md`
- [x] Reconstruct exact project state from `ORIGINAL_REQUEST.md`, `PROJECT.md`, `orchestrator_r1`, and active sub-orchestrator state folders (`sub_orch_m1_gen5`, `sub_orch_m4_gen2`, `sub_orch_e2e_gen5`)
- [x] Inherited DONE milestones (DO NOT REDO):
  - `M2_UpperTheory` (5/5 Iter 1 PASS — `/home/antigravity/.agents/teamwork/sub_orch_m2/handoff.md`)
  - `M3_LowerEngine` (5/5 PASS — `/home/antigravity/.agents/teamwork/sub_orch_m3_gen2/handoff.md`)
  - `M5_UpperFrontier` (5/5 Iter 2 PASS — `/home/antigravity/.agents/teamwork/sub_orch_m5/handoff.md`)
- [x] Initialize `BRIEFING.md`, `progress.md`, define `teamwork_sub_orchestrator`, prepare fresh successor folders (`sub_orch_m1_gen6`, `sub_orch_m4_gen3`, `sub_orch_e2e_gen6`), and launch all 3 recovered sub-orchestrators in parallel
- [x] **`M1_Core` / Task 1–2 (`scripts/verify_axioms.sh` Wave 12)**: Re-verified full local baseline (`lake build ShannonC7`: 2,756 jobs, 0 errors, 0 warnings in 1m14s; `./scripts/verify_axioms.sh --verbose`: 3,600 decls / 564 public theorems across 20 modules, kernel-replayed with `axioms ⊆ [propext, Classical.choice, Quot.sound]`). Hardened `scripts/verify_axioms.sh` `set_option` check from denylist to closed positive whitelist (`isAllowedOptionName`), verified 15/15 adversarial test cases + unknown-option rejection + full 20-module 3-stage audit PASS.
- [x] **`M4_LowerFrontier` / Task 2 (`search/lower/verify_witness.py` Wave 8)**: Verified Mathematically Closed 7-Gate Positive Whitelist (Stage 7A) + Closed Lexical Whitelist (Stage 7B), `75/75` self-tests PASS, and live paired witness + `ShannonC7/FrontierLower.lean` (`3258822357711717/10^15`, `d=220`, 113 digits) PASS.
- [x] **`E2E_Track` / Task 3**: Fixed `verify/common.py` `lake build` invocation for Lake 5.0.0 (`LEAN_NUM_THREADS=2` instead of unsupported `-j 2`), verified `verify/run_e2e.sh --self-test` (`18/18 PASS`), `--list` (`164 + 18`), zero bytecode pollution, and published `TEST_READY.md`.
- [x] **`M6_Final` / Task 4**: Created `ShannonC7/Main.lean` (exporting all 16 § 4.4 symbols + canonical sandwiches + open-problem `Prop`s) and `RESULTS.md`. Full verification passed: `lake build ShannonC7` (`2757` jobs, 0 errors, 0 warnings), `./scripts/verify_axioms.sh` (`3605` total decls / `567` public theorems across 21 modules, `axioms ⊆ [propext, Classical.choice, Quot.sound]`), `verify/run_e2e.sh --all` (**164/164 PASS**, exit 0), `verify/run_e2e.sh --self-test` (**18/18 PASS**), and `verify_witness.py` PASS.
- [x] **Stretch / Task 5A (`ShannonC7/PortfolioLower.lean`, commit `5ea0af2`)**: Discovered **Decoupled Portfolio Free-J Auxiliary Upgrading** (`AuxPartition.upg1FreeJ`) combined with 3-fold (`Γ₆^⊠3`, 21-term `portfolioPat3`) and 4-fold (`Γ₆^⊠4`, 57-term `portfolioPat4`) pullbacks. Rather than collapsing `PortCore` port density `d/a` via single-aux `prodXupg1`, we keep `PortCore` built via `prodStd` (`d/a ≈ 0.50`) and recursively attach decoupled upgraded auxiliary partitions using arbitrary independent sets `J₂` (`M₂, M₄, M₆, M₉, M₁₄`).
  - **New pure-kernel Lean 4 theorem** `ShannonC7.c7_lower_portfolio` (imported by `ShannonC7/Main.lean`):
    $$\frac{3258827798879807}{1000000000000000} \le \Theta(C_7)$$
    via a 113-digit witness in $C_7^{\boxtimes 220}$ (`portfolioCard = 74732706807043919643697829190664893546186880071325260826072346221160104101520910506260341279794670838950095660097`), plus `c7_lower_portfolio_gt_frontier` proving strict improvement of **`+0.0000054412`** over M4's `c7_lower_frontier` (`3.258822357711717`, `d=220`).
  - Closes **96.7%** of the gap from M4 to BPZ v2 (`3.258827985920007`, `d=500`, `native_decide`) at less than half the dimension ($d=220$ vs $d=500$) and with zero `native_decide`; honestly remains `1.870e-7` below BPZ v2 and `4.821e-6` below Tandon (`3.258832620353`, `d=500`, unrefereed preprint).
  - **Verified clean:** `lake build ShannonC7` (2,758 jobs, 0 errors, 0 warnings), `./scripts/verify_axioms.sh` (**0 forbidden tokens across 22 files; 3,747 total declarations / 609 public theorems kernel-replayed; axioms ⊆ [propext, Classical.choice, Quot.sound]**), `verify/run_e2e.sh --all --no-build` (**164/164 PASS**), `verify/run_e2e.sh --self-test` (**18/18 PASS**), and `verify_witness.py` PASS (locked `FrontierLower.lean` and `RESULTS.md` untouched).
  - **Failed / saturated lower-bound attempts (honest report):** `LayeredTuple` with 5D $b_0 \le 7$ (and even hypothetical $b_X = 8$) peaked at `3.258724`; automatic `LayeredTuple` from `prodXupg1` peaked at `3.25882689`; 3-way `prodCore3` + `Aux3_freeJ` peaked at `3.25882694`; `auxB` (`O=B`) caused Pareto-beam collapse to `3.258742`; $d=10$ surgical port-5/7 unlocking lost more `a₂`/`d₂` than gained; `Γ_Q^2` exact MIP at $d=10$ did not beat `134,753`; higher `Γ₆^⊠5` pullbacks did not exceed `3.258827798879807`. Reaching BPZ v2 / Tandon (`d=500`) requires heterogeneous multi-layer substitution machinery beyond 2-state `Γ₆`.
- [x] **Stretch / Task 5B (`α(C₇⁴) ≤ 112` & `≤ 114` feasibility probe)**: Conducted quantitative computational feasibility benchmarks on $C_7^{\boxtimes 4}$ (`2,401` vertices) anchored on the `1,016` canonical $C_7^{\boxtimes 3}$ 33-set orbits (`search/upper/c7_cube_33_orbits.txt`):
  - **Anchored LP relaxation obstruction:** Even after anchoring Band 0 to a canonical 33-set $R_o$ and adding all `4,830` geometric cuts (`2,401` $K_2^4$-cliques $\le 1$, `1,372` 3-tubes $\le 3$, `1,029` 10-slabs $\le 10$, `28` 33-bands $\le 33$), the exact HiGHS LP optimum remains identically **`115.500000`** on Orbits `#467`, `#0`, and `#100` (witnessed by the fractional point $x_{t,v} = \frac{1}{2} \mathbf{1}_{v \in R_o}$ across all 7 slices). Thus pure LP/Farkas certificates cannot even close $N=115$ ($\alpha \le 114$) without branching or higher-order SDP/Terwilliger cuts.
  - **CP-SAT & CDCL SAT (CaDiCaL 1.9.5) benchmarks:** CP-SAT with all 4,095 cuts on Orbit `#467` ($N=115$) stalled at 60 conflicts in 20.13s (`UNKNOWN`). Pure CaDiCaL 1.9.5 reached `1,000,000` conflicts in 26.49s (`BUDGET`) on Orbit `#467` for $N=115$ (exact profile `(16,17,16,17,16,17,16)`) and `500,000` conflicts in 12.69s (`BUDGET`) for $N=113$ (`(16,17,16,16,16,16,16)`), without refuting a single one of the `1,016` orbits.
  - **Exact 33-band transition branching (`N=115`):** Even under the strict subset `|B₀ ∩ B₁| = 17` (ignoring overlapping non-adjacent slices `|B₀ ∩ B₁| > 17`, up to `B₀ = B₁` with $\binom{33}{17} \approx 1.17 \times 10^9$ splits), Orbit `#467` has `8,484` `R₁` candidates (`3,012` distinct `(S₀,S₁)`) and Orbit `#0` has `3,228` (`1,173` distinct), with exact 128-bit Tomita branching factors `16→17`: avg `7.85–9.91` (max `60–150`) and `17→16`: avg `86.4–120.9` (max `215–309`).
  - **Conclusion:** Direct SAT/MIP/branch-and-bound refutation of $\alpha(C_7^{\boxtimes 4}) \le 114$ or $\le 112$ across all 1,016 orbits (and multi-profile $N=113$) is computationally intractable for direct pure-kernel Lean 4 replay without a dedicated SDP/symmetry-reduction certificate; `ShannonC7.alpha_c7_pow4_le_115` remains our certified pure-kernel upper bound on $C_7^{\boxtimes 4}$.

## Iteration Status
Current iteration: 1 / 32 (QUOTA ALERT on `M1_gen6` escalated to Sentinel at 06:09Z; `M4` Wave 8 & `E2E` Wave r14 still running; exact checkpoint persisted on disk!)

---

## Milestone M3 (`ComplementAndStructural`) — 2026-11-27T20:28:00Z

### Track L2 — Complement $\overline{C_7}$ Lower-Bound Breakthrough (`ShannonC7/ComplementLower.lean`)
- **Finite-power & asymptotic `PartGadget` records (beating Bohman–Holzman $17^{1/4} \approx 2.030543185$):**
  - Direct $d=5$ code (`C35`, `4orb+ext` in $\overline{C_7}^{\boxtimes 5}$): `alpha_c7_compl_pow5_ge_35` ($\alpha(\overline{C_7}^{\boxtimes 5}) \ge 35$) and `c7_compl_lower_35` ($35^{1/5} \le \Theta(\overline{C_7})$, $\approx 2.036168005$).
  - Pure-kernel `PartGadget` `(35, 1, 35, 23, 7, 5)` (`search/lower/compl_witnesses/compl_c7_d5_partgadget.json`) lifted via an 8-node `prodStd` + `prodXupg1` DAG to $d=140$ (`complFrontierCard = 17630403766597908028404660108047961464583300`):
    - `c7_compl_lower_frontier`: `2036581869953041 / 10^15 ≤ shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ` ($\approx 2.036581869953041$).
    - `c7_compl_lower_gt_bh`: `(17 : ℝ) ^ (1 / 4 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ`.
    - `c7_compl_lower_gt_35`: `(35 : ℝ) ^ (1 / 5 : ℝ) < shannonCapacity (SimpleGraph.cycleGraph 7)ᶜ`.
- **Supporting search tooling (`search/lower/compl_*`):** `compl_d5_sat.py`, `compl_d4_exact.cpp`, `compl_d5_search.cpp`, `compl_orbit_search.cpp`, `compl_d5_blowup.cpp`, `compl_d5_opt_gadget.cpp`, `compl_gadget_search.cpp`, `compl_gadget_search.py`, `compl_emit_lean.py`.
- **Honest open leads & dead ends:**
  - $d=3$: exact $\alpha(\overline{C_7}^{\boxtimes 3}) = 8$ (`OPTIMAL` via CP-SAT).
  - $d=4$: $K_3$-slice double counting gives $\alpha(\overline{C_7}^{\boxtimes 4}) \le 18$ across 4 canonical profiles; exact `17` vs `18` timed out $>90\text{s}$ on Profile 0, so exact $\alpha(\overline{C_7}^{\boxtimes 4}) \in \{17, 18\}$ remains open (discovered $d=4$ `PartGadget` `(17, 1, 17, 7, 5, 5)` reaching `2.03180354` at $d=64$, superseded by $d=5$).
  - $d=5$: exhaustive 5-orbit canonical scan (28 generators, 6,720 size-35 codes), `2.15M` 4-orbit extensions, 18,270 LNS steps, and 663k ILS steps achieved max `35` (`36..41` remain open). Pure 5-orbit `S35` failed `c=35` in `Aut`-scans and negation-symmetric ILS maxed at `33`/`34`, whereas non-orbit `C35` succeeded.
  - $d=6, 7$: orbit search + LNS reached `70` ($d=6$, `71..88` open) and `140` ($d=7$, `143..186` open).

### Track S1/S2 — Structural, Exact & Barrier Theorems (`ShannonC7/StructuralBounds.lean`, `ShannonC7/Tests/StructuralTests.lean`)
- **General odd-cycle square exactness:** `oddCycle_pow2_indepNum` and `oddCycle_pow2_indepNum_eq_div` prove $\alpha(C_{2k+1}^{\boxtimes 2}) = k^2 + \lfloor k/2 \rfloor = \lfloor k(2k+1)/2 \rfloor$ for all $k \ge 1$ (`1, 5, 10, 18, 27` for $k=1..5$), via `cycleGraph_sliceDoubleCount` and `oddCycle_indepNum` (correcting an earlier draft typo `k(2k+1) + ⌊k/2⌋`).
- **Fractional clique cover, Lovász complement & $\mathbb{Q}(\cos(\pi/7))$, torus packing & Rosenfeld equivalence:**
  - `FracCliqueCover`, `FracIndepSet`, weak duality, `shannonCapacity_le_fracCliqueCoverNum`, `IsVertexTransitive`, `c7_fracCliqueCoverNum` ($7/2$), `c7_compl_fracCliqueCoverNum` ($7/3$), and trig-free upper bounds `c7_upper_fracCliqueCover` ($\Theta(C_7) \le 7/2$) and `c7_compl_upper_fracCliqueCover` ($\Theta(\overline{C_7}) \le 7/3$).
  - `lovaszThetaOddCycle_mul_compl`, `lovaszThetaC7_mul_compl` ($\vartheta(C_7)\vartheta(\overline{C_7}) = 7$), `c7_shannonCapacity_mul_compl_le` ($\Theta(C_7)\Theta(\overline{C_7}) \le 7$), and exact $\mathbb{Q}(\cos(\pi/7))$ polynomial/cubic identities (`cos_pi_div_seven_inv_eq_poly`, `lovaszThetaC7_eq_poly_cos`, `lovaszThetaC7Compl_eq_poly_cos`, `lovaszThetaC7_sub_compl`, `lovaszThetaC7Compl_cubic`).
  - $2^d$-torus box packing (`torusBox`, `c7Pow_isIndepSet_iff_pairwiseDisjoint_boxes`, `c7Pow_volume_bound`, $L_\infty \ge 2$ via `c7Pow_isIndepSet_iff_linf_ge_two`), cohomomorphism monotonicity (`shannonCapacity_mono_cohom`), `c7_prod_compl_shannonCapacity_ge_seven`, clique/disjoint blowups, and Rosenfeld $k$-fold equivalence (`lexIndepBlowup_indepNum`, `fracCliqueCoverNum_le_of_lexBlowup_cliqueCover`, `exists_lexBlowup_cliqueCover_of_fracCliqueCover`).
- **Barrier & obstruction theorems:**
  - Unified primal/dual SDP (`lovaszTheta`, `schrijverTheta`, `SchrijverCert`, `indepNum_le_schrijverTheta`).
  - `Gilbert32` ($\mathrm{Fin}\,32$, Hamming distance $\in \{1,2\}$): `gilbert32_indep_four` ($\alpha = 4$), `gilbert32_sq_indep_twenty` ($\alpha(G_{32}^{\boxtimes 2}) \ge 20$), `gilbert32_schrijverTheta_eq_four` ($\vartheta'(G_{32}) = 4$), `gilbert32_schrijver_fails_submult` ($\vartheta'(G_{32})^2 = 16 < 20$), and `gilbert32_lovaszTheta_eq` ($16/3$).
  - `Haemers27` ($\mathrm{srg}(27,10,1,5)$) & `Schlafli27` ($\mathrm{srg}(27,16,10,8)$): `haemers27_minrank_le_seven` (all fields `F`; `= 7` for `haemers27FittingMatrix` under `[CharZero F]`), `haemers27_lovaszTheta_eq_nine` ($\vartheta = 9$), `haemers27_haemers_beats_lovasz` ($\Theta(H_{27}) \le 7 < 9 = \vartheta(H_{27})$), `schlafli27_exact` ($\alpha = \Theta = \vartheta = 3$), and `haemers27_schlafli27_gate_g3` ($7 \cdot 3 = 21 < 27$).
  - Bukh–Cox fractional Haemers bound (`FracHaemersRep`, `fracHaemers`, `shannonCapacity_le_fracHaemers`): `fracHaemers_oddCycle` ($\mathcal{H}_f^{\mathbb{F}}(C_{2k+1}) = (2k+1)/2$ for $k \ge 2$ over every field `F`), `fracHaemers_c7` ($7/2$), and `lovaszThetaC7_lt_fracHaemers_c7` ($\vartheta(C_7) < \mathcal{H}_f^{\mathbb{F}}(C_7)$).
- **Verified clean:**
  - `LEAN_NUM_THREADS=4 lake build ShannonC7.ComplementLower ShannonC7.StructuralBounds ShannonC7.Tests.StructuralTests`: **0 errors, 0 warnings** (`2752` jobs).
  - `./scripts/verify_axioms.sh --verbose ShannonC7.ComplementLower ShannonC7.StructuralBounds ShannonC7.Tests.StructuralTests`: **PASSED** (`784` total declarations / `117` public theorems across `3` modules; `0` forbidden tokens; `axioms ⊆ [propext, Classical.choice, Quot.sound]`).
  - `find verify -name "__pycache__" -o -name "*.pyc"`: empty.
  - (Pending M4 final integration: importing `ComplementLower` and `StructuralBounds` into `Main.lean` and updating `RESULTS.md`.)

---

## Milestone M1 (`LowerFrontier`) — 2026-11-27T22:15:00Z

### Track L1 — Heterogeneous Multi-Layer Substitution $d=620$ Lower-Bound Breakthrough (`ShannonC7/TandonLower.lean`)
- **New pure-kernel Lean 4 lower bound (`ShannonC7.TandonLower.c7_lower_m1` at $d=620$):**
  $$\frac{3258835618853760}{10^{15}} = 3.258835618853760 \le \Theta(C_7)$$
  certified via a 319-digit witness `m620Card` in $C_7^{\boxtimes 620}$ (`c7_lower_m1_card`, `c7_lower_m1_pow_le`, `c7_lower_m1_sharp`), strictly surpassing:
  - `PortfolioLower.lean` (`3.258827798879807`, $d=220$, `c7_lower_m1_gt_portfolio`),
  - BPZ v2 (`3.258827985920007`, $d=500$, `native_decide`, `c7_lower_m1_gt_bpz_v2`),
  - Tandon (`arXiv:2608.30273`, `3.258832620353266`, $d=500$, `c7_lower_m1_gt_tandon`).
- **New Lean 4 modules (pure kernel, zero `sorry` / `native_decide` / `partial`):**
  - `ShannonC7/LayeredSubstLower.lean`: pure-kernel multi-arity `Subst` / `Code` / `Realisation.multiSubst` infrastructure, `rfl`-certified BPZ substitution/code tables (`T2a_ok`, `T3b_ok`, `C4a_ok`, `S2a`, `S3b`, `K4a`), and `HetLeftInput` / `Realisation.hetGao` / `w_hetGao` / `hetGao_P_O_eq`.
  - `ShannonC7/TandonDataLower.lean`: pure-kernel 5D tries (`tB5`..`tX15`), `T5_fn` / `T5_inv`, 20-set 5D rectangle partition, 4-bit closed-neighborhood signatures, and `Vec16` histogram lemmas.
  - `ShannonC7/TandonLower.lean`: in-kernel certificate proofs of `C₁ = 27,488` (`J10_out_card`), `C₂ = 12,839,823` (`J15_out_card`), and `C₄ = 841,760,069,965,664` (`J30pp_out_card`), building `R40_s0`, `R65_s1`, `R50_s2`, `R155 = S3b(R40_s0, R65_s1, R50_s2)`, and `m620Card_le_pi` (`K4a(R155^4)`).
  - `ShannonC7/Tests/TandonLowerTests.lean`: contract checks, layer weights ($d = 5..155$), strict improvement & sharpness checks, and `#print axioms`.
- **Supporting witness & verification tooling (`search/lower/`):**
  - `search/lower/witnesses/m1_tandon_d620.json`, `search/lower/verify_m1_tandon.py`, `search/lower/M1_SEARCH_NOTES.md`.
- **Honest dead-end summary (`search/lower/M1_SEARCH_NOTES.md`):**
  - Exhaustive `64,538,880`-automorphism `Aut(C_7^5)` 10D `T'` scan peaked at `27,480` (none `> 27,480`).
  - Exhaustive `282,475,249`-vertex 10D `0`/`1`-tight swap scan on `J^+` found `0` improvements beyond `C₁ = 27,488`.
  - Track S1 5D probes (`PortSystem.ofColoring` on `R_{5,7}` / `R_9` peaked at `314`/`313`; `AuxPartition` ILS capped at `322`; `C_7^5` MIS probe peaked at `367`; non-367 `b >= 8 + 11*(367-a)` ILS peaked at `3625 < 4045`).
  - Track S2 `Γ_Q^⊠2` exact CP-SAT optimum `= 134,689 < 134,753 = |I₁₀|`.
  - `S3` / `K4` CP-SAT over `Letter.sep` and `1,036`-point asymmetric `K4a` coordinate polish yielded no improvement over `S3b` + `K4a`.
- **Verified clean:**
  - `LEAN_NUM_THREADS=4 lake build ShannonC7.LayeredSubstLower ShannonC7.TandonDataLower ShannonC7.TandonLower ShannonC7.Tests.TandonLowerTests`: `2059` jobs, `0` errors, `0` warnings.
  - `./scripts/verify_axioms.sh --verbose ShannonC7.LayeredSubstLower ShannonC7.TandonDataLower ShannonC7.TandonLower ShannonC7.Tests.TandonLowerTests`: **PASSED** (`1672` total declarations, `530` public theorems, `0` forbidden tokens, `axioms ⊆ [propext, Classical.choice, Quot.sound]`).
  - `python3 -B search/lower/verify_m1_tandon.py`: **PASSED** (`C1=27488`, `C2=12839823`, `C4=841760069965664`, 319-digit `M620`, `3.258835618853760`).
  - `find verify -name "__pycache__" -o -name "*.pyc"`: empty.
  - (Pending M4 final integration: promoting `ShannonC7.TandonLower.c7_lower_m1` into `ShannonC7/Main.lean`, `RESULTS.md`, and `verify/cross_check.py`, and updating the default `180s` timeout in `verify/` since the full 29-module `./scripts/verify_axioms.sh` audit takes `~224s`.)

---

## Milestone M2 (`UpperFrontier`) — 2026-11-28T21:43:37Z

### Track M2_U2 — Quartet & Quintet Finite-Power Breakthrough (`ShannonC7/AlphaC7Quad.lean`)
- **New pure-kernel Lean 4 upper bounds (tightening $C_7^{\boxtimes 4}$ from `115` to `114` and $C_7^{\boxtimes 5}$ from `401` to `399`):**
  - `ShannonC7.alpha_c7_pow4_le_114 : (strongPowPi (SimpleGraph.cycleGraph 7) 4).indepNum ≤ 114`
  - `ShannonC7.alpha_c7_pow5_le_399 : (strongPowPi (SimpleGraph.cycleGraph 7) 5).indepNum ≤ 399` (via `alpha_c7_pow5_le_of_pow4`)
  - Implemented in `ShannonC7/AlphaC7Quad.lean` (`29,209` lines, `21.10 MB`, `Elab.async false`) + `ShannonC7/Tests/AlphaC7QuadTests.lean` (`47` lines, `5` test theorems), deterministically generated by `search/upper/u2_gen_alpha_quad_lean.py` via 33-band `c7QuadIsoPi` + `BitStream60` SWAR CSP (`checkCspBS_sound`) + Orbit `#206` (`0xe4ccd6ac`) `Aut3` stabilizer (`|Stab|=3`) symmetry.
  - Pure-kernel hygiene: `11,245` module declarations, `0` `sorry`, `0` `native_decide`, `0` `partial`, `axioms ⊆ {propext, Classical.choice, Quot.sound}` (`7` audited public theorems).
- **Honest Phase 2 refutation telemetry (`search/upper/u2_refute_n115.cpp`, `u2_refute_n114.cpp`, `u2_refute_n113.cpp`, `u2_telemetry.json`):**
  - $N=115$: completely refuted (`1,016` orbits, `364` `Aut2`-canonical `U`s / `3,170` splits, `101,324` CSP nodes → Orbit `#206` stabilizer contradiction).
  - $N=114$ ($D_{\max}=3$, `8` profiles): `4,178,974` partial splits across `237` orbits in `60s` (`~18M+` extrapolated; unbounded 6-thread run stopped at `51m56s` / `2.64 GiB` RSS).
  - $N=113$ ($D_{\max}=5$, `38` profiles): `25,126,964` partial splits across `6` partial orbits in `60s` (`8.30 GiB` RSS).
  - Both $N=114$ and $N=113$ hit a genuine combinatorial wall under raw 33-band window-CSP and remain open for future multi-band/SAT/ILP work.

### Track M2_U1 — Symmetrized SDP Barrier (`search/upper/u1_*.py`)
- **Honest negative SDP barrier across `(ℤ/7ℤ)^d ⋊ B_d`-symmetrized hierarchies (`u1_scheme_sdp.py`, `u1_terwilliger_las15.py`, `u1_anchored_sdp.py`, `u1_verify_sdp.py`):**
  - Single-step Bose–Mesner: $\vartheta = \vartheta' = \vartheta^+ = N_+ = \vartheta(C_7)^d$ (`121.15219320` on $C_7^{\boxtimes 4}$, `401.94265851` on $C_7^{\boxtimes 5}$); unanchored `Las_1 + N_+ + RLT` = `115.50000001` ($d=4$) and `401.94266451` ($d=5$).
  - `G_d` `S_3`-invariant `Las_{1.5}`: `10.01049793` ($d=2$), `34.63807519` ($d=3$), `119.93944398` (pure $d=4$), `115.50000158` ($d=4$ + `N_+` + RLT), `401.94277612` ($d=5$ restricted dual UB).
  - `R_o`-anchored `Las_1`: `14/14` runs across `#467, #206, #542, #577, #781, #0, #17` (`s0 ∈ [14,16]` & `s0=16`) pinned at `115.000000` (rigorous dual UBs `115.00002422`–`115.05869666`; `#467` `86,696`-cut stress test `115.00003087`).
  - Barrier rule (`< 115.0` on $d=4$ or `< 401.0` on $d=5$): `triggered = False`; `ShannonC7/SdpUpper.lean` properly not created.

### Track M2_U3 — Asymptotic Frontier Probe (`search/upper/u3_asymptotic_probe.py`)
- **Honest negative asymptotic barrier across `23/23` multi-copy / tensor-spectral candidates (`u3_asymptotic_probe_results.json`):**
  - Evaluated all `23` candidates against `search/upper/obstruction_testbed.py` Gates G1–G4 (`K2`, `C5`, `Gilbert32`, `Haemers27`, `Schlafli27`, `C7`, `C7_compl`, `C7_sq`): `15 FULL_PASS` (every compliant functional satisfies `≥ ϑ(C_7) = 3.317667`), `8 FAIL`, `0` breakthroughs (`breakthrough_trigger == False`; zero Lean files modified).

### Verified Clean & Pending M4 Integration Items
- **Verified clean:**
  - `flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 lake build`: `2767` jobs, `EXIT=0`.
  - `flock -w 7200 /tmp/shannon_lake.lock env PATH="$HOME/.elan/bin:$PATH" LEAN_NUM_THREADS=1 ./scripts/verify_axioms.sh`: **PASSED** (`17,448` total declarations / `1,263` public theorems across `31` modules; `0` forbidden tokens; `axioms ⊆ [propext, Classical.choice, Quot.sound]`; `2296.17s`).
  - `find verify -name "__pycache__" -o -name "*.pyc"`: empty.
- **Pending M4 (`FinalIntegrationAndPush`) action items:**
  - Clean up non-fatal warnings in `ShannonC7/AlphaC7Quad.lean` (exponent-threshold `256 < 343` and minor tactic linter warnings).
  - Fix `verify/common.py:761` (`run_verify_axioms_script`) default `--lean-timeout 180s` vs `~38 min` full 31-module `./scripts/verify_axioms.sh` replay in `verify/run_e2e.sh` (which caused `161/164 PASS` + `3` `[TIMEOUT]`s on `T1-F14-03`, `T3-P15`, `T4-W07` under default 180s).
  - Sync `ShannonC7/FinitePowerUpper.lean` / `ShannonC7/Main.lean` / `RESULTS.md` / `verify/tiers/tier4.py` / `README.md` / `CONTRIBUTING.md` with `alpha_c7_pow4_le_114` and `alpha_c7_pow5_le_399` (alongside M1/M3 exports).

## Milestone M4 (FinalIntegrationAndPush)

- **Zero-Warning Lean Build (32/32 modules, 0 warnings, 0 errors)**:
  - Fixed all 115 compiler/linter warnings in `ShannonC7/AlphaC7Quad.lean` cleanly at generator sources (`/mnt/nvme2tb/shannon_upper_scratch/u2_build/sec4_base_flat.lean`, `gen_sec4_v3.py`, `gen_sec5_v2.py`) and added sanity assertions (`set_option exponentiation.threshold 2048` present, `push_neg` absent) in `search/upper/u2_gen_alpha_quad_lean.py` (`29,208` lines). Verified byte-for-byte deterministic regeneration (`SHA256`: `3d9c9bbd9ed73160f0a10cada7c68707ac299233f9e3b11240c4a44789168b87` for `AlphaC7Quad.lean`, `21a728b1e3a55a311fdefba3248b52a29c4f35521223f3eea4d5d5f98f025ccd` for `Tests/AlphaC7QuadTests.lean`).
  - Fixed docstring inaccuracy in `ShannonC7/StructuralBounds.lean:46` (`Hamming distance ∈ {1, 2}`, matching `def gilbert32`).
  - Full `lake build` (`LEAN_NUM_THREADS=1`) completed cleanly (`2768` jobs, `32/32` `.trace` files with `0` warnings and `0` errors).
- **`ShannonC7/Main.lean` & `ShannonC7/Tests/MainTests.lean`**:
  - Integrated `TandonLower`, `AlphaC7Quad`, `ComplementLower`, `StructuralBounds` alongside `Core`, `FrontierLower`, `PortfolioLower`, `FinitePowerUpper`.
  - Upgraded `c7_shannonCapacity_sandwich` (`ShannonC7/Main.lean:73–76`) via `c7_lower_m1` and `c7_upper_lovasz` to `3258835618853760 / 10^15 ≤ Θ(C_7) ≤ lovaszThetaC7` (`ϑ(C_7) = 7 cos(π/7) / (1 + cos(π/7)) < 3317667207395 / 10^12 ≈ 3.317667207394`, via `c7_upper_rational`).
  - Upgraded `c7_compl_sandwich` (`ShannonC7/Main.lean:89–93`) via `c7_compl_lower_frontier` and `c7_compl_upper_lovasz` to `2036581869953041 / 10^15 ≤ Θ(\overline{C_7}) ≤ 1 + (Real.cos (Real.pi / 7))⁻¹` (`1 + sec(π/7) ≈ 2.109916264175`, alongside trig-free `c7_compl_upper_fracCliqueCover : Θ(\overline{C_7}) ≤ 7 / 3`).
  - Added `c7_lower_hierarchy`, `c7_compl_sandwich_gt_bh`, `c7_pow4_sandwich` (`108 ≤ α(C_7^4) ≤ 114`), and `c7_pow5_sandwich` (`367 ≤ α(C_7^5) ≤ 399`).
  - Added `ShannonC7/Tests/MainTests.lean` checking main theorem signatures and `#print axioms`.
- **Verification Harness, Documentation & Gate Results**:
  - Added `axioms_timeout: int = 3600` (`--axioms-timeout`) in `verify/common.py` and `verify/runner.py`, keeping `scripts/verify_axioms.sh` Stage 1/2/3 trust-level-0 replay and `lean_timeout = 180` (`verify/e2e_audit.lean`) intact while fixing the `180s` `verify_axioms.sh` timeout.
  - Synchronized `verify/e2e_audit.lean` (`52` `#print axioms` declarations), `verify/cross_check.py`, `verify/self_test.py`, `verify/tiers/tier{1,3,4}.py` (`37` deliverables in `T4-W08`), `RESULTS.md`, `search/lower/LOWER_RESEARCH_REPORT.md`, `search/upper/UPPER_RESEARCH_REPORT.md`, `PROJECT.md`, `HANDOFF.md`, `README.md`, `TEST_INFRA.md`, `TEST_READY.md`, and `docs/notes/progress.md`.
  - **Verified clean:** `lake build` (`2768` jobs, `0` errors, `0` warnings; `32/32` `.trace` clean), `verify/run_e2e.sh --self-test` (`18/18 PASS`), `verify/run_e2e.sh --all --no-build` (`164/164 PASS`, incl. `T1-F14-03` full `./scripts/verify_axioms.sh` Trust-Level-0 replay), `verify_witness.py` (`--self-test` `75/75` + `frontier_c7_d220_partgadget.json` PASS), `verify_m1_tandon.py` (PASS), and `verify/` free of `__pycache__` / `.pyc`.

---

## Milestones M5 & M6 (Post-M4 Research Pivot & Track C Batch Integration)

- **Milestone M5.1 (`N=114` C++ SAT/CSP Refutation — Paused & Pivoted to Track C):**
  - High-memory multi-band / SAT attempts at refuting $\alpha(C_7^{\boxtimes 4}) = 114$ hit a severe combinatorial explosion and did not close $N = 114$. The Lean-certified finite-power bounds remain $108 \le \alpha(C_7^{\boxtimes 4}) \le 114$ and $367 \le \alpha(C_7^{\boxtimes 5}) \le 399$ (`ShannonC7/AlphaC7Quad.lean`).
- **Milestone M5.2 (`SlicePotentialBarrier.lean`):**
  - Formalized the general `1/2` cyclic slice-potential barrier (`slicePotential_barrier`, `c7_slicePotential_barrier`, and concrete `d = 1..3` instantiations `c7_slicePotential_barrier_pow1..3`) proving that any cyclic `t -> t+1` slice-potential proof yields at most $p \cdot \mu \ge \frac{p}{2} \alpha(G)$, explaining why naive greedy slice-by-slice potential bounds stall and cannot break $n/2$ on $C_7$.
- **Milestone M6.1 (`ParityPeakLower.lean`, `ParityPeakDataLower.lean`, $d = 660$ Lower-Bound Frontier):**
  - Upgraded the Lean-certified lower bound in `ShannonC7/Main.lean` (`c7_shannonCapacity_sandwich` and `c7_lower_hierarchy_extended`) from `3258835618853760 / 10^15` ($d = 620$) to `3258838060196637 / 10^15` ($d = 660$) via `shannon_capacity_c7_lower_parity_peak`: `T4`-twisted `C_1' = 27,488`, parity-weighted 4D `C_4' = 841,760,071,521,787` (`+1,556,123` over Tandon's `C_4`), and non-uniform `C_5` composition over `(114, 154, 114, 154, 124)` (339-digit cardinality `m660ParityCard`).
  - Strictly surpasses `TandonLower` (`c7_lower_parity_peak_gt_m1`) and external `c7_proof_bundle` Theorem B (`3.258838060196527`, `c7_lower_parity_peak_gt_bundle_m660`).
  - Landed independent verifier `search/lower/verify_parity_peak.py` and witness `search/lower/witnesses/winner_c5_nonunif.json`.
- **Milestone M6.2 (`MinrankLower.lean`, `search/upper/verify_lrat.py`):**
  - Pure-kernel `sac_refutation_sound` certifies universal-field Haemers minrank lower bounds: `haemers_minrank_c7_pow2_ge_twelve` ($\operatorname{minrk}_F(C_7^{\boxtimes 2}) \ge 12 > \vartheta(C_7^{\boxtimes 2})$) and `haemers_minrank_c7_pow3_ge_thirtyfive` ($\operatorname{minrk}_F(C_7^{\boxtimes 3}) \ge 35$) over ANY field `F`.
  - **Honest scope note (`THM-C7-09`):** External bundle `c7_proof_bundle` (`external/c7_proof_bundle/`) contains a SAT/LRAT proof claiming $\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \ge 36$; that `>= 36` bound holds **only over $\mathbb{F}_2$** (`ZMod 2`), is verified by `search/upper/verify_lrat.py`, and is NOT formalized in Lean 4 or claimed over arbitrary fields `F`.
- **Milestone M6.3 (`AsymptoticSpectrumProbe.lean`, `M6_3_UPPER_REPORT.md`):**
  - Formalized three Strassen / Vrana / Schrijver asymptotic-spectrum barrier theorems: Barrier B3 (`lovaszTheta_lexIndepBlowup`: $\vartheta(G[\overline{K_s}]) = s\,\vartheta(G)$), projective-rank obstruction (`projRank_c7_ge_seven_halves`), Barrier B5 (`c7_pow_schrijverTheta_eq`: $\vartheta'(C_7^{\boxtimes d}) = \vartheta(C_7)^d$ via `c7NonnegPrimal`), and Barrier B2 (`vrana_vt_simplex_collapse`: Jensen-concave $\operatorname{Aut}(G)$-invariant functionals collapse at the uniform distribution).
  - Evaluated `9/9` asymptotic spectrum / Lovász-type probes (`search/upper/m6_3_consolidated_results.json`, `search/upper/M6_3_UPPER_REPORT.md`); `0` breakthroughs beat $\vartheta(C_7)$ (`vrana_max_P_min_TH_Hf = 26.842031 < 27.0` on `disjoint_union_2H27_U_3S27`).
- **External Bundle:** Landed verified non-oversized artifacts (`<= 50 MB`) from `c7_proof_bundle` under `external/c7_proof_bundle/`.

---

## Milestone M7 (`M7_FinalPush`: `Pow6Lower`, `J₁₀^{++}` & `RESEARCH_BREAKTHROUGHS.md`)

- **`ShannonC7/Pow6Lower.lean` (`α(C₇^⊠6) ≥ 1,109`):** Pure-kernel `Trie7 6` certification (`alpha_c7_pow6_ge_1109`) of `best_d6_1109.json`, re-exported via `ShannonC7/Main.lean` (`c7_pow6_lower`) and audited in `MainTests.lean` and `verify/e2e_audit.lean`.
- **`ShannonC7/J10ppDataLower.lean` + `ParityPeakDataLower.lean` + `ParityPeakLower.lean` (`d = 660`, `3258838085571675 / 10^15`):** Pure-kernel certification of the `134,753`-vertex `J₁₀^{++}` parity-peak core (`90` pairwise-separated rectangles, `C₁ = 27,488`, `J10pp_in = 107,265`, `C₂ = 12,839,823`, `C₃ = 14,046,705`, `C₄ = 842,152,880,291,812`, `C₅ = 44,533,418,777,857,086,691,200`, `339`-digit `m660Card`) under uniform `T₅`, establishing `3258838085571675 / 10^15 ≤ Θ(C₇)`.
- **`docs/notes/RESEARCH_BREAKTHROUGHS.md`:** Consolidated Track A/B/C discoveries, unformalized C++/SAT results (`n113_solver.cpp` exhaustive `N = 113` refutation giving unformalized `α(C₇^⊠4) ≤ 112` / `α(C₇^⊠5) ≤ 392`; `CaDiCaL` `minrk_{F₃}(C₇^⊠2) ≥ 13`), Bukh–Cox analytic minrank corollary (`≥ 13` at `k=2`, `≥ 43` at `k=3`), `35` Track B gate evals (`0` breakthroughs), and Barriers B6–B10 with SHA-256 artifact inventory.

---

## Milestone M9 (`M9_W2BCertification`: Pure-Kernel `W2-B` & Wave 2 Consolidation)

- **`ShannonC7/W2BJ10Data.lean` + `ShannonC7/W2BJ15Data.lean` + `ShannonC7/W2BLower.lean` (`d = 660`, `3258838151461088 / 10^15 ≤ Θ(C₇)`):**
  - Pure-kernel Lean `4.32.2` certification of the Wave 2-B `J₁₀^{W2B}` (`134,753` vertices, `86` `st10`-split rectangles over `152` `Trie7 5` sets, `C₁ = 27,488`, `p₁ = 104,785`, `p₃ = 2,480`) + `J₁₅^{W2B}` `Γ₁₅³` (`339` blocks over `15` `g15` tries [`742` multiset vertex sum / `710` distinct 5D vertices], `49,496,279` vertices, `12,843,088` clean under `(T₀, T₄, T₄)` — i.e., `(T_0, T_1, T_2)` with `T₁ = T₂ = T₄` from `TandonDataLower`/`ParityPeakLower` — giving `C₂ = 12,839,823`, `C₃ = 14,046,885`, `C₄ = 842,153,256,554,016`, `C₅ = 44,533,437,908,687,626,600,716`, `339`-digit `m660Card_w2b`), strictly surpassing M7 (`c7_lower_w2b_gt_parity_peak`) by `+6.5889413 × 10⁻⁸`.
  - Generated reproducibly via `search/lower/gen_w2b_lean.py`; integrated into `ShannonC7/Main.lean` (`c7_shannonCapacity_sandwich`, `c7_lower_hierarchy_w2b`, keeping `c7_lower_hierarchy` & `c7_lower_hierarchy_extended` intact), `ShannonC7/Tests/MainTests.lean`, `ShannonC7/Tests/W2BLowerTests.lean`, `verify/e2e_audit.lean`, `verify/cross_check.py`, `verify/self_test.py`, and `verify/tiers/tier{1,3,4}.py` while keeping `.lake/build/lib/lean/ShannonC7/AlphaC7Quad.olean` SHA-256 unchanged (`67f2bd77452f767aaf9be53ff0b9333cf93e46586f37c1de34245791ee152dde`).
- **Wave 2 (`W2-A..D` & `consult_geodesic`) Honest Documentation (`docs/notes/RESEARCH_BREAKTHROUGHS.md`):**
  - Documented `W2-A` `d = 8, 9` UOR/geometric/algebraic hierarchy (`12,111` `I₅⊠I₃` `100%` rigid, `Deep_CD_Octonion_AutI4 = 10,981` [witness `10,762`], `SelfDual [8,4]_{F_7} = 9,604`), `W2-B` `Γ_fine` unformalized ceiling (`3.2604062`) & `S3b₁₅`/`Γ₁₅²`/`Γ₁₅³->Γ₁₅` collapses, `W2-C` `3^d`/`5^d` Lovász-umbrella resolution + `M_mixed` (`63.5%–90.9%` Parseval energy) + Bose–Mesner/RLT collapse, `W2-D` `0/14` upper breakthroughs across Barriers B11–B15 (`49` total gate evals across B1–B15), and `consult_geodesic` closure of zero-locus, Ihara-zeta Ramanujan, and `SPD(n)` Lovász-face geodesics.
