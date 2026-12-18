# Research Archives Directory Index (`research/`)

Every campaign folder in `research/`, grouped by phase in date order: **65 folders, 10,386 tracked files** (as of 2026-12-17).

- **Current campaign:** [`c7_grand_blackboard_2026_12_17/`](c7_grand_blackboard_2026_12_17/) (Wave 6 is the latest). Live state: [`memory/WORKING_STATE.md`](../memory/WORKING_STATE.md) §4.
- **Never rename or move these folders.** 3,822 tracked files hardcode `research/<campaign>/` paths (scripts, JSON manifests, reports). Start new work in a new folder and add a row here.
- **Read-only (closed):** every `stage*` folder and `socratic_step12`–`socratic_step18` (see `CLAUDE.md`). `stage26_theta_c7/scratch/` is the shared `TMPDIR` and must be left empty.
- **Before `research/`:** the Nov 28–29 work is in `external/c7_proof_bundle/` (certificates), `search/lower/` (lower-bound search) and `verify/` (tiered audit harness).

| Phase | Dates (Dec 2026) | Folders |
| :--- | :--- | :--- |
| 1. Spectral conservation, upper-bound atlas, new-math cycles | 1–7 | `discovery_v5_archive`, `upper_attack_v6`, `c7_new_math`, `c7_frontier_v2` |
| 2. First-principles discovery stages | 5–9 | `stage7` – `stage23` |
| 3. Direct charter probes | 9 | `stage24_direct`, `charter_p1` – `charter_p4` |
| 4. Specialized deep attacks | 9–10 | `asymptotic_dual_attack`, `boolean_3wave_attack`, `saturn_geometry_c7`, `linear_code_gateway`, `linear_code_gateway_v2`, `gen25_linear_exact_attack`, `gen26_saturation_and_branch3`, `stage25_theta_c7` |
| 5. Exact-Θ stages | 10–14 | `stage26_theta_c7` – `stage41_las2_decision_spectral_and_u_dual` |
| 6. Socratic steps | 14–17 | `socratic_step12_triad` – `socratic_step23_convocation` |
| 7. Latest campaigns | 16–17 | `operation_c7_crash`, `c7_discovery_lab`, `c7_grand_blackboard_2026_12_17` (current) |

Cross-campaign syntheses:
- [`README.md`](../README.md) — certified results dashboard and repository overview
- [`docs/BREAKTHROUGHS.md`](../docs/BREAKTHROUGHS.md) — breakthroughs and new results
- [`docs/OPEN_PROBLEMS.md`](../docs/OPEN_PROBLEMS.md) — open mathematical and formalization frontiers
- [`docs/LEAN_VERIFICATION.md`](../docs/LEAN_VERIFICATION.md) — certified Lean 4 library vs. prototypes
- [`docs/REASSESSMENT_2026-12-17.md`](../docs/REASSESSMENT_2026-12-17.md) — step-back review after Operation C₇ Crash
- [`docs/RESEARCH_CHRONICLE.md`](../docs/RESEARCH_CHRONICLE.md) — taxonomy of everything tried (large: search it with `scripts/archive_search.py`)

---

## Phase 1 — Spectral Conservation, Upper-Bound Barrier Atlas & New-Math Cycles

| Directory | Files | Focus & Key Verified Outcomes | Primary Reports / Indexes |
| :--- | ---: | :--- | :--- |
| [`discovery_v5_archive/`](discovery_v5_archive/) | 9 | Active-mode Fourier conservation law, `92% -> 99.33%` $\{\pm 3\}$-kernel dominance (`S_10 = 134,753`), 486-orbit $C_7^4$ size-108 atlas, Stage 2 `M1–M6` upper-bound closures. | [`LEDGER_V5.md`](discovery_v5_archive/LEDGER_V5.md), [`stage1_spectral_report.md`](discovery_v5_archive/stage1_spectral_report.md), [`stage2_upper_report.md`](discovery_v5_archive/stage2_upper_report.md) |
| [`upper_attack_v6/`](upper_attack_v6/) | 767 | Generations 1–24 systematic upper-bound attack: exact $\Theta_{\mathrm{lin}}(C_7^c) = 7^{1/3}$ (`Thm G13`), `Thm S42` ($A_2$ unit lattice), `Thm S48'` ($N_+^{o(n)}$), `Thm W26.1` ($s$-tensors), `Thm W2-12/13/15` (9 3-tensor Haemers functionals), `Thm W32.3` complement-sacrifice window, `Thm W2-21` (Holevo–RI ONB collapse), `Thm G78(b)–(c)`. | [`PRIOR_BARRIERS_INDEX.md`](upper_attack_v6/PRIOR_BARRIERS_INDEX.md), [`RESEARCH_LOG.md`](upper_attack_v6/RESEARCH_LOG.md), [`gen24/CROSS_POLLINATION.md`](upper_attack_v6/gen24/CROSS_POLLINATION.md) |
| [`c7_new_math/`](c7_new_math/) | 700 | Cycles 1–38 invention lab: all-field fractional Haemers collapse, OpenAI 2026 Family 379 Euclidean mean-width evaluation, matmul-free ternary mod-256 engine (`cycle16`), seeded CVZ 3-tensor & 3-point SDP ablations. | [`PRIOR_WORK_ARCHIVE_INDEX.md`](c7_new_math/PRIOR_WORK_ARCHIVE_INDEX.md), [`cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md`](c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md) |
| [`c7_frontier_v2/`](c7_frontier_v2/) | 1,121 | Waves 1–6, Seminars 1–4, Stages 3–6: asymmetric copositive collapse, RTX 4090 bit-sliced ternary `XOR+POPCOUNT` engine (`14.15 TOPS`), Fubini sinc-damping law, 10D ILS & `baseR5` port rigidity. | [`CORE_THEORY_MAP.md`](c7_frontier_v2/CORE_THEORY_MAP.md), [`stage6/STAGE6_SYNTHESIS.md`](c7_frontier_v2/stage6/STAGE6_SYNTHESIS.md), [`THEORY_LEDGER.md`](c7_frontier_v2/THEORY_LEDGER.md) |

---

## Phase 2 — First-Principles Discovery Stages (`stage7` – `stage23`)

| Directory | Files | Focus & Key Verified Outcomes | Primary Reports & Lean Prototypes |
| :--- | ---: | :--- | :--- |
| [`stage7/`](stage7/) | 26 | Refined/asymmetric BPZ sub-alphabets, `HE0_2541` GPU search, Pisot mean-defect analysis. | [`lb_refined_bpz/REPORT.md`](stage7/lb_refined_bpz/REPORT.md), [`ub_pisot_meandef/REPORT.md`](stage7/ub_pisot_meandef/REPORT.md) |
| [`stage8/`](stage8/) | 20 | Cold non-`H_705` $d=6$ cores, shared-vertex spatial fiber Bernoulli closure, degree-3/4 clique copositive tensors. | [`lb_d6_and_cold_cores/REPORT.md`](stage8/lb_d6_and_cold_cores/REPORT.md), [`ub2_degree3_tensor/REPORT.md`](stage8/ub2_degree3_tensor/REPORT.md) |
| [`stage9/`](stage9/) | 2 | **`Wave26Lower` (`3.258840066218353`, $d=340$)** design & promotion report. | [`wave26_lower/REPORT.md`](stage9/wave26_lower/REPORT.md) |
| [`stage10/`](stage10/) | 21 | 32 invariant classes, clique $m$-tensor CVZ closure, `H1–H4` & 2D-plaquette quotients, binary bispectrum. | [`FINAL_REPORT.md`](stage10/FINAL_REPORT.md) |
| [`stage11/`](stage11/) | 39 | 5-way adversary closures (`O1–O5`, Tseitin, `GR_m`, Lozanovskii), iterated `S3b` & `GLC_d`/`MAQ_d` pincer. | [`STAGE11_CONVERGENCE_MEMO.md`](stage11/STAGE11_CONVERGENCE_MEMO.md), [`STAGE11_STAGE3_REPORT.md`](stage11/STAGE11_STAGE3_REPORT.md) |
| [`stage12/`](stage12/) | 541 | Copy-Lemma/$\overline{\Gamma^*}$, complex border rank, continuous $\mathbb{T}_7^d$ MD Moiré trap, non-abelian wreath orbits. | [`STAGE12_SYNTHESIS_REPORT.md`](stage12/STAGE12_SYNTHESIS_REPORT.md) |
| [`stage13/`](stage13/) | 29 | Non-Hilbertian $\ell_p$/Orlicz/CAT(0), $\Theta_{\mathbb{Z}}$, $m$-OGP, `G28`/`G310` Gates 1–2. | [`STAGE13_CONVERGENCE_MEMO.md`](stage13/STAGE13_CONVERGENCE_MEMO.md), [`stage3_gate1_g310/GATE1_REPORT.md`](stage13/stage3_gate1_g310/GATE1_REPORT.md) |
| [`stage14/`](stage14/) | 21 | `O(d)`-moment Galois $\hookrightarrow \mathrm{Las}_m$, 5-Class `[GAP-UB2]`, `Gate LB-1` (`11.8B` GPU `[13,8]_7` scan), conditional Lean scaffolds. | [`STAGE14_CONVERGENCE_MEMO.md`](stage14/STAGE14_CONVERGENCE_MEMO.md), [`lean_proto/Stage14UB.lean`](stage14/lean_proto/Stage14UB.lean) |
| [`stage15/`](stage15/) | 27 | Hypercontractivity/KKL/PFR, Class-6 `Thm A1`/`B3`, $\mathbb{Z}_{49}$ Gray & `SL(2,7)` closures, catalytic ceiling. | [`STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md`](stage15/STAGE15_SYNTHESIS_AND_EXECUTION_PLAN.md), [`lean_proto/Stage15UB.lean`](stage15/lean_proto/Stage15UB.lean) |
| [`stage16/`](stage16/) | 128 | Sum-free cubic skewness, pure non-SAT $\alpha(C_7^3) \le 33$, Fourier-deflated GPU polish (`1,109/3,686/12,111`), `Sep18`. | [`STAGE16_CAMPAIGN_REPORT.md`](stage16/STAGE16_CAMPAIGN_REPORT.md), [`lean_proto/Stage16UB.lean`](stage16/lean_proto/Stage16UB.lean) |
| [`stage17/`](stage17/) | 72 | Dilute-phase projected Bernoulli mirage sealed ($d_{\mathrm{peak}} = 11 \to 0$), cyclic sparse-carry quotients. | [`STAGE17_INVENTION_DOSSIER.md`](stage17/STAGE17_INVENTION_DOSSIER.md), [`lean_proto/Stage17UB.lean`](stage17/lean_proto/Stage17UB.lean) |
| [`stage18/`](stage18/) | 161 | `Iso V/VI`, `Door C2'` bases, `H_40` hole-punch cavities, `VT_C5` catalytic record. | [`STAGE18_DOSSIER.md`](stage18/STAGE18_DOSSIER.md), [`lean_proto/Stage18UB.lean`](stage18/lean_proto/Stage18UB.lean) |
| [`stage19/`](stage19/) | 230 | Strict vector colorings, universal $d \le 4$ phase-multiplicative no-go, `Bilinear Iso VII`, `Thm B5`, shift-equivariant catalysis seal. | [`STAGE19_RESET_BRIEF.md`](stage19/STAGE19_RESET_BRIEF.md), [`lean_proto/Stage19C2.lean`](stage19/lean_proto/Stage19C2.lean) (`0 sorry`) |
| [`stage20/`](stage20/) | 228 | **$\Theta(\overline{C_7}) \ge 2.056599295$ world record** (`champR8`, promoted to `Stage20Records.lean`), PDA/Dyck CFG & torus-shear seals. | [`STAGE20_SUMMARY.md`](stage20/STAGE20_SUMMARY.md), [`lean_proto/Stage20C2.lean`](stage20/lean_proto/Stage20C2.lean) (`0 sorry`) |
| [`stage21/`](stage21/) | 198 | **$\alpha(C_7^{8,9,18,19})$ records**, **all-field `Conj B2.3` refutation (`Cay(41)^c`)**, **equivariant topology/Fadell–Husseini seal (`p7_multilinear_biclique_separation`)**, Paley lifts (promoted to `Stage21Records`/`Stage21C2Records`). | [`cycle1/audit_c1.md`](stage21/cycle1/audit_c1.md), [`cycle2/audit_c2.md`](stage21/cycle2/audit_c2.md), [`lean_proto/Stage21C2.lean`](stage21/lean_proto/Stage21C2.lean) (`0 sorry`) |
| [`stage22/`](stage22/) | 374 | Zero-loss $K_{7/2}$ function-graph ladder (`33..3,684`), $\alpha(W_L^{\boxtimes 2}) \ge 1{,}108$, `cls 147/151 <= 363`, `Thm D1-CLQ-MET-SUBGRAPH` (all $d \ge 4$), `T_ori` all-field `Conj B2.3`, `PR_m <= 2`, `C_5 ⊠ G <= 2 bar_chi(G)`. | [`cycle1/audit_c1.md`](stage22/cycle1/audit_c1.md), [`cycle2/audit_c2.md`](stage22/cycle2/audit_c2.md), [`lean_proto/Stage22C1.lean`](stage22/lean_proto/Stage22C1.lean), [`Stage22C2.lean`](stage22/lean_proto/Stage22C2.lean) (`0 sorry`) |
| [`stage23/`](stage23/) | 326 | **Crown Jewel `Stage23C2.lean` (`242` public theorems, `0 sorry`):** unconditional ALL-$d \ge 4$ `THETA + SA_3 + CLQ + MET` collapse, 1-vertex Schrijver $(3/7)^d$ collapse, all-field Grassmann fractional Haemers, $G_{35}$ 5-diagonal waveguide bounds (`<= 108`, `<= 378`), chiral $C_7^7/\mathbb{Z}_7 = 3{,}426$, `Las_{1.5}(C_7^5)` cliff collapse, `Z4_H150_152 <= 29`. | [`cycle1/audit_c1.md`](stage23/cycle1/audit_c1.md), [`cycle2/audit_c2.md`](stage23/cycle2/audit_c2.md), [`lean_proto/Stage23C2.lean`](stage23/lean_proto/Stage23C2.lean) (`0 sorry`) |

---

## Phase 3 — Direct Charter Probes (`stage24_direct`, `charter_p1` – `charter_p4`)

| Directory | Files | Focus & Key Verified Outcomes | Primary Artifacts |
| :--- | ---: | :--- | :--- |
| [`stage24_direct/`](stage24_direct/) | 8 | Chiral pure-permutation quotients `C_7^{6,7,8}/G` across 13 groups (`990 / 2439 / 7457`, all far below records). | [`strike4_out.json`](stage24_direct/strike4_out.json) |
| [`charter_p1/`](charter_p1/) | 2 | Spectral anatomy of the $C_7^{\boxtimes d}$ ladder under Lovász Fourier-Idempotence Defect $\Delta_\vartheta$. | [`anatomy_c7_ladder.json`](charter_p1/anatomy_c7_ladder.json) |
| [`charter_p2/`](charter_p2/) | 6 | Full-rank sliver lattices + $L_1=1$ nudge (`d=6..8: 1074, 3580, 11036`, capped at $\le 105^{1/4}$). | [`sliver_lattices_out.json`](charter_p2/sliver_lattices_out.json) |
| [`charter_p3/`](charter_p3/) | 94 | `H_6/H_7` substitution ceiling ($\vartheta_w(H_6)^{1/5} = 3.259317$, `0` free/1-conf additions), fixed-$M$ Fourier-$U_d$ annealing (`367/1,109`), 32T OpenMP [`factor_wmis.cpp`](charter_p3/factor_wmis.cpp) (`W_L ⊠ W_L = 1,107` in `5.6s`), quotiented-`B` products (`1,106 / 3,670 / 12,111`). | [`h6_capacity_out.json`](charter_p3/h6_capacity_out.json), [`p3c_factor_wmis_out.json`](charter_p3/p3c_factor_wmis_out.json), [`factor_wmis.cpp`](charter_p3/factor_wmis.cpp) |
| [`charter_p4/`](charter_p4/) | 19 | Unquotiented `C_7 ⊠ W_{55555} = 1,103` & `W_L ⊠ W_{55555} = 12,111` (`390,625`v), certified `Las_2 + CLQ_3 + CLQ_4` on $C_7^3$ (`34.3718` certified / `34.0871` raw), and ready-to-run `Z4_H150_152_4D` CP-SAT script. | [`p4c_d8_wl_w55555_out.json`](charter_p4/p4c_d8_wl_w55555_out.json), [`verify_p4b_las2_sa_c73_out.json`](charter_p4/verify_p4b_las2_sa_c73_out.json), [`probe_p4a_z4_cpsat.py`](charter_p4/probe_p4a_z4_cpsat.py) |

---

## Phase 4 — Specialized Deep Attacks (All Independently Zero-Shared-Code Audited)

| Directory | Files | Focus & Key Verified Outcomes | Independent Audit Report |
| :--- | ---: | :--- | :--- |
| [`asymptotic_dual_attack/`](asymptotic_dual_attack/) | 21 | 12-graph `W32.3` verification harness, minimal umbrella ranks (`C_7` rank `5`, $\mathbb{R}^3$-impossibility), closure of non-equivariant cherry-3-tensors $F^\theta$, and **new strictly chiral $d = 7$ multi-fiber witness (`3,430`, $|S \cap (-S)| = 0$)**. | [`audit/AUDIT_REPORT.md`](asymptotic_dual_attack/audit/AUDIT_REPORT.md) |
| [`boolean_3wave_attack/`](boolean_3wave_attack/) | 15 | Exact Hard-Core 3-Wave Annihilation Identity (`K_3 - 1`, verified to `< 1e-12`), exact $\mathbb{F}_7^\times$-linear 1-word Delsarte/MacWilliams LP collapse through $d = 25$ (`0.999995 * \vartheta^{25}`), saddle-point $\mathbb{E}[n_3/d] \le 0.230104$. | [`audit/AUDIT_REPORT.md`](boolean_3wave_attack/audit/AUDIT_REPORT.md) |
| [`saturn_geometry_c7/`](saturn_geometry_c7/) | 18 | Divergence-free 4D incompressible Euler shear flow + 2-flank horseshoe packing (`105 -> 108` at $d=4$), odd-parity void-fluid percolation & local odd-parity SDP collapse ($d=4,5$), and 18 non-conic functionals audited across `W32.3`. | [`audit/AUDIT_SATURN_REPORT.md`](saturn_geometry_c7/audit/AUDIT_SATURN_REPORT.md) |
| [`linear_code_gateway/`](linear_code_gateway/) | 20 | Exact minimum polynomial degree $D_{\min}(d)$ over $\mathbb{F}_5, \mathbb{F}_7$, initial Genus-2 MacWilliams LPs ($d \le 6$), and matroid indecomposability (`70/70` `[10,6], [12,7], [15,9]` codes). | [`audit/AUDIT_REPORT.md`](linear_code_gateway/audit/AUDIT_REPORT.md) |
| [`linear_code_gateway_v2/`](linear_code_gateway_v2/) | 20 | C++17+AVX-512 Genus-2 MacWilliams LP scaling to $d = 7$ (`G2_unc(7) = 3,291.72`, `G2_cpl(7) = 2,842.65`, zero `status_4`), **unconditional Block-Kronecker No-Go theorem**, and 16T AVX-512 SWAR Weight-2 linear-code forge on `[13,8], [18,11], [23,14]`. | [`audit/AUDIT_V2_REPORT.md`](linear_code_gateway_v2/audit/AUDIT_V2_REPORT.md) |
| [`gen25_linear_exact_attack/`](gen25_linear_exact_attack/) | 15 | **Zero-solver-trust refutation of $R_{\mathrm{sat}}^* = 1/4$ and $w_0^{(4)} = 15$** via explicit primal saturation witnesses for `H_{15,4}^{priv_glue}(2,2), (3,3)`, Branch-3 `Thm W2-22` closure via Disjoint Dual-Subcode Projection, and exact `[12,7]_7` subset-sum DFS (`2.925B` updates). | [`audit/AUDIT_GEN25_REPORT.md`](gen25_linear_exact_attack/audit/AUDIT_GEN25_REPORT.md) |
| [`gen26_saturation_and_branch3/`](gen26_saturation_and_branch3/) | 17 | Exact saturation of `H_{15,4}^{priv_glue}(2,3)`, interior contraction of `(2,6)` and `(3,6)` across `10.77M` zero cosets, complete `r = 4` multi-private ladder (`0/61` saturate for $n \le 14$), Zero-FFT Poisson-Gradient 3-tier `d_dual = 6` hierarchy, and `[13,8]_7` arithmetic-diamond pruning (`0 / 912,029+` `[12,7]_7` codes extend). | [`audit/AUDIT_GEN26_REPORT.md`](gen26_saturation_and_branch3/audit/AUDIT_GEN26_REPORT.md) |
| [`stage25_theta_c7/`](stage25_theta_c7/) | 456 | **9-cycle dual-track swarm lab (all zero-shared-code audited):** `Thm C5-1` nonlinear Heisenberg–Lovász obstruction; `0`-box analytic PL (`5.33×` Gen 18); edge-tolerant Architecture A-II (`Thm C7-A1` Edmonds extraction, `C7-A1.2` Block-Triangular Rigidity, `C8-A2.2` Zero-Conjecture 2-Block Cap, `C9-B1A` unconditional $K=2$ sparse-rational contraction, `C9-B2'` primal–dual $Z(M)$ unification); `[13,8]_7` unconditional $d_1 \ge 6, d_2 \ge 9, d_3 \ge 10$ (`Thm C9-A1`); Gate-`G1` kills of `Conj C6-B1/B2` (`Thm C7-S1` `J_4, S_8, S_16`), Galois quantization, & `NL2-Slice`; permanent closure of `baseR5`/`G_15^3`/`5+5` fibers, `[10,5]_7` Quotient-$\vartheta$ collapse, and convex Meyer $2^m$ barrier; archived chiral $d=6$ record `1,118`. | [`README.md`](stage25_theta_c7/README.md), [`STAGE26_HANDOFF_PROMPT.md`](stage25_theta_c7/STAGE26_HANDOFF_PROMPT.md), [`synth/CYCLE9_AUDIT_SYNTHESIS.md`](stage25_theta_c7/synth/CYCLE9_AUDIT_SYNTHESIS.md) |

---

## Phase 5 — Exact-Θ Stages (`stage26_theta_c7` – `stage41_*`)

| Directory | Files | Dates | Entry docs | What it is (from the entry doc) |
| :--- | ---: | :--- | :--- | :--- |
| [`stage26_theta_c7/`](stage26_theta_c7/) | 1,015 | Dec 10–14 | [`PLAN.md`](stage26_theta_c7/PLAN.md) | Exact asymptotic Shannon capacity of C₇. `PLAN.md` is a large chronological log: search it, don't read it whole. `scratch/` is the shared `TMPDIR` (keep it empty). |
| [`stage27_exact_theta_c7_seminar/`](stage27_exact_theta_c7_seminar/) | 19 | Dec 12 | [`GRAND_THEORY_BLUEPRINT.md`](stage27_exact_theta_c7_seminar/GRAND_THEORY_BLUEPRINT.md), [`SEMINAR_CHARTER.md`](stage27_exact_theta_c7_seminar/SEMINAR_CHARTER.md) | Grand theory blueprint: unified 14-barrier map. |
| [`stage28_direct_c7_attack/`](stage28_direct_c7_attack/) | 36 | Dec 12 | [`CYCLE3_DIRECT_C7_REPORT.md`](stage28_direct_c7_attack/CYCLE3_DIRECT_C7_REPORT.md), [`CHARTER.md`](stage28_direct_c7_attack/CHARTER.md) | Direct all-n exact-Θ attack, cycles 1–3 (post-repair master report). |
| [`stage29_grand_discovery/`](stage29_grand_discovery/) | 18 | Dec 12 | [`01_QUORUM_DEBATE_AND_BLUEPRINT.md`](stage29_grand_discovery/01_QUORUM_DEBATE_AND_BLUEPRINT.md), [`00_GRAND_HISTORY_POSTMORTEM.md`](stage29_grand_discovery/00_GRAND_HISTORY_POSTMORTEM.md) | Quorum debate and fused phase-2 blueprint; grand history post-mortem. |
| [`stage30_exact_breakthrough/`](stage30_exact_breakthrough/) | 18 | Dec 12 | [`STAGE30_EXACT_BREAKTHROUGH_REPORT.md`](stage30_exact_breakthrough/STAGE30_EXACT_BREAKTHROUGH_REPORT.md) | Master synthesis of a cross-family frontier sprint. |
| [`stage31_nonconic_linear_pfr/`](stage31_nonconic_linear_pfr/) | 22 | Dec 12 | [`STAGE31_EXACT_CAPACITY_REPORT.md`](stage31_nonconic_linear_pfr/STAGE31_EXACT_CAPACITY_REPORT.md) | Soft-tile packing, irreducible linear collapse, quotient expansion. |
| [`stage32_softtile_expander_nonlinear/`](stage32_softtile_expander_nonlinear/) | 26 | Dec 12 | [`STAGE32_REPORT.md`](stage32_softtile_expander_nonlinear/STAGE32_REPORT.md) | Soft-tile linear bounds, coupled-MDS front-ends, unrestricted nonlinear capacity. |
| [`stage33_c7_exact_solution/`](stage33_c7_exact_solution/) | 26 | Dec 12 | [`01_STAGE33_QUORUM_BLUEPRINT.md`](stage33_c7_exact_solution/01_STAGE33_QUORUM_BLUEPRINT.md), [`00_ADVERSARIAL_DIRECTION_AUDIT.md`](stage33_c7_exact_solution/00_ADVERSARIAL_DIRECTION_AUDIT.md) | Locked quorum execution blueprint; audit in `phase3_audit/`. |
| [`stage34_k2_hoc_spectral/`](stage34_k2_hoc_spectral/) | 46 | Dec 12–13 | [`01_STAGE34_QUORUM_BLUEPRINT.md`](stage34_k2_hoc_spectral/01_STAGE34_QUORUM_BLUEPRINT.md) | Unified quorum execution blueprint (Rev 83); audit in `phase3_audit/`. |
| [`stage35_chiral_flux_sos_exact/`](stage35_chiral_flux_sos_exact/) | 58 | Dec 13 | [`01_STAGE35_QUORUM_BLUEPRINT.md`](stage35_chiral_flux_sos_exact/01_STAGE35_QUORUM_BLUEPRINT.md) | Locked quorum execution blueprint; audit in `phase3_audit/`. |
| [`stage36_exact_asymptotic_paradigms/`](stage36_exact_asymptotic_paradigms/) | 49 | Dec 13 | [`01_STAGE36_QUORUM_BLUEPRINT.md`](stage36_exact_asymptotic_paradigms/01_STAGE36_QUORUM_BLUEPRINT.md) | Two-sided skewed-box / Dual-Bohr program and giant-mode inverse step; audit in `phase3_audit/`. |
| [`stage37_first_principles_reset/`](stage37_first_principles_reset/) | 101 | Dec 13 | [`STAGE37_REPORT.md`](stage37_first_principles_reset/STAGE37_REPORT.md) | First-principles reset, external frontier synthesis, audited verdicts. |
| [`stage38_full_frontier_attack/`](stage38_full_frontier_attack/) | 78 | Dec 13 | [`STAGE38_REPORT.md`](stage38_full_frontier_attack/STAGE38_REPORT.md) | Full-frontier 8-door attack. |
| [`stage39_residual_frontier/`](stage39_residual_frontier/) | 55 | Dec 13 | [`STAGE39_REPORT.md`](stage39_residual_frontier/STAGE39_REPORT.md) | Residual-frontier 4-target attack. |
| [`stage40_mixed_las2_and_diagonal_cube/`](stage40_mixed_las2_and_diagonal_cube/) | 51 | Dec 13 | [`STAGE40_REPORT.md`](stage40_mixed_las2_and_diagonal_cube/STAGE40_REPORT.md) | Mixed-pair Las₂, non-submodular closure, crossing R1, diagonal cube (1,1,1). |
| [`stage41_las2_decision_spectral_and_u_dual/`](stage41_las2_decision_spectral_and_u_dual/) | 73 | Dec 13–14 | [`STAGE41_REPORT.md`](stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md) | Exact full-block Las₂(G₂₇⁴, C₇⁴) and the complete all-order R1 program. |

---

## Phase 6 — Socratic Steps (`socratic_step12_triad` – `socratic_step23_convocation`)

| Directory | Files | Dates | Entry docs | What it is (from the entry doc) |
| :--- | ---: | :--- | :--- | :--- |
| [`socratic_step12_triad/`](socratic_step12_triad/) | 62 | Dec 14 | [`STEP12_TRIAD_SYNTHESIS.md`](socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md) | Three parallel tracks (a, b, c), cross-pollinated and verified. |
| [`socratic_step13_theta_lin/`](socratic_step13_theta_lin/) | 9 | Dec 14 | [`STEP13_REPORT.md`](socratic_step13_theta_lin/STEP13_REPORT.md) | Zero-±3 core-only duality; exact K=2 core-L¹ theorem. |
| [`socratic_step14_triad/`](socratic_step14_triad/) | 55 | Dec 14 | [`STEP14_TRIAD_SYNTHESIS.md`](socratic_step14_triad/STEP14_TRIAD_SYNTHESIS.md) | Tracks: core-L¹, Z₄ decider, nonlinear dual. |
| [`socratic_step15_thm14_1_proof/`](socratic_step15_thm14_1_proof/) | 16 | Dec 14 | [`STEP15_REPORT.md`](socratic_step15_thm14_1_proof/STEP15_REPORT.md) | Analytic anatomy of Theorem 14.1 (Huber-L²); scale-free Theorem 15.1. |
| [`socratic_step16_triad/`](socratic_step16_triad/) | 49 | Dec 14 | [`STEP16_TRIAD_SYNTHESIS.md`](socratic_step16_triad/STEP16_TRIAD_SYNTHESIS.md) | Tracks: linear tracial, Z₄ decider, nonlinear duals. |
| [`socratic_step17_theta_tr_c7/`](socratic_step17_theta_tr_c7/) | 9 | Dec 14 | [`STEP17_REPORT.md`](socratic_step17_theta_tr_c7/STEP17_REPORT.md) | Direct all-n attack on Θ_tr(C₇) vs ϑ(C₇). |
| [`socratic_step18_c7_head_to_head/`](socratic_step18_c7_head_to_head/) | 31 | Dec 15 | [`STEP18_HEAD_TO_HEAD_SYNTHESIS.md`](socratic_step18_c7_head_to_head/STEP18_HEAD_TO_HEAD_SYNTHESIS.md) | Head-to-head dual-front synthesis on Θ(C₇). |
| [`socratic_step19_blackboard/`](socratic_step19_blackboard/) | 1,123 | Dec 15–16 | [`STEP19_BLACKBOARD_SYNTHESIS.md`](socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md), [`00_BRIEF.md`](socratic_step19_blackboard/00_BRIEF.md), [`review/REVIEW_MASTER.md`](socratic_step19_blackboard/review/REVIEW_MASTER.md) | Step 19 ("Stage 42") blackboard: synthesis covers rounds 1–6 and Tracks H, M, P; later rounds are in `blackboard/`. |
| [`socratic_step20_theorists/`](socratic_step20_theorists/) | 10 | Dec 16 | [`02_SYNTHESIS_R2.md`](socratic_step20_theorists/02_SYNTHESIS_R2.md), [`00_BRIEF.md`](socratic_step20_theorists/00_BRIEF.md) | Theorist rounds 1–2 with the lead's red-team synthesis. |
| [`socratic_step21_breakthrough/`](socratic_step21_breakthrough/) | 150 | Dec 16 | [`00_REVIEW/README.md`](socratic_step21_breakthrough/00_REVIEW/README.md) | Review and ingestion pack. |
| [`socratic_step22_grand_blackboard/`](socratic_step22_grand_blackboard/) | 650 | Dec 16–17 | [`BLACKBOARD.md`](socratic_step22_grand_blackboard/BLACKBOARD.md), [`ROUND1_SYNTHESIS.md`](socratic_step22_grand_blackboard/ROUND1_SYNTHESIS.md), [`KILL_LEDGER.md`](socratic_step22_grand_blackboard/KILL_LEDGER.md) | First Grand Blackboard, rounds 1–7 (round 7: tracial n=4 adjudication). |
| [`socratic_step23_convocation/`](socratic_step23_convocation/) | 141 | Dec 16 | [`STEP23_SYNTHESIS.md`](socratic_step23_convocation/STEP23_SYNTHESIS.md), [`STEP23_BRIEF.md`](socratic_step23_convocation/STEP23_BRIEF.md) | Grand convocation of eight field seats. |

---

## Phase 7 — Latest Campaigns (Dec 16–17)

| Directory | Files | Dates | Entry docs | What it is (from the entry doc) |
| :--- | ---: | :--- | :--- | :--- |
| [`operation_c7_crash/`](operation_c7_crash/) | 412 | Dec 16–17 | [`CHARTER.md`](operation_c7_crash/CHARTER.md), [`PHASE5_SYNTHESIS.md`](operation_c7_crash/PHASE5_SYNTHESIS.md) | Phases 0–5: P1 block saturation refuted; LC survives but is unproved; finite reduction lost. |
| [`c7_discovery_lab/`](c7_discovery_lab/) | 153 | Dec 17 | [`FINAL_REPORT.md`](c7_discovery_lab/FINAL_REPORT.md), [`BEST_BET.md`](c7_discovery_lab/BEST_BET.md), [`C1_N2_CERTIFICATE.md`](c7_discovery_lab/C1_N2_CERTIFICATE.md), [`PLAN_2026-12-17.md`](c7_discovery_lab/PLAN_2026-12-17.md), [`PROMPT_2026-12-17.md`](c7_discovery_lab/PROMPT_2026-12-17.md) | Five sprints; best bet C1 (CJ-1); exact n=2 C1 certificate, conditional on G2; later probes (ten-square quotient, slice rank, spherical harmonics). |
| [`c7_grand_blackboard_2026_12_17/`](c7_grand_blackboard_2026_12_17/) | 73 | Dec 17 | [`CHARTER.md`](c7_grand_blackboard_2026_12_17/CHARTER.md), [`AMENDMENT_1.md`](c7_grand_blackboard_2026_12_17/AMENDMENT_1.md), [`PHASE0_INTEGRATION.md`](c7_grand_blackboard_2026_12_17/PHASE0_INTEGRATION.md) | **CURRENT.** 14-field Grand Blackboard, `WAVE1/`–`WAVE6/`; Wave 6 is the latest (see `memory/WORKING_STATE.md` §4). |
