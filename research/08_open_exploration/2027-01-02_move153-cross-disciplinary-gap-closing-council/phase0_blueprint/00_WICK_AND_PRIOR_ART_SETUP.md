# Move 153 Phase 0 — Dual Prior-Art Audit, Anchor Manifest, & `wick` Readiness Setup

_Prepared by Chair 7 (`synthesizer-verifier`, Gemini 4 Neon) · 2027-01-02 UTC · Baseline HEAD: `94fbbf814494685afe6e5e838b018783ac370f24`_

- **Certified corridor (Move 152, `94fbbf814`):**
  $$3.25885888404125 \;<\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$$
  (Lean 4 lower: `3.258840066218353`; both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.)
- **Purpose of this file:** Give every Move 153 chair (1) an exact dual prior-art audit (`atlas_query.py` + `archive_search.py` + literal `rg`) across all 4 cross-disciplinary primitive families so no chair duplicates a closed mechanism, (2) a verified disk-path manifest of all Move 153 anchor artifacts, and (3) `wick` hardware status, scratch layout, and strict RAM/CPU budgets.

---

## 1. Dual Prior-Art Audit Across the 4 Cross-Disciplinary Primitive Families

Commands run (single-threaded, `PYTHONDONTWRITEBYTECODE=1`):
- `python3 -B scripts/atlas_query.py --open-seams` and `--search "<term>"` (single-term and grouped queries).
- `python3 -B scripts/archive_search.py "<group>"` across all 9 grouped queries covering all 4 domains.
- Exact literal `rg -l -i` and `rg -n -C 2 -i` across `docs/` and `research/` for all 25 individual terms (excluding Move 153's own stub README and `research/campaigns.json` / `research/README.md` / `research/08_open_exploration/README.md` index entries).

### 1.1 Exact 25-Term Literal Presence Matrix (Pre-Move-153 Repo)

| Domain | Term | Pre-M153 Files | Atlas Buckets / Seams | Status | Exact Prior-Art Verdict (Closed vs. Genuinely Untouched) |
| :--- | :--- | ---: | :--- | :--- | :--- |
| **Quantum Chem** | `Mazziotti` | `0` | — | **UNTOUCHED** | Zero prior occurrences anywhere in `docs/` or `research/`. |
| **Quantum Chem** | `Erdahl` | `0` | — | **UNTOUCHED** | Zero prior occurrences anywhere in `docs/` or `research/`. |
| **Quantum Chem** | `Jordan-Wigner` | `0` | — | **UNTOUCHED** | Zero prior occurrences anywhere in `docs/` or `research/`. |
| **Quantum Chem** | `Mott` | `0` | — | **UNTOUCHED** | Zero prior occurrences anywhere in `docs/` or `research/`. |
| **Quantum Chem** | `2-RDM` / `T1` / `T2` | `1` | (`[B49]`, `[S2]`, `[S5]` related) | **PARTIAL KILL — READ FIRST!** | **`2026-12-19_p0-fejer-holder-and-dual-c7c-energy/README.md#L15` (`exp1`):** Single-copy Fermionic 2-RDM (`P, Q, G`) reproduces $\vartheta$ identically on $C_5, C_7, \overline{C_7}, G_{27}, C_5^{\boxtimes 2}$; adding single-copy `T1, T2` snaps $C_5 \to 2, C_7 \to 3, \overline{C_7} \to 2$, leaves $G_{27}=9$, and **breaks $\boxtimes$-submultiplicativity on $C_5^{\boxtimes 2}$ ($2^2 < 5$)**! Single-copy Fermionic Wedge ($\Lambda^2$) also breaks $\boxtimes$ via Cooper-pair mixing (`#L16`). |
| **Quantum Chem** | `N-representability` | `0` (4 false hits) | — | **UNTOUCHED** | All 4 pre-M153 hits (`2026-12-21_.../CLAIM_LEDGER.md#L284` + JSONs) match `"non-representability"` of `p_H` by local Gibbs potentials, NOT quantum $N$-representability. |
| **Quantum Chem** | `Fock` | `9` (all Bombieri–Fock) | — | **UNTOUCHED (fermionic)** | All 9 hits (`2026-12-21_.../pod_e_entropy/LEDGER.md#L36`, `c7-e-w2/README.md#L40,L283`) refer to the **Bombieri–Fock polynomial norm** on $\mathrm{Sym}^n(\mathbb{C}^d)$, proving collective-handle $\Lambda_{\mathrm{coll}} = \lambda(G, P)$ (Marton's $\vartheta$-entropy). Fermionic Fock / hard-core boson `2-RDM` on tensor powers is untouched. |
| **Quantum Chem** | `fermion` | `92` | (`[B49]`, `[B25]`, `[B27]`) | **PRIOR ANALOGY ONLY** | `stage25_theta_c7/integration/CYCLE6_CROSS_POLLINATION.md#L111` & `probe_c6_b_nl2_fermion_action.py` tested Fourier negative-mass "fermion-sign" $L^1$ action $N_-(I)$; `c7_frontier_v2/seminar2/field_fluid_pos1.md` discussed hard-core discrete determinants conceptually. Neither tested `SyncNPA_2^comm` + lifted `T1/T2` or Jordan–Wigner chains. |
| **Crystallography** | `Hauptman` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Crystallography** | `Karle` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Crystallography** | `4-beam` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Crystallography** | `ptychography` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Crystallography** | `charge flipping` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Crystallography** | `quartet` | `370` (calibration!) | `[B22]`, `[B42]` (3-wave) | **UNTOUCHED (4-beam)** | Almost all `370` hits refer to the **Calibration Quartet** (`W32.3, C_5, G_27, C_5^4_kf`), NOT Hauptman–Karle 4-beam phase quartets $\phi_h + \phi_k + \phi_l + \phi_{-h-k-l}$. **Related closed 3-wave work:** Move 130 (`REPORT_M130_...md`) already proved Sayre cubic bispectrum conservation (`T_{AAA}+3T_{AAK}+3T_{AKK}+T_{KKK}`), axis-aligned 3-wave sign-lock, and tested non-convex RAAR/GS phase retrieval (`stage16`, `boolean_3wave_attack`, `Move 130`); `[B22]` & `[B42]` closed raw `S_3` magnitude ratios & $S_3$-bispectrum Gibbs KL. |
| **Solid-State / Geom** | `Frank-Kasper` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `Sadoc` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `Mosseri` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `Nelson-Spaepen` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `curved space` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `polytype` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Solid-State / Geom** | `disclination` | `10` | — | **FINITE-TORUS JAM CLOSED** | `stage14/seminar/pos1_genesis.md#L45-47` (conceptual $k=7>6$ starling analogy); `c7_frontier_v2/THEORY_LEDGER.md#L73,L284-289` & `wave3/plane3/report.md#L18-20,L49-50` proved the **Conserved $7/8$ Disclination & Lazy Avalanche Law** (`MS-W2-8`, `Thm P3-W3.1`, `MS-W4-5`) on continuous $L^\infty$ torus chambers $T_{3.5}^d$ ($d=6,7,8$, $|S|\le 40$). **Constructive Frank–Kasper / Sadoc–Mosseri decurving networks and unbounded-$n$ polytype stacking are untouched.** |
| **Biology / Ocean** | `wobble` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences. |
| **Biology / Ocean** | `neutral network` | `0` | — | **UNTOUCHED** | Zero pre-M153 occurrences (`stage18/round1/asymptotic_r1.md#L155` only mentions Lovász-saddle neutrality). |
| **Biology / Ocean** | `ocean372` / `372` | `6` | `[B185]`, `[B197]` | **WHOLE-BLOCK CAP PROVED** | Move 100 `OCEAN_AUDIT.md#L47-49`, `data/ocean372.txt`, `checks/ocean_cover.py`, `G94.md#L7`: **every** schedule (even arbitrary non-stationary, arbitrary depth, message-dependent rotations, prefix operations) restricted to the **1,352 rotation-closed whole 5-pitch blocks + whole stars** is strictly capped at $372^{1/5} = 3.26669500135\ldots$. **Explicit escape seam (`OCEAN_AUDIT.md#L49`):** *"It says nothing about arbitrary five-pitch blocks or cuts inside blocks."* |
| **Biology / Ocean** | `hull` | Move 101, 118, 152 | `[B197]` | **PARTIALLY CLOSED** | Move 101 `OCEAN_HULL.md` certified `3.258858884021` via private-split convex hull; `[B197]` (`Move 118`) proved $R^5$ private-split rotations collapse identically to unrotated $R^2$ (`rot_helps = 0/601`) on pinned `atoms.json`; Move 152 certified `3.25885888404125` using `hull=False` + `614` $\mathbb{R}^{81}$ stationary public completions. All pinned-`atoms.json` hull/completion schedules remain $\le 372^{1/5}$. |
| **Biology / Ocean** | `variable-length` | `17` | (`[B174]` ordered tree) | **PRIOR TEMPLATES ONLY** | `stage18` `trellis_r1.md#L101` (`VL-CAT-JOIN` catalytic joins) and Move 100 `ORDERED_TREE.md` (`[B174]`: variable-depth ordered tree $\Phi_r(X)$ hits $7/2$ on $G^t B_m$). **Sub-block / variable-boundary / frame-shifted cuts inside Ocean 5-pitch blocks have NOT been built.** |
| **Biology / Ocean** | `non-stationary` | `65` | — | **OPEN WITH NEW ALPHABET** | Prior hits (`stage28`, `stage36`, `Move 152`) only ran stationary or fixed-alphabet policies. Non-stationary scheduling on pinned `atoms.json` is still capped by $372^{1/5}$; pairing non-stationary scheduling with **new atoms or sub-block / wobble boundaries** breaks the `ocean372.txt` assumption. |

### 1.2 Diagnostic Summary — Exact Broken Assumptions Required for Each Move 153 Domain

1. **Quantum Chemistry (`SyncNPA_2^comm` + `T1/T2` / `N-representability` / `Jordan-Wigner`):**
   - **Trap to avoid:** Do **NOT** re-run single-copy fermionic `P, Q, G, T1, T2` (`2026-12-19` `exp1` already proved `P, Q, G = \vartheta` and `T1/T2` snaps $C_5 \to 2$, failing $\boxtimes$-submultiplicativity $2^2 < 5$ on $C_5^{\boxtimes 2}$, while leaving $G_{27} = 9$). Also do **NOT** re-run the closed 6-block M95 tracial NPA-2 root (`[Bucket 49]`, `[S2]`).
   - **Assumption to break:** Move 152 Track 3 already proved $\mathrm{SyncNPA}_2^{\mathrm{comm}}(G_{27}) \le 7.0000$ via exact commuting synchronous cube constraints. Move 153 must evaluate **$\mathrm{SyncNPA}_2^{\mathrm{comm}}$ directly on $C_7$ and $C_7^{\boxtimes 2}$** (testing whether commuting synchronous constraints break $\vartheta(C_7)$ AND pass $C_5 \mapsto \sqrt{5}, C_5^{\boxtimes 2} \mapsto 5$), and if testing `T1/T2`/`N-representability`/`Jordan-Wigner`, must formulate a **$\boxtimes$-submultiplicative / product-consistent** constraint (never single-copy integer-forcing `T1/T2`!).
2. **Crystallography (`Hauptman-Karle` 4-beam quartets, `ptychography`, `charge flipping`):**
   - **Trap to avoid:** Do **NOT** re-derive Sayre 3-wave bispectrum conservation or heuristic RAAR/GS phase retrieval (`Move 130`, `stage16`, `[B22]`, `[B42]`).
   - **Assumption to break:** Go beyond 3-wave triplets to **4-beam Hauptman–Karle quartet invariants** (incorporating cross-reflection magnitudes $|E_{h+k}|, |E_{h+l}|, |E_{k+l}|$ and negative-quartet sign relations), **ptychographic overlapping-probe multi-slice consistency**, or **charge-flipping dual-space energy certificates**, and test explicitly whether the resulting inequality is dimension-uniform ($\boxtimes$-compatible) and passes the Calibration Quartet ($C_5, C_5^{\boxtimes 4}_{\mathrm{kf}}, G_{27}$).
3. **Solid-State / Geometry (`Frank-Kasper` decurving, `Sadoc-Mosseri`, `Nelson-Spaepen`, `polytypes`):**
   - **Trap to avoid:** Do **NOT** re-run local $|S|\le 40$ hub-star chamber Benders/CP-SAT on $T_{3.5}^d$ ($d=6,7,8$), which is sealed at $R=7/8$ (`MS-W2-8`, `Thm P3-W3.1`, `MS-W4-5`).
   - **Assumption to break:** Constructive **curved-space-to-flat-$\mathbb{Z}_7^n$ decurving maps** (inserting structured negative-disclination networks / Frank–Kasper $\sigma$/Laves/polytype stacking layers across growing $n$) OR an explicit asymptotic **disclination-density conservation law** proving mandatory volume loss in flat $\mathbb{Z}_7^n$ (calibrated on $C_5$ where decurving is exact with zero disclinations!).
4. **Biology / Ocean Grammar (`wobble`, `neutral networks`, `variable-boundary` Ocean escape past `372^{1/5}`):**
   - **Trap to avoid:** Do **NOT** expect any schedule/hull/completion policy on the pinned 1,352-word whole-5-block `atoms.json` to exceed `372^{1/5} = 3.26669500135` (`ocean372.txt` proves this is mathematically impossible for ANY schedule!). Do **NOT** re-test $R^5$ private-split rotations on pinned `atoms.json` (`[B197]`, `rot_helps = 0/601`).
   - **Assumption to break:** Break the aligned 5-pitch whole-block boundary via **sub-block / variable-length / frame-shifted / wobble cuts inside 5-pitch blocks** (e.g., 1..4-pitch bridge/wobble insertions or overlapping multi-length blocks) OR expand the base alphabet beyond the 1,352 rotation-closed Ocean words so `ocean372.txt` no longer covers the output cells!
5. **H2 Catalytic BD-Fin + `J`-Leibniz (Anchor Cross-Check):**
   - **Trap to avoid:** `Seat Delta` (`round7_derivation.md` `Thm Δ4` Sandwich Theorem) proved that if every generator of $\mathcal{G}$ is Galois-tight ($\gamma=0$), then $J$ is exactly Leibniz on all of $\mathbb{N}[\mathcal{G}]$, closing the catalytic door (`-J/\tau^*` becomes a global monotone $\vartheta$-derivation). Move 152 Track 2 already closed single-factor/square/Class-A+B gadgets $G_{43}, G_{43B}, G_{43C}, H_{331}$ (`MOVE152_REPORT.md`).
   - **Assumption to break:** By `Thm Δ2`–`Δ5`, breaking the `J`-Leibniz obstruction requires **both** factors in $G \boxtimes H$ to have $\gamma > 0$ AND $\rho_G \otimes \rho_H \not\perp \sigma(L_{G\boxtimes H})$ (or breaking the `J'` super-Leibniz bound!).

---

## 2. Verified Disk Paths for All Move 153 Anchors

All `27` local repository paths below were verified present on disk (`2027-01-02`, HEAD `94fbbf814`).

### 2.1 Ocean, `372^{1/5}` Output Cover, & Upstream Pinned Validator
| Anchor | Exact Path | Size / Lines | Role / Key Fact |
| :--- | :--- | ---: | :--- |
| **`ocean372.txt`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/data/ocean372.txt` | `73,359 B` / `1,286 L` | Exact rational cover (`D` on L1 + `1,285` cells summing to `372D`) proving `372^{1/5} = 3.26669500135` cap on all 1,352 whole-block words. |
| **`ocean_cover.py`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_cover.py` | `7,426 B` / `233 L` | Solver-free exact integer verifier for `ocean372.txt`. |
| **`OCEAN_AUDIT.md`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_AUDIT.md` | `13,555 B` / `94 L` | Full physical decoding proof + `372^{1/5}` theorem & escape seam (`L47–49`). |
| **`OCEAN_HULL.md`** | `research/08_open_exploration/2026-12-30_move101-gemini-moonshots/phase1_moves/OCEAN_HULL.md` | `6,326 B` / `122 L` | Move 101 private-split convex hull proof (`3.258858884021` at `depth=1250`). |
| **`OCEAN_SLOTS.md`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/OCEAN_SLOTS.md` | `20,231 B` | Private slot schedule reference. |
| **`EXTERNAL.md`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/phase1_moves/EXTERNAL.md` | `6,146 B` | Champagne/Ocean external cover context. |
| **`ocean_{extract,decode,mass,adaptive}.py`** | `research/08_open_exploration/2026-12-28_move100-cross-disciplinary-blackboard/checks/ocean_{extract,decode,mass,adaptive}.py` | `1.8K / 8.0K / 16.6K / 5.7K` | Independent `2^{-192}` fixed-point extraction, decoding, mass, and adaptive hull verifiers. |
| **`verify_compass.py` (`wick`)** | `wick:/home/callard/shannon/scratch/phase.GYOdWJKI/ocean/witness/verify_compass.py` | `88,372 B` | **READ-ONLY** pinned upstream Ocean compiler & `10^{50}` big-int verifier (`SHA256SUMS` SHA256 `ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169`). |

### 2.2 Move 152 Artifacts (`G_43`, `G_43B`, `G_43C`, `H_331`, `SyncNPA_2^comm`, `H3`, Ocean Record, & Replay Audits)
Base directory: `research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/`

| Anchor | Relative Path Inside Move 152 | Size / Lines | Contents |
| :--- | :--- | ---: | :--- |
| **Master Report** | `MOVE152_REPORT.md` | `23,860 B` / `120 L` | Complete verified Move 152 summary (`3.25885888404125`, Tracks 1–5). |
| **`G_43` / `K_42` / `MELODY`** | `data/t2_part2a_exact_face_and_gap.json` | `95,893 B` / `6,752 L` | Exact $\mathbb{Q}(u_1)$ bases & dual faces for `K_42`, `G_43`, `MELODY_49`, `MELODY_48`. |
| **`G_43 ⊠ G_43`** | `data/t2_part2a_g43_sq_certified.json` | `8,941 B` / `282 L` | Certified `G_43 ⊠ G_43` $\Phi_s$ data (`s = 0.10, 0.25, 0.50`). |
| **`G_43B`, `G_43C`** | `data/t2_part2b_classb_scan.json` | `27,910 B` / `1,364 L` | Class B gadget scan (`G_43B`, `G_43C` exact `w_q_cert`). |
| **`H_331`** | `data/t2_part2b_h331_cert.json` | `3,098 B` / `186 L` | Exact 62-orbit Farkas certificate for `H_331`. |
| **Track 3 `SyncNPA_2^comm`** | `data/t3_g27_cube_cert_final.json`, `data/t3_g27_cube_sync2.json`, `data/t3_npa2tr_and_gibbs_audit.json` | `54.1K / 5.0K / 6.9K` | `G_27` commuting synchronous cube certification (`<= 7.0000`) & tracial NPA-2 audit. |
| **Track 4 `H3` (`G_27` / lines)** | `data/t4_g27_kempf_ness_results.json`, `data/t4_line_algebra_probe.json`, `data/t4_theorems_42_43_44_verify.json` | `28.5K / 5.8K / 1.1K` | `H3` Kempf–Ness, line-algebra, and `Thms 4.2–4.4` verification data. |
| **Track 5 Ocean Policies** | `data/t5_policy_splits_cont_404125.json.xz`, `data/t5_policy_splits_only_4026.json.xz`, `data/t5_ocean_exact_cert.json` | `1.06M / 1.23M / 13.6K` | New world record (`3.25885888404125`, `hull=False`, `depth=1250`, SHA256 `ff5c824f...`) + splits-only backup (`4026`, `2c8f1ec7...`). |
| **Standalone Replay Scripts** | `phase3_audit/replay_t{1,2,3,4,5}.py` | `34.8K / 93.2K / 153.5K / 31.5K / 42.6K` | Zero-shared-code exact re-verifiers for all 5 Move 152 tracks (`5/5 ALL_PASS`). |

### 2.3 Seat Delta (`Thm Δ1–Δ5`, `J`-Leibniz) & Relevant Prior-Art Benchmarks
| Anchor | Exact Path | Size / Lines | Contents |
| :--- | :--- | ---: | :--- |
| **Seat $\Delta$ `Thms Δ1–Δ5`** | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/round7_derivation.md` | `20,869 B` / `374 L` | `Thm Δ1` closure form, `Thm Δ2` `J`-Leibniz criterion (`L97–116`), `Thm Δ3` `J'` super-Leibniz (`L145`), `Thm Δ4` Sandwich Thm (`L162–193`), `Thm Δ5` gap theorem (`L202`). |
| **`Thm R7`, `R8`, `R12`, `BD`, `§13`** | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md` | `54,825 B` / `923 L` | No finite $\mathbb{N}[C_7]$ certificate (`R7`), Galois-curve theorem (`R8`), row-sum pushforward lemma (`§13`), `R12`, `BD`. |
| **Round 8 Pairs** | `research/06_socratic_steps/socratic_step19_blackboard/blackboard/round8_pairs.md` | `28,648 B` / `409 L` | Round 8 pair-coupling gadgets for Seat $\Delta$/$\beta$. |
| **Step 12–19 Review** | `research/06_socratic_steps/socratic_step19_blackboard/review/16_socratic_steps12-19.md` | `82,470 B` / `773 L` | Consolidated review (`L548–639`: Round 7/8 `J`-Leibniz & coupling synthesis). |
| **Prior 2-RDM `T1/T2` Kill** | `research/08_open_exploration/2026-12-19_p0-fejer-holder-and-dual-c7c-energy/README.md` | `12,968 B` / `90 L` | `L12–23`: exact single-copy 2-RDM (`P,Q,G,T1,T2`) & $\Lambda^2$ calibration kill. |
| **Prior 3-Wave Sayre Report** | `research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/REPORT_M130_COMPLEX_PHASE_PHASON_AND_GALOIS_QUANTIZATION.md` | `11,884 B` / `136 L` | Exact Sayre cubic bispectrum conservation, 3-wave sign-lock, and RAAR/GS diagnostics. |

---

## 3. `wick` Hardware Readiness & Move 153 Compute Budgets

Verified live via `ssh wick` (`2027-01-02`):

| Check | Live Verified State | Notes / Action |
| :--- | :--- | :--- |
| **Git Checkout** | Clean at `94fbbf814494685afe6e5e838b018783ac370f24` (`## main...origin/main`) | In sync with GitHub `origin/main`; zero untracked/dirty files. |
| **CPU Availability** | `32` logical CPUs · load avg `1.96, 1.52, 0.89` | External user job `/mnt/nvme2tb/claude/.r4-balanced.../later` (`~1` core, `0.5%` MEM) + background media/IPFS daemons active (**DO NOT TOUCH**). |
| **RAM Availability** | **`59 GiB` total · `45 GiB` used · `14 GiB` available** (`Swap: 2.4 GiB / 23 GiB`) | **TIGHTER THAN MOVE 152 (`50 GiB` free)!** Enforce strict per-track RSS discipline below. |
| **`phase.GYOdWJKI/`** | **INTACT (READ-ONLY)** | `ocean/SHA256SUMS` SHA256 `ec6c8afaf5869671c22ce1d021335f5a463e5123787589e86464550f9be31169`; `ocean/witness/verify_compass.py` (`88,372 B`) present and unmodified. |
| **Scratch Dirs** | Created cleanly: `/home/callard/shannon/scratch/move153_{t1,t2,t3,t4,t5}` | All Move 152 scratch dirs (`move152_*`) already removed. |
| **Python / Env** | `/home/callard/shannon/.venv/bin/python -B` | Always export `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`. |

### 3.1 Safe Per-Track Resource Budgets on `wick` (Given `14 GiB` Available RAM)

Because only **`14 GiB` RAM is currently available** on `wick`, concurrent Phase 1 tracks MUST obey the following budgets to avoid OOM collisions or swap thrashing:

| Scope | RAM Cap (RSS) | CPU / Thread Cap | Mandatory Environment Prefix |
| :--- | :--- | :--- | :--- |
| **Per-track (concurrent, T1–T5)** | **`<= 2.0 GiB`** | **`<= 4` threads** (`<= 6` peak if other tracks idle) | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 NUMEXPR_NUM_THREADS=4 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch/move153_t{N}` |
| **Aggregate across all active tracks** | **`<= 8.0 GiB`** (leaves `>= 6 GiB` OS/external headroom) | **`<= 20` CPUs** | Check `free -h` before launching any SDP (`C_7^2` `SyncNPA_2^comm` or `H3` corner). |
| **Heavy single-track SDP (`> 2.5 GiB`)** | **`<= 6.0 GiB` (serialized only!)** | **`<= 8` threads** | Block-diagonalize under $D_{14}$ / $D_{14} \wr S_2$ symmetry first; run ONLY when no other heavy SDP is active on `wick`. |
| **Local macOS sanity checks** | `N <= 500` dense `float64` | **`1` thread strictly** | `CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` |

- **Hygiene reminder:** Never touch `/mnt/nvme2tb/`, `phase.GYOdWJKI/`, external processes, or another track's `move153_t*` scratch folder. Delete any compiled binaries in tracked folders before commits; commit summaries/JSON certificates only, never raw exhaust logs.
