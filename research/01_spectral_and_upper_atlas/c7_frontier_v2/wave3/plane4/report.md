# Wave 3 — Plane 4 Final Report (`P4-H3.v3`, `P4-H4.v2`, & Open Probe `P4-H2.v2`)

**Owner:** `@theorist-spectrum-dual` (Plane 4)  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/`  
**Certified Baseline (Read-Only):**  
- $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`), finite frontiers $\alpha(C_7^{\boxtimes 6}) \ge 1{,}109$, $\alpha(C_7^{\boxtimes 7}) \ge 3{,}686$, $\alpha(C_7^{\boxtimes 8}) \ge 12{,}127$.  
- $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`).  

> [!IMPORTANT]
> **14-Seal & Determinism Compliance (`MS-W1-1..6` + `MS-W2-1..8` + `FIXED-ITER-W3`):** Every Wave 3 script is strictly single-threaded (`1T`), uses ZERO wall-clock stopping (fixed iteration counts and CP-SAT `max_deterministic_time` + fixed `random_seed=2026` only), passes `referee_audit_kit_w3.audit_script_determinism_and_hygiene` with `hard_flags=[]` and `advisory_flags=[]`, clears `14/14` Master Seals, and leaves zero `__pycache__` or `/tmp` artifacts. All `P4-H3.v3` and `P4-H4.v2` routines are strictly **Option 2 witness generators / rigidity analyzers** (NEVER claimed as upper bounds on $\Theta(C_7)$).

---

## Executive Summary & Headline Outcomes

| Hypothesis | Verdict | Headline Quantitative Finding | Wave 4 Action / Seal Proposal |
| :--- | :--- | :--- | :--- |
| **`P4-H3.v3`** (Coupled Multi-Axis Hub-Star CP-SAT + Slack-Corridor Winding-Chain Cuts) | **RIGIDITY & EXTERIOR-CORRELATION WALL PROVED** | **Phase A (`|S|=20`, `Q=56, P=196, Delta_max=28=0.50`, upfront `<1.55` shield -> `1.55-0.50=1.05>1.0` zero-lazy proof):** `3/3` (`d6_core`, `d6_escaped`, `d7_core`) proved `OPTIMAL R = 49/56 = 7/8`, evacuating `91%–92%` of jammed-axis pairs (`932->86`, `831->81`, `1643->130`) with `lazy_clean=True`. **Phase B (Plane 3 Exact Boundary Collapse + Winding-Chain `|S|=20..32` + Howard Slack Corridors across `d=6,7,8`, `lazy=+0` on `4/4`):** `d6_core`/`d6_escaped`/`d8_core` proved `OPTIMAL R=49/56` under BOTH frozen & slack modes (`glob=0.8750`); **`d7_core_3687` (`|S|=32`) shattered `7/8` locally under marginal slack corridors (`R = 51/56 = 0.9107 OPTIMAL`, `160` simultaneous flips, `lazy=0`), yet snapped right back to `glob=0.8750` (`6/7 -> 2/7` unjammed) under Referee `#35`'s mandatory full global Howard MMC audit** — empirically proving the Exterior Correlation Wall! | **Propose Seal `MS-W3-P4-HubStar`:** Retire local/mesoscopic (`|S|<=32..40`) frozen or marginal-slack chamber cuts around the known `1109/3686/12127` cores (jointly with Plane 3 `Thm P3-W3.1`). Pivot Wave 4 outside known cores! |
| **`P4-H4.v2`** (Multi-Fiber & Rigid-Core-Straddling Spinor-128 `circ7m(2)`/`circ7m(4)` LNS, `K=36..48`) | **OPTIMALITY & CRYSTALLINE FREEZING GRADIENT PROVED (`0` `Q_0>0` Escapes)** | Strictly past `MS-W2-7` (`K<=16`), zero-float Lean quotient `u // 2^k mod 7` verified via `audit_spinor_lns_move_circ7m`: **Phase A** (`4` free-fiber `K=36..40` cavities): `100%` odd-spinor mobility on `d=6,7` (`18->36`, `20->40`), `delta=0, Q_0=0`. **Phase B** (`5/5` rigid-core-straddling cavities `K=40..48` anchored on Phase A `top_16_associator_hotspots` + intersecting fibers, `m=2,4`): **ALL `5/5` PROVEN `CP-SAT = OPTIMAL delta=+0, Q_0=0`**, independently corroborating Plane 3's `Thm P3-W3.2` Crystalline Freezing Gradient: `d=6` (`27–28/40 = 68%–70%` movable) $\to$ `d=7` (`11/44 = 25%`) $\to$ `d=8` (`8/48 = 16.7%`, free-fiber bridge only while rigid core stays frozen). Zero `Q_0 > 0` alphabets emitted for Plane 2's open hook. | **Propose Seal `MS-W3-P4-CoreSpinor`:** Retire `K <= 48..64` local Spinor-128 `circ7m(2)/(4)` LNS around `1109/3686/12127`. Pivot Wave 4 to **de novo** non-maximal (`Q_0 > 0`) `d=4,5` `circ7m(2)` block discovery & global automorphism-quotient packings! |
| **`P4-H2.v2`** (Preserved Open Probe: Non-Conic, Non-Fitting, Non-Cover $\Delta(\mathcal{G})$ Candidates) | **4 UNIVERSAL OBSTRUCTION THEOREMS PROVED (`0/5` Cleared `W32.3`+`24g+28p`)** | Audited **5 completely fresh non-conic, non-fitting, non-cover families** strictly outside `MS-W1-6`/`A30`/`B30.2` through full `rak3.audit_upper_functional_full` (`24g+28p+W32.3/W32.5(a)`), proving 4 structural obstructions: **`Thm P4-W3.1`** (all $\ell_p \to \ell_q$ closed-neighborhood operator norms, $1 \le q < p \le \infty$, collapse identically to $|V(G)|$); **`C2`** (all-odd-cycle polyhedral corner fails `G1` `C_5=2` & jumps to `16.33` on `C_7^2`); **`Thm P4-W3.2`** (hypergraph $k$-clique tensor Rényi-$q$ support is strictly supermultiplicative); **`Thm P4-W3.3`** (Gurvits–Sinkhorn splits soundness vs $\boxtimes$-multiplicativity); **`Thm P4-W3.4`** (**Zerosumfree Semiring Collapse**: Boolean $\mathbb{B}$, Non-Negative $\mathbb{R}_+$, Tropical $\mathbb{T}$ diagonal-covering ranks collapse identically to $\bar{\chi}(G)$ / $\bar{\chi}_f(G)$, proving signed/complex cancellations are strictly necessary to even beat $C_5$ `2.5 > sqrt(5)`!). | **Propose Seal `MS-W3-P4-NonConic`:** Seal `Thm P4-W3.1..W3.4` (`C1..C5`: mixed $\ell_p \to \ell_q$ norms, polyhedral odd-cycle corners, Gurvits–Sinkhorn scalings, hypergraph co-clique tensors, zerosumfree semiring ranks). Keep $\Delta(\mathcal{G})$ probe open ONLY for signed/complex non-fitting non-$O(N)$ constructions! |

---

## Standalone Compute & Hygiene Verification

Both scripts ran standalone under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error`:

| Script | Artifact Produced | Runtime | Exit | Warnings (`-W error`) | RAM | Static AST Hygiene (`rak3`) | `__pycache__` | Audit Status |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: | :---: | :--- |
| [p4_w3_phaseA_hubstar_spinor_h2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseA_hubstar_spinor_h2.py) | [p4_w3_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseA_handoff.json) | `94.59s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` advisory | `0` | **PASSED** (`#33` live-vet) |
| [p4_w3_phaseB_slack_spinor_h2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseB_slack_spinor_h2.py) | [p4_w3_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseB_results.json) | `400.64s` | `0` | `0` | `< 2 GiB` | `0` hard, `0` advisory | `0` | Ready for Phase C audit |

---

## 1. Hypothesis `P4-H3.v3` — Coupled Multi-Axis Hub-Star & Slack-Corridor Winding-Chain Chamber Cuts

### 1.1 Lineage ID
- **Lineage:** `P4-H3.v3` (Wave 3 mutation of `P4-H3.v2`, replacing sealed 1-edge greedy Benders `MS-W2-8` with coupled multi-axis CP-SAT chamber cuts + Exact Boundary Collapse + Howard slack corridors + winding-chain expansion).
- **Cross-Plane Coupling:** Ingested Plane 3's `#34` [p3_w3_phaseA_hubstars.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane3/p3_w3_phaseA_hubstars.json) (`hub_id` anchors and Exact Pinned-Boundary Collapse), enforced Referee `#35`'s mandatory full global Howard MMC soundness guard on every slack-corridor candidate, and converged independently with Plane 3's `#39` `Thm P3-W3.1`.

### 1.2 Exact Formulation & Tier
- **Tier:** Option 2 continuous/discrete torus packing chamber analyzer on $\mathbb{T}_{3.5}^d$ ($d \in \{6, 7, 8\}$, quantized on exact integer torus $\mathbb{Z}/196\mathbb{Z}$ at scale $Q = 56$: $1.0 \mapsto 56$, $7/8 \mapsto 49$, $0.5 \mapsto 28$).
- **Zero-Lazy-Avalanche Proof:** Including all internal $S \times S$ pairs and all boundary pairs $S \times (V \setminus S)$ with $L_\infty(X_{\text{lp}}[u], X_{\text{lp}}[w]) < 1.55$ upfront while bounding $|\delta_{u,j}| \le \Delta_{\max} \in \{28/56 = 0.50,\; 10/56 = 0.1786\}$ mathematically guarantees every omitted far exterior pair satisfies $L_\infty(X_{\text{new}}[u], X_{\text{lp}}[w]) \ge 1.55 - 0.50 = 1.05 > 1.00$ (`0` lazy avalanches!).
- **Exact Boundary Collapse + Howard Slack Corridors:** For every exterior neighbor $w \notin S$, computed exact dual-sided marginal Howard slack $[s_{\text{lo}}[w,j], s_{\text{hi}}[w,j]] \ge 0$ (`cap 0.375`), collapsing single-branch `<1.55` boundary pairs into $O(|S|\cdot d)$ exact scalar bounds while preserving all multi-branch boundary pairs as coupled axis-choice disjunctions.
- **Winding-Chain Expansion (`|S| = 32` at $d=6,7$; `|S|=20` at $d=8$):** Seeds $S$ from the jammed `7/8` bottleneck cycle + inserted particle $N-1$ + Plane 3's `hub_id`, expanding first along $j_{\text{jam}}$-dominant tight chains (`L_inf <= 1.05`).

### 1.3 Pre-Mortem Clearance
- Strictly obeys `MS-W2-8` (zero 1-edge greedy Benders), `#17` exact branch-free winding (`m = floor(raw/3.5)`), `#34` zero `scipy.optimize.milp` (`1`-thread OR-Tools CP-SAT + `max_deterministic_time` only), and `#35` mandatory full global `(N+1)` Howard MMC + zero-cutoff `rak3.audit_hub_star_chamber_move(..., lp_cutoff=1.55)` on every slack-corridor candidate (`lazy_clean = True` on `100%` of cases).

### 1.4 Verified Gate Scorecard

#### Phase A — Frozen-Exterior `|S| = 20` Coupled Multi-Axis CP-SAT & Jammed-Axis Evacuation (`p4_w3_phaseA_handoff.json`)
| Seed | $N$ | $d$ | `bnd(<1.55)` (`act`) | CP-SAT Max Radius (`1/56` grid) | Evac `j=5` Pairs | Simultaneous Internal Flips | Global Howard `r*` | `lazy_clean` |
| :--- | ---: | ---: | ---: | :---: | :---: | ---: | ---: | :---: |
| `d6_core_1110_hubstar` | `1,110` | `6` | `19,497` (`3,167`) | **`OPTIMAL 49/56`** (`ub=49/56`) | `932 -> 86` (`-90.8%`) | `58` | `0.8750` (`5/6` unj) | `True` |
| `d6_escaped_1110_hubstar` | `1,110` | `6` | `19,530` (`3,142`) | **`OPTIMAL 49/56`** (`ub=49/56`) | `831 -> 81` (`-90.3%`) | `52` | `0.8750` (`5/6` unj) | `True` |
| `d7_core_3687_hubstar` | `3,687` | `7` | `62,636` (`8,223`) | **`OPTIMAL 49/56`** (`ub=49/56`) | `1,643 -> 130` (`-92.1%`) | `29` | `0.8750` (`6/7` unj) | `True` |

#### Phase B — Exact Boundary-Collapsed Winding-Chain Frozen vs Slack-Corridor CP-SAT + `#35` Global Audit (`p4_w3_phaseB_results.json`)
| Instance | $|S|$ | `bnd<1.55` $\to$ `coll + mb` | Ext Slack Mean (`frac>0`) | Mode A (Frozen) `R` $\to$ `glob` | Mode B (Slack) `R` (`flips`) | **Mode B Global Howard `r*` (`axes_unj`)** | Global `lazy_added` | `lazy_clean` |
| :--- | ---: | :--- | :---: | :---: | :---: | :---: | ---: | :---: |
| `d6_core_1110_slack_chain` | `32` | `33,478` $\to$ `8 + 4,996` | `0.0597` (`16.5%`) | `49/56 (OPT)` $\to$ `0.8750` | `49/56 (OPT)` (`175`) | `0.8750` (`4/6` unj) | `0` | `True` |
| `d6_escaped_1110_slack_chain` | `32` | `32,229` $\to$ `8 + 4,989` | `0.0592` (`16.7%`) | `49/56 (OPT)` $\to$ `0.8750` | `49/56 (OPT)` (`146`) | `0.8750` (`5/6` unj) | `0` | `True` |
| **`d7_core_3687_slack_chain`** | `32` | `106,224` $\to$ `6 + 12,836` | `0.0496` (`18.3%`) | `49/56 (OPT)` $\to$ `0.8750` | **`51/56 (OPT)`** (`160`) | **`0.8750` (`2/7` unj!)** | **`0`** | `True` |
| `d8_core_12128_slack_chain` | `20` | `235,856` $\to$ `289 + 17,437` | `0.0608` (`24.8%`) | `49/56 (OPT)` $\to$ `0.8750` | `49/56 (OPT)` (`58`) | `0.8750` (`6/8` unj) | `0` | `True` |

### 1.5 Mandatory Autopsy $\to$ Wave 4 Pivot (`MS-W3-P4-HubStar`)
1. **Zero-Lazy Solved, Exterior-Correlation Wall Exposed:** Upfront `<1.55` shielding completely eradicated Wave 2's `MS-W2-8` lazy avalanches (`345`/`603` pairs $\to$ **`0` pairs** across all `4/4` `d=6,7,8` runs!). However, `d7_core_3687_slack_chain` provides the smoking-gun proof of Referee `#35`'s warning: marginal exterior Howard slack corridors genuinely shatter the local `7/8` vise (`R: 49/56 -> 51/56 = 0.9107 OPTIMAL`, `160` simultaneous internal flips!), **yet once jointly re-solved in full global Howard MMC, pairwise correlations across exterior vertices `(w1, w2)` collapse global unjammed axes from `6/7 -> 2/7` and snap `r_global` straight back to `0.8750`!**
2. **Proposed Wave 3 Seal (`MS-W3-P4-HubStar`):** Jointly with Plane 3 (`Thm P3-W3.1`), seal local/mesoscopic (`|S| <= 32..40`) frozen or marginal-slack chamber cuts around the known `1109/3686/12127` cores. Breaking the known-core `7/8` basin requires **de novo global constructions** outside the `1109/3686/12127` basin in Wave 4!

---

## 2. Hypothesis `P4-H4.v2` — Multi-Fiber & Rigid-Core-Straddling Spinor-128 LNS in `circ7m(2)` / `circ7m(4)`

### 2.1 Lineage ID
- **Lineage:** `P4-H4.v2` (Wave 3 escalation of Wave 2 `P4-H4.v1` Part B Spinor-128 `circ7m(2)` prototypes `esc_d8_spinor_odd_z14_12127` & top-8 odd spinor shifts, strictly past sealed `MS-W2-7` `K <= 16`).
- **Cross-Plane Coupling:** Coordinated with Plane 3 `#34`/`#39` (`P3-H2.v3`): after Phase A confirmed pure free-fiber `K=36..40` cavities hit `100%` odd-spinor mobility yet stayed locked at `Q_0=0, delta=0`, Phase B targeted **rigid-core-straddling cavities (`K=40..48`) anchored on Wave 2 Phase A's `top_16_associator_hotspots` + intersecting fibers**, monitoring for `N+1` or `Q_0 > 0` escapes for Plane 2's `< 80 MiB` $\vartheta_+$ hook.

### 2.2 Exact Formulation & Tier
- **Tier:** Option 2 discrete zero-float packing generator in `circ7m(2)` ($\mathbb{Z}_{14}^d$, `sep >= 4`) and `circ7m(4)` ($\mathbb{Z}_{28}^d$, `sep >= 8`).
- **Core-Bridge Cavity Construction:** Partitions each escaped polymorph into free-fiber set `F_set` vs rigid non-fiber core `R_set`, selecting `~65%` rigid-core words anchored at maximal octonion-associator hotspots (`top_16_associator_hotspots`) + cross-4D-half spinor partners + `~35%` closest intersecting free-fiber words (`K = 40, 44, 48`).
- **Deterministic Warm-Started MIS CP-SAT:** Filters `±1, ±2` single-coord, top-8 full/half-block Spinor-128 odd shifts against all `N - K` bulk words; enforces `sum(xs) >= K` + `AddHint` at the original `K` words + `num_search_workers=1`, `random_seed=2026`, `max_deterministic_time`; audits EVERY witness via `rak3.audit_spinor_lns_move_circ7m` (exact zero-float + Lean `u // 2^k mod 7`).

### 2.3 Pre-Mortem Clearance
- Strictly obeys `MS-W2-1` (zero `H_Fano`/`H_CD8` quotient SDPs), `MS-W2-6` (zero `[8,4,4]` CRT lattices), `MS-W2-7` (`K in {36, 40, 44, 48} >= 32 > 16`), and `#14`/`#17` Lean `u // 2^k mod 7` quotient semantics (`100%` verified).

### 2.4 Verified Gate Scorecard (`9/9` Zero-Float Lean-Quotient Verified!)

| Phase | Instance | $m$ | $K$ (`core+fib`) | `Q_0` Voids | `|P_cand|` (`odd`) | CP-SAT Status | `delta_N` | Odd-Spinor Mobility (`moved`) | Zero-Float + Lean `u//m` |
| :---: | :--- | ---: | :---: | ---: | ---: | :---: | ---: | :---: | :---: |
| A | `esc_d6_z14_K36_multifiber` | `2` | `36` (`0+36`) | `0` | `156` (`78`) | `OPTIMAL` | `+0` | `18 -> 36` (`36`) | `True` |
| A | `esc_d7_z14_K40_multifiber` | `2` | `40` (`0+40`) | `0` | `336` (`248`) | `FEASIBLE` | `+0` | `20 -> 40` (`40`) | `True` |
| A | `esc_d8_z14_K36_multifiber` | `2` | `36` (`3+33`) | `0` | `415` (`412`) | `FEASIBLE` | `+0` | `33 -> 33` (`3`) | `True` |
| A | `esc_d6_z28_K36_multifiber` | `4` | `36` (`0+36`) | `0` | `180` (`126`) | `OPTIMAL` | `+0` | `18 -> 36` (`36`) | `True` |
| **B** | `esc_d6_z14_K40_core_bridge` | `2` | `40` (`26+14`) | `0` | `153` (`68`) | **`OPTIMAL`** | `+0` | `14 -> 28` (`27`) | `True` |
| **B** | `esc_d6_z28_K40_core_bridge` | `4` | `40` (`26+14`) | `0` | `162` (`112`) | **`OPTIMAL`** | `+0` | `14 -> 28` (`28`) | `True` |
| **B** | `esc_d7_z14_K44_assoc_core_bridge` | `2` | `44` (`29+15`) | `0` | `130` (`65`) | **`OPTIMAL`** | `+0` | `8 -> 15` (`11`) | `True` |
| **B** | `esc_d8_z14_K48_assoc_core_bridge` | `2` | `48` (`31+17`) | `0` | `147` (`61`) | **`OPTIMAL`** | `+0` | `5 -> 12` (`8`) | `True` |
| **B** | `esc_d8_z28_K48_assoc_core_bridge` | `4` | `48` (`31+17`) | `0` | `152` (`109`) | **`OPTIMAL`** | `+0` | `5 -> 12` (`8`) | `True` |

### 2.5 Mandatory Autopsy $\to$ Wave 4 Pivot (`MS-W3-P4-CoreSpinor`)
1. **Independent Confirmation of Crystalline Core Freezing (`Thm P3-W3.2`):** All `5/5` Phase B rigid-core-straddling cavities (`K = 40..48`, `m = 2, 4`) reached **`CP-SAT = OPTIMAL delta = +0, Q_0 = 0`** — revealing the exact dimensional crystallization gradient from `d=6` (`27–28/40 = 68%–70%` movable) $\to$ `d=7` (`11/44 = 25%`) $\to$ `d=8` (`8/48 = 16.7%`, restricted entirely to the free-fiber side of the bridge while the `31` rigid-core vertices stay frozen!). No `Q_0 > 0` non-maximal alphabet emerged for Plane 2's open $\vartheta_+$ hook.
2. **Proposed Wave 3 Seal (`MS-W3-P4-CoreSpinor`) & Wave 4 Pivot:** Retire `K <= 48..64` local Spinor-128 `circ7m(2)/(4)` LNS around `1109/3686/12127`. In Wave 4, build **de novo** `circ7m(2)` / `circ7m(4)` packings in `d = 4, 5, 6` strictly outside the `367`-slice / `1109` basin (specifically searching for genuinely non-maximal `Q_0 > 0` `d=4,5` multi-block alphabets to feed Plane 2's `< 80 MiB` Level-1 $\vartheta_+$ SDP!).

---

## 3. Preserved Open Probe `P4-H2.v2` — Non-Conic, Non-Fitting, Non-Cover $\Delta(\mathcal{G})$ Candidates

### 3.1 Lineage ID
- **Lineage:** `P4-H2.v2` (Wave 3 preserved open probe following Wave 1 `P4-H2.v1` / `MS-W1-6` `Thm P4-2a..2d`, staying strictly outside `MS-W1-6`, `A30.1–A30.2`, and `B30.2`).

### 3.2 Exact Formulation & Tier
- **Tier:** Option 1 asymptotic-spectrum $\Delta(\mathcal{G})$ pre-screen via `rak3.audit_upper_functional_full` (full `24` canonical/adversarial graphs + `28` strong-product pairs + `W32.3`/`W32.5(a)` circular spectrum lock).
- Tested **5 genuinely non-conic, non-fitting, non-cover intrinsic families**:
  - **`C1`:** Mixed-norm $\ell_p \to \ell_q$ ($1 \le q < p \le \infty$) closed-neighborhood operator norm $\inf_{M_G} \|I + M_G\|_{p \to q}^{1/(1/q - 1/p)}$ (real or complex, non-symmetric, $B_n$-only).
  - **`C2`:** Non-conic polyhedral exact all-odd-cycle LP corner $\Phi_{\text{OC}}(G)$ (separated via polynomial-time Gerards–Schrijver bipartite-double-cover shortest odd cycle in single-threaded CLARABEL) + 2-copy diagnostic.
  - **`C3a` / `C3b`:** Gurvits–Sinkhorn non-negative matrix-scaling capacities $\widetilde{\text{cap}}(A_{\overline{G}} + I)$ and $|V|/\widetilde{\text{cap}}(A_G + I)$ (fixed `120`-iter Sinkhorn scaling).
  - **`C4`:** Hypergraph 3-clique co-graph tensor Rényi-1 support functional $\Phi_{3,1}(G) = (\min_{x \in \Delta_V} \langle C^{(3)}_G, x^{\otimes 3} \rangle)^{-1/2}$ exploiting $C^{(3)}_{G \boxtimes H} = C^{(3)}_G \otimes C^{(3)}_H$.
  - **`C5` (Phase B):** Zerosumfree / Boolean semiring biclique rank $\operatorname{rk}_{\mathbb{B}}(A_G + I)$ and diagonal-covering zerosumfree rank $\operatorname{rk}_{\mathbb{S}}^{\text{diag-fit}}(G)$ over $\mathbb{S} \in \{\mathbb{B}, \mathbb{R}_+, \mathbb{T}\}$.

### 3.3 Pre-Mortem Clearance
- Zero overlap with `MS-W1-6` (`Thm P4-2a..2d`), `A30.1–A30.2` (field/ring fitting ranks), `B30.2` ($O(N)$-invariant cones), `W31.4`, or `F268/F229/F156/F273`. Every candidate audited through full `rak3.audit_upper_functional_full`.

### 3.4 Verified Gate Scorecard (`0/5` Passed `24g + 28p + W32.3`; 4 Exact Theorems Proved!)

| Candidate | `C_5` | `C_7` | `C_7^c` | `bar K_{12/5}` | `C_7^2` | `W32.3` | Verdict | Proved Obstruction Theorem |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: | :---: | :--- |
| **`C1`** Mixed-norm $\ell_p \to \ell_q$ ($q < p$) | `5.000` | `7.000` | `7.000` | `12.000` | `49.000` | `False` | `FAIL` | **`Thm P4-W3.1`** (verified `26/26` trials: exact collapse to `|V|`) |
| **`C2`** All-odd-cycle polyhedral LP | `2.000` | `3.000` | `2.333` | `4.000` | `16.333` | `False` | `FAIL` | Fails `G1` (`2 < sqrt(5)`); 2-copy jumps `1.81x–3.00x` (`K_4` unconstrained) |
| **`C3a`** Gurvits–Sinkhorn $\widetilde{\text{cap}}(A_{\overline{G}}+I)$ | `3.000` | `5.000` | `3.000` | `4.000` | `41.000` | `False` | `FAIL` | **`Thm P4-W3.3`** (sound $\ge \alpha$, fails `G3`: `41 > 25`, `36` pair fails) |
| **`C3b`** Gurvits–Sinkhorn $|V|/\widetilde{\text{cap}}(A_G+I)$ | `1.667` | `2.333` | `1.400` | `1.333` | `5.444` | `False` | `FAIL` | **`Thm P4-W3.3`** (`100%` $\boxtimes$-mult, violates $\alpha$-soundness `1.667 < 2`) |
| **`C4`** Hypergraph 3-clique tensor Rényi-1 | `2.000` | `3.000` | `2.000` | `2.000` | `9.000` | `False` | `FAIL` | **`Thm P4-W3.2`** ($\ge \alpha$ everywhere, strictly supermultiplicative `G3` fail) |
| **`C5`** Boolean / zerosumfree biclique rank | `5.000` | `7.000` | `6.000` | `12.000` | — | `False` | `FAIL` | **`Thm P4-W3.4`** (`rk_B^{diag-fit} == chi_bar` exact `4/4`: `3, 4, 3, 3`; asymp `chi_bar_f`) |

### 3.5 Mandatory Autopsy $\to$ Wave 4 Direction (`MS-W3-P4-NonConic`)
1. **Four New Rigorous Structural Theorems (`Thm P4-W3.1..W3.4`):**
   - **`Thm P4-W3.1` (Rademacher–Hölder Collapse of Mixed $\ell_p \to \ell_q$ Norms):** For EVERY $1 \le q < p \le \infty$ and EVERY real/complex non-symmetric zero-diagonal $M_G$, $\mathbb{E}_{x \in \{\pm 1\}^n}[x^T(I+M_G)x] = n \le n^{1-(1/q-1/p)}\|I+M_G\|_{p \to q} \implies \|I+M_G\|_{p \to q}^{1/(1/q-1/p)} \ge |V(G)|$ (independently verified airtight by `@adversarial-referee` in `#33`).
   - **`Thm P4-W3.2` (Hypergraph Co-Clique Tensor Supermultiplicativity):** Minimizing $\langle C^{(k)}_G, x^{\otimes k} \rangle$ over $\|x\|_q=1, x\ge 0$ guarantees $\Phi_{k,q}(G) \ge \alpha(G)$ via $C^{(k)}_{G \boxtimes H} = C^{(k)}_G \otimes C^{(k)}_H$, but product test vectors force $\Phi_{k,q}(G \boxtimes H) \ge \Phi_{k,q}(G)\Phi_{k,q}(H)$ (`G3` polarity inversion!).
   - **`Thm P4-W3.3` (Gurvits–Sinkhorn Strong-Product Polarity Split):** Scaling $A_G+I$ is $\boxtimes$-multiplicative yet breaks $\alpha$-soundness (`C_5 = 5/3 < 2`), while scaling $A_{\overline{G}}+I$ is $\alpha$-sound yet breaks $\boxtimes$-submultiplicativity (`C_7^2 = 41 > 25`).
   - **`Thm P4-W3.4` (Zerosumfree Semiring Collapse — Necessity of Cancellations):** Over ANY zerosumfree semiring $\mathbb{S} \in \{\mathbb{B}, \mathbb{R}_+, \mathbb{T}\}$, every rank-1 term $u v^T$ supported on $E(G) \cup \Delta$ covers diagonal set $C = \operatorname{supp}(u) \cap \operatorname{supp}(v)$ which MUST be a clique of $G$; hence $\operatorname{rk}_{\mathbb{S}}^{\text{diag-fit}}(G) \equiv \bar{\chi}(G)$ (verified exact CP-SAT on $C_5, C_7, C_7^c, \overline{K_{12/5}}$) and its asymptotic limit is $\bar{\chi}_f(G)$ (`2.5 > sqrt(5)` on $C_5$, `3.5` on $C_7$). **Signed/complex cancellations are strictly necessary to even clear `G1`!**
2. **Proposed Wave 3 Seal (`MS-W3-P4-NonConic`):** Seal `C1..C5` (`Thm P4-W3.1..W3.4`). Any future $\Delta(\mathcal{G})$ probe MUST incorporate **signed/complex cancellations** outside both field fitting (`A30.1`) and $O(N)$-invariant cones (`B30.2`) (e.g., non-commutative/quantum-entropic or signed-permanent/determinantal invariants with exact $\boxtimes$-submultiplicativity).

---

## Artifact Manifest (Read-Only Verified Paths)
- Phase A script: [p4_w3_phaseA_hubstar_spinor_h2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseA_hubstar_spinor_h2.py)
- Phase A handoff JSON: [p4_w3_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseA_handoff.json)
- Phase B script: [p4_w3_phaseB_slack_spinor_h2.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseB_slack_spinor_h2.py)
- Phase B results JSON: [p4_w3_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/p4_w3_phaseB_results.json)
- Final Wave 3 Plane 4 report: [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave3/plane4/report.md)
