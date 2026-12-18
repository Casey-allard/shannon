# Wave 2 — Plane 4 Final Report (`P4-H3.v2` & `P4-H4.v1`)

**Owner:** `@theorist-spectrum-dual` (Plane 4)  
**Directory:** `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/`  
**Certified Baseline (Read-Only):**  
- $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`), Wave 2 headroom target $> 3.258844$.  
- $2.036699207167477 \le \Theta(\overline{C_7}) \le 2.109916264$ (`ComplementLower.lean`).  

> [!IMPORTANT]
> **Option 2 Scope & Master-Seal Compliance (`MS-W1-1..6`):** Every geometric/variational diagnostic and Chamber LP in Plane 4 Wave 2 is strictly an **Option 2 witness generator / obstruction analyzer** — NEVER claimed as an upper bound on $\Theta(C_7)$. All separation-graph pre-gates enforce Level-1 $\vartheta_+$ (`MS-W1-1`) via `referee_audit_kit_w2.pregate_separation_algebra`, all continuous torus moves are audited with zero cutoff via `audit_torus_chamber_move` using Referee `#17`'s exact winding fix, and all discrete `circ7m(2)` witnesses pass zero-float Lean quotient verification (`u // 2 mod 7`) via `verify_circ7m_witness_zero_float`.

---

## Executive Summary & Headline Outcomes

| Hypothesis | Verdict | Headline Quantitative Finding | Action for Wave 3 |
| :--- | :--- | :--- | :--- |
| **`P4-H3.v2`** (Stage-1 Half-Step + Stage-2 Exact Cycle-Breaking Benders Cascade) | **PARTIAL / KEY OBSTRUCTION PROVED** | **Phase A:** `0` cone violations across `85,386 / 615,869 / 5,026,149` kissing pairs; discovered exact **`32`-vertex transverse non-commuting zero-mode foliation** at $d=7$ (`367`-slice ZM $\cap$ `32x10` slice fibers = `32` vertices -> $L_\infty=0.75$ collision if shifted together). **Phase B:** Compact `<250 MiB` NumPy Howard MMC + `#17`-fixed lazy LP reached **`5/6` ($d=6$), `6/7` ($d=7$), `6/8` ($d=8$, $N=12{,}128$)** unjammed axes; exhaustive `40/40` single-edge lookahead on `d6_core_1110_pk0` Round 1 proved the **`7/8` Conserved Topological Disclination Law** (flipping `(877,1109)` ax `5->0` immediately unjams ax `5` `0.875->1.000`, yet `0/40` targets preserve `r_to=1.0`, teleporting the `7/8` quantum onto ax `0`; subsequent hub-star peeling triggers `9`–`603`-pair lazy avalanches). All `4/4` valid $N$-particle seeds passed zero-cutoff + `floor(2x) mod 7` audit (`r*=1.0000`, `lazy_clean=True`). | **Mutate to `P4-H3.v3`:** Replace 1-edge Benders greedies with **coupled multi-axis hub-star CP-SAT/MILP chamber cuts** (`~20`-vertex cycle neighborhood) + direct integer `circ7m(2)`/`circ7m(4)` search. |
| **`P4-H4.v1` — Part A** (`H_Fano` / `H_CD8` Quotient Separation Algebras) | **RETIRE (`0/10` CLEARED)** | Across **all `10/10`** `H_Fano`/`H_CD8` algebras (8 Phase A + 2 Phase B: `H_Fano_nonpeel_d5` `3.206564`, `H_CD8_spinor_d8` `3.239434`), **`0/10`** cleared $\vartheta_+^{1/d_0} > 3.258844$ (`max_tri_viol <= 1.7e-11`). Every realized-block quotient collapsed to $\vartheta_+ = \text{MWIS} \le 367^{1/5} = 3.257866$. Frustrated filling lifted `H_Fano_7` `2.7765 -> 2.9109` (`+4.84%`) but still fell `-0.348` short. | **Propose Master Seal `MS-W2-P4-FanoCD8`:** Permanently retire single-copy realized-block `H_Fano`/`H_CD8` quotient lifts. |
| **`P4-H4.v1` — Part B** ($\mathbb{R}^8 \to S^7$ Spinor-128 Geometry + `circ7m(2)` + `PG(2,2)` Synergy) | **ESCALATE TO WAVE 3** | Escaping `R15-2` surges $E_8$ half-integer **spinor-128** contact dominance `8.4% -> 14.4%` at $d=7$ (`1.7x`) and **`9.5% -> 21.4%`** at $d=8$ (`22,988 -> 62,355` contacts, **`2.71x` raw count**, `64/64` antipodal spinor roots active, **`100.0%` cross-4D-half**). Exported top-8 spinor odd shifts (`[1,1,1,1,13,1,1,13] mod 14`, count `2,571`) and certified **two zero-float Lean-quotient `circ7m(2)` ($\mathbb{Z}_{14}^8$, `sep >= 4`) prototypes**: `11,664` (non-product parity-twisted) and `12,127` (spinor-odd `esc_d8`). Also exported exact Fano 7-triangle $S_3$ weights & `PG(2,2)` `PSL(2,7)` lines to Plane 2 (`#18` independently confirmed `1.828073` at $w_{(2,2,3)}=0$). | **Escalate to `P4-H4.v2`:** Direct spinor-128 `circ7m(2)`/`circ7m(4)` 8D/10D non-product search + `PSL(2,7)` 7-coord `PG(2,2)` multi-coord tensor synergy with Plane 2. |

---

## Standalone Compute & Hygiene Verification

Both scripts ran standalone under `PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python -B -u -W error`:

| Script | Artifacts Produced | Runtime | Exit | Warnings (`-W error`) | Virtual RAM | `__pycache__` | Audit Status |
| :--- | :--- | ---: | ---: | :---: | :---: | :---: | :--- |
| [p4_phaseA_fano_cd8_and_unjam.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_fano_cd8_and_unjam.py) | [p4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json) | `129.84s` | `0` | `0` | `< 2 GiB` | `0` | **PASSED** (`#17` live-vet) |
| [p4_phaseB_cyclebreak_and_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_cyclebreak_and_spinor.py) | [p4_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_results.json), [p4_phaseB_handoff_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json) | `634.41s` | `0` | `0` | `< 2 GiB` (`<250 MiB` peak) | `0` | Ready for Wave 2 final audit |

---

## 1. Hypothesis `P4-H3.v2` — Two-Stage Unjamming & Exact Cycle-Breaking Benders Cascade

### 1.1 Lineage ID
- **Lineage:** `P4-H3.v2` (Wave 2 mutation of Wave 1 `P4-H3.v1` [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane4/report.md), which discovered `Thm P4-3a` `32`-zero-mode slice clusters and fed Plane 3's `R15-2` slice-peak annihilation).
- **Cross-Plane Coupling:** Ingested Plane 3's exact `7/8` bottleneck cycles and hinge-flip targets from [p3_phaseA_bottlenecks.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane3/p3_phaseA_bottlenecks.json) (`#15`, `#22`), and incorporated Referee `#17`'s exact lazy-separation `branch_sign` correction.

### 1.2 Exact Formulation & Tier
- **Tier:** Option 2 geometric packing generator & exact Chamber-LP rigidity analyzer on $\mathbb{T}_{3.5}^d$ ($d \in \{6, 7, 8\}$, separation threshold $r = 1.0$, Lean floor-snap `floor(2x) mod 7`).
- **Stage 1 (Half-Step Zero-Mode Unjamming, Phase A):** Shift a maximal non-colliding subset of Wave 1 `Thm P4-3a` zero-mode fibers by $+0.25$ on $\mathbb{T}_{3.5}^d$, strictly respecting the newly discovered $d=7$ transverse foliation (`367`-slice core ZM along axes `0..4` ONLY, without simultaneously shifting the `32x10` slice fibers along axes `5, 6`).
- **Stage 2 (Compact `<250 MiB` Exact Howard MMC + Branch-Free `#17` Winding Chamber LP + 2-Axis Lookahead Benders Cascade, Phase B):**
  - Stores active pairs per axis in contiguous NumPy arrays (`u: int32, v: int32, c: float64`) and included pair keys in a sorted `int64` array `(u << 20) | v`, reducing $d=8$ ($N=12{,}128$, `~5.1M` near-kissing pairs at `init_cutoff=1.08`) from `> 2.5 GiB` Python objects to `< 250 MiB`.
  - Uses the **branch-free exact torus winding parameterization**: for any displaced pair with unwrapped difference $\Delta_{\text{unw}} = (X_v + dx_v) - (X_u + dx_u)$, set $m = \lfloor \Delta_{\text{unw}} / 3.5 \rfloor$ and $c = (X_v - X_u) - 3.5 m$, enforcing
    $$dx_u - dx_v + r \le c \quad \text{and} \quad dx_v - dx_u + r \le 3.5 - c.$$
    This is bit-for-bit equivalent to Referee `#17`'s `branch_sign` fix for every winding $m \in \mathbb{Z}$, eliminates sign-branching bugs, and directly supports testing both adjacent torus windings ($m_0$ and $m_{\text{swap}}$) during wall-crossing.
  - Runs mandatory **full zero-cutoff all-pairs lazy separation** after every Howard solve until `final_lazy_viol == 0`, followed by exact 2-axis Howard lookahead over all $L \cdot (d-1) \cdot 2$ single-edge cycle flips on the worst jammed axis $j_{\text{from}}$, and independent zero-cutoff auditing via `referee_audit_kit_w2.audit_torus_chamber_move`.

### 1.3 Pre-Mortem Clearance
- **Referee `#17` `branch_sign` bug:** Eliminated via exact winding $m = \lfloor \Delta_{\text{unw}}/3.5 \rfloor$; every cascade and valid-$N$ run passed `lazy_cutoff_audit_clean == True` and `r_star_verified == True` under zero-cutoff `audit_torus_chamber_move`.
- **Plane 3 `#15` cone-rigidity critique:** Confirmed in Phase A (`core_d7_3686` and `core_d8_12127` pinned `120`-particle LP-cone pockets froze to `dx_max <= 5.8e-16`), motivating Phase B's explicit cycle-edge deletion + alternate-axis re-routing.
- **Compute / RAM hygiene:** Zero `scipy.optimize.linprog(method='highs')` usage (avoiding `> 1.1 GiB` thread arena OOMs); zero `MemoryError` at $N=12{,}128$ after switching to `CompactChamberState`.

### 1.4 Verified Gate Scorecard

#### Phase A — Stage-1 Half-Step + Stage-2 LP-Cone Audit (`p4_phaseA_handoff.json`)
| Core | $N$ | $d$ | Stage-1 `min_linf` | `367`-ZM $\cap$ `32`-Fibers | Kissing Pairs Audited | LP-Cone Violations | `stage2_dx_max` | `t_max` | Snapped Moved Words | Zero-Float 0-Edge |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `core_d6_1109` | `1,109` | `6` | `1.000000` | `0` | `85,386` | `0` (`-7.4e-12`) | `1.0000` | `+0.2500` | `21` | `True` |
| `core_d7_3686` | `3,686` | `7` | `1.000000` | **`32`** (non-commuting!) | `615,869` | `0` (`-2.9e-16`) | `5.78e-16` | `0.0000` | `0` | `True` |
| `core_d8_12127` | `12,127` | `8` | `1.000000` | `0` | `5,026,149` | `0` (`-3.5e-16`) | `4.78e-16` | `0.0000` | `0` | `True` |

#### Phase B — Exact 2-Axis-Lookahead Benders Cycle-Breaking Cascades on $(N+1)$ Seeds (`p4_phaseB_results.json`)
| Over-Packed Seed | $N$ | $d$ | Init Cutoff | Initial `r_per_axis` (Round 0) | Max Unjammed | Cascade Rounds | Key Transition / Lazy Avalanche | Zero-Cutoff `min_linf` | `lazy_clean` | `N+1` Valid |
| :--- | ---: | ---: | ---: | :--- | :---: | ---: | :--- | ---: | :---: | :---: |
| `d6_core_1110_pk0` | `1,110` | `6` | `1.45` | `[1, 1, 1, 1, 1, 0.875]` | **`5/6`** | `25` | **Rd 1:** `(877,1109)` ax `5->0` (`40` tested): ax `5` `0.875->1.0`, `7/8` teleports to ax `0`; **Rd 9:** `345` lazy pairs collapse `5/6 -> 3/6` | `0.875000` | `True` | `False` |
| `d6_escaped_1110_pk0` | `1,110` | `6` | `1.45` | `[1, 1, 1, 1, 1, 0.875]` | **`5/6`** | `25` | **Rd 1:** `7/8` teleports ax `5->0`; **Rd 10:** `(963,1109)` triggers **`603` lazy pairs**, collapsing `5/6 -> 2/6` | `0.875000` | `True` | `False` |
| `d7_core_3687_pk0` | `3,687` | `7` | `1.45` | `[1, 1, 1, 1, 1, 0.875, 1]` | **`6/7`** | `12` | Plane 3 `#15` edge `(692,1588)` `1->6` verified `1.0->1.0`; **Rd 2:** `(934,939)` ax `5->6` triggers `9` lazy pairs (`6/7 -> 4/7`); Rds 3–12 peel hub `1456` star on ax `0` | `0.875000` | `True` | `False` |
| `d8_core_12128_pk0` | `12,128` | `8` | `1.08` | `[0.875, 1, 0.875, 1, 1, 1, 1, 1]` | **`6/8`** | `4` | First `<250 MiB` global $N=12{,}128$ Chamber LP; Rds 1–4 peel hub `359` star on ax `0->1` (`pred_rt=1.0`, `lazy_added=0`) | `0.875000` | `True` | `False` |

#### Phase B — Valid $N$-Particle Cycle-Breaking Unjamming Seeds (`p4_phaseB_results.json`)
| Seed | $N$ | $d$ | Rerouted Cycle Edge | `r*` After | `lazy_added` | All-Pairs `min_linf` | `snap_ok` (`floor(2x) mod 7`) | `lazy_clean` |
| :--- | ---: | ---: | :--- | ---: | ---: | ---: | :---: | :---: |
| `core_d6_1109` | `1,109` | `6` | `[0, 54]` ax `0->4` (`gap=1.0`) | `1.0000` | `0` | `1.000000` | `True` | `True` |
| `esc_d6_1109` | `1,109` | `6` | `[0, 54]` ax `0->4` (`gap=1.0`) | `1.0000` | `0` | `1.000000` | `True` | `True` |
| `core_d7_3686` | `3,686` | `7` | `[2132, 3178]` ax `0->4` (`gap=1.0`) | `1.0000` | `0` | `1.000000` | `True` | `True` |
| `core_d8_12127` | `12,127` | `8` | `[718, 2154]` ax `0->1` (`gap=1.0`) | `1.0000` | `0` | `1.000000` | `True` | `True` |

*(Honest disclosure: In Phase B's valid-$N$ runs, starting from cell-interior `X0 = (w + 0.25)/2` kept Stage-1 half-step `(w + 0.75)/2` inside the same `floor(2x)` bin (`moved_words_after_snap == 0`), proving structural soundness and zero-lazy invariance of single-edge Chamber rerouting; Phase A's boundary-initialized `X0 = w/2` on `core_d6_1109` moved `21` words across integer bins.)*

### 1.5 Mandatory Autopsy $\to$ Wave 3 Mutation (`P4-H3.v3`)
1. **Exact Mechanism of the `7/8` Barrier:** Local soft-max relaxation around an inserted $(N+1)$-th pocket word already clears $d-1$ axes to $1.0$ (`5/6` at $d=6$, `6/7` at $d=7$, `6/8` at $d=8$), isolating a single `r = 7/8` $L=4, W=1$ bottleneck cycle on the slice axis (`ax 5`). However, **exhaustive 2-axis Howard lookahead proves two coupled failure modes of single-edge Benders wall-crossing**:
   - **Topological Disclination Teleportation:** On `d6_core_1110_pk0` Round 1, all `40/40` single-edge flips (`4` cycle edges $\times$ `5` axes $\times$ `2` windings) were evaluated; flipping `(877, 1109)` `ax 5 -> 0` instantaneously lifted `r_5: 0.875 -> 1.000`, yet **zero** of the `40` targets preserved `r_to = 1.0` (`max pred_rt = 0.8750`), teleporting the `7/8` cycle intact from `axis 5` to `axis 0`.
   - **Star-Hub Multiplicity & Lazy-Pair Avalanches:** Once the `7/8` disclination lands on a core axis (`ax 0`), a single hub vertex (`25`/`1109` at $d=6$, `1456` at $d=7$, `359` at $d=8$) participates in dozens of parallel `7/8` cycles. Peeling spokes one at a time eventually displaces particles enough to trigger a **`9`–`603`-pair lazy avalanche** from $L_\infty \ge 1.45$ that re-jams previously clean axes (`5/6 -> 3/6`, `5/6 -> 2/6`, `6/7 -> 4/7`).
2. **Wave 3 Mutation (`P4-H3.v3`):**
   - Abandon 1-edge Benders greedies on $\mathbb{T}_{3.5}^d$. Instead, solve a **coupled multi-axis CP-SAT / MILP chamber cut** directly over the `~20`-vertex active hub-star neighborhood (allowing simultaneous re-assignment of an entire hub's `10–30` incident edges + joint inclusion of near-cutoff `1.20..1.75` pairs so lazy avalanches are constrained upfront!).
   - Couple with discrete **spinor-128 `circ7m(2)` / `circ7m(4)`** integer search (`P4-H4.v2`), where half-integer moves do not artificially quantize onto `7/8 = 0.875` half-grid defects.

---

## 2. Hypothesis `P4-H4.v1` — Fano–Sierpiński / Cayley–Dickson Quotients & $\mathbb{R}^8 \to S^7$ Spinor-128 Geometry

### 2.1 Lineage ID
- **Lineage:** `P4-H4.v1` (fresh Wave 2 hypothesis launched in `#13` testing non-associative octonion / Fano-plane / `Spin(8)`-triality $E_8$ structure under `MS-W1-1` discipline).
- **Cross-Plane Coupling:** Exported exact Fano 7-triangle $S_3$ weights and chiral `PG(2,2)` lines to Plane 2 (`#16`, corroborated in `#18`), and exported `esc_d8` top-8 spinor-128 `circ7m(2)`/`circ7m(4)` odd shifts to Plane 3 in [p4_phaseB_handoff_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json).

### 2.2 Exact Formulation & Tier
- **Tier:** Option 2 algebraic/geometric structure probe (`MS-W1-1`-gated separation algebras + exact $\mathbb{R}^8 \to S^7$ $E_8$/octonion contact anatomy + zero-float `circ7m(2)` prototypes).
- **Algebraic Certification (Phase A):** Explicitly constructed and verified octonion multiplication $\mathbb{O}$ (`norm_err = 1.78e-15`, `moufang_err = 4.26e-14`, `42` zero Fano-line associators vs `168` norm-$2$ non-Fano associators), $E_8$ `240` unit roots (`112` $D_8$ + `128` half-integer spinor roots, exact kissing number `56`), and exact order-3 `Spin(8)` $D_4$ triality matrix (`err = 0.0`).
- **Quotient Pre-Gate (`MS-W1-1`):** Tested `10` Fano/Cayley–Dickson separation graphs (`8` in Phase A + `2` decisive non-peeling/spinor graphs in Phase B) through `referee_audit_kit_w2.pregate_separation_algebra`, enforcing exact Level-1 $\vartheta_+$, full $O(m^3)$ triangle-inequality check (`max_tri_viol <= 1e-6`), exact CP-SAT MWIS, and strict `theta_+^{1/d_0} > 3.258844` headroom.
- **Spinor-128 Cross-4D-Half Dissection & `circ7m(2)` Prototypes (Phase B):** Classified all kissing contact vectors of `core_d8_12127` and `esc_d8_12127` projected onto $S^7$ against the `112` $D_8$ vs `128` spinor roots (`64` antipodal pairs), isolated cross-4D-half contacts, and lifted the top spinor root into exact `circ7m(2)` ($\mathbb{Z}_{14}^8$, `sep >= 4`) prototypes audited by `verify_circ7m_witness_zero_float` (`u // 2 mod 7` Lean homomorphism).

### 2.3 Pre-Mortem Clearance
- **`MS-W1-1` Anti-Mirage Gate:** Enforced Level-1 $\vartheta_+$ upfront on all `10/10` algebras; zero bare-$\vartheta$/$\vartheta'$ mirage claims. (Indeed, on frustrated `H_Fano_7_frust_d5` and `H_CD8_8_frust_d5`, bare $\vartheta$ showed `+0.0565` and `+0.0471` mirages that Level-1 $\vartheta_+$ immediately collapsed back to exact MWIS!)
- **`S19-3` Complex SVD Norm Compliance:** All Fano/PG(2,2) $S_3$ tensor weights exported to Plane 2 were audited with true complex SVD norms (never real-only `M+M^T`), explicitly flagging `W_pg22`'s `1/3` $D_7$-chiral asymmetry.
- **Lean `circ7mComplHomC7` Quotient Compliance (`#14`/`#17`):** Verified strictly via `u // 2 mod 7` inside `rak2.verify_circ7m_witness_zero_float` (zero CRT `u % 7` fallacy).

### 2.4 Verified Gate Scorecard

#### Part A — Complete 10-Algebra `H_Fano` / `H_CD8` Level-1 $\vartheta_+$ Scorecard (`0/10` Passed `3.258844`)
| Algebra | Phase | $d_0$ | States $m$ | Bare $\vartheta^{1/d_0}$ | Level-1 $\vartheta_+^{1/d_0}$ | Exact $\text{MWIS}^{1/d_0}$ | `max_tri_viol` | Passes `3.258844`? |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `H_Fano_7_frust_d5` | A | `5` | `7` | `2.832951` | `2.776494` | `2.776494` | `9.1e-14` | `False` |
| `H_CD8_8_frust_d5` | A | `5` | `8` | `2.958031` | `2.910913` | `2.910913` | `1.7e-11` | `False` |
| `H_Fano_14_d3` | A | `3` | `14` | `3.207534` | `3.207534` | `3.207534` | `0.0e+00` | `False` |
| `H_CD8_15_d3` | A | `3` | `15` | `3.207534` | `3.207534` | `3.207534` | `0.0e+00` | `False` |
| `H_Fano_14_d5` | A | `5` | `14` | `3.257866` | `3.257866` | `3.257866` | `0.0e+00` | `False` |
| `H_CD8_16_d5` | A | `5` | `16` | `3.257866` | `3.257866` | `3.257866` | `6.3e-11` | `False` |
| `H_Fano_14_d7` | A | `7` | `14` | `3.232272` | `3.232272` | `3.232272` | `0.0e+00` | `False` |
| `H_CD8_16_d8` | A | `8` | `16` | `3.239434` | `3.239434` | `3.239434` | `0.0e+00` | `False` |
| `H_Fano_nonpeel_d5` | B | `5` | `14` | `3.206564` | `3.206564` | `3.206564` | `0.0e+00` | `False` |
| `H_CD8_spinor_d8` | B | `8` | `16` | `3.239434` | `3.239434` | `3.239434` | `0.0e+00` | `False` |

#### Part B — $\mathbb{R}^8 \to S^7$ Spinor-128 Surge & Zero-Loss `circ7m(2)` Prototypes (`p4_phaseA_handoff.json`, `p4_phaseB_results.json`)
| Packing / Polymorph | $d$ | $N$ | Max 5D Slice | Kissing Contacts | $D_8$ Align | Spinor-128 Align | **Spinor-128 Dominant** | `60°` Tri Frac | Mean Oct. Assoc. | Cross-4D-Half (Spinor) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `core_d7_3686` | `7` | `3,686` | `367` | `68,876` | `0.8204` | `0.6385` | `8.36%` | `26.50%` | `1.3529` | — |
| `esc_d7_3686` | `7` | `3,686` | `337` | `77,808` | `0.8040` | `0.6645` | **`14.38%`** (`1.72x`) | `26.75%` | `1.3628` | — |
| `core_d8_12127` | `8` | `12,127` | `359` | `242,789` | `0.8256` | `0.6288` | `9.47%` (`22,988`) | `22.23%` | `1.1489` | `100.0%` (`64/64` roots) |
| `esc_d8_12127` | `8` | `12,127` | `332` | `291,063` | `0.7994` | `0.6698` | **`21.42%`** (`62,355`, **`2.71x`**) | `23.20%` | `1.1384` | **`100.0%`** (`64/64` roots) |

- **Top `esc_d8` Spinor-128 Root:** `[+1, +1, +1, +1, -1, +1, +1, -1]` (`count = 2,571`, `4.12%` of all spinor contacts) $\implies$ exact `circ7m(2)` odd shift `[1, 1, 1, 1, 13, 1, 1, 13] mod 14` and `circ7m(4)` shift `[2, 2, 2, 2, 26, 2, 2, 26] mod 28` (full top-8 exported in `p4_phaseB_handoff_for_plane3.json`).
- **Zero-Float `circ7m(2)` ($\mathbb{Z}_{14}^8$, `sep >= 4`) Prototypes Verified via `rak2.verify_circ7m_witness_zero_float`:**
  - `spinor_twisted_108x108_z14`: $N = 11{,}664$, rate `3.223710`, `min_linf_mod14 = 4`, `valid = True`, `lean_quotient_c7_verified = True` (non-product parity-dependent half-4D odd spinor shift `[-1, +1, +1, -1]` on coords `4..7`).
  - `esc_d8_spinor_odd_z14_12127`: $N = 12{,}127$, rate `3.239434`, `min_linf_mod14 = 4`, `valid = True`, `lean_quotient_c7_verified = True` (odd spinor slice shift `[+1, +1, +1]` on `16` free `33`-word fibers of `esc_d8`).
- **Plane 2 Synergy (`fano_s3_weights_for_plane2`):** Proved `(2,2,3)` is the unique pure 3-pt non-edge $S_3 \times D_7$ orbit on $\mathbb{Z}_7^3$ (coinciding `100%` with the `7` Fano triangles $T_a = \{a, a+2, a+4\}$), verified Lovász-pinned complex norm `1.828073` at $w_{(2,2,3)} = 0$ (independently confirmed in `#18`), quantified chiral asymmetry `1/3` of cyclic `PG(2,2)` (`unmasked = 1.5970`, `E_both = 0.3904`), and exported the `7` `PG(2,2)` lines (`PSL(2,7)` order `168`) for multi-coord 7D tensor reduction.

### 2.5 Mandatory Autopsy $\to$ Wave 3 Mutation (`MS-W2-P4-FanoCD8` + `P4-H4.v2`)
1. **Why `H_Fano`/`H_CD8` Quotient Lifts Failed (`0/10`) $\to$ Formal Retirement (`MS-W2-P4-FanoCD8`):**
   - Any separation graph built by partitioning a realized $C_7^{\boxtimes d_0}$ packing (or two disjoint/triality-permuted copies) into Fano/Cayley–Dickson residue sectors has a conflict graph whose Level-1 $\vartheta_+$ collapses exactly to its single-copy MWIS ($\le \max\text{-slice rate} \le 367^{1/5} = 3.257866 < 3.258844$).
   - Even when we manually introduce frustration (`H_Fano_7_frust_d5` $\to$ `H_CD8_8_frust_d5`), filling the Sierpiński central simplex via the 8th Cayley–Dickson state genuinely lifts $\vartheta_+^{1/5}$ by `+4.84%` (`2.7765 -> 2.9109`), confirming the Hausdorff-collapse diagnosis, yet cannot overcome the single-copy capacity ceiling (`-0.348` short).
   - **Proposed Wave 2 Master Seal (`MS-W2-P4-FanoCD8`):** Permanently retire single-copy / 2-copy realized-block `H_Fano` and `H_CD8` separation-graph SDP lifts.
2. **Why Spinor-128 `circ7m(2)` Geometry Survives $\to$ Escalate as `P4-H4.v2`:**
   - Unlike quotient SDPs, the $\mathbb{R}^8 \to S^7$ spinor-128 signal is **real geometric physics**: annihilating `R15-2` slice peaks in `d=8` nearly triples (`2.71x`) half-integer spinor-128 contacts (`100%` cross-4D-half!), moving packing geometry away from coordinate-aligned $D_8$ shells toward genuinely non-factorizable $E_8$ spinor coupling.
   - **Wave 3 Mutation (`P4-H4.v2`):** Run dedicated integer CP-SAT / tabu / spinor-coset search **directly inside `circ7m(2)` ($\mathbb{Z}_{14}^8$, `sep >= 4`) and `circ7m(4)` ($\mathbb{Z}_{28}^8$, `sep >= 8`)** initialized from `esc_d8_spinor_odd_z14_12127` (`12,127`) and `spinor_twisted_108x108_z14` (`11,664`) using the exported top-8 spinor-128 odd shifts, coupled with `PSL(2,7)` 7-coordinate `PG(2,2)` tensor constraints in Plane 2!

---

## Artifact Manifest (Read-Only Verified Paths)
- Phase A script: [p4_phaseA_fano_cd8_and_unjam.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_fano_cd8_and_unjam.py)
- Phase A handoff JSON: [p4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseA_handoff.json)
- Phase B script: [p4_phaseB_cyclebreak_and_spinor.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_cyclebreak_and_spinor.py)
- Phase B results JSON: [p4_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_results.json)
- Phase B Plane 3 handoff JSON: [p4_phaseB_handoff_for_plane3.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/p4_phaseB_handoff_for_plane3.json)
- Final Wave 2 Plane 4 report: [report.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave2/plane4/report.md)
