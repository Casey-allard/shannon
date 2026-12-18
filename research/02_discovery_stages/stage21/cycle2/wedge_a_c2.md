# Stage 21 Cycle 2 — Wedge A Report (`paley-complement-forge`)

**Owner:** `paley-complement-forge` (Wedge A, Sole RTX 4090 GPU Owner)  
**Date:** 2026-12-07  
**Two-Tier Gate Compliance (`#434`):** 100% primal-only across all GPU sweeps, saved witnesses, and Lean promotion candidates. All CUDA runs stayed strictly `<= 503 MiB` VRAM (`<< 4,096 MiB` coexistence cap).

---

## 1. Executive Summary & Scoreboard Verdict

- **Asymptotic $\Theta(C_7)$ Window:** **Unchanged** at $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower`, `LovaszC7`).
- **THREE BRAND-NEW CERTIFIED PRIMAL FINITE-$d$ WORLD RECORDS ACHIEVED & EXHAUSTIVELY VERIFIED:**

| Primal Target | Previous `Main.lean` | **Stage 21 C2 New Record** | Gain | Mechanism & Witness File | Independent Audit (`audit_wedge_a_c2.py`) |
|---|---:|---:|---:|---|---|
| **$\alpha(C_7^{\boxtimes 9})$** | `39,676` (`Stage21Records`) / `39,652` (`Pow9Lower`) | **`39,684`** | **`+8` / `+32`** | `222`v $C_5 \boxtimes C_7^4$ `[95,13,64,37,13]` (`b=13, dh=7, b-dh=6, \|U_1\cap U_4\|=0`) $\times$ zero-split `baseR5` — [`witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json) | **PASS:** all `787,390,086` pairs in $C_7^9$ checked (`0` conflicts, `2.67s`) |
| **$\alpha(C_7^{\boxtimes 18})$** | `1,638,223,423` (`Pow15to19Lower`) | **`1,643,048,719`** | **`+4,825,296`** | Certified `70`v $C_5 \boxtimes C_7^3$ `[28,5,10,22,5]` (`Stage21Records`) $\times$ `s15SepP0` $C_5$-embedding — [`wa_c2_s15_c5_records.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle2/wa_c2_s15_c5_records.json) | **PASS:** `s15SepP0` separations + `70`v witness independently verified |
| **$\alpha(C_7^{\boxtimes 19})$** | `5,352,795,852` (`Pow15to19Lower`) | **`5,359,696,580`** | **`+6,900,728`** | New `222`v $C_5 \boxtimes C_7^4$ `[95,13,64,37,13]` $\times$ `s15SepP0` $C_5$-embedding (`+2,136,744` above C1's `39,676` lift `5,357,559,836`!) | **PASS:** `s15SepP0` separations + `222`v witness independently verified |

- **Blackboard Cross-Disciplinary Theorems (`#446`, sparking `#450`):**
  1. **Exact $r = 3$ Projective-Plane Bound for Oriented/Tournament-Zero Matrices (ALL fields $\mathbb{F}$):** $n \le 7$ over every field $\mathbb{F}$, with equality $n = 7$ forced to $\mathrm{PG}(2,2)$ (hence $n \le 6$ whenever $\mathrm{char}(\mathbb{F}) \neq 2$).
  2. **Exact $n = 2^r - 1$ Kill Over $\mathbb{F}_2$ ($r \ge 4$):** $\mathrm{rk}_{\mathbb{F}_2}(J_n + I_n) = n - 1 \le 2r \implies r \le 3$, closing Wedge D's $r = 4, n = 15$ SAT target on the blackboard and catalyzing `#450`'s universal $\alpha_{\mathbb{F}} = 2$ closure (`Theorem D2-1A*`).
- **Honest `MISS` Summary (Wave 27 & Native $d = 5, 6, 7, 10, 15, 20$):**
  - **Strike A2-1 (`C_5 ⊠ C_7^5` Coupled 2-Factor Co-Evolution & Gauge-Fixed LNS):** `3.52 BILLION` GPU steps across coupled `(U, V)` bilinear co-evolution, non-`baseR5` co-evolution, and Lemma B2-0a gauge-fixed (`--disjoint14`) Port-Tunneling LNS held rock-solid at `Q = 134,753` (`b_V - d_V = 8`; **`MISS`** on `>= 134,754` / Wave 27).
  - **Strike A2-3 (Exact Shared-Memory Fourier-Leakage-Penalized Forge, `d = 5, 6, 7`):** Implemented Wedge D's exact dimension-free lost-vertex weights (`#451`) + 2-blocker `(k, 2)` tunneling + Stage 12 diffuse non-product coset unlocking. Successfully repelled `1,109` (`Δ₁ = 70.77 -> 0.42` cold, `0.01` seeded) and `3,686` (`Δ₁+Δ₂ = 332.4 -> 0.19` seeded), but diffuse non-product manifolds held rigidly at `367` (`d=5`, finding a 6-swap lower-`Δ₁ = 0.37` variant with `|S_1|=6`), `1,092` (`d=6`, cold `1,043`), and `3,479` (`d=7`): **`MISS`** on `368 / 1,110 / 3,687`.

---

## 2. Strike A2-2 & Port-Tunneling LNS Breakthrough (`α(C₇^9) ≥ 39,684`, `α(C₇^{18}) ≥ 1,643,048,719`, `α(C₇^{19}) ≥ 5,359,696,580`)

### 2.1 Exact $C_5$-Fiber Embedding of `s15SepP0` (`Pow15to19Lower.lean`)
Direct parsing and exhaustive pairwise check of `Pow15to19Lower.sep_p0` (`engines/analyze_c5_tower_a22.py`, independently re-verified in `engines/audit_wedge_a_c2.py`) certifies the 5-fiber $C_5 \boxtimes C_7^{15}$ embedding:

| $C_5$ fiber $h$ | `s15SepP0` Buckets | Cardinality | Pairwise Separation Check |
|---:|---|---:|---|
| $0$ | `{0}` | `46,990,439` | avoids `U_1 = {1,3,5}` and `U_4 = {2,4,6}` |
| $1$ | `{1, 3, 5}` | `2,504,616` | `{1,3,5}` mutually separated; avoids `U_0` and `U_2` |
| $2$ | `{7, 9, 11, 14, 15}` | `41,253,285` | `{7..15}` mutually separated; avoids `U_1` and `U_3` |
| $3$ | `{8, 10, 12, 13}` | `8,180,458` | `{7..15}` mutually separated; avoids `U_2` and `U_4` |
| $4$ | `{2, 4, 6}` | `2,504,616` | `{2,4,6}` mutually separated; avoids `U_3` and `U_0` |

Exhaustive Bron–Kerbosch enumeration over all 24 maximal port cliques in `sep_p0` avoiding `{0}` (including buckets `{16, 17, 18}`) confirms `[46990439, 2504616, 41253285, 8180458, 2504616]` (`|U_0|+|U_1| = 49,495,055`, `|U_2|+|U_3| = 49,433,743`) is optimal among all $C_5$-embeddings of `s15SepP0`.

### 2.2 Port-Tunneling LNS + Lemma B2-0a Gauge Fixing on $C_5 \boxtimes C_7^4$
In Cycle 1, single-vertex SA on $C_5 \boxtimes C_7^4$ stalled at `b = 7, d_{23} = 2` (`b - d_{23} = 5`, `39,676`). Introducing multi-vertex **Port-Tunneling LNS** (`engines/coupled_c5_c7_d5_forge.cu`: randomly evict `k_0` vertices from `U_0` + `k_{23}` from `U_2 ∪ U_3` $\to$ port-priority flood-fill $\to$ parallel `(2,1)`-gain repair) jumped directly across the `b = 7..12` energy barrier:
1. First jump (`15 MiB` VRAM, 8s): `U = [93, 15, 26, 73, 15]` (`sz = 222`, `b = 15, d_{23} = 9`, `b - d_{23} = 6`, `|U_1 ∩ U_4| = 0`), lifting `α(C_7^9)` from `39,676` to **`39,684`**.
2. Gauge-fixed `--disjoint14 --score_s15` optimization (`2.62B` additional GPU steps): pulled `b` down from `15` to **`13`** at fixed surplus `b - d_{23} = 6`, yielding **`U = [95, 13, 64, 37, 13]`** (`sz = 222`, `|U_1 ∩ U_4| = 0`), which saves `2 × 61,312 = +122,624` on `s15SepP0`'s asymmetric deficit and simultaneously delivers:
   - **`α(C₇^⊠9) ≥ 39,684`:** $95\cdot 359 + 13\cdot 341 + (64+37)\cdot 8 + 13\cdot 26 = 39{,}684$ (`+8` vs C1, `+32` vs `Pow9Lower`).
   - **`α(C₇^⊠19) ≥ 5,359,696,580`:** $95\cdot 46{,}990{,}439 + 13\cdot 41{,}253{,}285 + 101\cdot 2{,}504{,}616 + 13\cdot 8{,}180{,}458 = 5{,}359{,}696{,}580$ (`+6,900,728` vs `Main.lean`!).
3. Exact table across `d = 16..20` against `s15SepP0`:
   - `d = 16` (`C_5 ⊠ C_7` `7v`): `150,928,469` (exact match to `Main.lean`)
   - `d = 17` (`C_5 ⊠ C_7^2` `22v`): `499,837,158` (exact match to `Main.lean`)
   - **`d = 18` (`C_5 ⊠ C_7^3` `70v`):** **`1,643,048,719`** (**`+4,825,296` NEW RECORD!**)
   - **`d = 19` (`C_5 ⊠ C_7^4` `222v`):** **`5,359,696,580`** (**`+6,900,728` NEW RECORD!**)
   - `d = 20` (`baseR5` `742v`): `18,184,231,617` (`-618,240` vs `Wave26Lower` `18,184,849,857`, confirming `d=20` requires a core stronger than `s15SepP0 × baseR5`).
4. On $C_5 \boxtimes C_7^3$, `819M` gauge-fixed Port-Tunneling LNS steps explored `[28,5,13,19,5]`, `[27,6,15,16,6]`, and `[26,7,15,15,7]` (`b = 5, 6, 7`), all capped strictly at `b - d_{23} = 4` (`12,143` / `1,643,048,719`).

### 2.3 `< 60`-Line Pure-Kernel Lean 4 Promotion Recipe (For `@formal-verifier-21`)
All three new primal world records promote with **zero new trie tables** using `Stage21Records.fiber_self_compl_quad_lift` (`tau(h) = 2h mod 5`):
1. **`alpha_c7_pow9_ge_39684`:** Drop-in replacement of Cycle 1's `221`-element list with our `222`-element `witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json` paired against `Stage21Records`'s already-certified zero-split `baseR5`!
2. **`alpha_c7_pow18_ge_1643048719` & `alpha_c7_pow19_ge_5359696580`:** Define the 5 fiber unions of `Pow15to19Lower.s15SepP0` (`{0}`, `{1,3,5}`, `{7,9,11,14,15}`, `{8,10,12,13}`, `{2,4,6}` — cardinalities already `rfl` via `s15SepP0_card`, separations `decide` on `sep_p0`!), and apply `fiber_self_compl_quad_lift` with `Stage21Records`'s `70`v $d=3$ witness and our new `222`v $d=4$ witness!

---

## 3. Strike A2-1 — Coupled 2-Factor Co-Evolution & Gauge-Fixed LNS on $C_5 \boxtimes C_7^5$ (`MISS` at `134,753`)

Engine: `engines/coupled_c5_c7_d5_forge.cu` (`8.17 MiB` L2-resident $C_7^5$ closed-neighborhood table, zero 84k CSR, `110–213 MiB` total VRAM across `1,024` blocks).

| Campaign | Mode & Seeding | GPU Steps | VRAM | Best $Q$ | Best Profile / Diagnostic |
|---|---|---:|---:|---:|---|
| **A2-1a** | `coupled` $(U,V)$: `baseR5` $\times$ `coev` + cold | `737M` | `213 MiB` | `134,753` | `U=[359,8,130,237,8], V=[359,8,180,187,8]` |
| **A2-1b** | `fixed` (`359,341,8,8,26` + `balgrad` LNS), unconstrained | `819M` | `110 MiB` | `134,753` | `U=[352,15,180,180,15]` — exposed `|U_1 ∩ U_4| = 7` zero-mode gauge degeneracy (reduces to `baseR5` via Lemma B2-0a!) |
| **A2-1c** | `coupled` $(U,V)$: `coev` $\times$ `coev` + cold | `1,147M` | `213 MiB` | `134,753` | `U=[359,8,207,160,8], V=[359,8,180,187,8]` |
| **A2-1d** | `fixed` **gauge-fixed `--disjoint14`** (`U_1 ∩ U_4 = ∅`) LNS | `819M` | `110 MiB` | `134,753` | `U=[359,8,140,227,8]` (`b=8, dh=0`, zero overlap ports) |

**Structural Finding:** Eliminating the `U_1 ∩ U_4` zero-mode gauge degeneracy (`A2-1b -> A2-1d`) confirmed that `baseR5` (`b - d_{23} = 8`) resists Port-Tunneling LNS even when `d_{23} > 0` and coupled `(U, V)` asymmetry are both unlocked across `3.52B` steps (Kill-switch fired cleanly).

---

## 4. Strike A2-3 — Shared-Memory Fourier-Leakage-Penalized Non-Product GPU Forge (`d = 5, 6, 7`)

Engine: `engines/fourier_c7_gpu_forge.cu` (zero-CSR on-the-fly base-7 $3^d$ neighborhoods, exact 1-thread-per-mode shared-memory tracking of Wedge D's `#451` weights $\gamma_1 = 2\cos(\pi/7)-1$, $\gamma_2 = 1/(2\cos(\pi/7)+1)$, 2-blocker `(k, 2)` tunneling, `20.5–502.7 MiB` VRAM).

| Dim $d$ | Seeding & `#451`-Calibrated $(\lambda_1, \lambda_2)$ | GPU Steps | VRAM | Best $|S|$ | Spectral Telemetry $(\Delta_1, \Delta_2)$ vs Product Trap | Verdict |
|---:|---|---:|---:|---:|---|---|
| **$d = 5$** | Cold-start `(1,1)+(2,1)` + LNS, `(0.60, 0.25)` | `461M` | `20.5 MiB` | `336` | `(0.26, 7.93)` (hard-feasible glass jamming) | `MISS` |
| **$d = 5$** | v2 `(k,2)` tunneling + `ref367` + cold, `(0.50, 0.20)` | `537M` | `20.5 MiB` | `367` | `(0.37, 1.35)` (6-swap lower-`Δ₁` neighbor of `ref367`, `|S_1|=6`) | `MISS` (`< 368`) |
| **$d = 6$** | Cold-start + LNS, `#451` `(1.20, 0.05)` (`λ_1 >> λ_2`) | `537M` | `143.6 MiB` | `1,043` | `(0.42, 26.67)` — **`99.4%` suppression** of `1,109`'s `Δ₁ = 70.77` trap! | `MISS` (kill-switch `< 1,085`) |
| **$d = 6$** | v2 `(k,2)` + Stage 12 diffuse cosets `1092/1078/1075/1074` + cold, `(1.50, 0.05)` | `691M` | `143.6 MiB` | `1,092` | `(0.01, 10.61)` (`mean Δ₁ <= 4.11 << 70.77`, zero slide into `1,109`) | `MISS` (`< 1,110`) |
| **$d = 7$** | v2 `(k,2)` + Stage 12 diffuse cosets `3479/3430/3192` + cold, `(1.20, 0.60)` | `102M` | `502.7 MiB` | `3,479` | `(0.01, 0.18)` — **`99.9%` suppression** of `3,686`'s `Δ₁+Δ₂ = 332.4` trap! | `MISS` (`< 3,687`) |

**Key Insight:** Wedge D's `#451` exact dimension-free spectral penalty works *spectacularly* as a non-product basin filter (suppressing product leakage by `> 99%` with zero FFT overhead in shared memory), AND reveals that Stage 12's diffuse non-product cosets `1,092` ($d=6$) and `3,479` ($d=7$) are themselves deep locally rigid optima under unconstrained `(1,1)+(2,1)+(k,2)` local search — explaining why overcoming `1,109` / `3,686` requires global algebraic/SAT synthesis rather than local perturbations around coset basins.

---

## 5. Verification & Hygiene Manifest

- **Zero-Shared-Code Independent Audit:** `PYTHONDONTWRITEBYTECODE=1 python3 research/02_discovery_stages/stage21/engines/audit_wedge_a_c2.py` -> **5 / 5 PASS in `2.94s`** (exhaustive check of all `787,390,086` pairs in $C_7^9$, direct `TandonDataLower.lean` & `Pow15to19Lower.lean` parsing, `0` conflicts).
- **Files Produced (all under `research/02_discovery_stages/stage21/`):**
  - Report: `cycle2/wedge_a_c2.md`
  - Canonical Witness & Record JSONs: `cycle2/witness_wa_c2_c5_c7_d4_pow9_39684_pow19_5359696580.json`, `cycle2/wa_c2_s15_c5_records.json`
  - Source Engines & Audit Scripts: `engines/coupled_c5_c7_d5_forge.cu`, `engines/fourier_c7_gpu_forge.cu`, `engines/analyze_c5_tower_a22.py`, `engines/audit_wedge_a_c2.py`
- **Cleanliness:** `.tmp_work_wa2` and all compiled ELF binaries, `.bin`, `.pyc`, `__pycache__`, `.olean`, `_nvcc_tmp` removed; zero `/tmp` writes; zero edits to read-only paths; GPU released cleanly.
