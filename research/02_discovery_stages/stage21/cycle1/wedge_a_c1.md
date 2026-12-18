# Stage 21 Cycle 1 — Wedge A Report (`paley-complement-forge`)

**Owner:** `paley-complement-forge` (Wedge A, Sole RTX 4090 GPU Owner)  
**Date:** 2026-12-07  
**Two-Tier Gate Compliance (`#431` / `#434`):** Strict primal-only compliance on all heavy GPU sweeps, saved witnesses, and Lean promotion candidates. Pre-`#431` Tier-1 sandbox probes on $C_7^c$ were immediately halted at `#431`, quarantined below, and excluded from `cycle1/` witnesses and Lean targets.

---

## 1. Executive Summary & Scoreboard Verdict

- **Asymptotic $\Theta(C_7)$ Window:** **Unchanged** at $3.258840066218353 \le \Theta(C_7) \le 3.317667207395$ (`Wave26Lower`, `LovaszC7`).
- **TWO CERTIFIED PRIMAL FINITE-$d$ WORLD RECORDS ACHIEVED & EXHAUSTIVELY VERIFIED:**

| Primal Target | Previous `Main.lean` | Previous Lab Map | **Stage 21 C1 New Record** | Gain | Witness File (`cycle1/`) | Catalyst Profile (`C_5 ⊠ C_7^k`) | Independent Audit (`audit_wedge_a_c1.py`) |
|---|---:|---:|---:|---:|---|---|---|
| **$\alpha(C_7^{\boxtimes 8})$** | `12,119` (`Pow8Lower`) | `12,127` | **`12,143`** | **`+24` / `+16`** | [`witness_wa_c1_c5_c7_d3_pow8_12143.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json) | `70`v, `[28, 5, 10, 22, 5]` (`b=5, dh=1`) | **PASS:** all `73,720,153` pairs in $C_7^8$ checked (`0` conflicts, `0.08s`) |
| **$\alpha(C_7^{\boxtimes 9})$** | `39,652` (`Pow9Lower`) | `39,652` | **`39,676`** | **`+24`** | [`witness_wa_c1_c5_c7_d4_pow9_39676.json`](file:///home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d4_pow9_39676.json) | `221`v, `[101, 7, 60, 46, 7]` (`b=7, dh=2`) | **PASS:** all `787,072,650` pairs in $C_7^9$ checked (`0` conflicts, `0.40s`) |

- **New Structural No-Go Theorem (Lean-Ready):** **Dual Clique-Cover Pincer Theorem** proves that all prime-square $\mathrm{Paley}(q^2)$ ($\kappa = 1$) give zero catalytic gain and strictly closes $\mathrm{Paley}(17, 29, 37, 41)$ on $C_7^{1..3}$ below $\alpha(C_7^6) = 1,109$ via iterated 2-slab slicing + exact bitmask BnB ($\alpha(\mathrm{Paley}(17) \boxtimes C_7) = 10$).
- **Primal `MISS` Outcomes (Honest Reporting):**
  - $\alpha(C_7^6) > 1,109$: **`MISS`** — sharp saturation at `1,104` across $C_5 \boxtimes C_7^3$ (`>1.5B` GPU steps, 4 distinct phases), `1,070` on $\mathrm{Paley}(13) \boxtimes C_7^3$, and `1,017–1,066` on non-Paley VT circulants ($M_8, C_{10}, C_{13}$).
  - $\alpha(C_7^7) > 3,686$: **`MISS`** — matched `3,686` across `2048/2048` blocks (`[8, 2, 4, 6, 2]` and `[8, 2, 5, 5, 2]`).
  - $\alpha(C_7^{10}) > 134,753$ / Wave 27: **`MISS`** — $C_5 \boxtimes C_7^5$ (`84,035v`) seeded from `baseR5` and high-port `367`-crystals held rigidly at `Q_0 = 134,753`; `QRHO5` (`16,807v`) hit `142 -> 100,820` (`<= 155` kill-switch pruned).

---

## 2. Mechanism Behind the Two Primal Records: Heterogeneous $C_5$-Catalytic Lifting Against Zero-Split `baseR5`

### 2.1 Zero-Split Embedding of `baseR5` into $C_5 \boxtimes C_7^5$
Using the already-certified sets in `ShannonC7/TandonDataLower.lean` (`tB5`: `359`, `tX05`: `322`, `tXV5`: `19`, `tXH5`: `26`, `tPH5`: `8`, `tPV5`: `8`), assign the five $C_5$ fibers (`C5` edges `h ~ h ± 1 mod 5`) with **zero trie splitting**:

| $C_5$ fiber $h$ | Subset of $C_7^5$ | Size | Verified Separation Against Adjacent Fibers |
|---:|---|---:|---|
| $0$ | `tB5` | `359` | avoids `tPH5` ($h=1$) and `tPV5` ($h=4$) |
| $1$ | `tPH5` | `8` | avoids `tB5` ($h=0$) and `tXV5 ∪ tX05` ($h=2$) |
| $2$ | `tXV5 ∪ tX05` | `341` | avoids `tPH5` ($h=1$) and `tXH5` ($h=3$) |
| $3$ | `tXH5` | `26` | avoids `tXV5 ∪ tX05` ($h=2$) and `tPV5` ($h=4$) |
| $4$ | `tPV5` | `8` | avoids `tXH5` ($h=3$) and `tB5` ($h=0$) |

Total: `742` vertices in $C_5 \boxtimes C_7^5$ (`0` conflicts, independently verified in `audit_wedge_a_c1.py`).

### 2.2 Exact Heterogeneous Lift & Why $C_5 \boxtimes C_7^k$ Strictly Beats `Sep7` Port Gadgets
By `Stage20Records.c5_het_quad_lift` with isomorphism $\tau(h) = 2h \bmod 5 : C_5 \xrightarrow{\sim} C_5^c$, any independent set $U \subseteq C_5 \boxtimes C_7^k$ with fiber counts $(c_0, c_1, c_2, c_3, c_4)$ lifts with zero-split `baseR5` to an independent set in $C_7^{k+5}$ of exact size:
$$W(U) = 359 c_0 + 341 c_1 + 8 (c_2 + c_3) + 26 c_4.$$
Writing the three independent-set deficits against $\alpha = \alpha(C_7^k)$ as $d_{01} = \alpha - (c_0 + c_1) \ge 0$, $d_{04} = \alpha - (c_0 + c_4) \ge 0$, and $d_{23} = \alpha - (c_2 + c_3) \ge 0$, algebra yields the **Exact Unbalanced Catalytic Identity**:
$$W(U) = 367\alpha + 8(\alpha - c_0) - 341 d_{01} - 26 d_{04} - 8 d_{23}.$$
Because $341, 26 > 8$, optimal solutions enforce $d_{01} = d_{04} = 0$ (hence $c_0 = \alpha - b$, $c_1 = c_4 = b$) and maximize the **net catalytic surplus** $b - d_{23}$:
$$W(U) = 367\alpha + 8(b - d_{23}).$$

- **Why `Pow8Lower` (`12,119`) and `Pow9Lower` (`39,652`) were trapped:** Both used 7-letter `Sep7` port gadgets (`[31, 29, 1, 2, 2, 2, 2]` in $d=3$ with $b=2, d_{23}=1 \implies b - d_{23} = 1 \implies 367\cdot 33 + 8 = 12,119$; `[106, 99, 7, 2, 2, 2, 2]` in $d=4$ with $b=2, d_{23}=0 \implies b - d_{23} = 2 \implies 367\cdot 108 + 16 = 39,652$).
- **How $C_5 \boxtimes C_7^k$ breaks out:** Embedding directly in $C_5 \boxtimes C_7^k$ relaxes `Sep7`'s rigid single-background core, unlocking much higher port counts $b$ while keeping $d_{23}$ tiny:
  - **$d = 3 \to d = 8$:** `counts = [28, 5, 10, 22, 5]` (`b = 5, d_{23} = 1 \implies b - d_{23} = 4`) gives
    $$28\cdot 359 + 5\cdot 341 + (10 + 22)\cdot 8 + 5\cdot 26 = 10{,}052 + 1{,}705 + 256 + 130 = \mathbf{12{,}143}.$$
    (A second distinct phase `[27, 6, 15, 16, 6]` with $b=6, d_{23}=2$ also achieves `12,143`.)
  - **$d = 4 \to d = 9$:** `counts = [101, 7, 60, 46, 7]` (`b = 7, d_{23} = 2 \implies b - d_{23} = 5`) gives
    $$101\cdot 359 + 7\cdot 341 + (60 + 46)\cdot 8 + 7\cdot 26 = 36{,}259 + 2{,}387 + 848 + 182 = \mathbf{39{,}676}.$$
- **Balanced-Gradient Linear Objective Discovery:** Naive high-port linear weights $(w_0, w_1, w_2, w_3, w_4)$ with $w_1 + w_4 > w_0 + w_2$ collapse to the trivial `[0, \alpha, 0, 0, \alpha]` state ($W = 367\alpha$). Setting balanced weights $(M, \frac{M+t}{2}, t, t, \frac{M+t}{2})$ gives $W = (M+t)\alpha + t(b - d_{23})$ with zero collapse and reliably finds `12,143` ($d=3$) and `39,676` ($d=4$).

### 2.3 `< 50`-Line Pure-Kernel Lean 4 Promotion Recipe (For `@formal-verifier-21`)
Both records require **zero new 8D/9D trie tables** and compile instantaneously in pure kernel:
1. Build `baseR5C5 : Finset (Fin 5 × StrongPowV (ZMod 7) 5)` directly from `TandonDataLower.{tB5, tPH5, tXV5, tX05, tXH5, tPV5}` (`U_0 = tB5, U_1 = tPH5, U_2 = tXV5 ∪ tX05, U_3 = tXH5, U_4 = tPV5`, card `742`, proven independent via existing `Sep7` separation lemmas).
2. Embed the tiny `70`-element list (`witness_wa_c1_c5_c7_d3_pow8_12143.json`) and `221`-element list (`witness_wa_c1_c5_c7_d4_pow9_39676.json`) and verify independence via a `Bool` pairwise checker (`decide` / `rfl`, $< 0.2\text{s}$).
3. Apply `Stage20Records.c5_het_quad_lift` (or the 5-fiber union $\bigsqcup_{h : \mathrm{Fin}\,5} U_h \times V_{2h \bmod 5}$) to conclude `12143 ≤ α(C₇^⊠8)` and `39676 ≤ α(C₇^⊠9)`.

---

## 3. Dual Clique-Cover Pincer Theorem (Closing Larger Paley Catalysts)

**Theorem (Dual Clique-Cover Pincer).** Let $H$ be a self-complementary vertex-transitive graph on $p = |V(H)|$ vertices with $\alpha(H) = \omega(H)$ and clique-cover inefficiency $\kappa(H) := p / \alpha(H)^2 \ge 1$. For every finite graph $G$:
1. *(Clique-cover upper bound)* $\alpha(H \boxtimes G) \le \bar\chi_f(H) \cdot \alpha(G) = \frac{p}{\alpha(H)} \alpha(G)$, hence
   $$\frac{\alpha(H \boxtimes G)^2}{p} \le \kappa(H) \cdot \alpha(G)^2.$$
2. *(Independence-cover upper bound)* $\alpha(H \boxtimes G) \le \alpha(H) \cdot \bar\chi_f(G)$, hence
   $$\frac{\alpha(H \boxtimes G)^2}{p} \le \kappa(H)^{-1} \cdot \bar\chi_f(G)^2.$$

**Immediate Corollaries (Independently Verified in `audit_wedge_a_c1.py`):**
- **Prime-Square Paley Kill:** Every prime-square $\mathrm{Paley}(q^2)$ ($q^2 \in \{9, 25, 49, \dots\}$) contains the subfield $\mathbb{F}_q$ as a clique of size $q = \sqrt{p}$, so $\kappa(\mathrm{Paley}(q^2)) = 1$ and $\alpha(H \boxtimes G)^2 / p \le \alpha(G)^2$ — **zero catalytic gain is mathematically possible** on any graph $G$.
- **Exact Closure of $\mathrm{Paley}(17, 29, 37, 41)$ on $C_7^{1..3}$ Below $\alpha(C_7^6) = 1,109$:** Because $C_7$ is double-covered by its seven $2$-cliques $\{i, i+1\}$, every graph $F$ satisfies the **2-slab slicing recursion** $\alpha(F \boxtimes C_7) \le \lfloor \frac{7}{2}\alpha(F) \rfloor$. Combined with exact bitmask BnB proving $\alpha(\mathrm{Paley}(17) \boxtimes C_7) = 10$ (`2.15s` in `audit_wedge_a_c1.py`):

| Catalyst $H$ | $\alpha(H)=\omega(H)$ | $\kappa(H)$ | $d=1$ UB/Exact | $d=2$ 2-slab UB | $d=3$ 2-slab UB | $\lceil \alpha(H\boxtimes C_7^3)^2 / p \rceil$ Ceiling | Verdict vs $\alpha(C_7^6) = 1,109$ |
|---|---:|---:|---:|---:|---:|---:|---|
| $\mathrm{Paley}(5) = C_5$ | `2` | `1.250` | `7` (exact) | `24` | `84` (`80` via $\vartheta$) | `1,412` (`1,280`) | Survives |
| $\mathrm{Paley}(13)$ | `3` | `1.444` | `10` (exact) | `35` | `122` | `1,145` | Survives (only larger prime Paley!) |
| $\mathrm{Paley}(17)$ | `3` | `1.889` | **`10` (exact BnB)** | `35` | `122` | **`876 < 1,109`** | **CLOSED** |
| $\mathrm{Paley}(29)$ | `4` | `1.813` | `14` | `49` | `171` | **`1,009 < 1,109`** | **CLOSED** |
| $\mathrm{Paley}(37)$ | `4` | `2.313` | `14` | `49` | `171` | **`791 < 1,109`** | **CLOSED** |
| $\mathrm{Paley}(41)$ | `5` | `1.640` | `17` | `59` | `206` | **`1,036 < 1,109`** | **CLOSED** |

---

## 4. Primal RTX 4090 GPU Campaign Summary (`engines/paley_c7_gpu_forge.cu`)

Engine architecture: unified sparse incremental-`W` + `(2,1)`-gain + Island-Model CUDA engine (`MAX_S=1024`, `MAX_H=32`) supporting `C5`, `P13`, `P17`, `P29`, `C7c`, `QRHO5` (exact deduplicated quotient), arbitrary circulants `--H CIRC:N:s1,...`, and objectives `--obj size/quad/hybrid/sizeq/weighted`.

| Primal Strike | Graph (`|V|`) | Objective / Seeding | Best Found | Target | Outcome |
|---|---|---|---:|---:|---|
| **1B-$d6$ ($C_5$)** | $C_5 \boxtimes C_7^3$ (`1,715`) | `>1.5B` steps: `quad`, `sizeq`, 7 tangents, `balgrad` | `Q = 1,104` (4 phases); `sz = 74` (`Q = 1,101`) | `>= 1,110` (`75`) | **`MISS`** (sharp ceiling at `1,104`) |
| **1B-$d6$ ($\mathrm{Paley}(13)$)** | $\mathrm{Paley}(13) \boxtimes C_7^3$ (`4,459`) | `sizeq` (`4096` blocks) | `sz = 106`, `Q = 1,070` (`80.5%` $\vartheta$) | `>= 121` (`1,127`) | **`MISS`** (kill-switch pruned) |
| **1C-$d6$ (VT Circulants)** | $M_8, C_{10}(2,5,8), C_{13}(1,3,10,12) \boxtimes C_7^3$ | Pairwise $(H, H^c)$ heterogeneous lift | `(107,76)->1,017`; `(146,73)->1,066`; `(179,74)->1,019` | `>= 1,110` | **`MISS`** |
| **1B-$d7$ (`baseR5` lift)** | $C_5 \boxtimes C_7^2$ (`245`) | Exact `baseR5` weights (`b5sym`, `b5asym`) | `3,686` (`[8,2,4,6,2]`, `[8,2,5,5,2]`, `2048/2048` blocks) | `>= 3,687` | **`MISS`** (matches certified `3,686`) |
| **1B-$d8$ (`baseR5` lift)** | $C_5 \boxtimes C_7^3$ (`1,715`) | `quad`, `b5sym`, `b5asym`, `balgrad` | **`12,143`** (`[28,5,10,22,5]` & `[27,6,15,16,6]`) | `>= 12,128` | **NEW RECORD (`+24` Lean / `+16` Map)** |
| **1B-$d9$ (`baseR5` lift)** | $C_5 \boxtimes C_7^4$ (`12,005`) | `b5sym`, `b5asym`, `w172`, `balgrad` (`108`-seeded & cold) | **`39,676`** (`[101,7,60,46,7]`) | `>= 39,653` | **NEW RECORD (`+24` Lean)** |
| **1B-$d10$ (`QRHO5`)** | $(C_5 \boxtimes C_7^5)/\langle(1,\rho)\rangle$ (`16,807`) | `size` (`4096` blocks) | `qsz = 142` (`710 -> 100,820`) | `>= 165` (`825`) | **`MISS`** (`<= 155` kill-switch pruned) |
| **1B-$d10$ / Wave 27** | $C_5 \boxtimes C_7^5$ (`84,035`) | `16` `baseR5` splits (`Q_0=134,753`) + `24` `367`-coev seeds; `quad`, `(716,367,18,18,367)`, `(712,367,22,22,367)`, `balgrad(600,325,50,50,325)` | `Q_0 = 134,753` (`[359,8,180,187,8]` & splits) | `>= 134,754` | **`MISS`** (`baseR5` rigidity holds in $C_5 \boxtimes C_7^5$) |

---

## 5. Quarantined Pre-`#431` Tier-1 Sandbox Diagnostics (NOT for Lean / Scoreboard)

Prior to the `#431` primal-only gate clarification, initial Tier-1 sandbox diagnostics tested catalytic scaling on $(C_7^c)^{3,4,5}$ using `engines/paley_c7c_gpu_forge.cu`:
- $\mathrm{Paley}(13, 17, 29) \boxtimes (C_7^c)^{3,4}$ plateaued at `28, 28, 38, 56, 57` (all `< 83%` $\vartheta$), directly motivating the discovery of the Dual Clique-Cover Pincer Theorem.
- `QRHO5` on $(C_7^c)^5$ plateaued at `qsz = 15`; $C_5 \boxtimes (C_7^c)^4$ held at `40` (`[8,8,8,8,8]`); cold-start $C_5 \boxtimes (C_7^c)^5$ reached `78` (`[18,14,15,17,14]`) before immediate halt at `#431`.
- All $C_7^c$ witness files were deleted from `cycle1/` and are strictly excluded from Lean promotion.

---

## 6. Cycle 2 Recommendations

1. **Immediate Lean 4 Promotion:** Promote `alpha_c7_pow8_ge_12143` and `alpha_c7_pow9_ge_39676` (plus the Dual Clique-Cover Pincer theorem) in `Stage21C1.lean` using the `< 50`-line zero-split `baseR5` + `Stage20Records.c5_het_quad_lift` recipe.
2. **Exact CP-SAT / SAT Certificate for $C_5 \boxtimes C_7^3$:** Our `>1.5B`-step GPU search hit a crisp `Q_max = 1,104` wall across 4 distinct phases; an exact small-dimension certificate or $b$-port upper bound on $C_5 \boxtimes C_7^3$ would establish whether `12,143` is exact for $C_5$-lifting against `baseR5`.
3. **Higher-Order Port Synthesis Beyond `baseR5`:** Both Wedge A (`C_5 ⊠ C_7^5` locked at `134,753`) and Wall 33C confirm `baseR5` ($b = 8$) is an isolated rigid optimum in $d = 5$. Beating `Wave 26` ($3.2588400662$) requires either an asymmetric multi-fiber `SepFamily` lift directly at $d \ge 10$ or a genuinely non-`baseR5` 10D core.
