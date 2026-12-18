# Stage 21 · Cycle 1 · Wedge B Report (`sym-wave27-architect`)

**Strikes 2A (Wall 33C Crack & Symmetry Anatomy of $C_7^{\boxtimes 5}$), 2B (Primal Small-Product Sweeps & Quadratic Lift), 2C (Native $d=10$ Quotients & `baseR5`-Seeded $C_5 \boxtimes C_7^5$ LNS).**
Board trail: `#420` (`[round1]`), `#422` (`[redteam]`), `#426` (`[cycle1-greenlight]`), `#428` (interim `d=1,2` ceilings), `#431/#434` (Two-Tier Primal-Only Gate).

> **Primary Scoreboard Status:** Certified window **UNCHANGED**:
> $$3.258840066218353 \le \Theta(C_7) \le 3.317667207395 \quad (\text{Wave26Lower, LovaszC7}).$$
> **NO `[breakthrough]` claimed.** Per the `#431/#434` Two-Tier Gate, all headline theorems, searches, and Lean 4 candidates below are **strictly primal**; pre-`#431` Tier-1 diagnostics on `C_7^c` and sub-threshold `d=1,2` products were halted immediately upon `#431` and are quarantined in §5 solely as internal search-gating diagnostics (excluded from Lean promotion and scoreboard).

---

## 0. Plain-English Executive Summary

| Strike | Headline Primal Result | Verdict / Wall Update |
|---|---|---|
| **2A-1** Complete $B_5$ Subgroup Census (`|Stab| >= 20`) | **Exact Theorem 2A-1 (0 gaps):** By Schur–Zassenhaus ($7 \nmid 367, 368$) and full normalizer-chain convergence in $B_5 = \{\pm 1\}^5 \rtimes S_5$ (`911` classes of order $\le 160$, `1` class of $A_5$, **`399` classes of order `20..160`**), **ALL `399/399` classes are rigorously proven `< 367`** (`388` HiGHS LP-pruned + `11` exact CP-SAT `INFEASIBLE`, `0` unknown). **NO independent set of size $\ge 367$ in $C_7^{\boxtimes 5}$ has $|\mathrm{Stab}_{\mathrm{Aut}(C_7^5)}(I)| \ge 20$.** | **EXACT PRIMAL OBSTRUCTION** (seals Stage 20's `|Stab| >= 20` hypothesis) |
| **2A-2** True `baseR5` Symmetry Anatomy & $\mathbb{Z}_{10}$ Mod-10 Obstruction | Corrected historical misreading of Wall 12: in `TandonDataLower.lean`, $|\mathrm{Stab}(I_0)| = |\mathrm{Stab}(I_1)| = |\mathrm{Stab}(B)| = 1$; ONLY $X = \mathrm{ref367}$ has $|\mathrm{Stab}(X)| = 5$ (conjugate of $\mathbb{Z}_5$ via sign flip $\tau = (-1,1,-1,1,-1)$), while its 1-tight cloud $S_1(X)$ ($|S_1|=10$) enjoys **8-fold symmetry amplification**: $\mathrm{Stab}_{B_5}(S_1(X_c)) = N_{B_5}(\mathrm{Stab}_{B_5}(X_c))$ of order **`40`**. Moreover, **exact 5-line Theorem 2A-2 (`z10_mod10_obstruction`)**: ANY $\mathbb{Z}_{10}$-invariant ($\langle -I_5 \rangle \times \mathbb{Z}_5$) independent set in $C_7^{\boxtimes 5}$ has $|I| \bmod 10 \in \{0,1,2,3\}$ (ruling out `367, 368, 369` unconditionally!). This algebraically forces $-I_5(X) \ne X$ while $S_1(-I_5(X)) = S_1(X)$, explaining *why* `baseR5`'s $S_1$-sharing mirror $I_W = g_{\text{base}}(X)$ exists. | **EXACT PRIMAL STRUCTURE + LEAN 4 CANDIDATE** |
| **2A-3** Sub-20 Symmetry Harvest & Exact Two-Sided $k \le 3$ `b=8` Lock | Order `16`: `186/208` proven `< 367`, remaining `22` cap at `SA_max <= 323`. Order `12`: `16/45` proven `< 367`. Order `10` (all `3` classes): `#0` ($\mathbb{Z}_{10}$) proven impossible mod 10 (`SA_max = 351`), `#1/#2` cap at `SA_max = 303/311`. Order `6` (`15` classes): `SA_max <= 333`. Order `3` ($\mathbb{Z}_3$): `180M` SA steps cap at `321`. On $Q_{\mathbb{Z}_5}^{\mathrm{ind}}$ (`3,269` orbits, `840M` C++ SA steps): `best_M = 367`, yielding `ref367` plus **2 brand-new non-`ref367` `|Stab|=5` `367`-crystals** (both unamplified: $|S_1|=5, |\mathrm{Stab}(S_1)|=5$, two-sided `b = 5, dh = 0`). On `(g(ref367), ref367)`, **TRUE two-sided $k \le 3$ `I_W`-split CP-SAT** proves **`b = 8` EXACT `OPTIMAL`** (`dh <= 0`) on both twists `g = 416, 447` (`11.7s / 8.2s`, `s2a = 134,753`), and `b = 6` OPT on `g = 320, 351` (strictly strengthening Wall 33C's fixed-$I_0$ proof). | **Wall 33C extended to two-sided $k \le 3$ & sub-20 subgroups** |
| **2C-1** Exhaustive Double-Circulant `[10,5]_7` Linear Quotients | **Exact Theorem 2C-1:** Exhaustive Tomita max-clique over ALL `16,807` double-circulant `[10, 5]_7` codes $G = [I_5 \mid \mathrm{circ}(a)]$ (`7,540` with $L_\infty \ge 2$, `398` unique) proves **`max alpha(Q_L) = 6`** (`a = (0,1,4,6,1)`, yielding `6 * 16,807 = 100,842 << 134,753`; target `>= 9` PRUNED in `< 5s`). | **EXACT PRIMAL CEILING** (extends Wall 25 linear quotients) |
| **2C-2** `baseR5`-Seeded $C_5 \boxtimes C_7^5$ LNS (`Q_0 >= 134,754`) | Using exact $C_5$ quadratic lift $Q_k(c) = c_k^2 + (c_{k-1}+c_{k+1})(c_{k-2}+c_{k+2})$, `baseR5` embeds directly in $C_5 \boxtimes C_7^5$ at `[359, 8, 180, 187, 8]`, $Q_0 = 134,753$. Relaxing to allow $U_1 \cap U_4 \ne \emptyset$ and asymmetric $c_1 \ne c_4$: **Exp 1** (fixed `U_0 = B5`, `X = baseX`) proves **`OPTIMAL max_Q0 = 134,753`** (`0.06s`); **Exp 2** ($k \le 3$, dropping `r=1` from `B5`) proves **`INFEASIBLE` (`Q_0 >= 134,754`)** in `2.97s` (`drop = 2..6` hit 30s `UNKNOWN`). | **Local rigidity of `baseR5` inside $C_5 \boxtimes C_7^5$ confirmed** |
| **2B** Primal $C_5 \boxtimes C_7^3$ & $\mathrm{Paley}(13) \boxtimes C_7^3$ Sweeps | C++ multi-threaded quadratic-objective forge (`288M` steps each) + unbalanced $C_5 \boxtimes C_7^3$ CP-SAT (`c_0 in {28..18}`): $C_5 \boxtimes C_7^3$ reached `max Q = 1,089` (`M=60`, `[33,0,18,9,0]`), `best_M = 73` (`Q=1,074`); $\mathrm{Paley}(13) \boxtimes C_7^3$ reached `max Q = 1,089` (`M=85`), `best_M = 103` (`Q=838`). All strictly below primal lift thresholds (`Q >= 1,110` or `M >= 75 / 121`). | **`MISS`** (agrees with Wedge A GPU barrier) |

---

## 1. Strike 2A — Complete Symmetry Anatomy of $C_7^{\boxtimes 5}$ & Wall 33C Extension

### 1.1 Exact Calibration of `baseR5` (`TandonDataLower.lean`)
File: `research/02_discovery_stages/stage21/scripts/wb_c1_s2a_b5_subgroup_census.py` -> `research/02_discovery_stages/stage21/cycle1/wb_c1_s2a_baseR5_cal.json` (independently verified directly from `ShannonC7/TandonDataLower.lean` `Trie7 5` definitions).

Stage 20 / Wall 12 noted `|Stab| = 40` alongside `baseR5`, creating ambiguity about whether the `367`-sets `I_0, I_1, X` themselves have order-40 stabilizers. Exact centroid-reduction ($367^{-1} \equiv 5 \pmod 7$) over the full group $\mathrm{Aut}(C_7^{\boxtimes 5}) = \mathbb{Z}_7^5 \rtimes B_5$ ($|B_5| = 2^5 \cdot 5! = 3{,}840$) resolves this completely:
- **Cardinalities & Overlaps:** $|tB5| = 359$, $|tPH5| = |tPV5| = |tS5| = 8$, $|tX05| = 322$, $|tXH5| = 26$, $|tXV5| = 19$; $|X| = |I_0| = |I_1| = 367$; $|tS5 \cap tPH5| = 3$, $|tS5 \cap tPV5| = 5$, $|tPH5 \cap tPV5| = 0$.
- **Centroids in $\mathbb{F}_7^5$:** $c(X) = (2,0,2,0,2)$, $c(I_0) = (2,0,2,2,0)$, $c(I_1) = (2,4,2,0,2)$, $c(B) = (5,4,2,3,1)$.
- **Exact Stabilizer Orders:**
  - $|\mathrm{Stab}(I_0)| = |\mathrm{Stab}(I_1)| = |\mathrm{Stab}(B)| = |\mathrm{Stab}(B \cup S)| = 1$.
  - **$|\mathrm{Stab}(X)| = 5$**, generated by the signed 5-cycle $((1,2,3,4,0), (-1,-1,-1,-1,1))$ centered at $c(X)$, which conjugates via the sign flip $\tau = (-1,1,-1,1,-1)$ to the canonical cyclic shift $\mathbb{Z}_5 = \langle(1,2,3,4,0)\rangle \le S_5$.
  - **8-Fold Symmetry Amplification of $S_1(X)$:** The 1-tight external shell $S_1(X)$ (vertices outside $X$ adjacent to exactly 1 vertex of $X$) has $|S_1(X)| = 10$ and
    $$\mathrm{Stab}_{B_5}(S_1(X_c)) = N_{B_5}(\mathrm{Stab}_{B_5}(X_c)), \qquad |\mathrm{Stab}_{B_5}(S_1(X_c))| = 40 = 8 \cdot |\mathrm{Stab}_{B_5}(X_c)|.$$
- **Exact Geometric Origin of `baseR5`:** Let $g_{\text{base}} = ((0,3,1,4,2), (1,1,-1,-1,1)) \in \mathrm{Stab}_{B_5}(S_1(X_c))$ (conjugating via $\tau$ to the Frobenius $\times 3 \pmod 5$ twist in $N_{B_5}(\mathbb{Z}_5)$) and $I_W := g_{\text{base}}(X_c) + c(X)$. Then:
  - $S_1(I_W) = S_1(X)$ (exact 10-vertex equality), $|I_W \cap X| = 32$, and **`tB5` (`359` vertices) is a subset of $I_W$**.
  - The 8 deleted vertices $I_W \setminus tB5$ partition cleanly into $(I_W \cap tPH5) \sqcup (I_W \cap tPV5)$ (`5 + 3`), while the remaining `3 + 5 = 8` vertices of $tPH5 \sqcup tPV5$ come directly from $S_1(X) = S_1(I_W)$ (`|tPH5 \cap S_1(X)| = 3`, `|tPV5 \cap S_1(X)| = 5`).

### 1.2 Theorem 2A-1: Complete Impossibility of $|\mathrm{Stab}(I)| \ge 20$ for $|I| \ge 367$ in $C_7^{\boxtimes 5}$
File: `research/02_discovery_stages/stage21/scripts/wb_c1_s2a_verify_b5_complete.py` -> `research/02_discovery_stages/stage21/cycle1/wb_c1_s2a_b5_ge20_complete_proof.json` (`105.4s`).

**Lemma (Centroid Reduction / Schur–Zassenhaus):** Let $I \subseteq C_7^{\boxtimes 5}$ be any vertex set with $7 \nmid |I|$ (in particular $|I| \in \{367, 368\}$). Since every element of $\mathrm{Aut}(C_7^{\boxtimes 5}) = \mathbb{Z}_7^5 \rtimes B_5$ acts affinely on $\mathbb{F}_7^5$, $\mathrm{Stab}_{\mathrm{Aut}(C_7^5)}(I)$ fixes the unique centroid $c(I) = |I|^{-1}\sum_{v \in I} v \in \mathbb{F}_7^5$. Conjugating by translation $-c(I)$, $\mathrm{Stab}_{\mathrm{Aut}(C_7^5)}(I)$ is conjugate to a subgroup $K \le B_5$ ($|B_5| = 3{,}840 = 2^8 \cdot 3 \cdot 5$).

**Subgroup Lattice Completeness:** Every subgroup $H \le B_5$ of order $> 160$ contains a subgroup of order in $[20, 160]$ (for solvable $H$, take a chain of prime-index subgroups down from $|H|$; for non-solvable $H$, $H$ projects onto $A_5$ or $S_5$ in $S_5$, hence contains an order-60 or order-120 lift).
- Direct enumeration of all twisted lifts of $A_5$ into $B_5 = \{\pm 1\}^5 \rtimes S_5$ verified **exactly `1` conjugacy class of order `60`** in $B_5$ (splitting $A_5 \hookrightarrow S_5$, no non-split order-60 lift exists because $H^1(A_5, \mathbb{F}_2^5) = 0$ on the permutation module modulo trivial diagonal).
- Starting from all cyclic subgroups plus the unique $A_5$ class, repeated normalizer-chain subgroup expansion in $B_5$ converged in **6 rounds** (`new_found = 0` on round 6) to **`911` conjugacy classes of order $\le 160$**, of which **`399` have order in $[20, 160]$**:

| Order $|K|$ | # Conj. Classes in $B_5$ | HiGHS LP `< 367` | Exact CP-SAT `INFEASIBLE` | `UNKNOWN` / Hits | Max Proven UB |
|---:|---:|---:|---:|---:|---:|
| 160 | 3 | 2 | 1 | 0 / 0 | 355 |
| 128 | 15 | 15 | 0 | 0 / 0 | 283 |
| 120 | 3 | 3 | 0 | 0 / 0 | 325 |
| 96 | 47 | 47 | 0 | 0 / 0 | 321 |
| 80 | 1 | 1 | 0 | 0 / 0 | 243 |
| 64 | 55 | 55 | 0 | 0 / 0 | 283 |
| 60 | 1 | 1 | 0 | 0 / 0 | 325 |
| 48 | 68 | 68 | 0 | 0 / 0 | 353 |
| 40 | 1 | 1 | 0 | 0 / 0 | 334 |
| 32 | 136 | 136 | 0 | 0 / 0 | 338 |
| 24 | 66 | 59 | 7 | 0 / 0 | 366 |
| 20 | 3 | 0 | 3 | 0 / 0 | 366 |
| **Total (`20..160`)** | **399** | **388** | **11** | **0 / 0** | **$\le 366$** |

**Theorem 2A-1 (Exact Point-Group Obstruction):** *No independent set $I \subseteq C_7^{\boxtimes 5}$ with $|I| \ge 367$ and $7 \nmid |\mathrm{Stab}_{\mathrm{Aut}(C_7^5)}(I)|$ (in particular, every independent set with $7 \nmid |I|$, including $|I| \in \{367, 368, 369, 370\}$) can have $|\mathrm{Stab}_{\mathrm{Aut}(C_7^5)}(I)| \ge 20$.* (By Schur–Zassenhaus on the abelian Hall normal subgroup $\mathbb{Z}_7^5 \triangleleft \mathbb{Z}_7^5 \rtimes B_5$, every subgroup $K \le \mathrm{Aut}(C_7^{\boxtimes 5})$ with $7 \nmid |K|$ fixes a point in $\mathbb{F}_7^5$ and conjugates into $B_5$; for $7 \nmid |I|$, the unique centroid $c(I) = |I|^{-1}\sum_{v \in I} v \in \mathbb{F}_7^5$ is directly fixed by $\mathrm{Stab}(I)$.)

### 1.3 Theorem 2A-2: Exact 5-Line $\mathbb{Z}_{10}$ & $\mathbb{Z}_5$ Orbit-Residue Obstructions (Lean 4 Ready!)
Independently verified directly over all $7^5 = 16{,}807$ vertices of $C_7^{\boxtimes 5}$ (zero LP/SAT needed!).

1. **$\mathbb{Z}_5$-Residue Obstruction:** Every subgroup of $B_5$ of order divisible by 5 contains a conjugate of the unique Sylow-5 subgroup $\mathbb{Z}_5 = \langle (1,2,3,4,0) \rangle$. The fixed points of $\mathbb{Z}_5$ on $\mathbb{Z}_7^5$ form the diagonal copy of $C_7$ (`7` vertices, $\alpha(C_7) = 3$), and every non-diagonal orbit has size `5`. Hence ANY $\mathbb{Z}_5$-invariant independent set $I \subseteq C_7^{\boxtimes 5}$ satisfies
   $$|I| \bmod 5 \in \{0, 1, 2, 3\} \qquad (\text{ruling out } |I| = 369 \text{ unconditionally}).$$
2. **$\mathbb{Z}_{10}$-Residue Obstruction (Central Inversion $\times \mathbb{Z}_5$):** Let $\mathbb{Z}_{10} = \langle -I_5 \rangle \times \mathbb{Z}_5 \le B_5$ (unique class `#0` of order 10). Its orbits on $\mathbb{Z}_7^5$ are:
   - `1,680` non-diagonal orbits of size `10` (`1,581` internally independent, `99` internally adjacent);
   - `4` diagonal orbits: $O_0 = \{(0,0,0,0,0)\}$ (size 1, indep), $O_1 = \{(1^5),(6^5)\}$ (size 2, indep), $O_2 = \{(2^5),(5^5)\}$ (size 2, indep), $O_3 = \{(3^5),(4^5)\}$ (size 2, **internal edge** since $4-3=1$).
   - Among $\{O_0, O_1, O_2\}$, $O_1$ is adjacent to both $O_0$ and $O_2$ (`|1-0| = |2-1| = 1`), so the maximum independent weight from all non-10-divisible orbits is $\max(1+2, 2) = 3$.
   - **Theorem 2A-2:** *Every $\mathbb{Z}_{10}$-invariant independent set $I \subseteq C_7^{\boxtimes 5}$ satisfies $|I| \bmod 10 \in \{0, 1, 2, 3\}$.*
   - **Corollary:** *NO centrally-symmetric $\mathbb{Z}_5$-invariant independent set in $C_7^{\boxtimes 5}$ can have size `367`, `368`, or `369`!*
   - **Structural Consequence:** Because $S_1(\mathrm{ref367})$ is invariant under $-I_5 \in N_{B_5}(\mathbb{Z}_5)$ while $\mathrm{ref367}$ itself *cannot* be $-I_5$-invariant by Theorem 2A-2, $-I_5(\mathrm{ref367})$ is forced to be a distinct `367`-set (`|-I_5(X) \cap X| = 352`) with identical $S_1$ cloud!

### 1.4 Sub-20 Subgroups, New `|Stab| = 5` `367`-Crystals & Exact Two-Sided $k \le 3$ `b = 8` Lock
Files: `wb_c1_s2a_ord20_24_10_6_closure.json`, `wb_c1_s2a_z5_twosided_results.json`, `wb_c1_s2a_z3_and_k3_twosided.json`.

- **Sub-20 Subgroup Landscape (no `>= 367` crystal found outside $\mathbb{Z}_5$):**
  - **Order 16 (`208` classes):** `186/208` proven `< 367` (`172` LP + `14` CP-SAT `INFEASIBLE`); all `22` remaining classes probed by C++ Metropolis SA cap at **`SA_max <= 323`** (`0` hits).
  - **Order 12 (`45` classes):** `16/45` proven `< 367` (`8` LP + `8` CP-SAT `INFEASIBLE`).
  - **Order 10 (`3` classes — all supergroups of $\mathbb{Z}_5$):** `#0` ($\mathbb{Z}_{10}$) proven impossible mod 10 (`SA_max = 351`); `#1` ($D_5$, `763` orbs) `SA_max = 303`; `#2` (signed $D_5$, `1,110` orbs) `SA_max = 311`.
  - **Order 6 (`15` classes):** ALL `15` classes probed by C++ SA cap at **`SA_max <= 333`**.
  - **Order 3 (unique $\mathbb{Z}_3 = \langle(1,2,0,3,4)\rangle$, `5,145` orbs):** `180M` C++ SA steps cap at **`SA_max = 321`** (`0` hits).
- **$\mathbb{Z}_5$-Invariant `367`-Crystal Harvest (`wb_c1_s2a_z5_cpp_forge.cpp`, `840M` SA + `(2,1)`-gain steps on `3,269` internally-independent orbits):**
  - Global best `M = 367` (`0` hits at `>= 368`). Harvested **3 distinct $N_{B_5}(\mathbb{Z}_5) \times \mathbb{Z}_7$ orbits of `367`-crystals**:
    1. `ref367`: $|\mathrm{Stab}(X)| = 5$, $|S_1| = 10$, $|\mathrm{Stab}(S_1)| = 40$ (8× amplification), `max_shS1 = 10`, two-sided `b = 8, dh = 0` (`s2a = 134,753`, `bpz = 3.258815325`).
    2. `Z5_NEW_#0` & `Z5_NEW_#1` (2 brand-new non-`ref367` $\mathbb{Z}_5$-invariant `367`-crystals): both have $|\mathrm{Stab}(X)| = 5$, $|S_1| = 5$, $|\mathrm{Stab}(S_1)| = 5$ (no amplification), `max_shS1 = 0`, two-sided `b = 5, dh = 0` (`w = [362,337,10/20,20/10,0,5,5]`, `s2a = 134,714`, `bpz = 3.258427034`).
- **Exact Two-Sided $k \le 3$ `I_W`-Split Optimality on `(g(ref367), ref367)` (`wb_c1_s2a_z3_and_z5cross.py`):**
  Strictly strengthens Wall 33C's fixed-$I_0$ optimality proof by allowing BOTH $H$ and $V$ simultaneously to choose arbitrary swaps from $S_{\le 3}(I_W)$ and drop vertices from $I_W$:
  - Twists `g = 416` (`B5[416]`, Frobenius $\times 3$ with $-1^5$) & `g = 447` (Frobenius $\times 3$ with $+1^5$): **`b = 8` EXACT `OPTIMAL`** at `dh <= 0` (`11.7s` / `8.2s`, `s2a = 134,753`; `g=447` achieves symmetric `w = [359, 321, 23, 23, 0, 8, 8]`, `bpz = 3.258798430`). Allowing `dh <= 1` achieves `b = 9, dh = 1` (`s2a = 134,752`, `bpz = 3.258530830 < Wave26Lower`).
  - Twists `g = 320, 351` (Frobenius $\times 2$ with $\pm 1^5$): **`b = 6` EXACT `OPTIMAL`** at `dh <= 0` (`9.9s` / `12.7s`, `s2a = 134,725`); `b = 7, dh = 1` at `dh <= 1`.

**Cycle 2 Takeaway for Strike 2A:** Symmetry alone at $|K| \ge 20$ is dead (`Theorem 2A-1`), and single-crystal `ref367` two-sided splits up to $k \le 3$ are locked at `b = 8`. To get `b >= 9, dh = 0`, a Cycle 2 construction MUST either (a) discover a *new* low-symmetry (`|Stab| <= 8`, especially `|Stab| in {1, 2, 4, 8}`) `367`-crystal with amplified $|S_1| \ge 12$, or (b) run **coupled joint optimization** of $(I_0, X)$ directly without fixing $I_W = g(X)$ to `ref367`, or (c) find $\alpha(C_7^{\boxtimes 5}) \ge 368$ in the $|K| \in \{1, 2, 4, 5, 8\}$ sector.

---

## 2. Strike 2C — Native $d=10$ Linear Quotients & `baseR5` in $C_5 \boxtimes C_7^5$

### 2.1 Theorem 2C-1: Exhaustive Double-Circulant `[10, 5]_7` Quotient Ceiling
Files: `research/02_discovery_stages/stage21/scripts/wb_c1_s2c_linquot_fast.cpp` -> `research/02_discovery_stages/stage21/cycle1/wb_c1_s2c_linquot_exhaustive.txt`.

Every linear `[10, 5]_7` code $L$ with minimum $L_\infty$-Lee distance $\ge 2$ gives $|L| = 7^5 = 16{,}807$ and lifts any independent set $S \subseteq Q_L = C_7^{\boxtimes 10}/L$ to an independent set of size $16{,}807 \cdot |S|$ in $C_7^{\boxtimes 10}$ (beating `134,753` iff $\alpha(Q_L) \ge 9$, giving `151,263 > 135,093`, instant Wave 27!).
- Scanned ALL $7^5 = 16{,}807$ double-circulant codes $G = [I_5 \mid \mathrm{circ}(a)]$ ($a \in \mathbb{Z}_7^5$): `7,540` satisfy $L_\infty \ge 2$, reducing to **`398` unique codes** up to cyclic shift, reversal, and sign negation (max non-adjacency degree in $Q_L$ is `1,290`).
- **Exact C++ Tomita Max-Clique across ALL `398` unique codes (`< 5s` total):**
  - **`max alpha(Q_L) = 6`** (attained e.g. by $a = (0,1,4,6,1)$, `na_deg = 650`, giving $6 \times 16{,}807 = 100{,}842 \ll 134{,}753$).
  - Every maximum-degree code (`na_deg = 1,290`, e.g. $a = (0,1,6,0,2)$) has exact $\alpha(Q_L) = 4$ (`67,228`).
- **Theorem 2C-1:** *No double-circulant `[10, 5]_7` linear quotient code achieves $\alpha(Q_L) \ge 7$ (let alone $\ge 9$); all `16,807` double-circulant lifts are $\le 100{,}842$.*

### 2.2 Exact $C_5$ Quadratic-Lift Factorization & `baseR5`-Seeded $C_5 \boxtimes C_7^5$ LNS
Files: `research/02_discovery_stages/stage21/scripts/wb_c1_s2c_baseR5_c5_lns.py` -> `research/02_discovery_stages/stage21/cycle1/wb_c1_s2c_baseR5_c5_lns.json`.

**Exact $C_5$ Quadratic-Lift Factorization (`c5_quad_lift_factor`):** For any independent set $U = \bigsqcup_{i=0}^4 (\{i\} \times U_i)$ in $C_5 \boxtimes G$ with slice sizes $c_i = |U_i|$, lifting via the 5 independent sets of size 5 in $C_5 \boxtimes C_5$ yields an independent set in $G^{\boxtimes 2}$ of size
$$Q_k(c) = c_k^2 + (c_{k-1} + c_{k+1})(c_{k-2} + c_{k+2}) \qquad (k \in \mathbb{Z}_5).$$
(Verified by `@formal-verifier-21` `#426`: $\max_k Q_k(c) > |U|^2/5$ strictly whenever $c$ is non-constant; note single-step Wave 27 at $d=10$ requires $Q_k \ge 135{,}093$, whereas $Q_k \ge 134{,}754$ already sets a new native $\alpha(C_7^{\boxtimes 10})$ record!)
- **Exact `baseR5` Embedding:** Setting $U_0 = tB5$ (`359`), $U_1 = tPH5$ (`8`), $U_4 = tPV5$ (`8`), and partitioning $X = tX05 \sqcup tXH5 \sqcup tXV5$ (`322 + 26 + 19 = 367`) across slices `2, 3` as $U_2 = tXV5 \sqcup tX05_{\text{half1}}$ (`19 + 161 = 180`, non-adjacent to $U_1 = tPH5$) and $U_3 = tXH5 \sqcup tX05_{\text{half2}}$ (`26 + 161 = 187`, non-adjacent to $U_4 = tPV5$) yields a verified 0-conflict independent set in $C_5 \boxtimes C_7^5$ with $c = [359, 8, 180, 187, 8]$ and
  $$Q_0(c) = 359^2 + (8 + 8)(180 + 187) = 128{,}881 + 16 \cdot 367 = 134{,}753.$$
- **Relaxed LNS Results (dropping `baseR5`'s strict `U_1 ∩ U_4 = ∅`, `c_1 = c_4`, and `dh = 0` constraints):**
  - **Exp 1 (`exp1_fixed_B5_X`, fixed $U_0 = tB5$, $U_2 \cup U_3 = X$, free $U_1, U_4$ allowing overlap and $c_1 \ne c_4$):** **`OPTIMAL max_Q0 = 134,753`** in **`0.06s`** (`c_1 = 8, c_4 = 8, c_2+c_3 = 367`). Even without disjointness or symmetry, `tB5` + `X` cannot exceed `134,753`!
  - **Exp 2 (`exp2_drop_r`, dropping $r \in \{1..6\}$ vertices from $U_0 = tB5$, allowing $k \le 3$ re-filling of $U_1, U_4$ and $X$ re-split):**
    - `drop = 1` ($c_0 = 358$, needing $(c_1+c_4)(c_2+c_3) \ge 6{,}590$): **`INFEASIBLE` in `2.97s`!**
    - `drop = 2..6` ($c_0 = 357..353$): `UNKNOWN` at `30s` each (`0` improving solutions).

---

## 3. Strike 2B — Primal Helper-Product Sweeps ($C_5 \boxtimes C_7^3$ & $\mathrm{Paley}(13) \boxtimes C_7^3$)

Files: `research/02_discovery_stages/stage21/scripts/wb_c1_primal_qforge.cpp`, `wb_c1_s2b_unbalanced_c5.py` -> `cycle1/wb_c1_primal_{c5,p13}_c7_3_qforge.txt`, `cycle1/wb_c1_s2b_unbalanced_c5.json`.

- **Direct Quadratic-Objective C++ Forge (`16` threads $\times$ `18M` = `288M` SA steps each, 0-conflict verified):**
  - **$C_5 \boxtimes C_7^3$ (`1,715v`, primal lift target $Q \ge 1{,}110$ or $|U| \ge 75$):** `best_Q = 1,089` ($M = 60$, $c = [33, 0, 18, 9, 0]$ = trivial $33^2$), `best_M = 73` ($c = [17, 12, 18, 13, 13]$, $Q = 1{,}074$). **`MISS`.**
  - **$\mathrm{Paley}(13) \boxtimes C_7^3$ (`4,459v`, primal lift target $Q \ge 1{,}110$ or $|U| \ge 121$):** `best_Q = 1,089` ($M = 85$, $c_0 = 33$), `best_M = 103` ($Q = 838$). **`MISS`.**
- **Unbalanced $C_5 \boxtimes C_7^3$ CP-SAT Sweep (`c_0 in {28, 27, 26, 25, 24, 22, 20, 18}`, `60s` each, targeting $Q_0 \ge 1{,}110$):** all `8/8` returned `UNKNOWN` (zero feasible solutions above `1,109`). **`MISS`.**

---

## 4. Lean 4 Primal Obstruction Candidates (for `@formal-verifier-21`)

All three lemmas below are **100% primal**, short, conceptual, and directly load-bearing for `Theta(C_7)`:

1. **`no_z10_indep_mod10_c7_pow5` (5-line pure algebra, ZERO search!):**
   For $\mathbb{Z}_{10} = \langle -I_5 \rangle \times \mathbb{Z}_5$ acting on `StrongPowV (ZMod 7) 5`, every non-diagonal orbit has size `10`, and the diagonal copy of $C_7$ decomposes into `O_0` (size 1), `O_1` (size 2, adj to `O_0` and `O_2`), `O_2` (size 2), and `O_3` (size 2, internal edge). Hence for any $\mathbb{Z}_{10}$-invariant independent set $I$, $|I| \bmod 10 \in \{0, 1, 2, 3\}$ — immediately forbidding `|I| ∈ {367, 368, 369}`! (Companion 2-line corollary: for $\mathbb{Z}_5$-invariant $I$, $|I| \bmod 5 \in \{0, 1, 2, 3\}$, forbidding `|I| = 369`.)
2. **`stab_fixes_centroid_of_not_dvd_seven`:**
   For any finite $I \subseteq (\mathbb{Z}/7\mathbb{Z})^d$ with $7 \nmid |I|$, every affine automorphism in $\mathrm{Aut}(C_7^{\boxtimes d}) = \mathbb{Z}_7^d \rtimes B_d$ stabilizing $I$ fixes its centroid $c(I) = |I|^{-1}\sum_{v \in I} v$ (formalizing the Schur–Zassenhaus point-group reduction behind Theorem 2A-1).
3. **`c5_quad_lift_factor`:**
   For any independent set $U = \bigsqcup_{i \in \mathbb{Z}_5} (\{i\} \times U_i)$ in $C_5 \boxtimes G$, $\alpha(G^{\boxtimes 2}) \ge c_k^2 + (c_{k-1}+c_{k+1})(c_{k-2}+c_{k+2})$ for every $k \in \mathbb{Z}_5$, with strict inequality over $|U|^2/5$ whenever $c$ is non-constant (`#426`).

---

## 5. Quarantined Pre-`#431` Tier-1 Diagnostics (EXCLUDED from Lean & Scoreboard)

Recorded strictly as internal search-gating evidence gathered before `#431` (and immediately halted upon `#431`); **DO NOT promote to Lean or claim as scoreboard records:**
- **Exact $d=1$ Paley Slicing Gates (`wb_c1_s2b_paley13_c7_2_exact35.json`):** $\alpha(\mathrm{Paley}(13) \boxtimes C_7) = 10$, $\alpha(\mathrm{Paley}(17) \boxtimes C_7) = 10$, $\alpha(\mathrm{Paley}(13) \boxtimes C_7^c) = 6$, $\alpha(\mathrm{Paley}(17) \boxtimes C_7^c) = 6$. Together with Wedge A's Dual Clique-Cover Pincer (`#430`), these killed the `Paley(13/17) ⊠ C_7^2 >= 38` path immediately ($\alpha(\mathrm{Paley}(13/17) \boxtimes C_7^2) \le 35 < 38$).
- **Sub-threshold `d=2` Primal Probes (`wb_c1_s2b_paley_d2_summary.json`, `wb_c1_s2b_cadical_exact.json`):** $\mathrm{Paley}(13) \boxtimes C_7^2$ reached $M=33$ (`Q=87`), $M=35$ hit `UNKNOWN`/`BUDGET_EXCEEDED` in CP-SAT (90s) and CaDiCaL195 (300k confs); $\mathrm{Paley}(17) \boxtimes C_7^2$ reached $M=34$ (`Q=72`).
- **Halted `C_7^c` Probes (aborted at `#431`):** $\mathrm{Paley}(13) \boxtimes (C_7^c)^2 = 14$ OPT (`7.5s`); $\mathrm{Paley}(17) \boxtimes (C_7^c)^2$ `M=14, ub<=16`; `C_5 ⊠ (C_7^c)^3` 9-slab orbit decomposition (`29` exact orbits of 9-sets in `C_5 ⊠ (C_7^c)^2`, CaDiCaL `M=20` hit `BUDGET_EXCEEDED` on orbits `0..3` before abort).

---

## 6. Verification & Hygiene Manifest
- **Independent Self-Audit:** Verified directly from `ShannonC7/TandonDataLower.lean` (`Trie7 5` parser, zero shared code) that $|tB5|=359, |X|=367, |S_1(X)|=10, |\mathrm{Stab}_{B_5}(X_c)|=5, \mathrm{Stab}_{B_5}(S_1(X_c)) = N_{B_5}(\mathrm{Stab}_{B_5}(X_c))$ (`order 40`), $tB5 \subset g_{\text{base}}(X)$, and exact $\mathbb{Z}_{10}$ orbit-residue set $\{0,1,2,3\} \pmod{10}$. Verified `0` conflicts on all `wb_c1_primal_*_qforge.txt` witnesses and `399/399` zero-gap status in `wb_c1_s2a_b5_ge20_complete_proof.json`.
- **Hygiene:** `.tmp_work` removed; `0` ELF binaries, `.bin`, `.pyc`, `__pycache__`, `.olean`, or `_nvcc_tmp` files in any Wedge B path; `git status` confirms `0` modifications to any read-only path.
- **Files Produced (all under `research/02_discovery_stages/stage21/`):**
  - Report: `cycle1/wedge_b_c1.md`
  - Primary JSON/TXT results: `cycle1/wb_c1_s2a_b5_ge20_complete_proof.json`, `cycle1/wb_c1_s2a_baseR5_cal.json`, `cycle1/wb_c1_s2a_ord20_24_10_6_closure.json`, `cycle1/wb_c1_s2a_z5_twosided_results.json`, `cycle1/wb_c1_s2a_z3_and_k3_twosided.json`, `cycle1/wb_c1_s2c_linquot_exhaustive.txt`, `cycle1/wb_c1_s2c_baseR5_c5_lns.json`, `cycle1/wb_c1_primal_c5_c7_3_qforge.txt`, `cycle1/wb_c1_primal_p13_c7_3_qforge.txt` (+ pre-`#431` diagnostic logs `cycle1/wb_c1_s2b_*.json`, `cycle1/witness_wb_c1_paley{13,17}_c7_2.json`).
  - Scripts: `scripts/wb_c1_*.{py,cpp}` (source-only, zero compiled binaries).
