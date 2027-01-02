# Move 152 · Phase 1 · Track 1 (`H1` / `Crack 2A`) — Exact `ℤ[ζ_5]` Lift Audit of `S_365`, Native `𝔽_7` Unipotent Circulants, & Calibrated `196v` / `2,401v` (`Lemma 1C`) Attack

**Author:** Chair 3 (`algebraic-topological`) · **Date:** 2027-01-02 · **Base:** `HEAD fc62357ab` (post-Move 151)  
**Pre-flight rules honored:** Opus 5.5 Sharpenings `Lemma 1A–1D` (`phase0_blueprint/00_OPUS55_PREFLIGHT_VETTING.md`) & `wick` resource caps (`<= 8 CPUs`, `<= 2.5 GiB` RAM, zero binaries left behind).  
**Corridor (UNCHANGED):** `3.258840066218353` (Lean 4) `< 3.258858884021` (Ocean) `< Θ(C_7) ≤ ϑ(C_7) = 3.3176672073940954`. Both `<` and `=` remain **open**.  
**Rigor tags:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`.

---

## Executive Verdict & Decision Impact

| Sub-Track | Question | Result | Rigor Tag | Decision / Impact on `Crack 2A` & `Θ(C_7)` |
|---|---|---|---|---|
| **1A** (`S_365`, $n=8$) | Does Step 12's $\mathbb{F}_{16}$ break `S_365` (`r=365 < 392.755`) lift to char 3 ($\mathbb{F}_{81}$), char 7 ($\mathbb{F}_{2401}$), char 0 ($\mathbb{Q}(\zeta_5)$), or ANY odd char? | **NO — EXACT OBSTRUCTION IDEAL IS LITERALLY `(2)`:** `9/9` big-int-verified primitive $\mathbb{Z}[\zeta_5]$ Farkas certs give **`gcd N(y(0)) = 16 = 2^4`** (`gcd D = 2`; just two `45`/`47`-row certs suffice!), cross-checked by direct exact GE over $\mathbb{F}_{81}$ & $\mathbb{F}_{2401}$ (`rk=365, rk_aug=366`) | `computer-assisted (exact)` | **Closes all three Step 12 $\mathbb{F}_{16}$ supports (`S_21`, `S_87`, `S_365`) simultaneously in EVERY odd char & char 0.** Strictly *same-support diagnostic* (`Lemma 1A`): `Crack 2A` **SURVIVES** the `S_365` lift test. |
| **1B-1** (Native $\mathbb{F}_7$ unipotent circulants) | How low do native $\mathbb{F}_7$ nilpotent circulants $A_n = \mathbb{F}_7[\Delta_1,\dots,\Delta_n]/(\Delta_i^7)$ drop at $n=2,3,4$? | **$n=2$:** exact closed-form `1 + u_1 u_2 - (u_1+u_2)^4` (`rk=6 < 7`); **$n=3$:** **NEW exact verified `343×343` witness of rank `13`** (`rate = 2.351335`, beating $6\cdot 3=18$ & $6^{3/2}=14.697$); **$n=4$:** proved Alon `deg >= 8`, best found `36 = 6^2` (`rate = 2.44949`), no `<= 19` hit | `computer-assisted (exact)` (witnesses & deg bounds) / `numerical` (n=4 search) | **New exact char-7 circulant record at $n=3$ (`rk=13`),** but Alon's $\deg \ge 2n$ threshold crosses $p-1=6$ at $n=4$, blocking univariate $P(\ell(u))$ collapses there. |
| **1B-2/1B-3** (`196v` block $\overline{C_7}^{*2}[\overline{K_4}]$ at `r=19` & `Lemma 1C` `2,401v` gate) | Does ANY native $C_7$ fitting of the necessary `196v` block achieve `r = 19` over $\mathbb{F}_7, \mathbb{F}_{29}, \mathbb{F}_3, \mathbb{F}_2$ or char 0 ($\mathbb{R}/\mathbb{C}$), and if so does it pass the `2,205`-vertex `Lemma 1C` gate? | **0 verified `196v r=19` hits** across `36.25B` calibrated C++17 Gibbs/SA updates (`best_E = 14` on `196v` $\mathbb{F}_{29},\mathbb{F}_3$; `best_E = 16` on $\mathbb{F}_7,\mathbb{F}_2$; `best_E = 8` on `48v` $\mathbb{F}_2$, halving Move 149's `14`), `6` CaDiCaL `F_2` $H_7$ runs, and char-0 L-BFGS-B (`H_7` sharp `12`-order-of-magnitude cliff between exact `r = 22` at `6.47e-15` and border-rank mirage floor `r = 21..19` at `8.8e-4..4.5e-3`) | `numerical` (non-hits) + `computer-assisted (exact)` (`G_27` CP-SAT, `Lemma 1C` control, `47v` MIP core) | **`Crack 2A` SURVIVES at $n=4$ across $\mathbb{F}_7, \mathbb{F}_{29}, \mathbb{F}_3, \mathbb{F}_2, \mathbb{C}$ — DIAGNOSTIC ONLY (`Lemma 1C/1D`).** Finite non-hits carry zero asymptotic weight ($\rho_{\mathbb{F}} = \inf_n$). **`Lemma 1C` gate is unit-tested and armed**, waiting on any future `196v r=19` witness. |

**Bottom line on `H1` / `Crack 2A`:** `Crack 2A` survives every falsification test executed in Move 152 (both `S_365` exact lift and $n=4$ native $C_7$ `196v` block attacks across char $0, 2, 3, 7, 29$). **Epistemic boundary (`Lemma 1D`):** Survival is strictly diagnostic — turning `Crack 2A` into a proof of $\Theta(C_7) < \vartheta(C_7)$ still requires an **all-$n$ non-product lower-bound theorem** placing $\rho_{\mathbb{F}}(\overline{C_7}) > \bar\vartheta_7 = 2.109916264$ in some characteristic $\neq 2$ (a matrix-rigidity-hard problem that must fail in char 2 and fail for border-minrank).

---

## 1. Part 1A — Exact `ℤ[ζ_5]` Lift Audit of Step 12's `S_365` (`n = 8`)

**Source code & verified receipt:**  
- C++17 kernel: [`scripts/t1_s365_kernel.cpp`](../scripts/t1_s365_kernel.cpp)  
- Exact Python orchestrator & verifier: [`scripts/t1_s365_z_zeta5_cert.py`](../scripts/t1_s365_z_zeta5_cert.py)  
- Curated JSON receipt: [`data/t1_s365_results.json`](../data/t1_s365_results.json) (runtime `5.895s` on `wick`, `8T`, `< 30 MiB` RAM)

### 1.1 Exact Theorem & Complete Step-12 Witness Table (`computer-assisted (exact)`)

Let $S_{365} \subset \mathbb{Z}_5^8$ be the 365-frequency support of [`c5_star8_f16_witness.json`](../../../06_socratic_steps/socratic_step12_triad/track_a/c5_star8_f16_witness.json) (independently re-verified across all $3^8 = 6{,}561$ points of $S_8 = \{-1,0,1\}^8$ over $\mathbb{F}_{16} = \mathbb{F}_2[x]/(x^4+x+1)$ with $\zeta_5 = 8$: `0` errors, $f(0) = 1$). Over any field $K$ containing a primitive 5th root of unity $\zeta_5$, let $V(S_{365}) \in K^{6561 \times 365}$ have entries $V(S_{365})_{x,j} = \zeta_5^{\langle a_j, x \rangle \bmod 5}$ with `zero_idx = 3280` corresponding to $x = 0$ (whose row is $\mathbf{1}^\top$).

> **Theorem `T1.A` (Exact Characteristic-2 Exclusivity of Step 12's `S_365` — `computer-assisted (exact)`):**  
> Define the $\mathbb{Z}[\zeta_5]$-Farkas obstruction ideal
> $$I(S_{365}) \;:=\; \big\{\, y(0) \in \mathbb{Z}[\zeta_5] \;:\; \exists\, y \in \mathbb{Z}[\zeta_5]^{6561}\ \text{with}\ y^\top V(S_{365}) = 0 \,\big\} \;\trianglelefteq\; \mathbb{Z}[\zeta_5].$$
> Then **$I(S_{365}) = (2)$ identically** (the unique prime ideal above $2$, inert of norm $N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(2) = 16$). Consequently, the same-support circulant fitting system $V(S_{365}) c = e_0$ is feasible over a field $K$ containing a primitive 5th root of unity **if and only if $\operatorname{char}(K) = 2$**; in particular, it is **unconditionally infeasible** over $\mathbb{Q}(\zeta_5)$ (char $0$), $\mathbb{F}_{81}$ (char $3$), $\mathbb{F}_{2401}$ (char $7$), and every odd characteristic $p \ge 3$ (with char $5$ also trivially infeasible since $\Phi_5(t)=(t-1)^4$ forces $\zeta_5 = 1$, making $y=(-1,1)$ on $\{0, x_1\}$ a trivial certificate).

**Proof receipt:**
1. Since $V(S_{365}) c = e_0$ is feasible over $\mathbb{F}_{16} \cong \mathbb{Z}[\zeta_5]/(2)$, every $y \in \mathbb{Z}[\zeta_5]^{6561}$ with $y^\top V(S_{365}) = 0$ satisfies $y(0) \in (2)$, so $I(S_{365}) \subseteq (2)$ and $16 \mid N_{\mathbb{Q}(\zeta_5)/\mathbb{Q}}(y(0))$.
2. Using multi-prime CRT ($64$ primes $p \equiv 1 \pmod 5$ near $2^{30}$, all 4 embeddings $\omega^1,\dots,\omega^4$ converted to power basis $\{1,\zeta_5,\zeta_5^2,\zeta_5^3\}$ via exact Vandermonde inverse) + Wang rational reconstruction + exact $\pi_5 = (1-\zeta_5)$ primitivization + **100% exact Python big-integer verification of $y^\top V(S_{365}) = 0$ across all 365 columns**, we extracted **9/9 verified primitive $\mathbb{Z}[\zeta_5]$ certificates**:

| Basis Ordering | Nonzero Support (excl. `0`) | Primes Used | Rational Denom $D$ (bits) | $\pi_5$ Divs | $\log_2 N(y(0))$ | Small Prime Valuations of $N(y(0))$ | Exact 365-Col Verified |
|---|---:|---:|---:|---:|---:|---|---|
| **`ord0_wt_asc`** | **44** | 16 | `27,986,410,210` (35b) | 3 | 132 | `2^4 · 5^1 · 11^4 · ...` | **YES** |
| `ord1_conj_pair_wt_asc` | 45 | 16 | `33,077,020` (25b) | 1 | 98 | `2^8 · 5^3 · ...` | **YES** |
| `ord2_wt_asc_revlex` | 44 | 16 | `27,986,410,210` (35b) | 3 | 132 | `2^4 · 5^1 · 11^4 · ...` | **YES** |
| **`ord_wt_asc_rot2`** | **46** | 16 | `3,007,293,048,124` (42b) | 0 | 166 | `2^8 · ...` (**coprime to 3, 5, 7, 11!**) | **YES** |
| `ord_wt_asc_rot4` | 316 | 32 | 365b | 2 | 1453 | `2^4 · 5^2 · 11^4 · ...` | **YES** |
| `ord_wt_asc_rot6` | 282 | 16 | 164b | 3 | 649 | `2^8 · 5^1 · ...` | **YES** |
| `ord6_wt2_first` | 257 | 48 | 514b | 0 | 2055 | `2^8 · 5^4 · 31^4 · ...` | **YES** |
| `ord7_lex` | 365 | 16 | `1,353,000` (21b) | 1 | 80 | `2^12 · 3^4 · 5^11 · 11^4 · ...` | **YES** |
| `ord8_wt_desc` | 362 | 32 | 243b | 1 | 970 | `2^20 · 3^8 · 5^15 · 11^12 · 31^4 · ...` | **YES** |

3. Already from the two tiny certificates **`ord0_wt_asc`** (`44+1 = 45` rows out of `6,561`, $D = 2 \cdot 5 \cdot 11 \cdot 254421911$) and **`ord_wt_asc_rot2`** (`46+1 = 47` rows, $D = 2^2 \cdot 751823262031$), we obtain:
   $$\gcd\big(N(y_{\mathrm{ord0}}(0)),\, N(y_{\mathrm{rot2}}(0))\big) \;=\; \gcd_{k=1}^{9} N(y_k(0)) \;=\; \mathbf{16 \;=\; 2^4}, \qquad \gcd_k D_k \;=\; \mathbf{2}.$$
   Since $(2)$ is prime in $\mathbb{Z}[\zeta_5]$ of norm $16$ and $I(S_{365}) \subseteq (2)$ contains elements whose norms have gcd $16$, necessarily $I(S_{365}) = (2)$. $\square$

4. **Independent Direct Field Cross-Checks (Opus `Lemma 1A`):** Direct exact Gaussian elimination in $K_p = \mathbb{F}_p[t]/(t^4+t^3+t^2+t+1)$ ($p=3,7$, since $\operatorname{ord}_5(3) = \operatorname{ord}_5(7) = 4$), independently verified across all 365 columns in pure Python:
   - **$\mathbb{F}_{81}$ (char 3):** `rank(V_{\neq 0}) = 365`, `rank(V) = 365`, `rank([V | e_0]) = 366`, **`feasible = False`** (`0.028s`, exact Farkas support size `360`).
   - **$\mathbb{F}_{2401}$ (char 7):** `rank(V_{\neq 0}) = 365`, `rank(V) = 365`, `rank([V | e_0]) = 366`, **`feasible = False`** (`0.243s`, exact Farkas support size `365`).
5. **Complete Step-12 Obstruction Synthesis (Move 151 + Move 152):** All three Step 12 $\mathbb{F}_{16}$ circulant witnesses — `S_21` ($n=4$, Move 151), `S_87` ($n=6$, Move 151), and **`S_365` ($n=8$, Move 152)** — have exact obstruction ideal $I(S) = (2)$ ($\gcd N(y(0)) = 16$).
6. **`Thm H1.1` Fano-Violation Diagnostic (strictly diagnostic only):** Under scalar restriction $\mathbb{F}_{16}/\mathbb{F}_2$ (`4`-fold representation in $\mathbb{F}_2^{1460}$), `S_365`'s rowspace exhibits an exact **`margin = -4`** violation of Move 151's char-$\neq 2$ Non-Fano inequality `Thm H1.1` ($4\times$ the 1D $F_7$ violation `-1`), matching `S_21` (`-4`). Notice that unlike the 5-atom $\mathbb{F}_4$ core itself, the 5 residues of a single 2D block inside $V(S_{365})$ span full rank `5` over $\mathbb{F}_{16}$ (`f2_rank = 20`, zero raw rank-2 triples in block 0), confirming the char-2 break comes from the coupled multi-block $\mathbb{F}_4$ coefficients `{1, 6, 7}` in `c5_star8_f16_witness.json`.

---

## 2. Part 1B-1 — Native `𝔽_7` Unipotent Circulants on `C̄_7^{*2,3,4}`

**Source code & verified receipt:**  
- Script: [`scripts/t1_f7_unipotent_circulants.py`](../scripts/t1_f7_unipotent_circulants.py)  
- Verified JSON receipt: [`data/t1_f7_circulants.json`](../data/t1_f7_circulants.json)

Over $\mathbb{F}_7$, $\mathbb{Z}_7^n$ is non-semisimple: a $\mathbb{Z}_7^n$-circulant $M_f$ corresponds to a polynomial $f \in \mathbb{F}_7[u_1,\dots,u_n]/(u_i^7 - u_i)$ satisfying $f(0) = 1$, $f|_{\{-1,0,1\}^n \setminus \{0\}} = 0$, and its exact $\mathbb{F}_7$-rank equals $\dim_{\mathbb{F}_7}(A_n \cdot f)$ under the nilpotent finite-difference algebra $A_n = \mathbb{F}_7[\Delta_1,\dots,\Delta_n]/(\Delta_i^7)$.

| Dim $n$ | Alon Min Degree (`proved`) | Generic Char-0 Circulant | Tensor Baseline from Lower $n$ | Best Native $\mathbb{F}_7$ Circulant Rank | Exact Rate $r^{1/n}$ | Exact Graded Hilbert Function $h_k$ | Status |
|---:|---:|---:|---:|---:|---:|---|---|
| $n = 1$ | $\ge 2$ | `3` | — | **`3`** (`1 - u^2`) | `3.000000` | `[1, 1, 1]` | `proved` |
| $n = 2$ | $\ge 4$ | `7` | $3^2 = 9$ | **`6`** (`1 + u_1 u_2 - (u_1+u_2)^4`) | `2.449490` | `[1, 2, 1, 1, 1]` | `computer-assisted (exact)` (`49×49` verified) |
| **$n = 3$** | **$\ge 6$** (`deg<=5` proved infeasible) | $\ge 17$ | $6 \cdot 3 = 18$ | **`13`** (`single_l6_(1,1,5) + even deg<=4`, `49` monomials) | **`2.351335`** | **`[1, 3, 3, 3, 1, 1, 1]`** | `computer-assisted (exact)` (**NEW!** `343×343` verified, `0` errors) |
| $n = 4$ | **$\ge 8$** (`deg<=7` proved infeasible) | — | $6^2 = 36$ | `36` ($f_2(u_1,u_2) f_2(u_3,u_4)$) | `2.449490` | `[1, 4, 6, 6, 7, 6, 3, 2, 1]` | `computer-assisted (exact)` (witness & `deg>=8`) / `numerical` ($S_4$ & `(2+2)`-sym search) |

**Exact algebraic explanation of the $n=2, 3$ speedup and the $n=4$ ceiling (`proved`):**
1. At $n = 2$, Move 151's rank-6 $\mathbb{F}_7$ circulant simplifies to the remarkable closed form
   $$f_2(u_1, u_2) \;=\; 1 + u_1 u_2 - (u_1 + u_2)^4 \pmod 7,$$
   which vanishes at $(\pm 1, \pm 1)$ via the char-7 coincidence $2^4 = 16 \equiv 2 \pmod 7$ ($2^3 \equiv 1 \pmod 7$); all derivatives of order $\ge 2$ depend solely on $s = u_1 + u_2$, collapsing the shift-span to dimension `1 + 2 + 3 = 6`.
2. At $n = 3$, Alon's Combinatorial Nullstellensatz forces $\deg(f) \ge 2n = 6 \le p - 1 = 6$, so **univariate Fermat powers $\ell(u)^6$** ($\ell \in \mathbb{P}^2(\mathbb{F}_7)$) STILL reach the minimum degree `6`! Exactly `36/57` projective linear forms admit a fitting of the form $c\,\ell(u)^6 + g_{\le 4}(u)$ (`even`), yielding our **new exact rank-`13` $\mathbb{Z}_7^3$-circulant** (`343×343` verified directly mod 7, rate `2.351335`, strictly beating $6^{3/2} = 14.697$ and $6\cdot 3 = 18$, and tensoring to `13^2 = 169` vs `6^3 = 216` at $n=6$!).
3. At $n = 4$, Alon's bound forces **$\deg(f) \ge 2n = 8 > p - 1 = 6$** (verified directly on $\{-1,0,1\}^4$: `deg <= 7` is infeasible). Thus pure univariate linear-form polynomials $\sum P_k(\ell_k(u))$ ($\deg \le 6$) can no longer fit $\overline{C_7}^{*4}$ over $\mathbb{F}_7$; products of degree-8 terms are required. Local nullspace descent inside both the $S_4$-symmetric (`30` orbits, `null_dim = 21`) and $(2+2)$-symmetric (`54` orbits, `null_dim = 41`, warm-started from $f_2 \otimes f_2$) even $\deg \le 8$ subspaces did not improve below rank `36` (nowhere near the target `r = 19`).

---

## 3. Part 1B-2, 1B-3, & 1B-4 — Calibrated Attack on the `196v` Block `C̄_7^{*2}[K̄_4]` at `r = 19` and Exact `Lemma 1C` `2,401v` Linear-Extension Gate

Per Opus `Lemma 1B`, every $C_5$-pullback ansatz has rank $\ge 20$ at $n = 4$ over every field, so all searches below are **strictly $C_7$-native**. Per Opus `Lemma 1C`, every rank-19 fitting of `2,401v` $\overline{C_7}^{*4}$ restricts to a rank-19 fitting on every one of its `294` induced `196v` blocks $\overline{C_7}^{*2}[\overline{K_4}]$, after which extending to all `2,205` outside vertices is governed by linear neighbor-span equations.

**Source code & verified receipts:**  
- Dual-mode C++17 `O(deg + p)` Heat-Bath Gibbs + Breakout solver: [`scripts/t1_n4_r19_solver.cpp`](../scripts/t1_n4_r19_solver.cpp)  
- Finite-field orchestrator, CP-SAT/PySAT checks, & exact `Lemma 1C` gate: [`scripts/t1_n4_r19_196v_and_2401v.py`](../scripts/t1_n4_r19_196v_and_2401v.py)  
- Char-0 ($\mathbb{R}/\mathbb{C}$) analytic-gradient L-BFGS-B + border-rank audit: [`scripts/t1_char0_lbfgs_196v.py`](../scripts/t1_char0_lbfgs_196v.py)  
- Verified receipts: [`data/t1_n4_r19_results.json`](../data/t1_n4_r19_results.json) (`660.87s`, `8T`) & [`data/t1_char0_lbfgs_results.json`](../data/t1_char0_lbfgs_results.json) (`213.59s` + `46s` extra skewed sweep, `1T`)

### 3.1 Mandatory Calibrations & Self-Audit of Solver Limits

Every solver was calibrated against exact ground-truth benchmarks BEFORE live interpretation, and we **explicitly report both passes and honest solver limitations**:

| Calibration Control | Ground Truth | Finite-Field Engine (`C++17` / `CP-SAT`) | Char-0 Engine (`L-BFGS-B`, `bnd=5.0`) | Rigor Tag |
|---|---|---|---|---|
| **`G_27` (`27v`, $b=1$)** | $\mathrm{minrk}_{\mathbb{F}}(G_{27}) = 7$ over $\mathbb{F}_2,\mathbb{F}_3,\mathbb{F}_7,\mathbb{F}_{29},\mathbb{R}$ (`rank(A-I)=7`) | **CP-SAT exact:** `F_2, F_3, F_7 r=6` **INFEASIBLE** (`0.02–0.24s`); `F_2, F_3 r=7` **OPTIMAL** (`rk=7`, `0.07–0.33s`) *(Note: local Gibbs trapped at `E=10..12` coloring basin)* | `r=6`: fail (`loss=9.0`); `r=7`: trapped at `loss=6.0` (6-vertex collapse — honest limitation on `G_27`!) | `computer-assisted (exact)` (`CP-SAT` & `A-I`) |
| **`G_min` (`15v`, Step 16 `Thm 16-3A.2`)** | $\mathrm{minrk}_{\mathbb{F}_2} = 6 < 7 = \mathrm{minrk}_{\mathrm{char}\neq 2}$ | **C++17 dual-mode PASSES 8/8:** `F_2 r=6` **FOUND (`E=0`, `0.003s`)**; `F_3,F_7,F_29 r=6` fail (`E=2`); all 4 fields `r=7` **FOUND (`E=0`, `<=0.001s`)** | `r=6`: fail (`loss=1.0`, `rel=1.93`); `r=7`: **HIT (`rel=4.60e-16`, `0.003s`)** | `computer-assisted (exact)` |
| **$\overline{C_7}^{*2}$ (`49v`, $b=1$)** | $\mathrm{minrk}_{\mathbb{F}} = 5$ (all fields); $r=4$ infeasible | **C++17 dual-mode PASSES 8/8:** all 4 fields `r=4` fail (`E=22..24`); all 4 fields `r=5` **FOUND (`E=0`, `0.004–0.39s`)** | `r=4`: fail (`loss=2.92`); `r=5` clamped: `loss=2.79e-3` (box-pinned) | `computer-assisted (exact)` (`C++17`) |
| **`Lemma 1C` Unit Test (`14v` $\to$ `49v`, $r=5$, $\mathbb{F}_7$)** | Induced `14v` block $\overline{C_7}[\overline{K_2}]$ has $\mathrm{minrk} \ge 5 = \mathrm{rk}(M)$ | **PASS:** verified `rk_blk = 5`, `0/35` outside span-5 conflicts, all 35 true outside vectors satisfy linear orthogonality equations | — | `computer-assisted (exact)` |
| **Exact `47v` Core $H_{\min}^{(14/3)}[\overline{K_4}]$ (`188` clones, `r=19`)** | $\chi_4 = 19$ (`0/1` exact witness exists, Move 149) | **HiGHS MIP PASS:** exact `0/1` `r=19` witness avoiding $K_4$ (`deleted = {(3,3),(4,5)}`) used as warm start; cold Gibbs on `47v` reached `E=12` in `11.2s`; cold `196v r=20` reached `E=4` ($\mathbb{F}_{29}$) & `E=10` ($\mathbb{F}_7$) in `8.8s` | — | `computer-assisted (exact)` (MIP) / `numerical` (cold Gibbs) |
| **$H_7$-Equivariant Control (`b=1` $\overline{C_7}^{*2}$, `7` orbits)** | Known `r=7` ($\mathbb{C},\mathbb{F}_{29}$ circulant) and `r=6` ($\mathbb{F}_7$ circulant) | **HONEST CATCH:** Finite-field single-entry Gibbs (`all_id=False`) FAILED `H_7 b=1 r=7` over $\mathbb{F}_{29}$ (`best_E=19/56`) because dense Fourier couplings lack a sparse 1-entry gradient — so finite-field `H_7` Gibbs runs (`best_E=175..699`) are **explicitly discounted as uncalibrated**! | **L-BFGS-B PASSES 5/5:** `TypeA r=7` (**`1.75e-15`**, `0.008s`), `TypeC r=7` (**`1.66e-15`**, `0.034s`), AND **NEW exact char-0 `H_7` `r=6`** on ALL 3 orbits: `TypeA` **`3.16e-15`**, `TypeB` **`3.53e-15`**, `TypeC` **`5.31e-15`** (`max|U|~2.0`, `0.01–0.03s`)! | `numerical` (precision `~1e-15`, bounded norm) |

> **Self-Audit Highlight:** Catching the finite-field `H_7` single-entry Gibbs failure on its own positive control (`H_7 b=1 F_29 r=7`) prevented any false negative overclaim and motivated the char-0 complex L-BFGS-B `H_7` engine, which passed every $H_7$ control to **`~10^{-15}` in `< 0.04s`**!

### 3.2 Live Unrestricted `48v` (`192` Clones) & `49v` (`196` Clones) Attack at `r = 19` (`36.25B` Exact Updates)

Our dual-mode `O(deg + p)` C++17 engine (`50/50` Symmetric $M = U D U^\top$ covering both quadratic-form classes + General $M = U W^\top$, `K_4`-clamped WLOG to the first `16` coordinates, eliminating `640` variables for free) executed **`12` unrestricted runs totaling `24.25 BILLION` exact updates** (`36.25B` including `H_7` runs) across $\mathbb{F}_7, \mathbb{F}_{29}, \mathbb{F}_3, \mathbb{F}_2$:

| Job (`r = 19`) | Field | Verts (Clones) | Init | Restarts × Sweeps | Exact Updates | Best Directed Violations `best_E` | Runtime | Hit? |
|---|---|---:|---|---:|---:|---:|---:|---|
| `48v_warm_F7_r19` | $\mathbb{F}_7$ | 48 (192) | 47v MIP warm | `64 × 4000` | `1.04B` | `14` (`7` undir / `3,312`) | `13.9s` | No |
| `48v_warm_F29_r19` | $\mathbb{F}_{29}$ | 48 (192) | 47v MIP warm | `64 × 4000` | `1.04B` | `14` | `15.0s` | No |
| `48v_warm_F3_r19` | $\mathbb{F}_3$ | 48 (192) | 47v MIP warm | `48 × 4000` | `0.77B` | `14` | `12.4s` | No |
| **`48v_warm_F2_r19`** | **$\mathbb{F}_2$** | **48 (192)** | **47v MIP warm** | `48 × 4000` | `0.77B` | **`8` (`4` undir — halves Move 149's `14`!)** | `12.1s` | No |
| `196v_cold_F7_r19` | $\mathbb{F}_7$ | 49 (196) | Cold | `128 × 5000` | `2.65B` | `16` (`8` undir / `3,430`) | `39.5s` | No |
| `196v_warm_F7_r19` | $\mathbb{F}_7$ | 49 (196) | 47v MIP warm | `128 × 5000` | `2.65B` | `16` | `34.3s` | No |
| **`196v_cold_F29_r19`** | **$\mathbb{F}_{29}$** | **49 (196)** | **Cold** | `128 × 5000` | `2.65B` | **`14` (`7` undir / `3,430`, `99.80%` sat)** | `40.4s` | No |
| **`196v_warm_F29_r19`** | **$\mathbb{F}_{29}$** | **49 (196)** | **47v MIP warm** | `128 × 5000` | `2.65B` | **`14`** | `37.5s` | No |
| **`196v_cold_F3_r19`** | **$\mathbb{F}_3$** | **49 (196)** | **Cold** | `96 × 5000` | `1.98B` | **`14`** | `34.0s` | No |
| `196v_warm_F3_r19` | $\mathbb{F}_3$ | 49 (196) | 47v MIP warm | `96 × 5000` | `1.98B` | `16` | `30.1s` | No |
| `196v_cold_F2_r19` | $\mathbb{F}_2$ | 49 (196) | Cold | `96 × 5000` | `1.98B` | `16` | `31.9s` | No |
| `196v_warm_F2_r19` | $\mathbb{F}_2$ | 49 (196) | 47v MIP warm | `96 × 5000` | `1.98B` | `16` | `30.1s` | No |

Additionally, `6` exact `PySAT` (`CaDiCaL 1.9.5`) runs on the `28`-row `7`-orbit $H_7$-equivariant $\mathbb{F}_2$ encodings (`40,376` vars, `142,128` clauses, `300k` conflict budget across `TypeA/B/C` and cubic partitions `(3,3)`, `(4,2)`) all reached `BUDGET_REACHED` (`7.6–9.8s` each — consistent with Move 150's Tseitin-XOR CDCL wall even at `28` coupled rows).

### 3.3 Char-0 ($\mathbb{C}/\mathbb{R}$) `H_7`-Equivariant Phase Transition & Border-Rank Mirage Discovery (`numerical`)

On `196v` $\overline{C_7}^{*2}[\overline{K_4}]$ over $\mathbb{C}$ under cyclic $H_7$-equivariance (`7` coupled `28×28` Fourier channels of ranks $(d_0,\dots,d_6)$ summing to $r$), analytic-gradient L-BFGS-B (`|Re,Im| <= 5.0` vs unbounded) reveals a **razor-sharp 12-order-of-magnitude phase transition between `r = 22` and `r = 21`**:

| Configuration | Orbit Step | Rank $r$ | Channel Split $(d_0,\dots,d_6)$ | Box Bound | `loss` | `rel_res` | `max|U|` | Expanded `196×196` Verified | Verdict |
|---|---|---:|---|---:|---:|---:|---:|---|---|
| `H7_b4_TypeC_r24` | `(1,2)` | **24** | `(4,4,4,4,4,4,0)` | `5.0` | `2.32e-27` | **`5.07e-15`** | `1.24` | `rk=24`, $\sigma_{25}=7.84\times 10^{-15}$ | **EXACT HIT (`0.07s`)** |
| `H7_b4_TypeC_r23` | `(1,2)` | **23** | `(4,4,4,4,4,3,0)` | `5.0` | `3.31e-27` | **`5.19e-15`** | `1.53` | `rk=23`, $\sigma_{24}=8.56\times 10^{-15}$ | **EXACT HIT (`0.12s`)** |
| **`H7_b4_TypeC_r22`** | **`(1,2)`** | **22** | **`(4,3,3,3,3,3,3)`** | **`5.0`** | **`4.37e-27`** | **`6.47e-15`** | **`1.50`** | **`rk=22`, $\sigma_{23}=9.74\times 10^{-15}$** | **EXACT HIT (`0.21s`) — beats $4\times 6=24$!** |
| `H7_b4_TypeC_r21` | `(1,2)` | 21 | `(3,3,3,3,3,3,3)` | `5.0` | `4.27e-05` | `1.42e-03` | `5.24` | — | **12-OOM CLIFF** (border-rank mirage) |
| `H7_b4_TypeC_r21_skew` | `(1,2)` | 21 | `(4,3,3,3,3,3,2)` | `5.0` | `5.65e-05` | `8.81e-04` | `5.46` | — | **12-OOM CLIFF** (independent of $d_0$) |
| `H7_b4_TypeC_r20` | `(1,2)` | 20 | `(3,3,3,3,3,3,2)` / `(4,4,3,3,2,2,2)` | `5.0` | `3.28e-04` | `2.47e-03` | `6.81` | — | Border-rank floor |
| `H7_b4_TypeC_r19` | `(1,2)` | 19 | `(3,3,3,3,3,2,2)` & 4 skewed splits | `5.0` | `1.31e-03` | `3.92e-03` | `7.07` | — | **Box-pinned (`5√2`) border-rank floor** |
| `H7_b4_TypeC_r19_unb` | `(1,2)` | 19 | `(3,3,3,3,3,2,2)` | `None` | `5.00e-04` | `2.58e-03` | **`17.19`** | — | **Unbounded norm blowup (Step 12 border-minrk $\le 16$)** |
| `H7_b4_TypeA/B_r19` | `(1,0)/(1,1)` | 19 | `(3,3,3,3,3,2,2)` | `5.0` | `1.74e-03` | `4.50e-03` | `7.07` | — | Box-pinned border-rank floor |
| `196v_R_r19` (unr., cold & warm) | — | 19 | unrestricted `K_4`-clamped | `5.0` | `1.06e-02` | `9.23e-03` | `5.00` | — | Box-pinned (`0` hits; `r=20` also box-pinned at `6.7e-3`) |

**Key Structural Diagnostics from Part 1B-4:**
1. **Exact char-0 $H_7$-equivariant subadditivity (`numerical` to `1e-15`):** On $\overline{C_7}^{*2}$ ($b=1$), $H_7$-equivariant minrank drops from circulant `7` down to **`6`** (across all 3 orbit types, hitting `3.16e-15..5.31e-15` in `0.01–0.03s`), and on `196v` ($b=4$), it drops strictly subadditively below $4 \times 6 = 24$ down to **`22`** (`6.47e-15`, `max|U| = 1.50`, `0.21s`), before slamming into a 12-order-of-magnitude wall at `r = 21 -> 20 -> 19` (`> 19` by 3 ranks!).
2. **Step-12 Border-Rank Mirage Quantified (`proved` cause + `numerical` witness):** Because Step 12 proved $\underline{\mathrm{minrk}}_{\mathbb{C}}(\overline{C_7}^{*n}) = 2^n$, the `196v` block satisfies $\underline{\mathrm{minrk}}_{\mathbb{C}}(\overline{C_7}^{*2}[\overline{K_4}]) \le 4 \cdot 4 = 16 < 19$. Unbounded continuous solvers therefore drive `loss -> 0` artificially by sending $\|U\|, \|W\| \to \infty$ (directly observed on both `H7_b1_TypeC_r5_unb` with `max|U| = 21.26` and `H7_b4_TypeC_r19_unb` with `max|U| = 17.19`). Enforcing box bounds `|Re, Im| <= 5.0` cleanly separates true bounded-norm solutions (`1e-15`, `max|U| <= 2.25`) from border-rank mirages (`1e-3`, `max|U|` pinned at box boundary).

---

## 4. What Changes Next & Honest Scope of `H1` / `Crack 2A`

1. **What is now closed (`computer-assisted (exact)`):**
   - **ALL Step-12 $\mathbb{F}_{16}$ frequency supports (`S_21`, `S_87`, `S_365`) are completely sealed** against lifting in every characteristic $\neq 2$ (exact obstruction ideal $= (2)$ in $\mathbb{Z}[\zeta_5]$ for all three!). Zero further compute should ever be spent trying to lift Step 12's 5-atom $\mathbb{F}_{16}$ supports.
   - **Native $\mathbb{F}_7$ unipotent circulants** achieved a genuine new exact record at $n=3$ (**`rk = 13`**, `rate = 2.351335`), while Alon's $\deg \ge 2n$ bound explains why the univariate $\ell^6$ mechanism stops at $n=3$.
2. **What remains open on `H1` (`Crack 2A`):**
   - Whether $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*2}[\overline{K_4}]) \in \{19, 20\}$ (and hence whether $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*4}) = 19$) remains **open** over $\mathbb{F}_7, \mathbb{F}_{29}, \mathbb{F}_3, \mathbb{F}_2, \mathbb{Q}$: our `36.25B` Gibbs updates and char-0 L-BFGS-B $H_7$ sweep found `0` hits at `r = 19` (`best_E = 14` on `196v`, `8` on `48v` $\mathbb{F}_2$, and a 12-OOM char-0 $H_7$ cliff at `22 -> 21`), leaving `Crack 2A` **alive** — though **strictly diagnostic** (`Lemma 1D`).
   - **Next sharp move if `H1` is pursued further:** Do **not** spend more brute-force local search on `196v`! Either: (a) attack `196v` / `48v` over $\mathbb{F}_2$ and $\mathbb{F}_3$ with a **native-Gaussian-elimination XOR/linear-algebra SAT solver** (`CryptoMiniSat5` / `Bosphorus` / `F4` Gröbner on the `3`-dimensional Schur complement `S` after clamping $K_4$ to $I_{16}$ — note `rank(S) <= 3`!), OR (b) pivot `Crack 2A` from finite-$n$ falsification to **proving an all-$n$ char-$\neq 2$ lower bound** exceeding $\bar\vartheta_7 = 2.109916$ (which must break both char 2 and border-rank simultaneously!).

---

## 5. Artifact & Hygiene Inventory

- **Local scripts (`scripts/t1_*`):** [`t1_s365_kernel.cpp`](../scripts/t1_s365_kernel.cpp), [`t1_s365_z_zeta5_cert.py`](../scripts/t1_s365_z_zeta5_cert.py), [`t1_f7_unipotent_circulants.py`](../scripts/t1_f7_unipotent_circulants.py), [`t1_n4_r19_solver.cpp`](../scripts/t1_n4_r19_solver.cpp), [`t1_n4_r19_196v_and_2401v.py`](../scripts/t1_n4_r19_196v_and_2401v.py), [`t1_char0_lbfgs_196v.py`](../scripts/t1_char0_lbfgs_196v.py).
- **Local curated receipts (`data/t1_*`, all finite JSON, zero `NaN`/`Inf`):** [`t1_s365_results.json`](../data/t1_s365_results.json) (`8.4 KB`), [`t1_f7_circulants.json`](../data/t1_f7_circulants.json) (`6.2 KB`), [`t1_n4_r19_results.json`](../data/t1_n4_r19_results.json) (`29.1 KB`), [`t1_char0_lbfgs_results.json`](../data/t1_char0_lbfgs_results.json) (`15.3 KB`).
- **Remote `wick` hygiene:** `/home/callard/shannon/scratch/move152_t1/` cleaned to `276 KB` (source + JSON receipts only; **zero compiled binaries**, zero temp dirs, zero `__pycache__`; zero tracked files touched on `wick`).
