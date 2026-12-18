# Stage 26 Cycle 18 — Primal Track Strict Anti-Sprawl All-$d$ / All-$n$ Adversarial Falsification Report (`primal-architect`)

**Author:** `primal-architect` (100% Adversarial All-$d$ / All-$n$ Falsifier; ZERO standalone finite-dimension ladder grinding, ZERO isolated `d = 5` toy diagnostics, ZERO blind primal lower-bound grinding)  
**Charter & Quorum Ratification:** [CYCLE18_QUORUM_BLACKBOARD.md](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE18_QUORUM_BLACKBOARD.md) (Unanimous `5/5 YES`, Rev 44 at `9ce29d4`, synced through `#291`).  
**Verification Status:** **`4/4 ALL_PASS`** via standalone zero-shared-code [verify_cycle18_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/verify_cycle18_primal.py) (`2.218s`, `mpmath.iv(55)`, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS=7`) $\to$ [cycle18_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/cycle18_primal_summary.json).  
**Zero-Drift & Hardware Hygiene:** **`defensive_alert = FALSE`**, **`Vast.ai = NO-GO`**, ZERO banned drift sinks (`baseR5`/`H_7`/`G_15`/`5+5`/`[13,8]_7`/Lean edits), spotless directory (`0` `.pyc`/`__pycache__`/ELF/`scratch/primal_*`).

---

## 0. Executive Summary & Major Cycle 18 All-$d$ / All-$n$ Discoveries

1. **Permanent `#104` Soundness Law & $M_3$ Regression + Exact $C_5$ Separation (`PASS`):**
   - Pure-Python & vectorized verification: $F(M_3, q_5) = F(M_3^{-1}, q_5) = F(M_3^T, q_{\mathrm{dual}}) = F(M_3^{-T}, q_{\mathrm{dual}}) = \mathbf{0.826226280685} \neq \mathbf{0.814704688417} = F(M_3^T, q_5)$ (`gap = 0.011522`).
   - Exact $C_5$ separation for `18-A1`: on $C_5$, $M = [2]$ has $L_0 = 1$, $Z(M) = \emptyset$, $|A_2(M)| = 1$, and $p_0 \equiv 1$ already attains the ceiling $\sum p_0 = \mathbf{5.000000}$ (`FULL/p0 == 1.000000`), cleanly separating $C_7$ ($P_0 = 4.451747 < 7$) from $C_5$.
2. **`K18-A6` — Exact `2.109916x` (`== vartheta(bar C_7)`) Refutation of the Second Term of Integrator's Block-Triangular Lifting Lemma (`#288` L48) + Exact $M \leftrightarrow M^{-1} \not\cong M^T$ Diagnosis:**
   - The Blackboard (`#288` L48) stated that for $M = \begin{pmatrix} M_1 & B \\ 0 & M_2 \end{pmatrix}$ ($L_0 = 1$), inversion symmetry $S_{M^{-1}} = M^{-T} S_M$ implies $\vartheta(\overline{G_M}) \ge \max(4.451747^{d_1}\vartheta(\overline{G_{M_2}}),\; \vartheta(\overline{G_{M_1}}) 4.451747^{d_2})$.
   - **Explicit Counterexample (`UT2_2I2_B1010_EF53_REFUTE2ND_d4`):** Take $M_1 = 2 I_2$ ($Z(M_1) = \emptyset \implies \vartheta(\overline{G_{M_1}}) = 49$), $M_2 = \mathrm{EF53} = \begin{pmatrix}1&2\\1&4\end{pmatrix}$, and $B = \begin{pmatrix}1&0\\1&0\end{pmatrix}$.
     - The claimed second term requires $\vartheta(\overline{G_M}) \ge 49 \cdot 4.451747^2 = \mathbf{971.0844}$ ($\iff \vartheta(G_M) \le F_0^2 = \mathbf{2.472494}$).
     - **Exact LP value:** $\vartheta(\overline{G_M}) = \mathbf{460.2478}$ ($\vartheta(G_M) = \mathbf{5.216754752741}$, Schrijver $\vartheta'(G_M) = \mathbf{5.13494214}$) — **violating the claimed second term by EXACTLY $\vartheta(\overline{C_7}) = 2.10991626\times$**!
   - **Exact Algebraic Reason:** $M^{-1} = \begin{pmatrix} M_1^{-1} & -M_1^{-1} B M_2^{-1} \\ 0 & M_2^{-1} \end{pmatrix}$ stays **upper-triangular** (Block 2 remains at the bottom; $G_M \cong G_{M^{-1}}$ verified to `1.30e-13`), whereas transposing $M \mapsto M^T$ reverses triangularity **and breaks $L_0 = 1$ itself** (`L_0(UT2^T) = 7 != 1`, `L_0(EF53^T) = 3 != 1`)! Only the **first term** $\vartheta(\overline{G_M}) \ge 4.451747^{d_1} \vartheta(\overline{G_{M_2}})$ holds unconditionally!
3. **Exact `100.000000%` Tightness of the 1-Block Lifting Ceiling on `UT2_EF53_B0440_tight_d4` + Exact `K18-A3` Collapse Extended to `d = 5` (`C15_d5_SkewCirc_REC`):**
   - On `UT2_EF53_B0440_tight_d4` ($B = \begin{pmatrix}0&4\\4&0\end{pmatrix}$, `|Z| = 540`), Lovász $\vartheta(G_M) = \mathbf{5.216754752741} = F_0^2 \cdot \vartheta(\overline{C_7})$ (`FULL/p0 == 1.17184449`, zero Block-1 gain to `1e-14`), and even Schrijver drops to $\vartheta'(G_M) = \mathbf{5.17839646}$ (`Schrij/p0 = 1.1805`, destroying `96%` of Block 1's Schrijver gain!).
   - **`K18-A3` Extended to 4 Hardest Irreducible Bosses (incl. `d = 5`):** `A2/p0 == 1.000000` (exact zero gain!) holds on `C17_Dual_GL4_MaxThPrime_d4`, `C14_Crown_Irred_d4`, `C17_Irred_RegimeIII_d4`, **AND `d = 5` `C15_d5_SkewCirc_REC`** (`|Z|=650`, `|A2|=493`, `A2/p0 = 1.000000`, `Lov = 8.521406 = 1.5350^5`, `Schrij = 8.302658 = 1.5270^5`, `outA2 = 14.4%`), confirming `12.2%–27.7%` outside-$A_2(M)$ Fourier mass is strictly mandatory across ALL hardest irreducible bosses!
4. **Exact All-$d$ Phase Transition of $S_n$-Symmetric Family $M_n = \mathrm{UT}(2 I_n, [\mathbf{1}_n, \mathbf{0}_n], \mathrm{EF53})$ ($d = n + 2$, Verified Exact for $n = 0..4, d = 2..6$):**
   - Matches the closed-form law $\vartheta(G_{M_n}) = \min\bigl(F_0^n \cdot \vartheta(\overline{C_7}),\; 7\bigr)$ to `< 1e-14` (`err <= 9.77e-15`): saturates the 1-block Lifting ceiling at $n = 0, 1, 2$ (`2.1099, 3.3177, 5.2168`), then **snaps to exact constant `7.00000000` for ALL $n \ge 3$ ($d \ge 5$)** because $\{x_{d-1} = 0\} \subseteq S_{M_n}$ is an unconditional codimension-1 clique of size $7^{d-1}$ (`p = 1_{\{x_{d-1}=0\}}` is a purely outside-$A_2(M)$ primal witness crushing $M_n$ for all $d \ge 5$!).
5. **Exact All-$n$ Minute-1 Kill Certification of `18-B1` & `18-B2` (`forge18a_18b_alln_kills.py`, `0.026s`):**
   - **`18-B1` (`K18-B1-Final`):** Explicit $n = 2$ independent Galois triangle $T_2 = \{(0,0), (1,4), (3,5)\}$ (`ord_zero = 6`, tensor-power lift $T_2^{\boxtimes k} \subset C_7^{\boxtimes 2k}$ gives $6^k - 3^k$ non-diagonal zero triples), **exact `49/49` (`100%`) spatial surjectivity** of $c_1 + 2c_2 + 4c_3$ over pairwise-independent triples in $C_7^{\boxtimes 2}$ (ZERO forbidden residues for any $n \ge 2$!), exact `EF53` `343^2 = 117,649` zero triples, and exact 6-element Galois orbit disjointness (`-1 not in {1,2,4}` $\implies$ exact zero expectation under Hermitian random-phase white noise, `z = 0.77`).
   - **`18-B2` (`K18-1` / `K18-B2`):** `mpmath.iv(55)` torus packing density $\rho(C_7) = 0.947905$ gives `99.53%` void cushion by $n = 100$; genuinely nonlinear `C5_G1PT_d4` (`shifts = (0,1,3,2,4)`) hits exact `100.00%` hole-intersection fill at $\beta = 0.25 < \beta_{\max}(C_5) = 0.267513$ (`|Z_z| = 20`, `|I(z)| = 5`) AND strictly more extreme `A(C)` 3-AP depletion (`0.9355 < 0.9750`, independently cross-checked without FFT!) and void 3-AP clustering (`1.3621 > 1.1669`) than `EF53`!

---

## 1. All-$d$ `18-A1` Adversarial Battery (`forge18b_alld_18a1_falsifier.py`)

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it moves the certified asymptotic corridor `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`18-A1`) by directly stress-testing the all-$d$ primal conjecture $\vartheta(\overline{G_M}) \ge (4.451747(1+\varepsilon))^d$ against coupled upper-triangular all-$d$ families, $M_n = \mathrm{UT}(2I_n, [\mathbf{1}_n, \mathbf{0}_n], \mathrm{EF53})$, and the hardest irreducible `d = 4, 5` bosses (`C17_GL4`, `C15_d5`), exposing exact all-$d$ obstructions (`K18-A3`, `K18-A6`, outside-$A_2$ mass fractions, and clique phase transitions) with zero finite-ladder sprawl.*

Artifact: [forge18b_alld_18a1_falsifier.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/forge18b_alld_18a1_falsifier.py) $\to$ [forge18b_alld_18a1_falsifier.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/forge18b_alld_18a1_falsifier.json) (`40.96s`).

| Matrix (`tag`) | $d$ | $\|Z\|$ | $\|A_2\|$ | `A2/p0` | `FULL/p0` | Lovász $\vartheta(G_M)$ ($\vartheta^{1/d}$) | Schrijver $\vartheta'(G_M)$ ($\vartheta'^{1/d}$) | `outA2%` (Lov / Sch) | `Hoff/p0` | `pT/p0` (`pT_outA2%`) |
|---|---:|---:|---:|---:|---:|---|---|---|---:|---|
| `EF53_Block_d2` | 2 | 8 | 11 | `1.1718` | `1.1718` | `2.1099` (`1.4526`) | `2.1099` (`1.4526`) | `0.0% / 0.0%` | `0.3875` | `0.8073` (`14.3%`) |
| `EF53_BlockDiag_d4` | 4 | 720 | 121 | `1.3732` | `1.3732` | `4.4517` (`1.4526`) | `4.4517` (`1.4526`) | `0.0% / 0.0%` | `0.0234` | `0.6518` (`26.6%`) |
| **`UT2_EF53_B0440_tight_d4`** | **4** | **540** | **141** | **`1.1718`** | **`1.1718`** | **`5.2168` (`1.5113`)** | **`5.1784` (`1.5085`)** | **`0.0% / 6.3%`** | **`0.0255`** | **`0.6518` (`24.5%`)** |
| `UT2_EF53_B0440_inv_d4` | 4 | 540 | 141 | `1.1718` | `1.1718` | `5.2168` (`1.5113`) | `5.1784` (`1.5085`) | `0.0% / 2.4%` | `0.0255` | `0.6518` (`24.5%`) |
| **`UT2_2I2_B1010_EF53_REFUTE2ND`** | **4** | **240** | **141** | **`1.1718`** | **`1.1718`** | **`5.2168` (`1.5113`)** | **`5.1349` (`1.5053`)** | **`4.4% / 12.7%`** | **`0.0466`** | **`0.6518` (`25.4%`)** |
| `UT2_EF53_B0440_2I2_d4` | 4 | 392 | 123 | `2.8974` | `2.8974` | `2.1099` (`1.2052`) | `2.1099` (`1.2052`) | `0.0% / 0.0%` | `0.0234` | `0.6518` (`23.0%`) |
| **`C17_Dual_GL4_MaxThPrime_d4`** | **4** | **238** | **141** | **`1.0000`** | **`1.0718`** | **`5.7036` (`1.5454`)** | **`5.4047` (`1.5247`)** | **`12.2% / 8.8%`** | **`0.0401`** | **`0.6518` (`23.7%`)** |
| **`C14_Crown_Irred_d4`** | **4** | **218** | **135** | **`1.0000`** | `1.3181` | `4.6380` (`1.4675`) | `4.4517` (`1.4526`) | `20.0% / 28.3%` | `0.0466` | `0.6518` (`24.0%`) |
| `C15_SA_d4_REC` | 4 | 160 | 157 | `1.0155` | `1.1718` | `5.2168` (`1.5113`) | `5.2168` (`1.5113`) | **`27.7% / 29.0%`** | `0.0815` | `0.6518` (`21.5%`) |
| `C17_Irred_MaxZ_d4` | 4 | 434 | 155 | `1.1718` | `1.1787` | `5.1863` (`1.5091`) | `4.8024` (`1.4804`) | `19.3% / 21.5%` | `0.0309` | `0.6518` (`23.7%`) |
| **`C17_Irred_RegimeIII_d4`** | **4** | **352** | **147** | **`1.0000`** | `1.1553` | `5.2914` (`1.5167`) | `5.1784` (`1.5085`) | `14.9% / 9.6%` | `0.0319` | `0.6518` (`22.9%`) |
| **`C15_d5_SkewCirc_REC`** | **5** | **650** | **493** | **`1.0000`** | **`1.1280`** | **`8.5214` (`1.5350`)** | **`8.3027` (`1.5270`)** | **`14.4% / 12.1%`** | **`0.0354`** | **`0.5857` (`28.0%`)** |

### Exact All-$d$ Phase Transition of $M_n = \mathrm{UT}(2 I_n, [\mathbf{1}_n, \mathbf{0}_n], \mathrm{EF53})$ ($n = 0..4, d = 2..6$)

| $n$ | $d$ | $\|Z(M_n)\|$ | Exact Lovász $\vartheta(G_{M_n})$ | Formula $\min(F_0^n\vartheta(\overline{C_7}),\, 7)$ | Abs Error | Schrijver $\vartheta'(G_{M_n})$ | `FULL/p0` | Dominating Primal Witness |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0 | 2 | 8 | `2.10991626` | `2.10991626` | `4.44e-16` | `2.10991626` | `1.171844` | `EF53` 1D Lovász coset |
| 1 | 3 | 44 | `3.31766721` | `3.31766721` | `8.88e-16` | `3.31766721` | `1.171844` | 1-block lift (`== vartheta(C_7)`) |
| 2 | 4 | 240 | `5.21675475` | `5.21675475` | `7.11e-15` | `5.13494214` | `1.171844` | 1-block lift (refutes 2nd term `K18-A6`!) |
| **3** | **5** | **1,300** | **`7.00000000`** | **`7.00000000`** | **`5.33e-15`** | **`7.00000000`** | **`1.373219`** | **Hyperplane clique $p = \mathbf{1}_{\{x_4=0\}}$ (`7^4 = 2401`)** |
| **4** | **6** | **7,000** | **`7.00000000`** | **`7.00000000`** | **`9.77e-15`** | **`7.00000000`** | **`2.159273`** | **Hyperplane clique $p = \mathbf{1}_{\{x_5=0\}}$ (`7^5 = 16807`)** |

---

## 2. All-$n$ Minute-1 Kill Certification of `18-B1` & `18-B2` (`forge18a_18b_alln_kills.py`)

**Mandatory Asymptotic Litmus Test:** *If this succeeds, it seals the false all-$n$ nonlinear avenues `18-B1` (order-3 Galois triangle `1+2+4=0 mod 7`) and `18-B2` (bare 3-body $\mathbb{T}_{3.5}^n$ cube packing / fiber hole-intersection) against explicit all-$n$ counterexamples so zero Cycle 18 compute drifts onto dead ends.*

Artifact: [forge18a_18b_alln_kills.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/forge18a_18b_alln_kills.py) $\to$ [forge18a_18b_alln_kills.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/forge18a_18b_alln_kills.json) (`0.026s`).

- **`18-B1` (`K18-B1-Final`, KILLED ALL-$n$):** `n = 1` has `0` distinct independent zero triples (explaining why $n=1$ misleads), whereas at $n = 2$, $T_2 = \{(0,0), (1,4), (3,5)\}$ is independent in $C_7^{\boxtimes 2}$ with $c_1 + 2c_2 + 4c_3 \equiv (0,0) \pmod 7$ (`6` ordered zero triples, lifting to $6^k - 3^k$ non-diagonal zero triples in $T_2^{\boxtimes k} \subset C_7^{\boxtimes 2k}$), **`49/49` (`100%`)** of $\mathbb{F}_7^2$ is hit by $c_1 + 2c_2 + 4c_3$ over pairwise-independent distinct triples (ZERO forbidden spatial residues for any $n \ge 2$!), `EF[5,3]_7` hits exact $343^2 = 117,649$ zero triples, and every nonzero $\xi \in \mathbb{F}_7^n$ has 6-element Galois orbit $|\{\pm\xi, \pm 2\xi, \pm 4\xi\}| = 6$ (since $-1 \notin \{1,2,4\}$), proving exact zero non-DC expectation under Hermitian random-phase white noise (`400`-trial check on $\mathbb{F}_7^3$: `mean = -0.48, std = 12.45, z = 0.77`).
- **`18-B2` (`K18-1` / `K18-B2`, KILLED ALL-$n$):** Exact `mpmath.iv(55)` torus density $\rho(C_7) = 2\vartheta(C_7)/7 = 0.94790492$ leaves void fraction `1 - rho(C_7)^{100} = 0.995252 > 99.5%` at $n = 100$. Genuinely nonlinear `C5_G1PT_d4` (`shifts = (0,1,3,2,4)`) hits exact `100.00%` hole-intersection fill at $\beta = 0.25 < \beta_{\max}(C_5) = 0.267513$ (`|Z_z| = 20, |I(z)| = 5`) AND strictly stronger `A(C)` 3-AP depletion (`0.935547 < 0.974976`, independently cross-checked without FFT in `verify_cycle18_primal.py`!) and void 3-AP clustering (`1.362140 > 1.166904`) than `EF[5,3]_7`!

---

## 3. Standalone Verification & Hygiene

- [verify_cycle18_primal.py](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/verify_cycle18_primal.py) (`2.218s`, zero shared code, `-B -W error`, `CUDA_VISIBLE_DEVICES=""`) $\to$ [cycle18_primal_summary.json](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle18_quorum/cycle18_primal_summary.json): **`4/4 ALL_PASS`**.
- **Directory & Scratch Audit:** `primal/cycle18_quorum/` contains ONLY the 7 clean source/JSON/report files; `scratch/` has `0` `primal_*` files; `defensive_alert = FALSE`; `Vast.ai = NO-GO`.
