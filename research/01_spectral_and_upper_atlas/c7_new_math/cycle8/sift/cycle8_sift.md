# Cycle 8 Report — `@inventor-sift` (Frontier D: Cohomomorphic Embeddings & Extensive $\Lambda$-Compounding)

**Deliverables:**
- Report: [cycle8_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/sift/cycle8_sift.md)
- Standalone verifier: [verify_cycle8_sift.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/sift/verify_cycle8_sift.py) (`4.85s`, `1` thread, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Verified JSON ledger: [cycle8_sift_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/sift/cycle8_sift_results.json)
- Cross-checked against `@lab-coder` probes: [probe_minrk_c7sq_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json) & [probe_qbar_decay_and_vrana_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_qbar_decay_and_vrana_results.json) (`#517`).

---

## Executive Summary

Frontier D investigated **(1) cohomomorphic embeddings $C_7^{\boxtimes k} \le_{\mathrm{cohom}} H[\overline{K_b}]$ ($k=1,2$)** into Haemers-gap target graphs $H$ (`Schlafli_int`, `Clebsch5`, `T_m`/`KG(m,2)`, `Paley`, and odd-weight binary orthogonality $\Omega_{\mathrm{odd}}(r, \mathbb{F}_2)$), and **(2) whether $\Lambda$-weighted `e_lam_P / |I|` (`Thm S7.3`) can compound extensively on non-product $C_7^n$ despite the `R_k -> th7` smearing barrier (`Rule #1`)**.

1. **CLOSED for $k=1$ & $b$-Blowups (`Thm S8.1`):** Any cohomomorphism $G \le_{\mathrm{cohom}} H[\overline{K_b}]$ pulls back $M \otimes I_b$ into $G$, forcing $\operatorname{minrk}_{\mathbb{F}}(G) \le \operatorname{minrk}_{\mathbb{F}}(H[\overline{K_b}]) \le b \cdot \operatorname{minrk}_{\mathbb{F}}(H)$ and $\vartheta(G) \le b \cdot \vartheta(H)$, plus the blowup floor $b \cdot \operatorname{minrk}_{\mathbb{F}}(H) \ge \alpha(G) \cdot \operatorname{minrk}_{\mathbb{F}}(H)/\alpha(H)$. Because $\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$ over **every** field $\mathbb{F}$, **$k=1$ is unconditionally closed**. Canonical SRG/Kneser/Paley targets also fail at $k=2$: `Schlafli_int(27,10,1,5)` (`\vartheta=9, \alpha=6, \operatorname{minrk}=7`) has ratio `7/6 = 1.1667` ($b=1$ fails $\alpha=6 < 10$; $b \ge 2$ gives $\ge 14 > 11.0069$; and $\frac{7}{6}\alpha(C_7^k) > \vartheta_7^k$ across all $k=1..5$), while `Clebsch5` has `6/5 = 1.2000` and `KG(m,2)` has $\alpha = \vartheta = m-1$ (zero gap).
2. **Exact Lower Bounds on $C_7^{\boxtimes 2}$ & Orthogonal Targets (`Thm S8.2`):**
   - Starting from `C7_sq(10)`, field-independent zero-propagation contradicts at vertex `(1, 2)`, **proving unconditionally $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$ over EVERY field $\mathbb{F}$**.
   - Identifying $\Omega_{\mathrm{odd}}(r, \mathbb{F}_2)$ ($V = 2^{r-1}$, $\operatorname{minrk}_{\mathbb{F}_2}/\alpha = 1.0000$, Hoffman $\ge 32.0 / 32.9697$ at $r=10,11$) as the sharp ratio-1 target, WLOG basis canonicalization ($\tilde{R}[I_{10}] = \tilde{C}[I_{10}] = [I_{10} \mid 0]$) plus exact AC-3 backtracking proves **in 55 nodes (`0` assumptions)** that **even NON-SYMMETRIC $\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \ge 12$**, and proves **$\operatorname{minrk}_{\mathbb{F}_p}^{\mathrm{sym}}(C_7^{\boxtimes 2}) \ge 12$** across **all** $p \in \{2, 3, 5, 7\}$ and both Witt classes (`1..37` nodes). Combined with `@lab-coder`'s $\mathbb{R}/\mathbb{C}$ ALS/DR (`exact_rank = 15`, `r <= 14` failing at `max_err >= 0.6938`), no rank-$\le 11$ cohomomorphism exists in any tested geometry.
3. **Smearing–$G_1$ Dilemma for Extensive $\Lambda$-Compounding (`Thm S8.3` & `Rule #1`):**
   - Globally (`s=0`), `e_lam_P / |I|` captures `77%–93%` of `Lam_gap / |I| = 1 - |I|/\vartheta_7^n` (`0.7814` on `C7_p5`), vanishing to `0.00000` on `C5_sq, C5_p4` (`G1`).
   - Trying to compound across stages $s = 1 \dots n-1$ hits an **exact dichotomy**: **projected marginals** preserve `G1` (`0.0` on `C5_p4`) yet decay exponentially (`C7_p5` `marg_e_lam_P`: `0.06793 -> 0.00194 -> 0.00009 -> 1.29e-6 -> 2.53e-8`, mirroring `Lam_k/Q_k`: `0.08693 -> 0.01642 -> 0.00327 -> 0.00095 -> 0.00031`) because `C7_p5` puts `wh[4]+wh[5] = 0.070066` at high Hamming weight; conversely, **uncoupled conditional slices** preserve non-zero values yet **violate `G1`** on `C5_sq` (`0.02211`) and `C5_p4` (`0.39005, 0.12857, 0.02211`).
   - Exact Boolean conditional entropy $\exp(H(X_k \mid X_{<k}))$ (`[6.995, 6.979, 6.537, 1.128, 1.019]` on `C7_p5`) explains both regimes simultaneously and confirms `G4` remains OPEN (`Rule #1`).

---

## 1. Theorem S8.1 — Universal Cohomomorphic Pullback & Haemers-Gap Target Audit

### 1.1 Exact Pullback Theorem (`G <=_{cohom} H[\overline{K_b}]`)
Let $\phi: V(G) \to V(H) \times [b]$ be a cohomomorphism ($x \neq y, xy \notin E(G) \implies \phi(x) \neq \phi(y)$ and $\phi(x)\phi(y) \notin E(H[\overline{K_b}])$). For **any** field $\mathbb{F}$ and **any** rank-$r$ matrix $M$ fitting $H$, the Kronecker blowup $\tilde{M} := M \otimes I_b$ fits $H[\overline{K_b}]$ with $\operatorname{rank}_{\mathbb{F}}(\tilde{M}) = b r$, and its pullback $M'_{xy} := \tilde{M}_{\phi(x),\phi(y)}$ fits $G$ with $\operatorname{rank}_{\mathbb{F}}(M') \le b r$. Consequently:
$$
\operatorname{minrk}_{\mathbb{F}}(G) \le \operatorname{minrk}_{\mathbb{F}}(H[\overline{K_b}]) \le b \cdot \operatorname{minrk}_{\mathbb{F}}(H),
\qquad
\vartheta(G) \le b \cdot \vartheta(H),
\qquad
b \cdot \operatorname{minrk}_{\mathbb{F}}(H) \ge \alpha(G) \cdot \frac{\operatorname{minrk}_{\mathbb{F}}(H)}{\alpha(H)}.
$$

**Immediate $k=1$ Closure:** Because $\operatorname{minrk}_{\mathbb{F}}(C_7) = 4$ over all fields $\mathbb{F}$ (`Thm B7.1`), **no** graph $H$ and **no** blowup $b \ge 1$ with $C_7 \le_{\mathrm{cohom}} H[\overline{K_b}]$ can yield $b \cdot \operatorname{minrk}_{\mathbb{F}}(H) < 4$ (let alone $< \vartheta_7 = 3.317667$).

### 1.2 Canonical Structured Target Audit

| Target $H$ | $\|V\|$ | $\alpha(H)$ | $\vartheta(H)$ | $\operatorname{minrk}$ UB ($\mathbb{R} / \mathbb{F}_p$) | $\operatorname{minrk}/\alpha$ | $C_7^{\boxtimes 2} \le_{\mathrm{cohom}} H[\overline{K_b}]$ Status |
|---|---:|---:|---:|---:|---:|---|
| `Schlafli_int(27,10,1,5)` | 27 | 6 | `9.0000` | `7` ($\mathbb{R}, \mathbb{F}_{2,3,5,7}$) | `1.1667` | $b=1$: $\alpha=6 < 10$; $b \ge 2$: $\ge 14 > 11.0069$ |
| `Clebsch5(16,5,0,2)` | 16 | 5 | `6.0000` | `6` ($\mathbb{R}, \mathbb{F}_{2,3,5,7}$) | `1.2000` | $b=1$: $\alpha=5 < 10$; $b \ge 2$: $\ge 12 > 11.0069$ |
| `T_m = L(K_m)` ($m=5..9$) | 10..36 | `2..4` | `2.5..4.5` | `R_eig = m` | $\ge 2.00$ | No Haemers gap ($\operatorname{minrk} > \vartheta$) |
| `KG(m,2)` ($m=5..9$) | 10..36 | `4..8` | `4.0..8.0` | $\ge \alpha = \vartheta$ | `1.0000` | Zero Haemers gap ($\alpha = \vartheta = m-1$) |
| `Paley(q)` ($q=5,13,17,29$) | `q` | $<\sqrt{q}$ | $\sqrt{q}$ | — | — | Need $q \ge 122$ for $\vartheta \ge 11.0069$ |
| `Omega_odd(10, F2)` | 512 | `10` | $\ge 32.0000$ | `<= 10` ($\mathbb{F}_2$) | `1.0000` | Ideal ratio `1.0000` (`alpha=10, Hoff=32.0`) |
| `Omega_odd(11, F2)` | 1024 | `11` | $\ge 32.9697$ | `<= 11` ($\mathbb{F}_2$) | `1.0000` | Ideal ratio `1.0000` (`alpha=11, Hoff=32.97`) |

For `Schlafli_int`, the blowup efficiency floor $\frac{7}{6}\alpha(C_7^k)$ exceeds $\vartheta_7^k$ for all $k=1..5$: `(3.50 > 3.318)`, `(11.67 > 11.007)`, `(38.50 > 36.517)`, `(126.00 > 121.152)`, `(428.17 > 401.943)`.

---

## 2. Theorem S8.2 — Field-Universal $C_7^{\boxtimes 2}$ Lower Bound (`>= 11`) & Exact AC-3 Refutations (`>= 12`)

### 2.1 Field-Universal Zero-Propagation (`minrk_F(C7^2) >= 11`)
Anchor on `C7_sq(10)` ($I_{10}$, so $M[I_{10}, I_{10}] = I_{10}$). Under **any** field $\mathbb{F}$, any rank-10 matrix $M = R C^\top$ has $r_u$ and $c_u$ supported inside $N(u) \cap I_{10}$ (cardinality `1` on 5 vertices, `2` on 27 vertices, `3` on 7 vertices). Iterating forced singletons ($|S_r(u) \cap S_c(u)| = 1 \implies M_{uu}=1$ forces that coordinate nonzero, zeroing all non-neighbors) reaches $S_r(u) \cap S_c(u) = \emptyset$ at vertex `(1, 2)`, **proving $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$ over EVERY field $\mathbb{F}$**.

### 2.2 WLOG Canonicalization & Exhaustive `r <= 11` Refutations
For **any** rank-11 factorization $M = R C^\top$ over **any** field $\mathbb{F}$, $A := R[I_{10}]$ and $B := C[I_{10}]$ ($10 \times 11$) satisfy $A B^\top = I_{10}$. Completing $A$ with one independent row $w^\top$ to $P_0 = \binom{A}{w^\top}$ and setting $P := \begin{pmatrix} I_{10} & 0 \\ -w^\top B^\top & 1 \end{pmatrix} P_0$ yields $\tilde{R} = R P^{-1}$, $\tilde{C} = C P^\top$ with $\tilde{R}[I_{10}] = \tilde{C}[I_{10}] = [I_{10} \mid 0]$ **without loss of generality**. Likewise, any symmetric rank-11 matrix over $\mathbb{F}_p$ puts $U[I_{10}] = [I_{10} \mid 0]$ with bilinear form $\operatorname{diag}(1,\dots,1,s_{10})$ across the two Witt square-classes $s_{10} \in \{1, g\}$.

Exact AC-3 + backtracking over these complete canonical domains yields:

| Case Tested ($r \le 11$ on $C_7^{\boxtimes 2}$) | Symmetry Assumption | Field / Witt Class | Feasible? | Exact Search Nodes | Unconditional Bound |
|---|---|---|---:|---:|---|
| Field-universal support | Non-symmetric | All $\mathbb{F}$ (`r <= 10`) | `False` | `1` pass (`(1, 2)`) | $\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 11$ |
| **`B(11, F_2)` (non-symmetric)** | **NONE (arbitrary $R, C$)** | $\mathbb{F}_2$ | **`False`** | **`55`** | **$\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \ge 12$** |
| $\Omega_{\mathrm{odd}}(11, \mathbb{F}_2)$ | Symmetric | $\mathbb{F}_2$ ($s_{10}=1$) | `False` | `19` | $\operatorname{minrk}_{\mathbb{F}_2}^{\mathrm{sym}}(C_7^{\boxtimes 2}) \ge 12$ |
| $\Omega_1(11, \mathbb{F}_3)$ | Symmetric | $\mathbb{F}_3$ ($s_{10}=1 / 2$) | `False` | `19` / `1` | $\operatorname{minrk}_{\mathbb{F}_3}^{\mathrm{sym}}(C_7^{\boxtimes 2}) \ge 12$ |
| $\Omega_1(11, \mathbb{F}_5)$ | Symmetric | $\mathbb{F}_5$ ($s_{10}=1 / 2$) | `False` | `19` / `7` | $\operatorname{minrk}_{\mathbb{F}_5}^{\mathrm{sym}}(C_7^{\boxtimes 2}) \ge 12$ |
| $\Omega_1(11, \mathbb{F}_7)$ | Symmetric | $\mathbb{F}_7$ ($s_{10}=1 / 3$) | `False` | `37` / `1` | $\operatorname{minrk}_{\mathbb{F}_7}^{\mathrm{sym}}(C_7^{\boxtimes 2}) \ge 12$ |

Cross-check with `@lab-coder`'s [probe_minrk_c7sq_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle8/coder/probe_minrk_c7sq_results.json) (`alert_le_11 = False`): over $\mathbb{R}/\mathbb{C}$, `C5_sq` hits `exact_rank = 8` (`r<=7` fails `>= 0.6194`) and `C7_sq` hits `exact_rank = 15` (`r=10..14` fail `>= 0.6938`).

---

## 3. Theorem S8.3 — Extensive $\Lambda$-Compounding vs Smearing & `G1` Dichotomy

Using `e_lam_P_of_weights` (`e_lam_P / |I|`) and `Lam_gap / |I| = 1 - |I|/\vartheta_m^n` alongside exact Boolean conditional branching factors $\exp(H(X_k \mid X_{<k}))$ (`\prod_k \exp(H_k) = |I|`):

| Set | $N$ | `e_lam_P / N` | `Lam_gap / N` | `e_lam_P / Lam_gap` | `marg_e_lam_P` ($r=1 \dots n$) | `slice_e_lam_P` ($r=1 \dots n$) | $\exp(H(X_k \mid X_{<k}))$ |
|---|---:|---:|---:|---:|---|---|---|
| `C5_sq` | 5 | `0.00000` | `0.00000` | `0.0000` | `0.0, 0.0` | **`0.02211`**, `0.0` | `[5.000, 1.000]` |
| `C5_p4` | 25 | `0.00000` | `0.00000` | `0.0000` | `0.0, 0.0, 0.0, 0.0` | **`0.02211, 0.12857, 0.39005`**, `0.0` | `[5.000, 1.000, 5.000, 1.000]` |
| `C7_sq` | 10 | `0.08533` | `0.09148` | `0.9328` | `0.00069, 0.08533` | `0.03114, 0.08533` | `[6.598, 1.516]` |
| `C7_cube` | 33 | `0.07655` | `0.09632` | `0.7948` | `8e-6, 0.00802, 0.07655` | `0.02264, 0.13017, 0.07655` | `[6.924, 3.552, 1.342]` |
| `C7_p4` | 108 | `0.08356` | `0.10856` | `0.7697` | `5e-8, 8e-5, 0.00425, 0.08356` | `0.01396, 0.11602, 0.20794, 0.08356` | `[6.996, 6.863, 2.164, 1.039]` |
| `C7_p5` | 367 | `0.06793` | `0.08693` | `0.7814` | `3e-8, 1e-6, 9e-5, 0.00194, 0.06793` | `0.01088, 0.10055, 0.21612, 0.26968, 0.06793` | `[6.995, 6.979, 6.537, 1.128, 1.019]` |
| `C7_sq^2` | 100 | `0.16157` | `0.17459` | `0.9254` | `5e-4, 0.02159, 0.02230, 0.16157` | `0.03114, 0.14866, 0.36191, 0.16157` | `[6.598, 1.516, 6.598, 1.516]` |
| `C7_cube*C7` | 99 | `0.16219` | `0.18285` | `0.8870` | `0.01547, 0.01040, 0.02899, 0.16219` | `0.03794, 0.18560, 0.27033, 0.16219` | `[6.924, 3.552, 1.342, 3.000]` |
| `C7_sq*C7_cube` | 330 | `0.16707` | `0.17899` | `0.9334` | `2e-4, 0.00818, 0.01173, 0.02152, 0.16707` | `0.02604, 0.14924, 0.33199, 0.44216, 0.16707` | `[6.598, 1.516, 6.924, 3.552, 1.342]` |

### Key Structural Diagnosis (`Rule #1` + Cycle 8 Smearing Rule)
1. **Why Marginals Smear Exponentially:** On `C7_p5(367)`, the first three coordinates branch nearly maximally (`6.995, 6.979, 6.537`), and the Lovász-dual spectrum concentrates at high Hamming weight `wh[4]+wh[5] = 0.070066` out of `0.086934` (`wh[1] = 0.001403`). Marginals onto $r < n$ coordinates truncate Fourier support to $\mathrm{wt}(\xi) \le r$, collapsing `marg_e_lam_P` from `0.06793` ($r=5$) down to `0.00194 -> 0.00009 -> 1.29e-6 -> 2.53e-8` (matching `Lam_k/Q_k = [0.086934, 0.016420, 0.003273, 0.000948, 0.000307, 0.0]` and `R_k = [3.0798, 3.2739, 3.3099, 3.3155, 3.3166]` in `probe_qbar_decay_and_vrana_results.json`).
2. **Why Uncoupled Slices Break `G1`:** Conditioning on fixed coordinates keeps high-weight aliasing intact, **but** individual slices of `C5_sq` and `C5_p4` have size `< th5^{rem}` (`1 < sqrt(5)`, `5 < 5^{3/2}`), causing false positives `slice_e_lam_P = 0.02211` on `C5_sq` and `[0.02211, 0.12857, 0.39005]` on `C5_p4`.
3. **Why Global `e_lam_P / |I|` Hits `Rule #1`:** Globally ($s=0$), `e_lam_P` captures `77%–93%` of `Lam_gap = |I|(1 - |I|/\vartheta_7^n)`. Thus on products (`C7_sq^2`, `C7_sq*C7_cube`), `e_lam_P / |I|` doubles (`0.16157..0.16707`) *solely* because `|I|/\vartheta_7^n` shrinks (`Lam_gap/|I| = 0.1746..0.1829`), while on primitive non-product `C7_sq..C7_p5`, `e_lam_P / |I|` remains `O(1)` (`0.06793..0.08533`). Per `Rule #1`, `e_lam_P / |I| >= c_0` can only force a constant prefactor `(1 - c_0)\vartheta_7^n`, never an exponential base drop.

---

## 4. Honest Gates `G1`–`G4` Scorecard & Remaining Gap

| Gate | Requirement | Cohomomorphic (`Thm S8.1–S8.2`) | Extensive $\Lambda$-Compounding (`Thm S8.3`) |
|---|---|---|---|
| `G1` ($C_5$-Sound) | Vanishes on $C_5^2(5), C_5^4(25)$ | N/A (target-graph upper bound) | **PASS globally (`0.00000`)**, **FAIL** uncoupled slices (`0.39005` on `C5_p4`) |
| `G2` (Complementary Lock) | $\ge 2.109916$ & nonlinear-valid | Valid for all sets (`k=1` closed) | **PASS** (nonlinear-exact on all $I$; fallback `G2_lock=True`) |
| `G3` (Submultiplicativity) | Survives $C_7^{\boxtimes 2m}$ as $n\to\infty$ | `k=2` `F2` closed (`>=12`), `Fp` sym closed (`>=12`) | **PASS globally** (`C7_sq^2`: `0.16157`); **FAILS** marginals (smear) |
| `G4` (Beats Lovász) | $\tilde{\vartheta}_7 < 3.3176672074$ | **OPEN / CLOSED at tested `H, F_2, F_p^sym`** | **OPEN** (`Rule #1` constant-factor cap; `C7 = 3.3176672074246665`) |
| Harness Verdict | `gate_harness.py` | — | `FULL_PASS` on Lovász fallback (`G4_beats_lovasz=False`) |

---

## 5. Concrete Mutations & Cross-Pollination Bridges

1. **Frontier A Bridge (`@inventor-algebra`):** Our `Thm S8.2` WLOG canonicalization $\tilde{R}[I_{10}] = \tilde{C}[I_{10}] = [I_{10} \mid 0]$ and exact `55`-node proof of $\operatorname{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \ge 12$ immediately narrows the remaining rank-11 search space for `C7_sq` to **non-symmetric** factorizations over odd primes $\mathbb{F}_p$ ($p \ge 3$) and $\mathbb{R}/\mathbb{C}$ (where `probe_minrk_c7sq_results.json` already sees `rank >= 15` numerically).
2. **Frontier B & C Bridge (`@inventor-banach` & `@inventor-packing`):** `Thm S8.3` proves that any successful extensive potential $\Psi(I)$ escaping **both** `R_k -> th7` marginal smearing (`0.06793 -> 2.53e-8` on `C7_p5`) **and** uncoupled-slice `G1` failure (`0.39005` on `C5_p4`) **must** couple neighboring coordinate slices across the $m$-cycle (as `VP(G)` / Vrana convex-corner $H_{\mathrm{TH}} - H_{\mathrm{VP}}$ functionals do on `C5_sq` vs `C7_sq`, `probe_qbar_decay_and_vrana_results.json`) rather than projecting marginals onto $r < n$ coordinates or isolating single-slice indicators.
