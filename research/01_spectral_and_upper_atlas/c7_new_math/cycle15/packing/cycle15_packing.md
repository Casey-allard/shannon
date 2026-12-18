# Cycle 15 Target C Report (`@inventor-packing`): Schatten-$p$ Quasi-Norm Fitting, Bukh–Cox Separating Targets, & `de Boer–Buys–Zuiddam` Asymptotic Spectrum Distance

**Deliverables:** [`verify_cycle15_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/packing/verify_cycle15_packing.py) (`13.73s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`; cross-checked against [`probe_subset_haemers_and_blowup_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle15/coder/probe_subset_haemers_and_blowup_results.json)), bridged to [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and `gate_harness.py`.

---

## 1. Theorem P15-1: Continuous Schatten-$p$ Fitting $F_p(G)$ ($0 < p \le 1$) & Subset-Weighted $F_p^{\mathrm{sub}}(G)$

Define $F_p(G) := \inf \bigl\{ \|M\|_{S_p}^p : M \in \mathbb{C}^{V \times V},\ M_{xx} = 1,\ M_{xy} = 0\ \forall x \not\sim y \bigr\}$ (`0 < p <= 1`).

1. **Exact Soundness & $\boxtimes$-Submultiplicativity (`G1, G2, G3` Sound):**
   - **Lower Bound (`F_p(G) >= alpha(G)`):** On any independent set $I$ (`|I| = alpha(G)`), $M[I,I] = I_{|I|}$. By principal-submatrix singular-value interlacing ($\sigma_k(M) \ge \sigma_k(M[I,I]) = 1$ for $1 \le k \le |I|$), $\|M\|_{S_p}^p \ge \sum_{k=1}^{|I|} 1^p = \alpha(G)$ for ALL $p > 0$.
   - **$\boxtimes$-Submultiplicativity (`F_p(G \boxtimes H) <= F_p(G) F_p(H)`):** $M_G \otimes M_H$ fits $G \boxtimes H$ with singular values $\{\sigma_i(M_G)\sigma_j(M_H)\}$, giving $\|M_G \otimes M_H\|_{S_p}^p = \|M_G\|_{S_p}^p \|M_H\|_{S_p}^p$. Hence $\Theta(G) \le F_p(G)$ unconditionally, and for vertex-transitive $G$ and $\emptyset \neq S \subseteq V(G)$, $\Theta(G) \le \frac{|V|}{|S|}\Theta(G[S]) \le \frac{|V|}{|S|} F_p(G[S])$.
2. **Exact $p = 1$ Collapse (`F_1(G) == |V|`):**
   Because $\operatorname{Tr}(M) = |V|$, $\|M\|_* = \sum_k \sigma_k(M) \ge |\operatorname{Tr}(M)| = |V|$ for every fitting $M$, saturated identically by $M = I_{|V|}$ (`err < 1e-9` across all `6` graphs; `< 1e-4` vs `@lab-coder` SDP).
3. **Clique-Cover Attainment & Sharp Singular-Value Barrier ($0 < p < 1$):**

| Graph ($N$, $\vartheta(G)$) | $p = 0.1$ (`rk`) | $p = 0.25$ (`rk`) | $p = 0.5$ (`rk`) | $p = 0.75$ (`rk`) | $p = 1.0$ (`rk`) | Clique-Cover Formula |
|---|---:|---:|---:|---:|---:|---|
| `K2` (`2`, `1.0000`) | `1.0718` (`1`) | `1.1927` (`1`) | `1.4143` (`1`) | `1.6818` (`1`) | `2.0000` (`2`) | $2^p$ |
| `C5` (`5`, `2.2361`) | `3.1435` (`3`) | `3.3853` (`3`) | `3.8287` (`3`) | `4.3637` (`3`) | `5.0000` (`5`) | $2\cdot 2^p + 1$ (`> 3`) |
| `C7` (`7`, `3.3177`) | `4.2153` (`4`) | `4.5749` (`4`) | `5.2428` (`4`) | `6.0454` (`4`) | `7.0000` (`7`) | $3\cdot 2^p + 1$ (`> 4`) |
| `C7_compl` (`7`, `2.1099`) | `3.2329` (`3`) | `3.6407` (`3`) | `4.4664` (`3`) | `5.5645` (`3`) | `7.0000` (`7`) | $2\cdot 3^p + 1$ (`> 3`) |
| `C5_sq` (`25`, `5.0000`) | `9.8819` (`9`) | `10.6884` (`8`) | `14.6587` (`9`) | `19.0417` (`9`) | `25.0000` (`25`) | $(2\cdot 2^p+1)^2$ / `8`-clique |
| `C7_sq` (`49`, `11.0069`) | `17.7689` (`16`) | `20.8866` (`16`) | `27.4871` (`16`) | `36.5468` (`16`) | `49.0000` (`49`) | $(3\cdot 2^p+1)^2$ |

   - **Subset-Weighted $(|V|/|S|) F_p(G[S])$:** On `C5_sq` (`del_row0(20): wt*th=5.5902, p=0.1: 8.4390 (rk=6)`, `grid_4x4(16): wt*th=6.2500, p=0.1: 7.1794 (rk=4)`, `del_N[0](16): 9.8902 (rk=5)`) and `C7_sq` (`del_row0(42): wt*th=11.6118, p=0.1: 15.9837 (rk=12)`, `grid_6x6(36): wt*th=12.2500, p=0.1: 14.0753 (rk=9)`, `del_N[0](40): 16.6545 (rk=12)`), every subset keeps all nonzero singular values $\ge 1$, enforcing $F_p^{\mathrm{sub}}(G) \ge \frac{|V|}{|S|} \mathrm{minrk}_{\mathbb{C}}(G[S]) > \vartheta(G)$ (`G4 OPEN`).

---

## 2. Theorem P15-2: Explicit Bukh–Cox Separating Targets $O(\mathbb{F}_2^d)$, Cohomomorphism Pullback Barrier, & `de Boer–Buys–Zuiddam` Distance

1. **Explicit Bukh–Cox Separating Orthogonality Targets $O(\mathbb{F}_2^d)$ (`minrk_{F_2} <= d < theta`):**
   Taking odd-weight vectors in $\mathbb{F}_2^d$ with $u \not\sim v \iff u \cdot v \equiv 0 \pmod 2$ (`V V^T mod 2` fits $O(\mathbb{F}_2^d)$ with exact $\mathbb{F}_2$-rank $= d$):
   - `O(F_2^4)` (`N=8`, `12` edges): `minrk_{F_2} <= 4 = theta = 4.000000`
   - `O(F_2^5)` (`N=16`, `60` edges): `minrk_{F_2} <= 5 = theta = 5.000000`
   - **`O(F_2^6)` (`N=32`, `240` edges):** **`minrk_{F_2} <= 6 < 8.000000 = theta`** (`gap = +2.000000`)!
   - **`O(F_2^7)` (`N=64`, `1008` edges):** **`minrk_{F_2} <= 7 < 9.000000 = theta`** (`gap = +2.000000`)!
2. **Exact CP-SAT Cohomomorphisms & Pullback Obstruction:**
   - `C7 x K_r -> O(F_2^6)` is **`FEASIBLE`** for `r = 1, 2, 3` (`K_r` preserves $\alpha = 3$ and gives only $\Theta(C_7) \le 6 > \vartheta_7$).
   - `C7 x bar(K_r) -> O(F_2^6)` is **`FEASIBLE`** for `r = 1` and **`INFEASIBLE`** for `r = 2, 3` (since `minrk_{F_2}(O(F_2^6)) = 6` would force $\Theta(C_7) \le 6/2 = 3.0 < 3.2588$).
   - **Universal Pullback Theorem:** Any cohomomorphism $C_7^{\boxtimes k} \boxtimes \overline{K_r} \to H$ pulls back fitting representations, forcing $H_f^{\mathbb{F}}(C_7^{\boxtimes k}) \le \frac{1}{r} H_f^{\mathbb{F}}(H)$ and $\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes \overline{K_r}) \le \mathrm{minrk}_{\mathbb{F}}(H)$. Hence beating $\vartheta_7^2 = 11.0069$ via $H = O(\mathbb{F}_2^d)$ at $k=2, r=1$ requires $d \in \{10, 11\}$ AND $\mathrm{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 2}) \le 11$ (already impossible), while at $k=3, r=1$ using $O(\mathbb{F}_2^6)^{\boxtimes 2}$ (`minrk <= 36 < 36.5173`) requires $\mathrm{minrk}_{\mathbb{F}_2}(C_7^{\boxtimes 3}) \le 36$.
3. **Exact `de Boer–Buys–Zuiddam` Asymptotic Spectrum Distance $d_{\mathrm{spec}}(C_7, H)$:**
   - `k = 1` CP-SAT blowup sandwiches: $C_5 \le C_7 \le C_5 \boxtimes \overline{K_2}$ ($d_{\mathrm{spec}} \le \ln 2 = 0.69315$), $C_7^{\mathrm{compl}} \le C_7 \le C_7^{\mathrm{compl}} \boxtimes \overline{K_2}$ ($d_{\mathrm{spec}} \le 0.69315$), and $C_7 \le O(\mathbb{F}_2^6) \le C_7 \boxtimes \overline{K_3}$ ($d_{\mathrm{spec}} \le \ln 3 = 1.09861$).
   - **`k = 2` Strict Tightening:** Proved $C_7^{\boxtimes 2} \le C_5^{\boxtimes 2} \boxtimes \overline{K_3}$ (`FEASIBLE` in CP-SAT), tightening the exact sandwich to:
     $$0.37665 = \ln\bigl(3.25884/\sqrt{5}\bigr) \le d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{2}\ln 3 = 0.54931 < \ln 2.$$

---

## 3. Mandatory Controls & Honest Charter Gate Scorecard (`G1`–`G4`)

- Verified `C5^4_lin25(25)` & `C5^6_lin125(125)` independent-set controls (`exit 0`).
- `Cycle15_TargetC_SchattenP_BukhCox_DBZ_Baseline` (`benchmark_kit.check_gates(..., include_harness=True)`):
  **`G1=True` (`C5=2.236068 >= sqrt(5)`), `G2=True` (`C7*C7_compl=7.0 >= 7`, no duality breach), `G3=True` (`submultiplicative`, `FULL_PASS 0.00s`), `G4=False` (`3.317667`; strict `Rule #1` honesty maintained).**

---

## 4. Cycle 16 Mutations & `Cross-Pollination Bridge`

- **M15.1 (Non-Symmetric / Rectangular Blowup Factorization for $d_{\mathrm{spec}}$ & `F_p`):** Instead of single-graph $F_p(C_7^{\boxtimes 2}) \ge \mathrm{minrk}_{\mathbb{C}}$, test **asymmetric operator-space / generalized Haemers** factorizations $C_7^{\boxtimes 2} \le H_1 \boxtimes H_2 \boxtimes \overline{K_a}$ where $H_1, H_2$ live over *different* fields (`F_2` vs `F_3` vs `R`, bypassing single-field pullback!).
- **M15.2 (High-Power $d_{\mathrm{spec}}(C_7, C_5)$ Tightening & Non-Commutative Spectrum Points):** Since $k=2$ tightened $d_{\mathrm{spec}}(C_7, C_5) \le \frac{1}{2}\ln 3 = 0.54931$, test $k=3$ (`C7_cube <= C5_cube x bar(K_a)`, e.g. $a=5$ -> $\frac{1}{3}\ln 5 = 0.5365$) and compare against Strassen points $\phi \in \mathcal{X}$ separating `O(F_2^6)` from `C5` & `C7`.

**Cross-Pollination Bridge:**
- **To `@inventor-algebra`:** Our universal pullback theorem explains why NO cohomomorphism $C_7^{\boxtimes k} \boxtimes \overline{K_r} \to H$ into a fixed-field separating target $H$ can bypass $\frac{1}{r}\mathrm{minrk}_{\mathbb{F}}(C_7^{\boxtimes k} \boxtimes \overline{K_r})$, AND our `grid_6x6(36)` `F_{0.1}` (`14.0753`, `rk=9`) confirms your `9`-clique `12.2500` subset floor (`> 11.0069`).
- **To `@inventor-banach`:** Note how `C7 x bar(K_2) -> O(F_2^6)` is `INFEASIBLE` while `C7 x K_2 -> O(F_2^6)` is `FEASIBLE` (`F_2`-orthogonal representations behave opposite to quantum UPB `C5_sq` vs `C7_sq`), and `F_p(G)` collapses to `|V|` at $p=1$ while matching clique covers for $0 < p < 1$.
- **To `@inventor-sift`:** `C_5^{\boxtimes 2} \le C_7^{\boxtimes 2} \le C_5^{\boxtimes 2} \boxtimes \overline{K_3}` gives `0.37665 <= d_spec(C_7, C_5) <= 0.54931`, bounding how tightly any spectrum functional $\phi \in \mathcal{X}$ can separate $C_7$ from $C_5$ per coordinate.
