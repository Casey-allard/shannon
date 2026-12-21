# `p1_qi_w1` — Non-Signaling vs. Entanglement-Assisted vs. Classical Zero-Error Separation Norms

**Pod:** `pod1_transplant` / **Subteam:** `quantum_information`  
**Status:** `refuted` (no passing Species 2 candidate; `is_candidate: false`, `gate_passed: false`)  
**Reproduction:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Runtime: `7.73 s` (zero warnings, writes [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/quantum_information/p1_qi_w1/output.json)).

---

## 1. Exact Gap Decomposition (Classical vs. EA/Lovász vs. Non-Signaling)

For a confusability graph $G$ (and its canonical clique-hypergraph channel $N_G$):

| Graph | $\alpha(G)$ (cl. 1-shot) | $\Theta(G)$ (cl. asymp.) | $\vartheta'(G)=\vartheta(G)=\vartheta^+(G)=\tilde{\vartheta}(G)$ (EA/DSW UB) | $\alpha_{\mathrm{NS}}(G)=\bar{\chi}_f(G)=\Upsilon(N_G)$ (CLMW / Shannon feedback) | EA − cl | NS − EA |
|---|---:|---:|---:|---:|---:|---:|
| $\overline{K}_m$ ($m=2,3,4$) | $m$ | $m$ | $m$ | $m$ | $0$ | $0$ |
| $C_5$ | $2$ | $\sqrt{5}$ | `2.2360679793` | `2.500000` | `0.236068` | `0.263932` |
| $C_7$ | $3$ | $[3.258840, 3.317667]$ | `3.3176672104` | `3.500000` | `0.317667` (asymp. $\le 0.058827$) | `0.182333` |
| $\overline{C_7}$ | $2$ | $[2, 2.109916]$ | `2.1099162676` | `2.333333` | `0.109916` | `0.223417` |

- **Complement product:** $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$ vs. $\alpha_{\mathrm{NS}}(C_7)\alpha_{\mathrm{NS}}(\overline{C_7}) = 49/6 = 8.166667 > 7$.
- **Bucket 1/2/3 relation:** $\alpha_{\mathrm{NS}}(N_G)$ equals fractional packing $\bar{\chi}_f(G)$ (locked at $7/2 = 3.5$ on $C_7$, Bucket 1). Schrijver $\vartheta'$, Lovász/DSW $\tilde{\vartheta}$, and Szegedy $\vartheta^+$ all coincide on $C_5, C_7, \overline{C_7}$ (Buckets 3, 10).

---

## 2. What Is Proved

1. **Separable / PPT cuts across the strong-product bipartition $G \mid H$ collapse to $\vartheta$ (`proved (written proof)` + numerical certificate):**
   For real symmetric optimal primal Lovász matrices $X_G^*, X_H^*$, the tensor product $X_G^* \otimes X_H^* = \sum_{i,j} \lambda_i \mu_j |u_i\rangle\langle u_i| \otimes |v_j\rangle\langle v_j|$ is simultaneously feasible for $\vartheta(G \boxtimes H)$, explicitly **separable**, and **PPT** ($(X_G^* \otimes X_H^*)^{T_H} = X_G^* \otimes X_H^* \succeq 0$). Verified to `max_edge_violation <= 3.56e-16` and `explicit_separable_recon_err <= 6.48e-11` on $C_5^{\boxtimes 2}$ (`5.0`), $C_7^{\boxtimes 2}$ (`11.006916`), and $C_7 \boxtimes \overline{C_7}$ (`7.0`).
2. **Maximally correlated state negativity collapses to $\vartheta'(G)$ (`proved (written proof)` + numerical check):**
   For $\rho_X = \sum_{u,v} X_{uv}|uu\rangle\langle vv|$, $\rho_X^{T_B}$ has eigenvalues $\{X_{uu}\} \cup \{\pm |X_{uv}| : u < v\}$, so $\|\rho_X^{T_B}\|_1 = \|X\|_{\ell_1} = 1 + C_{\ell_1}(X)$. Because the optimal $X^*$ is entrywise nonnegative on $C_5, C_7, \overline{C_7}$ (`min_X_entry >= -1.37e-16`), this equals $\vartheta'(G) = \vartheta(G)$ identically (`matches_vartheta_err <= 3.55e-15`).
3. **Exact analytic lower bounds for the ternary Bell-local cone $\mathcal{LOC}_n^{(0)} = \operatorname{cone}\{s s^T : s \in \{-1,0,1\}^n\}$ (`proved (written proof)` + exact LP):**
   Mixing all-ones $\mathbf{1}_n$ with the $n$ cyclic shifts of $(1,-1,\dots,1,0,0)$ yields feasible, entrywise-nonnegative matrices in $\mathcal{LOC}_{2k+1}^{(0)}$ with value $(4k^2-2k-1)/(4k-3)$: exact `11/5` on $C_5$, `29/9` on $C_7$, and `55/13` on $C_9$ (verified to `max_edge_err <= 6.94e-18`).
4. **PSD symmetric Bell-cut norm collapses to $n$ (`proved (written proof)`):**
   For $M \succeq 0$ with $M_{uu}=M_{vv}=M_{uv}=1$ on every non-edge $uv$, $(e_u - e_v)^T M (e_u - e_v) = 0$ forces $Me_u = Me_v$. Since $\overline{G}$ is connected for $C_5, C_7, \overline{C_7}$, $M = J_n$ is uniquely feasible, so $\phi_{\mathrm{symcut},\mathrm{PSD}}(G) = n$ (`5, 7, 7`).
5. **Exact conic duality obstruction (`proved (written proof)`):**
   Any relaxation $\max\{\langle J, X\rangle : X \in \mathcal{C}_n, \operatorname{Tr} X = 1, X_E = 0\} = \min\{t : tI - A \in \mathcal{C}_n^*, A_{\overline{E}} = 1\}$ needs $\mathcal{C}_n \subsetneq \mathcal{PSD}_n$ to beat $\vartheta(C_7)$, yet needs **dual** $\otimes$-closure ($\mathcal{C}_n^* \otimes \mathcal{C}_m^* \subseteq \mathcal{C}_{nm}^*$) for submultiplicativity. Classical/Bell cones ($\mathcal{CP}, \mathcal{LOC}^{(0)}, \mathcal{LOC}^{(k)}, \mathcal{DNN}$) are **primal** $\otimes$-closed (supermultiplicative), while their duals fail $\otimes$-closure.

---

## 3. What Was Tested Numerically & Killed (All 3 Species 2 Gates)

| Functional | Closest Buckets | `C5` | `C7` | `Cbar7` | `C7 * Cbar7` | Failed Checks / Exact Kill |
|---|---|---:|---:|---:|---:|---|
| $\alpha_{\mathrm{NS}}$ (`CLMW / frac-packing`) | 1, 7, 16 | `2.500000` | `3.500000` | `2.333333` | `8.166667` | `gate3.C7_below_vartheta` (`3.5 > 3.317667`) |
| $\vartheta_{\mathrm{SEP/PPT}}$ (cut $G \mid H$) | 3, 10 | `2.236068` | `3.317667` | `2.109916` | `7.000000` | `gate3.C7_below_vartheta` (collapses to $\vartheta$) |
| $\phi_{\mathcal{LOC}^{(0)}}$ (ternary Bell-local) | 3, 10 | `11/5 = 2.2` | `29/9 = 3.222222` | `61/29 = 2.103448` | `61/9 = 6.777778` | Fails `gate1` (`C5^2=5 > 4.84`, `C7*Cbar7=7 > 61/9`), `gate2`, `soundness` (`29/9 < 3.258840`), `gate3.Cbar7`, `complement_duality`. Adding $X \ge 0$ leaves all three optima unchanged; $k=2$ alphabet on $C_5$ gives `29/13 = 2.230769 < sqrt(5)`. |
| $\phi_{\mathrm{symcut}}$ ($\pm 1$ quadratic norm) | 4, 15 | `2.0` | `3.0` | `2.0` | `6.0` | Fails `gate2`, `soundness`, `gate3.Cbar7`, `complement_duality`, AND tensor submultiplicativity (`symcut(H_2)=2` vs `symcut(H_4)=8 > 4`; optimal $C_5$ matrix $M_5$ has $q_5=10$ vs witness $q_{25}=130 > 100$). |
| $\phi_{\mathrm{symcut},\mathrm{PSD}}$ | 3, 4 | `5.0` | `7.0` | `7.0` | `49.0` | `gate3.C7_below_vartheta` (collapses to $n$). |

Also verified numerically:
- **Relative entropy of coherence** $2^{S(\Delta(X^*))-S(X^*)}$ (= $2^{E_R(\rho_{X^*})}$): `1.713797` ($C_5$), `2.433893` ($C_7$), `1.519334` ($\overline{C_7}$) — strictly below $\alpha(G)$ (killed).
- **Complement-projector entanglement (Bucket 28 check):** on $C_5^{\boxtimes 2}$ ($d=3$, $I_5$), $(I_9 - P_{I_5})/4$ is rank 4, PPT (`pt_min_eig = -8.9e-17`), and **CCNR norm `1.097537 > 1`** (confirms Pentagon UPB bound entanglement). On $C_7^{\boxtimes 2}$ (true 5D orthonormal rep of $C_7$ from $X^*(\overline{C_7})$, `max_non_edge_ip = 5.5e-10`), $(I_{25} - P_{I_{10}})/15$ has rank 15 (`tol=1e-7`), is PPT (`pt_min_eig = -8.9e-11`), and has CCNR norm `0.519270 < 1` (not detected as entangled by CCNR).

---

## 4. Bucket Attestation

- **Closest Buckets:** `1` (nonnegative/fractional packing $\alpha_{\mathrm{NS}}$), `2` (EA $O_p$), `3` (Hilbert/PSD $\vartheta$), `4`/`15` (asymmetric operator norms), `10` (non-self-dual cones & $\vartheta'$), `24` (non-self-dual cone-Bessel), `28` (Pentagon UPB).
- **Novelty vs. closure:** $\mathcal{LOC}_n^{(0)}$ and $\phi_{\mathrm{symcut}}$ genuinely break Bucket 3 (PSD/Hilbert) and avoid Bucket 2 (EA $O_p$) and Bucket 28 (Pentagon UPB), and yield exact rational separations at $d=1$ (`C5=11/5`, `C7=29/9`, `Cbar7=61/29`), **but are rigorously killed** by Species 2 Gate 1 (supermultiplicativity / failed tensor submultiplicativity), Gate 2 ($C_5 < \sqrt{5}$), Lean lower bound ($29/9 < 3.258840$), and Complement Duality.
