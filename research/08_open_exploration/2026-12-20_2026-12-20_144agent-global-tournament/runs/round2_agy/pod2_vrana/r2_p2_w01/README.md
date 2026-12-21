# `r2_p2_w01` — Minimal Frustum $P_{\overline{C_7}}(r_0)$ Extremal Dual-Corner Search

**Pod:** `pod2_vrana` | **Status:** `numerical` (`is_candidate: false`, `gate_passed: false`)  
**Closest obstruction buckets:** `3, 10, 16, 37` (New Exclusions 1–3 honored; `p2_w11` retired)  
**Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json), [README.md](README.md)

## Executive Result

Programmatic search across Bucket 37's minimal frustum
$$P_{\overline{C_7}}(r_0) = \operatorname{QSTAB}(C_7) \cap \Big\{b \in \mathbb{R}_+^7 : \sum_{i=0}^6 b_i \le \frac{1}{r_0}\Big\}, \qquad s = \frac{1}{r_0} \in [\Theta_{\mathrm{LB}}, \vartheta(C_7)) = [3.258840066218353,\, 3.317667207394096),$$
enforcing `C_7 x Cbar_7`, `Cbar_7 x Cbar_7`, `C_7 x C_7`, Gate v8 (19 graph keys + co-homomorphisms + dualities), `Cbar_7 ⊔ K_1`, and `Paley(17)` found **no global non-$\mathrm{TH}$ valid dual corner** (`is_candidate: false`).

All **27** certified `CLARABEL` SDP solves passed Gate v8 tolerances:
- `status`: `optimal` (27/27)
- worst `min_dual_eig`: `-2.196e-10` (threshold `>= -1e-9`)
- worst `max_eq_residual`: `1.365e-13` (threshold `<= 1e-8`)
- worst `duality_gap`: `1.831e-10` (threshold `<= 1e-7`)
- max `|CLARABEL - SCS|`: `5.787e-10`

---

## Proved / Computer-Assisted (Exact Arithmetic)

1. **Exact frustum geometry & anti-blocking polarity (`fractions.Fraction` at $s \in \{3, 23/7, 33/10, 7/2\}$):**
   - All 7 base vertices $u_k = \mathbf{1}_{I_k}$ and 7 top vertices $v_k(s) = (s-3)\mathbf{1}_7 + (7-2s)\mathbf{1}_{I_k}$ satisfy $\operatorname{QSTAB}(C_7)$ and $\sum b_i \le s$ (tight on all $v_k(s)$).
   - $P_{\overline{C_7}}(r_0)^\circ = K(r_0) = \operatorname{conv}(\{r_0 \mathbf{1}_7\} \cup \operatorname{CLIQUE}(C_7))^\downarrow$ with exact `max_dot = 1`.
2. **Exact self-product theorem on $\overline{C_7} \boxtimes \overline{C_7}$:**
   - Bron–Kerbosch finds all **1,715** maximal independent sets of $\overline{C_7}^{\boxtimes 2}$ (all size `4`: `49` $2\times 2$ squares + `1,666` non-squares across 9 shape classes).
   - Exact `Fraction` check over all vertex pairs of $\operatorname{QSTAB}(C_7)$ and all 1,715 maximal IS gives **`max_dot = 1` identically**:
     $$\operatorname{QSTAB}(C_7) \otimes \operatorname{QSTAB}(C_7) \subseteq \operatorname{STAB}(\overline{C_7} \boxtimes \overline{C_7})^\circ.$$
   - Corollary: $\overline{C_7}^{\boxtimes 2}$ imposes **zero** additional cuts on $P_{\overline{C_7}}(r_0)$ for any $r_0 \in [2/7, 1/3]$.
3. **Exact `C_7 x Cbar_7` off-diagonal 3-edge decomposition & $K(r_0) \otimes P_{\overline{C_7}}(r_0)$ closure:**
   - Across all **980** realizations of all **8** maximal `m`-orbits, every one of the 7 off-diagonal maximal `m`-orbits decomposes as an exact nonnegative sum of 3 edges of $C_7$ (e.g. `[0,0,0,0,0,3,3] = 3*(5,6)`, `[0,1,1,0,1,2,1] = (1,2)+(4,5)+(5,6)`), forcing $b^T m \le 3$ for all $b \in \operatorname{QSTAB}(C_7)$.
   - Exact `Fraction` check at $s = 23/7$ and $s = 33/10$ gives `max_dot = 1`.
   - Since the diagonal $\Delta$ enforces $a^T v_k(s) \le 1$ and $a^T u_k \le 1$, **$A_{\max}(P_{\overline{C_7}}(r_0)) = K(r_0)$** identically (500 random LP directions: max gap `1.554e-15`).
4. **`Paley(17)` exact structure & co-homomorphisms:**
   - Self-complementary via $x \mapsto 3x \pmod{17}$ ($\alpha = 3$, $\vartheta = \sqrt{17} = 4.123105626$).
   - Contains induced 6-vertex `C_5 + pendant`: $C_5 = [0,1,10,6,4]$, pendant `7` attached to `6`, giving a verified **0-conflict 7-element IS** `{(0,6),(2,6),(0,0),(2,1),(4,10),(4,4),(4,7)}` in $C_7 \boxtimes \mathrm{Paley}(17)$.
   - Verified co-homomorphism witnesses: $\overline{C_7} \le \mathrm{Paley}(17)$ (`[0,1,0,1,0,1,2]`), $C_5 \le \mathrm{Paley}(17)$ (`[0,1,0,1,2]`), $\overline{C_9} \le \mathrm{Paley}(17)$ (`[0,1,0,1,0,1,0,1,2]`); exact backtracking shows $C_7 \not\le \mathrm{Paley}(17)$.
5. **`a_sum` self-product cutoff witness on $C_7^{\boxtimes 2}$:**
   - Explicit 0-conflict 10-set `[(0,2),(1,0),(1,5),(2,3),(3,0),(4,3),(4,5),(5,1),(6,4),(6,6)]` violates $a_{\text{sum}} \otimes R^4 a_{\text{sum}} \le 1$ at `1.02190505 > 1` ($a_{\text{sum}} = [0.703993, 0.148004, \dots, 0.703993]$ from $A_{\max}$ at $\lambda = 0$).

---

## Numerical Findings (`CLARABEL`, certified receipts)

| Measurement | Exact Value | Note |
|---|---:|---|
| $\vartheta(\overline{C_7}, v_0(s))$ at $s = 3.0$ | `1.0000000000` | On $\operatorname{STAB}(C_7) \subseteq \mathrm{TH}(C_7)$ |
| $\vartheta(\overline{C_7}, v_0(s))$ at $s = \Theta_{\mathrm{LB}}$ | **`1.0205853491`** | Exits $\mathrm{TH}(C_7)$ (`SCS` diff `3.42e-10`) |
| $\vartheta(\overline{C_7}, v_0(s))$ at $s = 23/7$ | `1.0231153908` | Outside $\mathrm{TH}(C_7)$ |
| $\vartheta(\overline{C_7}, v_0(s))$ at $s = 3.30$ | `1.0245143617` | Outside $\mathrm{TH}(C_7)$ |
| $\vartheta(\overline{C_7}, v_0(s))$ at $s = \vartheta(C_7)$ | **`1.0263051682`** | Outside $\mathrm{TH}(C_7)$ (`SCS` diff `5.79e-10`) |
| $\lambda_{\mathrm{TH}}$ along $(1-\lambda)\frac{s}{7}\mathbf{1}+\lambda v_0(s)$ | `0.56534550` (`LB`), `0.41910723` (`23/7`), `0.30612972` (`3.30`) | Exit point from $\mathrm{TH}(C_7)$ |
| Top-face Dirichlet(80) scan at $\Theta_{\mathrm{LB}}$ | max `1.00301697`, `63/80` in $\mathrm{TH}(C_7)$ | All vertices $v_k$ lie strictly outside $\mathrm{TH}(C_7)$ |
| $a_{\text{sum}}$ ray $t_{\max}$ for $C_7^{\boxtimes 2}$ | `0.79191241` | Gives `max v_k dot = 1.030338 > 1`, compatible $\lambda_b = 0$ |
| $B_{\mathrm{TH}}(\Theta_{\mathrm{LB}})$ extremal `max b_0` | **`0.69462887`** | vs $v_0[0] = 0.741160$ (`min_eig = -5.25e-11`) |
| $B_{\mathrm{TH}}(\Theta_{\mathrm{LB}})$ extremal `max b . I_0` | **`1.92380531`** | `min_eig = -1.48e-10` |
| $A_{\mathrm{TH}}$ on all 5 max `C_7^2` `m`-orbits | max **`3.08387236`** | `[1,1,2,1,2,1,2]`, all 5 $\le \Theta_{\mathrm{LB}}$ |
| $\overline{C_7} \sqcup K_1$ $\vartheta$ / $C_7 + K_1$ $\vartheta$ | `3.10991626` / `3.31766721` | `r_LB * vartheta(C_7) = 1.01805156 > 1` |
| `Paley(17)` `C_5 + pendant` pinch | **`3.23606798`** | Exact $1 + \sqrt{5} = 3.2360679775$ (`SCS` diff `1.35e-10`) |
| 21-graph poset LP (`unpinned` / `pinned to theta`) | `C7 >= 3.25884007`, `Cbar7 <= 2.33333333` / `2.23606798` | `CLARABEL` vs `HiGHS` diff $\le 4.38\times 10^{-12}$ |

The 5 exact maximal realizable `m`-orbits of $C_7^{\boxtimes 2}$ are:
- `[1,1,2,1,2,1,2]` (sum 10): $\vartheta(\overline{C_7}, m) = 3.08387236$
- `[0,0,3,0,3,0,3]`, `[0,1,2,0,3,0,3]`, `[0,1,2,1,2,0,3]`, `[0,2,1,1,2,0,3]` (all sum 9): $\vartheta(\overline{C_7}, m) = 3.00000000$

---

## Killed / Obstructed

1. **No non-$\mathrm{TH}$ corner outside $K(r_0)$:** Any non-uniform corner $a \in A_{\max}(B_\lambda)$ with $\sum a_i = 7/s$ outside $K(r_0)$ forces $\lambda_b = 0$ on $\Delta$; conversely any $\lambda_b \ge 0.2$ collapses `max_sum(a)` argmax straight to $r_0 \mathbf{1}_7$, and $\lambda_b = 1$ collapses $A_{\max}$ identically to $K(r_0)$.
2. **Global $\mathrm{TH}$ extension blocked at $\overline{C_7} \sqcup K_1$ (New Exclusion 1):** Putting $C(\overline{C_7} \sqcup K_1) \supseteq \mathrm{TH}(C_7 + K_1)$ yields $r_{\mathrm{LB}} \cdot \vartheta(C_7) = 1.01805156 > 1$ (and $r_{23/7}\cdot\vartheta(C_7) = 1.00972480 > 1$). The minimal 8-vertex extension frustum $\{(b, b_*) \ge 0 : b_i + b_{i+1} + b_* \le 1,\; \sum b_i + 3 b_* \le s\}$ still allows `(0,1)` (`max b_* = 1`) and `(v_k(s), 0)` (`max sum = s`), trading $b_*$ against $\sum b_i$ at slope `3` (`max sum = 3.158840` at `b_* = 0.05`).
3. **Finite 21-graph poset LP does not isolate a global corner:** Even enforcing all 19 Gate v8 keys + $\overline{C_7} \sqcup K_1$ + `Paley(17)` and pinning all other graphs to $\vartheta$, the LP remains feasible down to `C_7 = 3.25884007`, so no finite-poset solution yields a valid global multiplicative functional.

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
Completes in ~46s with zero warnings and writes `output.json`.
