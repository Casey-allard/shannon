# `r2_p2_w09` — Fractional-Diagonal-Pinch $C_7 \boxtimes \overline{C_7}$ Independent-Set Audit

**Pod:** `pod2_vrana`  
**Status:** `computer-assisted (exact arithmetic)` for orbit enumeration, conflict degrees, vertex audits, and the 14-diagonal polar collapse theorem; `numerical` (dual-certified `CLARABEL` + `SCS` cross-check) for `TH(C_7)` edge-face tangent and pyramid-cap ray values.  
**Candidate status:** `is_candidate: false`, `gate_passed: false` (structural audit, not a proposed $\Theta(C_7)$ upper-bound functional).  
**Closest obstruction buckets:** `[3, 10, 16, 37]`.

Run command:
```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod2_vrana/r2_p2_w09/script.py
```

---

## 1. Exact Structural Orbit Enumeration (`computer-assisted (exact arithmetic)`)

In $C_7 \boxtimes \overline{C_7}$ on $\mathbb{Z}_7^2$ (49 vertices, 14-regular, $\alpha = 7$), $\operatorname{Aut} \supseteq D_7 \times D_7$ (order 196) and $\operatorname{Stab}(\Delta_0) = \{(g, g) : g \in D_7\} \cong D_7$ (order 14), where $\Delta_0 = \{(i, i) : i \in \mathbb{Z}_7\}$.

- **All non-empty independent sets:** `63,518` total (`6,023` containing `(0,0)`).
- **All maximal independent sets:** `11,921` total (`1,450` containing `(0,0)`), verified by exact `Fraction` orbit-stabilizer double counting.
  - **72** full $D_7 \times D_7$ orbits (`1` of size 7, `68` of size 6, `3` of size 5; sum of orbit sizes `= 11,921`). Every full orbit meets $\Delta_0$.
- **Maximal independent sets intersecting $\Delta_0$:** `6,812` total (`57.14%`).
  - **497** diagonal-$D_7$ orbits (`sum = 6,812`), **974** cyclic-$\mathbb{Z}_7$ diagonal orbits (`20` reflection-symmetric diag-$D_7$ orbits).
  - **61** distinct distance-class profiles $(n_0, n_1, n_2, n_3)$ with $n_0 \ge 1$ (`48` undominated); **256** signed offset profiles.
- **Exact breakdown of the 497 diag-$D_7$ orbits by $(|I|, k = |I \cap \Delta_0|)$:**
  - `(7, 7)`: 1 (`prof=(7,0,0,0)`, orb size 1, $\Delta_0$)
  - `(7, 1)`: 1 (`prof=(1,2,2,2)`, orb size 7, $\Delta_0^-$)
  - `(6, 5)`: 2 (`prof=(5,0,1,0)` and `(5,1,0,0)`, orb size 14 each)
  - `(6, 4)`: 11; `(6, 3)`: 34; `(6, 2)`: 129; `(6, 1)`: 305
  - `(5, 3)`: 4; `(5, 2)`: 6; `(5, 1)`: 4
  - **`k = 6`: 0** (proved directly from conflict degrees on $\Delta_0$).
- **Conflict degrees with $\Delta_0$:** `d=0: 0`, `d=1: 2` (`(0,1)` hits `{1,6}`), `d=2: 2` (`(0,2)` hits `{0,6}`), `d=3: 3` (`(0,3)` hits `{0,1,6}`). Because every off-diagonal vertex kills $\ge 2$ points of $\Delta_0$, no maximal IS has $k = 6$, and any $k = 5$ IS admits only a single $d \in \{1, 2\}$ vertex.
- **$D_7$-averaged cross-correlation polytope $\mathcal{P}_{D_7}$** ($x_d = \frac{1}{|D_d|}\sum_{(u,v)\in D_d} b_u w_v$):
  - Over all maximal IS: $\mathcal{P}_{D_7} = [0, 1/7]^4$ (forced by the 4 pure distance orbits of the shifted diagonals $\Delta_k$).
  - Restricted strictly to $I \cap \Delta_0 \neq \emptyset$: `x_0 <= 1/7` and `7 x_0 + 14 x_1 + 14 x_2 + 14 x_3 <= 7` still hold exactly (via $\Delta_0^-$ profile `(1,2,2,2)`), while individual off-diagonal marginals relax to `x_1 <= 1/5`, `x_2 <= 1/5`, `x_3 <= 1/4`. Max weighted sum is `7.0` at `(1/7, 6/35, 6/35, 3/35)`.

---

## 2. Exact Valid Anti-Blocking Inequalities & 14-Diagonal Polar Collapse (`proved (written proof)` + `computer-assisted (exact arithmetic)`)

**Exact extreme-vertex audits** (all $\binom{14}{7} = 3{,}432$ rational bases in `Fraction`):
- $\operatorname{STAB}(C_7)^\circ = \operatorname{QSTAB}(\overline{C_7}) = \{b \ge 0 : b_i + b_{i+2} + b_{i+4} \le 1\}$ has exactly **16** vertices: `0` (1), `e_i` (7), `e_i+e_{i+1}` (7), `(1/3) 1_7` (1).
- $\operatorname{QSTAB}(C_7) = \operatorname{STAB}(\overline{C_7})^\circ = \{w \ge 0 : w_i + w_{i+1} \le 1\}$ has exactly **30** vertices: `0` (1), `e_j` (7), non-edges (14), 3-IS (7), `(1/2) 1_7` (1).

**Theorem 1 (Non-Diagonal Redundancy & 14-Diagonal Polar Collapse).**
1. For every maximal IS $I$ of $C_7 \boxtimes \overline{C_7}$ with $|I| \le 6$ (**71/72** full orbits = **11,907** maximal IS = **495/497** diag-$D_7$ orbits intersecting $\Delta_0$):
   - Its column multiplicity $m_I$ is dominated by a sum of 3 edge indicators of $C_7$ (verified `71/71`), hence $\alpha(C_7, m_I) = \vartheta(C_7, m_I) = \operatorname{QSTAB}(C_7, m_I) = 3$ identically (zero Lovász gap).
   - Its row multiplicity $r_I$ is dominated by a sum of 2 3-IS indicators of $C_7$ (verified `71/71`), hence $\alpha(\overline{C_7}, r_I) = \vartheta(\overline{C_7}, r_I) = \operatorname{QSTAB}(\overline{C_7}, r_I) = 2$ identically (zero Lovász gap).
   - **Exact verification (`0` violations across all 71 non-diagonal full orbits and all `16 × 30 = 480` extreme vertex pairs):**
     $$\forall b \in \operatorname{STAB}(C_7)^\circ,\; \forall w \in \operatorname{QSTAB}(C_7),\; \forall I \in \mathcal{I}(C_7 \boxtimes \overline{C_7}),\; |I| \le 6:\quad b^T A_I w \le 1.$$
2. **Corollary:** For any convex anti-blocking bodies $C(C_7) \subseteq \operatorname{STAB}(C_7)^\circ$ and $C(\overline{C_7}) \subseteq \operatorname{QSTAB}(C_7)$,
   $$C(C_7) \otimes C(\overline{C_7}) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ \iff \forall g \in D_7,\; \forall b \in C(C_7),\; \forall w \in C(\overline{C_7}),\quad \sum_{i=0}^6 b_i w_{g(i)} \le 1.$$
   All 11,907 non-diagonal maximal IS inequalities are completely redundant; only the **14 diagonals** $\Delta_k, \Delta_k^-$ (the unique size-7 full orbit, hitting `7/6 > 1` on `((1/3) 1_7, (1/2) 1_7)`) can cut $C(C_7) \otimes C(\overline{C_7})$. For $D_7$-invariant bodies, this reduces identically to $C(\overline{C_7}) \subseteq C(C_7)^\circ$.
3. **Minimal frustum polar pair check:** Setting $K(r_0) = \operatorname{conv}(\{r_0 \mathbf{1}_7\} \cup \operatorname{CLIQUE}(C_7))^\downarrow$ and $P_{\overline{C_7}}(r_0) = K(r_0)^\circ = \operatorname{QSTAB}(C_7) \cap \{\mathbf{1}^T w \le 1/r_0\}$, Theorem 1 proves $K(r_0) \otimes P_{\overline{C_7}}(r_0) \subseteq \operatorname{STAB}(C_7 \boxtimes \overline{C_7})^\circ$ for all $r_0 \in (2/7, 1/3]$. At $r_0 = 1/\Theta_{\text{LB}} = 0.306858$, $P_{\overline{C_7}}(r_0)^{\otimes 2}$ also hits exact max `1.000000000000` on all 140 maximal 4-IS of $\overline{C_7}^{\boxtimes 2}$ containing `(0,0)`.

---

## 3. Where `TH(C_7)` Pins `3.317667` vs Where Slack Remains (`numerical`, dual-certified)

When $C(\overline{C_7}) = \operatorname{TH}(C_7)$, the 14 diagonal inequalities force $C(C_7) \subseteq \operatorname{TH}(C_7)^\circ = \operatorname{TH}(\overline{C_7})$ pointwise.

- **Uniform $b = r_0 \mathbf{1}_7$:** Only the 14 diagonals (`m_I = 1_7`) pin $\vartheta(C_7) = 3.317667207424$ (`dual_gap = 1.65e-11`, `min_dual_eig = +5.88e-11`, `max_eq_res = 2.89e-15`), forcing $r_0 \le 0.301416609168$. All 11,907 non-diagonal maximal IS have exact max `3`, leaving strict slack `0.095750` at $r_\vartheta$ and `0.079427` at $r_{\text{LB}}$.
- **Uniform $w = s_0 \mathbf{1}_7$:** Only the 14 diagonals (`r_I = 1_7`) pin $\vartheta(\overline{C_7}) = 2.109916264209$ (`dual_gap = 8.58e-12`, `min_dual_eig = +1.00e-10`, `max_eq_res = 1.11e-15`). All 11,907 non-diagonal maximal IS have exact max `2`, leaving strict slack `0.052095` at $s_\vartheta$.
- **Exact edge-face tangent threshold inside the open corridor:**
  $$S_{\text{edge}} := \max_{\substack{w \in \operatorname{TH}(C_7) \\ w_0 + w_1 = 1}} \sum_{i=0}^6 w_i = 3.285983964017, \qquad r_{\text{edge}} = \frac{1}{S_{\text{edge}}} = 0.304322848483$$
  (`CLARABEL`: `dual_gap = 4.83e-09`, `min_dual_eig = +1.04e-09`, `max_eq_res = 1.56e-09`; 7×7 `SCS` cross-check `3.285983863428`, diff `1.01e-07`), attained at `w* = [0.5, 0.5, 0.422053, 0.513168, 0.415541, 0.513166, 0.422055]`.
- **Three regimes on the pyramid-cap edge ray** $b(t) = (1-t) r_0 \mathbf{1}_7 + t(e_0 + e_1)$:
  1. $r_0 \le r_\vartheta = 0.301417$ ($1/r_0 \ge 3.317667$): entire segment satisfies $\vartheta(C_7, b(t)) \le 1$ (strict slack `0.004380` at $t = 0.20$).
  2. $r_\vartheta < r_0 \le r_{\text{edge}} = 0.304323$ ($3.285984 \le 1/r_0 < 3.317667$): **partial cutoff** — $\Delta$ cuts off the apex neighborhood ($t < t^*(r_0)$) while leaving a strict-slack collar near $e_0 + e_1$ (e.g. at $r_0 = 0.303$: `t=0` gives `1.005253 > 1`, `t=0.20` drops to `0.999809 < 1`, `t=0.50` to `0.998586 < 1`).
  3. $r_{\text{edge}} < r_0 \le 1/3$ (including $r_{\text{LB}} = 0.306858$, $1/r_{\text{LB}} = 3.258840$): **full open-segment cutoff** — $\vartheta(C_7, b(t)) > 1$ for every $t \in [0, 1)$ (at $r_{\text{LB}}$: `t=0 -> 1.018052`, `t=0.50 -> 1.004942`, `t=0.99 -> 1.000083`), while all 11,907 non-diagonal IS retain exact slack $\ge (1-t)(1 - 3r_0) > 0$.
- **Interior vertex ray** $b_{\text{vert}}(t) = (1-t) r_{\text{LB}} \mathbf{1}_7 + t e_0$: $\Delta$ immediately drops below `1` by `t = 0.05` (`0.992562`) and dips to `0.943225` at `t = 0.20`.

---

## 4. What Is Killed / What Remains Open

- **Killed:** The hope that any of the 11,907 non-diagonal maximal IS of $C_7 \boxtimes \overline{C_7}$ (including all 495 non-diagonal diag-$D_7$ orbits intersecting $\Delta_0$, such as the extremal `k=5` orbits) add any cut beyond $\operatorname{STAB}(C_7)^\circ \times \operatorname{QSTAB}(C_7)$ or beyond the 14 diagonals.
- **Not proved / open:** This audit does not construct a valid global anti-blocking corner $C(\overline{C_7}) \subsetneq \operatorname{TH}(C_7)$ cutting off the uniform ray below `3.317667` (nor $w^*$`s edge face below `3.285984`) while maintaining all-power Kronecker closure.
