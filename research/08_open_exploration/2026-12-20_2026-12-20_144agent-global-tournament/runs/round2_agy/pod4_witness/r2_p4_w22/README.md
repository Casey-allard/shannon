# `r2_p4_w22` — Exact Haemers $G_{27}$ Positive Control Bundle

Positive control benchmark bundle for Haemers' graph $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{SRG}(27, 10, 1, 5)$ (intersection graph of the 27 lines on a smooth cubic surface). **Not** a candidate for $\Theta(C_7) < \vartheta(C_7)$ (`is_candidate: false`, `gate_passed: false`).

## Answer to the Size-7 Independent Set Question

**No independent set of size 7 exists in $G_{27}$.** Exact independence number is **$\alpha(G_{27}) = 6$**. The number $7$ is the **Haemers rank upper bound** ($\Theta(G_{27}) \le \mathcal{H}^{\mathbb{F}}(G_{27}) \le 7$), not an independent set size.

Canonical verified maximum independent set (sixer): `[0, 1, 2, 3, 4, 5]` = `['a_0', 'a_1', 'a_2', 'a_3', 'a_4', 'a_5']` (0 conflicts).

## Evidence Separation

### Proved (Written Proof)
- **$\alpha(G_{27}) \le 6$ (analytic proof):** Verified across all 216 non-edges $\{u, v\}$ of $G_{27}$ that $\overline{N}(u) \cap \overline{N}(v) \cong \mathrm{SRG}(10, 3, 0, 1)$ (Petersen graph), satisfying $A_{\mathrm{Pet}}^2 + A_{\mathrm{Pet}} - 2I = J$, hence eigenvalues $3^1, 1^5, (-2)^4$. By Hoffman's ratio bound, $\alpha(\mathrm{Pet}) \le \frac{10 \cdot 2}{3 + 2} = 4$, so every independent set $I$ in $G_{27}$ satisfies $|I| \le 2 + 4 = 6$. (Single non-neighborhoods $\overline{N}(u)$ are all Clebsch $\mathrm{SRG}(16, 5, 0, 2)$.)
- **$\operatorname{rank}_{\mathbb{F}}(I_{27} - A_{G_{27}}) = 7$ over every field $\mathbb{F}$ of every characteristic:** Exact principal minor $P = \{a_0,\dots,a_5,b_0\}$ has $\det(B_{P,P}) = -4 = -2^2$, and $B = U V$ with $U \in \mathbb{Z}^{27\times 7}$ and $2V \in \mathbb{Z}^{7\times 27}$ ($2B = U(2V)$). Thus for every odd prime $p$, $\operatorname{rank}_{\mathbb{F}_p}(B) = 7$ (both $\le 7$ from $2B = U(2V)$ and $\ge 7$ from $\det(B_{P,P}) \not\equiv 0 \pmod p$). Direct $\mathbb{F}_2$ Gaussian elimination yields $\operatorname{rank}_{\mathbb{F}_2}(B) = 7$. Since $B_{ii} = 1 \ne 0$ and $B_{ij} = 0$ on all non-edges, Haemers' theorem gives $\Theta(G_{27}) \le \mathcal{H}^{\mathbb{F}}(G_{27}) \le 7$ over every field $\mathbb{F}$.
- **Complement sacrifice & strict supermultiplicativity:** $\vartheta(\overline{G_{27}}) = 3 = \alpha(\overline{G_{27}}) \implies \Theta(\overline{G_{27}}) = 3$. The 27-element diagonal $\{(v,v)\}$ in $G_{27} \boxtimes \overline{G_{27}}$ (729 vertices) is an exact zero-conflict independent set, proving
  $$\Theta(G_{27})\,\Theta(\overline{G_{27}}) \le 7 \cdot 3 = 21 < 27 \le \alpha(G_{27} \boxtimes \overline{G_{27}}) \le \Theta(G_{27} \boxtimes \overline{G_{27}}).$$
  Every submultiplicative upper bound $\phi \ge \alpha$ satisfies $\phi(G_{27})\phi(\overline{G_{27}}) \ge 27$, forcing $\mathcal{H}^{\mathbb{F}}(\overline{G_{27}}) \ge 27/7 \approx 3.857143 > 3 = \vartheta(\overline{G_{27}})$.

### Computer-Assisted (Exact Arithmetic)
- **SRG verification:** $G_{27}$ is exact $\mathrm{SRG}(27, 10, 1, 5)$ (135 edges, 216 non-edges); $\overline{G_{27}}$ (Schläfli) is exact $\mathrm{SRG}(27, 16, 10, 8)$.
- **Exhaustive Bron-Kerbosch with pivoting:**
  - $\alpha(G_{27}) = 6$, **72** maximum independent sets (sixers), maximal independent set histogram `{5: 216, 6: 72}` (288 total).
  - $\omega(G_{27}) = \alpha(\overline{G_{27}}) = 3$, **45** maximal cliques (all triangles = the 45 tritangent planes).
- **Exact HiGHS MILP (zero gap):** $\alpha(G_{27}) = 6$ (`mip_gap = 0.0`, witness `[5, 11, 15, 19, 22, 24]`); explicit **9-triangle partition** proving $\bar{\chi}(G_{27}) = 9$:
  `[[0, 8, 13], [1, 9, 18], [2, 10, 22], [3, 11, 25], [4, 6, 15], [5, 7, 20], [14, 17, 26], [16, 19, 21], [12, 23, 24]]`.
- **Exact `Fraction` Haemers witness $B = I_{27} - A_{G_{27}}$:**
  - Minimal polynomial $B(B - 6I)(B + 9I) = 0$; $\operatorname{Tr}(B) = 27$, $\operatorname{Tr}(B^2) = 297 \implies$ exact spectrum $(-9)^1, 0^{20}, 6^6$.
  - $\operatorname{rank}_{\mathbb{Q}}(B) = 7$, pivots `[0, 1, 2, 3, 4, 5, 6]`, $\det(B_{P,P}) = -4$, exact factorization $B = U V = U B_{P,P}^{-1} U^T$ with $V$ entries strictly in $\{-1, -1/2, 0, 1/2, 1\}$.
  - Checked $\operatorname{rank}_{\mathbb{F}_p}(B) = 7$ directly for $p \in \{2,3,5,7,11,13,17,19,23,29,31\}$.
  - Complement witness $2I_{27} + A_{\overline{G_{27}}}$ fits $\overline{G_{27}}$ and has exact $\operatorname{rank}_{\mathbb{Q}} = 7$.
- **Exact `Fraction` Lovász $\vartheta$ KKT certificates:**
  - $G_{27}$: $X^* = \frac{1}{54}(2I + A_{\overline{G_{27}}})$ ($\operatorname{Tr}=1$, $\langle J,X^*\rangle = 9$, edges $= 0$, $X^* \ge 0$, min poly $X(X-6I)(X-18I)=0$ on $X_{\text{int}}$); $Z^* = 9I + \frac{9}{5}A_{G_{27}} - J$ (diag $= 8$, non-edges $= -1$, eigenvalues $0^7, (54/5)^{20}$); $X^* Z^* = 0$ identically $\implies \vartheta(G_{27}) = 9$ exact.
  - $\overline{G_{27}}$: $X_c^* = \frac{1}{135}(5I + A_{G_{27}})$ ($\operatorname{Tr}=1$, $\langle J,X_c^*\rangle = 3$); $Z_c^* = 3I + \frac{3}{2}A_{\overline{G_{27}}} - J$ (eigenvalues $0^{21}, 9^6$); $X_c^* Z_c^* = 0$ identically $\implies \vartheta(\overline{G_{27}}) = 3$ exact.
- **Cycle diagnostic (`I - A` exact $\mathbb{Q}$-rank):** `(C_5, C_7, Cbar_7)` have `rank_Q(I - A) = (5, 7, 7)` (while Bucket 16 fractional Haemers gives `(5/2, 7/2, 7/3)`).

### Numerical (Dual-Solver SDP Cross-Check)
All SDP runs executed under pinned Python 3.15 (`-B -W error`, zero warnings):
- **`G27` `CLARABEL` (`passes_gate_v8_receipt_thresholds: true`):** `status=optimal`, primal `9.000000092365854`, explicit dual `9.00000003058655`, `min_dual_eig = 1.2591675724839481e-09`, `max_eq_residual = 1.1102230246251565e-16`, `duality_gap = 6.177930345074856e-08`.
- **`G27` `SCS` cross-check:** `status=optimal`, primal `9.000000000000654`, `duality_gap = 6.252776074688882e-13`, `|CLARABEL - SCS| = 9.236519993294223e-08`.
- **`Schlafli` `CLARABEL` (`passes_gate_v8_receipt_thresholds: true`):** `status=optimal`, primal `3.0000000013598753`, `min_dual_eig = 7.256891697560473e-10`, `max_eq_residual = 5.10702591327572e-15`, `duality_gap = 6.180398415267518e-10`.
- **`Schlafli` `SCS` cross-check:** `status=optimal`, primal `3.0`, `duality_gap = 1.7763568394002505e-15`, `|CLARABEL - SCS| = 1.3598753234589367e-09`.
- **`G27` Schrijver $\vartheta'$ `CLARABEL` (`passes_gate_v8_receipt_thresholds: true`):** `status=optimal`, primal `9.000000072943958`, `min_dual_eig = -1.0031264287301614e-10`, `max_eq_residual = 8.060219158778636e-14`, `duality_gap = 7.140723390364201e-08`.
- **Small-cycle `CLARABEL` sanity check:** `C_5 = 2.2360679793419855` (exact $\sqrt{5} = 2.23606797749979$), `C_7 = 3.3176672104297276` (exact `3.317667207394096`), `Cbar_7 = 2.109916267589569` (exact $1 + \sec(\pi/7) = 2.1099162641747427$). Note: on `C_7`, default `CLARABEL` tolerance gave `min_dual_eig_from_primal = 5.88e-9` and `min_dual_eig_explicit = -3.76e-9`, so `C_7`'s standalone diagnostic flag `clarabel_receipt_ok` is `false` (all three `G27`/`Schlafli`/`Schrijver` receipts are `true`).

### Killed / Refuted
- **Hypothesis "explicit independent set of size 7 in $G_{27}$":** Refuted ($\alpha(G_{27}) = 6$, proved 3 ways).
- **Haemers bound as a $\Theta(C_7) < \vartheta(C_7)$ candidate:** Closed under Buckets 2 & 16 ($\mathcal{H}_f^{\mathbb{F}}(C_7) = 7/2 > \vartheta(C_7)$).

## Summary Sandwich

$$6 = \alpha(G_{27}) \le \Theta(G_{27}) \le \mathcal{H}^{\mathbb{F}}(G_{27}) \le 7 < 9 = \vartheta(G_{27}) = \vartheta'(G_{27}) = \bar{\chi}_f(G_{27}) = \bar{\chi}(G_{27}).$$

## Reproducibility

```sh
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w22/script.py \
  > research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w22/output.json
```

Files: `script.py`, `output.json`, `submission.json`, `README.md`.
