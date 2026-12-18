# Cycle 28 — Target B Report (`@inventor-banach`, Final Sprint 3 of 3)

- **Deliverables:** [verify_cycle28_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/verify_cycle28_banach.py), [cycle28_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/banach/cycle28_banach_results.json)
- **Standalone Execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`25.66s`** (`25.663s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS (5.966s)`.
- **Probe 1 & Probe 2 Cross-Checks:** Verified `F272, F276, F298, F300, F326` digest against [probe_ncrank_verp2_and_privu1u2_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ncrank_verp2_and_privu1u2_results.json) and PPT-DSW / $\vartheta', \vartheta, \vartheta^+$ agreement (`C5=2.236068, C7=3.317667, C7_compl=2.109916`) against [probe_ppt_rains_and_oddtorus_mpo_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle28/coder/probe_ppt_rains_and_oddtorus_mpo_results.json).

---

## 1. `M28-B1` (`Thm B28.1`): Non-Commutative Operator Systems $\mathcal{S}_G \subset M_N(\mathbb{C})$, PPT-DSW & OpenAI `F272, F276, F326, F298/F300`

1. **`Thm B28.1a` (Separable Schrijver–Perron Collapse of PPT-DSW & `F272` PPT-Square Cone):**
   - For ANY graph $G$ satisfying $\vartheta'(G) = \vartheta(G)$, let $M^* \succeq 0$ ($M^* \ge 0$ entrywise, $M^*_{ii} = 1$, $M^*_{ij} = 0$ on $E(G)$) be an optimal Schrijver primal matrix and $u \in \mathbb{R}_+^N$ ($\|u\|_2 = 1$) its Perron vector. Then $W_{AB}^* := M^* \otimes |u\rangle\langle u|$ is **separable**, **doubly nonnegative (`DNN`)**, and **PPT** ($(W_{AB}^*)^\Gamma = W_{AB}^* \succeq 0$), certifying
     $$\vartheta'(G) \le \tilde{\vartheta}_{\mathrm{DNN+PPT}}(\mathcal{S}_G) \le \tilde{\vartheta}_{\mathrm{PPT}}(\mathcal{S}_G) \le \tilde{\vartheta}(\mathcal{S}_G) = \vartheta(G).$$
   - Full $N^2 \times N^2$ SDPs on `C5` (`2.236068`), `C7` (`3.317667`), `C7_compl` (`2.109916`) and constructive `W*_AB` verification on `C5_sq` (`5.0`), `Haemers27` (`9.0`), `K(7,3)` (`15.0`) confirm exact collapse to $\vartheta(G)$. Since `F272` proves even the PPT-square channel cone strictly contains non-EB maps on $M_{21}(\mathbb{C})$ while classical $\mathcal{S}_G$ is already entanglement-breaking, PPT/Rains/PPT-square refinements cannot breach `G4` (`< 3.317667`).

2. **`F276`, `F326`, and `F298/F300` Audits:**
   - **`F276` (Holevo / Classical Capacity):** Uniform closed-neighborhood channels yield $2^{C_{\mathrm{Shan}}} = N/(\deg+1) < \alpha$ (`C5: 1.6667 < 2`, `C7: 2.3333 < 3`, `C7_compl: 1.4000 < 2`, `Haemers27: 2.4545 < 6`), whereas Lovász-umbrella ensembles give $2^{\chi(\mathcal{E})}$ = `2.917498 > sqrt(5)` on `C5` and `2.876050 < alpha=3` on `C7` (`G4` fail).
   - **`F326` ($K$-Convexity / Cotype–Cotype):** For $1 < p < \infty$, $\ell_p^d$ and $\ell_{p'}^d$ have finite cotype $\max(p,2), \max(p',2)$ (`K`-convex) with Banach–Mazur distortion $d^{|1/p-1/2|}$. Evaluating $\ell_p^3$ umbrella gauges across `p = 1.1..6.0` (`C5_val^2: 5.3536..1.4242`, `C7_val^2: 5.0535..1.3328`) breaks $\alpha \le f$ (`G4` fail) for every $p \ne 2$.
   - **`F298/F300` (Free Entropy Gap & MASA Paving):** Diagonal 2-paving of $T = B^* - I$ over the vertex MASA $\mathcal{D}_N$ gives $\max_r \|P_r T P_r\|_{\mathrm{op}}$ = `1.236068` (`C5`), `2.111989` (`C7`), `1.417895` (`C7_compl`), `7.433559` (`Haemers27`), while any sound paving upper bound on $B^*$ retains $\lambda_{\max}(B^*) \ge \vartheta(G)$ and `F298`'s $\chi < \chi^*$ lives strictly in $II_1$ factors.

---

## 2. `M28-B2` (`Thm B28.2`): Structural No-Go Against `NPA-(1+AB)` Submultiplicativity Repairs

1. **Continuous Thresholds `r*(G)` (`O(1)`-Rescaled `NPA-(1+AB)`):**
   - `C7`: `r* in [3.000, 3.010]` (`t_lo=2.824e-7`, `t_hi=3.489e-3`)
   - `C5_sq`: `r* in [5.000, 5.010]` (`t_lo=3.484e-9`, `t_hi=1.047e-3`)
   - `C5 x C7`: `r* in [7.000, 7.010]` (`t_lo=-2.610e-9`, `t_hi=3.418e-4`)
   - `C7 x C7_compl`: `r* in [7.000, 7.010]` (`t_lo=1.287e-7`, `t_hi=4.597e-4`)
   Even continuously, $r^*(C_5 \boxtimes C_7) \ge 7 > 2 \cdot 3$ and $r^*(C_7 \boxtimes \overline{C_7}) \ge 7 > 3 \cdot 2$ violate `G3`.

2. **Two-Part Structural No-Go (`Thm B28.2`):**
   - **Product-Symmetrized Repair Collapse:** For ANY sound ($\alpha \le f$) parameter $f$, defining $\widehat{f}(G) := \sup_H f(G \boxtimes H)/f(H)$ forces
     $$\widehat{f}(C_7) \ge \frac{\alpha(C_7 \boxtimes \overline{C_7})}{f(\overline{C_7})} = \frac{7}{2} = 3.500000 > \vartheta(C_7) = 3.317667 \quad (\text{when } f(\overline{C_7}) = 2),$$
     and even normalizing by $\vartheta(\overline{C_7})$ yields $\ge 7 / 2.109916 = 3.317667$ (`G4` fail).
   - **Single-Projector `NPA_\infty` Collapse (Cabello–Severini–Winter):** Without $k$-color labels, Lovász rank-1 projectors $P_i = |u_i\rangle\langle u_i|$ on $\mathbb{R}^3$ satisfy $\|P_i P_j\| = 6.5\times 10^{-16}$ on edges of $C_7$ and $\sum_i \langle c | P_i | c \rangle = 3.317667 = \vartheta(C_7)$, locking every finite or infinite level of single-projector `NPA_\ell` at $\ge \vartheta(C_7)$.

---

## 3. Controls, Gates (`G1–G4`), `gate_harness.py`, `Alon (1998)` & `Rule #1`

- **Charter Controls:** `Haemers27` (`alpha=6, vartheta=9`), `K(7,3)` (`N=35, alpha=15, theta=15.0, chi_bar=18`), `C5^4_lin25 = 25`, `C5^4_nonlin25 = 25`, `C5^6_lin125 = 125`, `C5^6_nonlin125 = 125`.
- **Gate Harness (`gate_harness.py`):** Anchor Lovász `FULL_PASS` (`5.966s`; `G1=True, G2=True, G3=True, G4=False`).

| Candidate | `G1` ($C_5=\sqrt{5}$) | `G2` (Compl Lock) | `G3` ($\boxtimes$-Submult) | `G4` ($< 3.317667$) | Obstruction (`Rule #1`) |
|---|---|---|---|---|---|
| `F272` PPT / DNN-DSW | True | True | True | False | Separable $W^* = M_{\mathrm{Schrijver}}^* \otimes |u\rangle\langle u|$ hits $\vartheta(G)$ |
| `F276` Holevo / $C_{\mathrm{Shan}}$ | False | False | True | False | Noisy $< \alpha$; Lovász $2^\chi$: `2.9175 > sqrt(5)` on `C5`, `2.8761 < 3` on `C7` |
| `F326` $K$-convex $\ell_p$ | False | False | False | False | Breaks $\alpha \le f$ for $p \ne 2$ (`C5: 1.780 < 2` at `p=3`) |
| `F298/F300` Paving | True | True | True | False | Vertex-MASA paving bounded via $\|B^*\| \ge \vartheta(G)$ |
| `NPA-(1+AB)` Sym Repair | True | True | True | False | $\widehat{f}(C_7) \ge 7/r^*(\overline{C_7}) = 3.500 > 3.3177$; CSW single-proj $= \vartheta$ |
