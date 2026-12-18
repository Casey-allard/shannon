# $\Theta(C_7)$ Research Charter

**Primary Open Problem:** Determine or strictly tighten the Shannon capacity of the 7-cycle:
$$\Theta(C_7) := \sup_{d \ge 1} \alpha(C_7^{\boxtimes d})^{1/d}, \qquad 3.258840066218353 \le \Theta(C_7) \le 3.317667207395.$$
*(Certified Lean 4 bounds: `Wave26Lower` via $d=340$ blowup of 5D core `baseR5`; `LovaszC7` $\vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)}$. External 2026 lower bounds—Gao `arXiv:2607.27869` at `3.258789` and Buys–Polak–Zuiddam `arXiv:2607.29681` at `3.25882798`—remain strictly below `Wave26Lower`. Certified finite-power records for $d=1..9$: `3, 10, 33, 108 (<=114), 367, 1109, 3686, 12143, 39684`, and `d=10 >= 134,753`.)*

---

## 1. Exact Mathematical Framework: The Lovász Fourier-Idempotence Defect Identity

Let $\mathbb{Z}_7^d$ carry the unnormalized discrete Fourier transform $\widehat{g}(\xi) = \sum_{x \in \mathbb{Z}_7^d} g(x)\, e^{-2\pi i \xi \cdot x / 7}$. Define Lovász's optimal 1D kernel $f_1 : \mathbb{Z}_7 \to \mathbb{R}$ and its $d$-fold product $f_d(x) = \prod_{j=1}^d f_1(x_j)$:
$$f_1(0) = 1, \qquad f_1(\pm 1) = \frac{1}{2\cos(\pi/7)}, \qquad f_1(\pm 2) = f_1(\pm 3) = 0.$$
Its 1D eigenvalues $\widehat{f_1}(k) = 1 + \frac{\cos(2\pi k/7)}{\cos(\pi/7)}$ are strictly nonnegative, with:
$$\widehat{f_1}(0) = \frac{7}{\vartheta(C_7)}, \qquad \widehat{f_1}(\pm 1) > 0, \qquad \widehat{f_1}(\pm 2) > 0, \qquad \widehat{f_1}(\pm 3) = 0.$$
Consequently, $\widehat{f_d}(\xi) = \prod_{j=1}^d \widehat{f_1}(\xi_j) \ge 0$ vanishes whenever $c_3(\xi) := |\{j \in [d] : \xi_j \in \{\pm 3\}\}| \ge 1$, and is strictly positive precisely on $\{0, 1, 2, 5, 6\}^d$. Let $U_d := \{0, 1, 2, 5, 6\}^d \setminus \{0\}$ (`dim = 5^d - 1`).

For **any** independent set $S \subseteq V(C_7^{\boxtimes d})$, two distinct vertices $x, y \in S$ cannot have $x_j - y_j \in \{-1, 0, 1\} \pmod 7$ for all $j$, so $f_d(x - y) = \delta_{x,y}$. Applying Plancherel and isolating $\xi = 0$ ($\widehat{f_d}(0) = (7/\vartheta(C_7))^d$, $\widehat{\mathbf{1}_S}(0) = |S|$) gives the **exact Lovász Fourier-Idempotence Defect Identity**:
$$\Delta_{\vartheta}(S) := 1 - \frac{|S|}{\vartheta(C_7)^d} = \frac{1}{7^d |S|} \sum_{\xi \in U_d} \widehat{f_d}(\xi)\, |\widehat{\mathbf{1}_S}(\xi)|^2 \ge 0,$$
subject to two exact $\{0,1\}$-indicator constraints:
1. **Parseval Conservation:** $\displaystyle \frac{1}{7^d |S|} \sum_{\xi \in \mathbb{Z}_7^d \setminus \{0\}} |\widehat{\mathbf{1}_S}(\xi)|^2 = 1 - \frac{|S|}{7^d}$.
2. **Fourier Idempotence ($\mathbf{1}_S^2 = \mathbf{1}_S$):** $\displaystyle \sum_{\eta \in \mathbb{Z}_7^d} \widehat{\mathbf{1}_S}(\eta)\, \widehat{\mathbf{1}_S}(\xi - \eta) = 7^d \widehat{\mathbf{1}_S}(\xi) \quad (\forall \xi \in \mathbb{Z}_7^d)$.

Equivalently, $\Delta_\vartheta(S) = 0$ is achievable iff a discrete $\{0,1\}$ set can banish all spectral mass from $U_d$ into $\{0\} \cup \{\xi : c_3(\xi) \ge 1\}$—which is tightly coupled back into $U_d$ by cyclic convolution $\star$ mod 7.

---

## 2. Three Hard Structural Constraints (Paper-First Gate)

Every conjecture or computational proposal MUST survive these three established laws before running heavy compute:

1. **Upper-Bound Law (What Cannot Beat `3.317667`):**
   Any $\boxtimes$-submultiplicative upper bound $< \vartheta(C_7)$ CANNOT be a $\otimes$-closed matrix cone (all collapse to $\vartheta$; Stage 23 C1 extended `SA_3 + 3-pt 2^d-cliques + MET` collapse to all $d \ge 4$), CANNOT be submodular / matrix-rank / entropic (`H_f^F = 3.5` across every field via 3-line Grassmann submodularity in Stage 23 C2), CANNOT come from `Las_{1.5}` (cliff collapse $\le 0.004\%$ at $d=5$) or pure `Las_2` (non-submultiplicative on $C_7^3$ where `34.10 <= Las_2(C_7^3) <= 34.375`), and CANNOT be fixed-size 1-vertex Schrijver conditioning (converges back to $\vartheta$ exponentially). Any $\boxtimes$-submultiplicative UB satisfying $\Phi(C_5) = \sqrt{5}$ must assign $\Phi(C_7^c) \in (2.109916264, \sqrt{5}]$.

2. **Lower-Bound Law (What Stalls Near `3.259` and Below):**
   All known bounds above `3.2578` (`Wave26Lower` `3.258840`, Gao 2026, BPZ 2026) originate from one 5D core (`baseR5`, `367` vertices, `91.31%` of $\vartheta^5$) and are asymptotically capped at $\vartheta(H_7)^{1/5} \approx 3.25932$. Full-rank integer lattices $7 B^{-1}\mathbb{Z}^d$ cap at $105^{1/4} \approx 3.20109$ (`d=5` best `315`), and unguided local GPU search jams around `3.23–3.24` for $d \ge 6$. Meanwhile, `W55555_367` fits inside a sheared $5^5$ waveguide box $W_{55555} \subset C_7^5$ (`3,125` vertices, `{0..4}^5` after affine shear), achieving `367` without full $7^5$ freedom or lattice periodicity.

3. **Methodological & Engineering Law:**
   - **One hypothesis at a time:** No unfocused parallel sweeps or heuristic restarts.
   - **Paper-first gate:** Every Phase 2+ direction must explain *which obstruction* it breaks before writing solver code.
   - **Lean 4 last:** Pure-kernel Lean 4 proofs (`0 sorry`) run ONLY after an actual $\Theta(C_7)$ or $\alpha(C_7^d)$ world record moves. Never touch read-only archives/certified directories during exploration.

---

## 3. Phase 1 Objective (Measurement First, Theory Choice Second)

Before choosing between **Case A** (constructing a new higher-$d$ non-lattice mechanism beating `3.25932` / breaking `d=4..8`) and **Case B** (proving a strictly positive Fourier-idempotence $U_d$-leakage floor beating $\vartheta(C_7)$), run one exact anatomy pass (`research/03_charter_probes/charter_p1/anatomy_c7_ladder.py`) over verified witnesses $d=1..7$:
- Verify $\Delta_\vartheta(S) = \frac{1}{7^d|S|}\sum_{\xi \in U_d} \widehat{f_d}(\xi)|\widehat{\mathbf{1}_S}(\xi)|^2$ to machine precision (`< 1e-11`).
- Measure non-DC Parseval fractions by $c_3(\xi) \in \{0..d\}$, spectral concentration, and $(c_0, c_1, c_2)$ shell breakdown of $\Delta_\vartheta(S)$ inside $U_d$ — comparing especially `baseR5_367` vs `W55555_367` vs `lattice_315` at $d=5$, and `1108` vs `1109` at $d=6$.
- Map `W55555_367` into its affine-sheared `{0..4}^5` box coordinates to inspect the exact combinatorial/Fourier mechanism that drops $\Delta_\vartheta$ from `21.6%` (`315` lattice) to `8.69%` (`367`).

---

## 4. Closed vs. Open State Matrix (Anti-Circularity Lock — Wall 39 + Phases 1–3C)

To prevent circular rediscovery across context boundaries, the tracks below are **PERMANENTLY CLOSED** unless a strict new hidden assumption outside prior hypotheses is stated explicitly:

| Track / Mechanism | Closure Evidence | Do Not Repeat |
|---|---|---|
| Pure `baseR5` `Subst(k=2,3)` & subset alphabets $G_r \subset H_6^k$ | Phase 3A ([h6_capacity_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/h6_capacity_out.json)): `S2a` peaks at `3.258805`, custom `Subst(3)` on `(R40,R75,R55)` $\le 3.258832$, $\vartheta_w(H_6)^{1/5}=3.259317$ | Do NOT re-optimize `baseR5`/`H_6`/`H_7` pure substitution or scan `Wave26` tails |
| `C_5 ⊠ C_7^{2..5}` catalyzed by `baseR5` | Stage 21 (`Q_0 = 134,753` lock across all high-port seeds, `12,143` OPT-locked at $d=8$) | Do NOT re-probe `C_5 ⊠ C_7^k` with `baseR5` weights |
| Single full-rank sliver lattices + $L_1=1$ nudge | Phase 2 (`1074, 3580, 11036` at $d=6,7,8$), capped at $105^{1/4}=3.20109$ | Do NOT re-run full-rank single-lattice nudges |
| Fixed-$M$ Fourier-$U_d$ annealing ($d=5,6$) | Phase 3B ([p3b_fourier_anneal_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/p3b_fourier_anneal_out.json)): locks at `367` / `1,109` even after 84% spike melt | Do NOT repeat fixed-$M$ Kawasaki annealing on $C_7^{5,6}$ |
| Chiral permutation quotients `C_7^{6,7,8} / G` | Phase 3C ([strike4_out.json](file:///home/callard/shannon/research/03_charter_probes/stage24_direct/strike4_out.json)): all 13 groups verified far below records (`PGL2_5` LP `1082.82`, `AGL3_2` LP `10285.65`) | Do NOT re-run small-group chiral permutation quotients |
| Quotiented-`B` products `A ⊠ (W_{66666}/Z_5)` & `A ⊠ (C_7^5/Z_5)` | Phase 3C ([p3c_factor_wmis_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p3/p3c_factor_wmis_out.json)): $Z_5$ weight-5 lock prevents $(A,B)$ diagonal shearing (`d=6: 1106, d=7: 3670, d=8: 12111`) | Do NOT re-run `A ⊠ (B/Z_5)` quotiented-factor searches |
| `SA_3 + 3-pt 2^d-cliques + MET` (ALL $d \ge 4$) | Stage 23 C2 (`Stage23C2.lean: thm_THETA_SA3_CLQ_MET_collapse_all_d_ge_4`) | Closed unconditionally $\forall d \ge 4$ |
| `FREE_q Las_{1.5}(C_7^5)`, pure `Las_2(C_7^3)`, 1-vtx Schrijver | Stage 23 C2 (`Las_{1.5}(C_7^5)=401.928` cliff collapse; `34.10 <= Las_2(C_7^3) <= 34.375` non-submultiplicative; `(3/7)^d` decay) | Do NOT expect asymptotic UB from `Las_{1.5}`, pure `Las_2`, or 1-vtx conditioning |
| Fractional Haemers $\mathcal{H}_f^{\mathbb{F}}$, CVZ `F^\theta` 3-tensors, $\ell_p\to\ell_q$ | Stage 23 C2 (`H_f^F = 7/2, 7/3` over ALL fields; `edge12` locks at $\mathrm{minrk}_{\mathbb{C}}$; $I_5$ & $H_2\otimes H_2$ breaks) | Do NOT test field-linear / 3-tensor `F^\theta` / $\ell_p\to\ell_q$ UBs |

### Active Phase 4A Status (Paused for Clean Window Handoff)
1. **Primal Hypothesis (`A ⊠ W_{55555}` Unquotiented, [run_p4a_unq_w55555.py](file:///home/callard/shannon/research/03_charter_probes/charter_p4/run_p4a_unq_w55555.py)):**
   - `d6_C7xW55555` (`21,875`v, `w=[1,1]`, seed `1,101`, `60s`, `2.05B` superfluid steps): verified `W = 1,103` (`rate = 3.2143704 < 1,109`) saved in [p4a_unq_w55555_out.json](file:///home/callard/shannon/research/03_charter_probes/charter_p4/p4a_unq_w55555_out.json) (`warm_best = 1,101`, `cold_best = 1,103`).
   - `d7_C72xW55555` (`153,125`v, `150s` budget) paused cleanly mid-run (`~15s` elapsed, `warm_best = 3,670`, `cold_best = 3,660`); `d8_WLxW55555` (`390,625`v, `240s` budget) was not yet reached.
2. **Dual Closure Probe (`Z4_H150_152_4D`, [probe_p4a_z4_cpsat.py](file:///home/callard/shannon/research/03_charter_probes/charter_p4/probe_p4a_z4_cpsat.py)):**
   - Staged and syntax-checked (Bron–Kerbosch all-maximal-cliques + exact `|G|=16` orbit-minimum symmetry breaking + worst-orbit `u=62` stabilizer reduction), not yet executed (`p4a_z4_cpsat_out.json` not generated yet).
3. **Window Handoff Document:** Full consolidated prompt & state map saved to [HANDOFF_NEXT_WINDOW.md](file:///home/callard/shannon/HANDOFF_NEXT_WINDOW.md).
