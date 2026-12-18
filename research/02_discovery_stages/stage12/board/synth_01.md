# Stage 12 Cross-Field Synthesis & Round 2 Directives (`synth_01.md`)

**Author:** Stage 12 Cross-Field Synthesizer & Red-Team Architect  
**Inputs Audited:** [`a1_01.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/board/a1_01.md), [`a2_01.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/board/a2_01.md), [`b_01.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/board/b_01.md), [`c_01.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/board/c_01.md), [`c_02.md`](file:///home/callard/shannon/research/02_discovery_stages/stage12/board/c_02.md), plus live `B × C` Round 2 checks (`test_d5_f3_exact.py`, `test_d5_fourier_compare.py`).  
**Red-Team Compliance Audit (`Walls 1–24` & `W32.3`):** **PASSED** across all 4 experts. Zero disguised conic/`NPA`/`COP`/`minrk_F`/CVZ/`GR_m`/Bernoulli/local-`baseR5` retries, zero `/tmp` usage, zero modifications to read-only directories, and all discrete LB witnesses verified with zero-float edge checks (`edges = 0`).

---

## 1. Major Cross-Field Unifications (Round 1 $\to$ Round 2)

### Unification I (`B × C × A1 × A2`): The $\lambda_{\pm 3}=0$ Parseval–Lovász Identity & Mixed-`3` Condensation Physics
Independent results from all four experts collapse onto **one exact Fourier mechanism**:
1. **Exact Lovász Slack Identity (Expert B):** For $A = I + \frac{1}{2\cos(\pi/7)} A_{C_7}$ ($A_{vv}=1$, $A_{uv}=0$ on non-edges; eigenvalues $\vartheta\lambda_0=7$, $\vartheta\lambda_{\pm 1}\approx 5.61356$, $\vartheta\lambda_{\pm 2}\approx 2.49827$, and **$\lambda_{\pm 3}(A) = 0$ identically**), every independent set $\sigma \in \{0,1\}^{7^d}$ of size $M$ satisfies:
   $$\vartheta^d M - M^2 = 7^{-d} \sum_{\xi \in \{0,\pm 1,\pm 2\}^d \setminus \{0\}} |\widehat{\sigma}(\xi)|^2 \prod_{i=1}^d \big(\vartheta \lambda_{\xi_i}(A)\big).$$
   Every Fourier mode containing **at least one $\pm 3$** pays **zero** Lovász deficit, whereas $\{0,\pm 1,\pm 2\}^d \setminus \{0\}$ modes pay positive multiplicative penalties (heaviest on 1D/2D marginals: factor `7` per `0` coordinate!).
2. **Forensic Confirmation in Extremal Crystals (Expert C & Expert B):**
   - `d=4, M=108`: `>60%` of $L^2$ energy lives in mixed-`3` modes `(0,1,1,3)`..`(1,2,3,3)`, while 1D marginals `(0,0,0,k)` are crushed to `0.018–0.056%`.
   - `d=5, M=367` (`SmallPowers.lean`): **`94.05%`** of AC energy lives in $\pm 3$-containing modes (`1.15%` in `{0,3}^5`, top `(0,1,1,2,3) 11.8%`), while the tiny **`5.95%`** leakage inside $\{0,\pm 1,\pm 2\}^5 \setminus \{0\}$ produces the entire `401.94 -> 367` gap (`12,823.9557`).
3. **Why A2's `v = [1,2,2,2,3,3]` (`M = 1,092`) Beat Wall 10's `1,091` Ceiling:**
   Coset unions of $L = \langle v \rangle$ can only place Fourier mass on $L^\perp = \{\xi : \xi \cdot v \equiv 0 \pmod 7\}$. Pure `{1,2}` generators miss key mixed-`3` balances or admit heavy weight-2 `{0,1,2}` marginals, whereas mixed-`{1,2,3}` generators align $L^\perp$ with low-penalty mixed-`3` modes.
4. **Why A1's Unconstrained Cold MD Jammed at `Wall 8` (`d=4`) and Subspace Stacks (`d=5`):**
   - At `d=4, M=108`, cold MD (`cal4_v6/v11`) over-condensed onto a **single** `(0,1,1,3)` wave (`|F|/M = 0.936–0.956`) instead of balancing the 4 cyclic-orbit waves (`0.65–0.68`), locking `1` smeared coordinate at the Farkas–Karp `49/25 = 1.9600` (`1` edge) limit.
   - At `d=5, M=367/368`, cold MD condensed onto a 2D/3D `(0,1,3)` crystal (`|F|/M ~ 0.90`) while jamming transverse axes into `1.75 = 7/4` 4-layer stacks.

### Unification II (`C × B`): Exponential Washout of `d=4` Obstructions & `Theta(C_7) ?= vartheta(C_7)`
- **Closed `UB` Frontiers (`b_01.md`):** Expert B closed non-Shannon polymatroids / Copy Lemma across $\overline{\Gamma^*}$ (`Theorems 1A–1D`: slice distributions hit `125 > vartheta^4` at $d=4$; $\mathrm{STAB}^\circ$ hits unsound `2.0`; index coding & zero-error clique channels collapse to $\bar\chi_f = (2.5, 3.5, 7/3)$) and closed degree-$\ge 2$ / Pfaffian / Grassmannian / border-rank $\underline{R} \ge \mathrm{sr} \ge 3.5^d$ / IS-vanishing 3-tensors (`I_5 subset C_5^2`) / Stanley–Reisner Hilbert functions (`Theorems 2A–2D`).
- **`d=4 -> d >= 5` Obstruction Decay (`b_01.md` + `c_02.md` + `B × C`):**
  1. B proved **Theorem 3A**: ANY pure 4D box/fiber cut (`alpha_4=108`) satisfies $p^*$ mass $(2\vartheta/7)^{d-4}\vartheta^4 < 108$ for all $d \ge 7$ (`103.19 < 108`) and unanchored $3.5^{d-4}\cdot 108 = 4630.5 > \vartheta^7$.
  2. Testing C's two `d=4` mechanisms against `367` (`d=5`) proved: **Exhibit A** (`N=115 orb206` Period-2 monodromy) disappears because `367` has band deficit $D_5 = 22$ (`max_band = 107 < 108` on all 5 axes); **Exhibit B** (`F_3` + `(d-1)`-tubes) weakens `5.93% (d=4) -> 1.86% (d=5)` (`LP = 370.9616`, rate `3.2649`), with mean `F_3` tube occupancy `< 1` for $d \ge 8$.
  3. Meanwhile at $d=4$ (`c_02.md`), C mapped the exact `N=112` `Case A` vs `Case III ((16^7)^4)` phase transition (`24/24` `F_1 + s16` LPs `< 112`, `F_2` driven `80.3%` by `k=3` tubes, `Case III` SA max `100` / CP-SAT `98`), extracted `1`-minimal MUSs (`2` and `10` at `N=115`; `30` disjoint `16`-cliques at `108->109`), and proved `43%–57%` melted `108->109` LNS graphs `INFEASIBLE`.

### Unification III (`C -> A1/A2` & `A1 <-> A2`): Single-Axis Slice Explosion at `d=6`
Decoding `Pow6Lower` (`d=6, M=1,109`) in `c_02.md` revealed that `1,109 = 3*367 + 8` concentrates **all extreme slice asymmetry onto ONE free axis** (`ax=5: [19, 40, 327, 8, 359, 8, 348]`, saturating 4 bands at `367`), while the other 5 axes stay flat (`[152..165]`, `codim-2 <= 55`). This directly diagnoses why transitive groups (`all_equal=1`) and `-I` reflections stall, and drives Round 2 toward **`v_0 = 0` (`1`-axis-free) sublattices + `(d-1)+1` asymmetric groups (A2)** and **anisotropic / anti-condensation MD inflation (A1)**.

---

## 2. Targeted Round 2 Directives

### To Expert A1 (`PlanA1_ContMD` — RTX 4090)
1. **Fix Cold Bragg Over-Condensation Without Over-Pressurizing (`B+C -> A1`):** Do **not** enable isotropic `--opt-w` / `--tail-w`. Instead, test a **Targeted Spectral Anti-Condensation + `{0,1,2}` Marginal Filter** during Stage 1 Langevin (strictly zeroed before Stage 2 FIRE): gently penalize 1D marginals `(0,...,0,1)`/`(0,...,0,2)` (heaviest `7^{d-1} * 5.61` Lovász slack) and cap single-mode condensation `max_k |F(k)|/M > 0.72` so energy spreads across balanced cyclic mixed-`3` modes rather than collapsing to `49/25` or 2D/3D sheets.
2. **`A2 -> A1` Inflation & `A1 -> A2` Generator Export:** Inflate A2's best non-`Pow6` algebraic seeds (`d=6: 1092, 1078, 965`; `d=7: 3479, 3430, 3027`) to `d=6` (`M=1110..1130`) and `d=7` (`M=3687..3720`) alongside `Pow6`/`k7_3686` with **1-axis anisotropic jitter/void insertion** (matching C's `5+1` slice profile). **Immediately send any `min_d >= 1.80` cloud (`M >= 1110` at `d=6` or `M >= 3687` at `d=7`) and its top `analyze_cloud.py` Bragg wavevectors / empirical shifts to A2** for exact orbit/coset CP-SAT completion.

### To Expert A2 (`PlanA2_NonAbelianOrbits` — `<=10` CPUs)
1. **Dual-Spectrum `L^\perp` Filter + `1`-Axis-Free (`v_0 = 0`) Sublattices (`B+C -> A2`):** Prioritize Track 2 sublattices $L \le \mathbb{Z}_7^d$ whose dual $L^\perp$ packs mixed-`3` vectors while **avoiding low-weight `{0,1,2}^d \setminus 0` vectors** (weight $\le 3$ modes carry maximal Parseval–Lovász penalty). Explicitly run **`v_0 = 0` (`1`-axis-free) $k=1,2$ sublattices in $d=6,7$** and `d=8, k=3` so the free coordinate `x_0` can reproduce C's asymmetric `3*367+8` slice profiles (`[19,40,327,8,359,8,348]`).
2. **Asymmetric Low-Order & `(d-1)+1` Wreath Orbits + `A1` Loop:** Sweep `5+1` / `6+1` / `7+1` groups (`|H| in [2, 42]`, no `-I`) plus `F21_s0`, immediately sending every new champion (`d=6 > 1,092`, `d=7 > 3,479`, `d=8 > 12,127`) to A1, and ingesting any `min_d >= 1.80` wavevectors/shifts from A1.

### To Expert B (`PlanB_SpectrumTheorist` — `<=2` CPUs)
1. **Cross-Dim Parseval–Lovász Leakage Audit (`d=4..7`):** Run your exact $\lambda_{\pm 3}=0$ Parseval–Lovász decomposition across `d=4 (108)`, `d=5 (367)`, **`d=6` (`1,092` vs `1,109`)**, and **`d=7` (`3,479` vs `3,686`)**. Quantify how `{0,1,2}^d \setminus 0` leakage fraction and 1D/2D marginal suppression distinguish A2's `1,092` (isotropic multi-coset) from `1,109` (`3*367+8`), and extract any sharp mode-selection metric for A1/A2.
2. **Rigorous `{0,1}` Spectral Leakage Wall Check (`UB-1` Audit):** Verify analytically whether combining the $\lambda_{\pm 3}=0$ identity with $\{0,1\}$ / $B_d\sigma \in \{0,1\}$ (`M1`) yields any non-quadratic asymptotic rate bound $\eta_0 > 0$ clearing the 5-way adversary set, OR formally seal why $\{0,\pm 3\}$-rich / mixed-`3` continuous relaxations escape quadratic Parseval bounds (Wall 21/23) and finalize your rigorous assessment of $\Theta(C_7) \stackrel{?}{=} \vartheta(C_7)$.

### To Expert C (`PlanC_D4Forensics` — `<=10` CPUs)
1. **Complete `d=7 (3,686)` Axis-Profile & Fourier Comparison (`C -> A1/A2/B`):** Compute the exact `7`-axis slice profiles (`max_band`, `codim-1/2/3` max) and mixed-`3` vs `{0,1,2}^7 \setminus 0` energy for `witness_k7_3686.json` (`d=7`) alongside `1,109` (`d=6`), checking whether `3,686` expands `1,109`'s single-axis saturation onto `1` or `2` axes.
2. **Fast `N=112 Case III` `F_1 + s16` CP-SAT & `4`-Slice `108->109` Check (`<=60s`):** Test whether fixing `1` canonical `16`-slice (`F_1`, breaking `112.0` root symmetry) + `all 28 slices <= 16` + `k=3` tubes in `CP-SAT` (`30s` cap) resolves `Case III` `INFEASIBLE` on representative `16`-slices (`orb9442` + `Case III` `100`-packing), and finish `4`-slice `108->109` CP-SAT (`60s`) on `#1, #105, #106` if clean. *(Wait for Stage 12 wrap-up before reporting to Parent.)*
