# Stage 40 Charter — Mixed-Pair `Las_2`, Non-Submodular Spectrum Cracks, Diagonal-Cube `(1,1,1)` Stacked-$A_2$-Sheet Geometry, & `T4-DenseV`

**Date:** December 13, 2026  
**Repository:** `/home/callard/shannon` (`Casey-allard/shannon`, `main` at `2398a87` / Rev 94)  
**Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage40_mixed_las2_and_diagonal_cube/`  

## 1. Sole North Star (Zero Inconsequential Sprawl)
Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
Certified ground-truth corridor (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only):
$$3.258840066218353 \;\text{(Lean 4)} \;<\; 3.2588407547461085 \;\text{(audited } d=700 \text{)} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394095.$$

## 2. User-Approved Stage 40 Four-Move Architecture
1. **Move 1 (Flagship Dual/Barrier Decision — Mixed-Pair-Supported `Las_2` on $G_{27}^{\boxtimes n}$ & $C_7^{\boxtimes n}$):** Direct follow-up to Stage 39 `Consequence A39-1` (`T1-OR-SEAL`, proving ALL OR-supported `Las_2` primals cap at $3^n$ on $C_7$ & $7^n$ on $G_{27}$). Build a mixed-pair-supported type-symmetric `Las_2` LMI on $G_{27}^{\boxtimes n}$ (2-class Bose–Mesner algebra!) and $C_7^{\boxtimes n}$: rate `= 9` on $G_{27}$ proves `Conj L_\infty` on a graph with a KNOWN gap ($\Theta \le 7 < 9 \implies$ pivot off fixed-level SOS for $C_7$!), while a stall + all-$n$ dual delivers the first Lasserre gap detector and template for $C_7$!
2. **Move 2 (Three Newly Exposed Non-Submodular Spectrum Cracks):** (a) The **$\pm 1$ $\ell_p$-contractive orthogonal-representation sector** newly exposed by Stage 39 joint Audit A+B refutation `B39-2` ($P_{1,2} = \frac{1}{2}\begin{pmatrix}1 & \pm 1 \\ \pm 1 & 1\end{pmatrix}$); (b) **non-product** oblique idempotents (`Stage 29 Open Lemma S29-Tracial-Mult`, surviving product `T2-2(c)`); and (c) ordinary-sum crossing decompositions `R1` ($\widetilde{Q}(T) < \widetilde{\operatorname{sr}}(T)$ on high-flattening-rank $s \ge 4$ tensors), strictly enforcing paper gates (`\overline{K_m}=m, C_5=\sqrt{5}, F(\overline{C_7}) > 2.1099164, \boxtimes`-submultiplicativity).
3. **Move 3 (User-Requested Diagonal-Cube `(1,1,1)` Stacked-$A_2$-Sheet Geometry on $C_7^{\boxtimes 3m}$ & $(\mathbb{R}/3.5\mathbb{Z})^{3m}$):** Investigate the exact `(1,1,1)` body-diagonal projection of the 3-cube (`000/111` fused at center, surrounded by the 6 outer hexagon corners $\leftrightarrow$ 7 stacked $A_2/7A_2$ hexagonal sheets $S_0,\dots,S_6$ with $\Delta s = 0, \pm 1, \pm 2$ and ONLY the single `000 <-> 111` spoke at $\Delta s = \pm 3$!) — BOTH as a continuous $3m$-dimensional diagonal-tucking helical primal mechanism (beyond Astra6.2's `W_6 = 3` and single fixed-sum layer!) AND as a diagonal-slice dual obstruction, calibrated strictly on $C_5$ (`Gate G1`) and size-matched random-MIS null!
4. **Move 4 (Landmark Sub-Problem — `Open Lemma T4-DenseV` via Flag-Adapted `Thm T4-BUT` Duals):** Close the final 100% dense-column shear gap (`r >= 22, s < 0.0993 r`) using flag-adapted `Thm T4-BUT` duals AND recheck `S26-C13-1` under Audit A's corrected $0.3837 r$ rank bound ($M=[[0,2],[2,2]]$) toward unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!

## 3. Strict Hygiene & Methodology
- **ZERO arbitrary research limits, fail-closed gates, or 1-minute quick kills.**
- **ZERO LOCAL GPU USAGE:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (`Vast.ai = NO-GO`), CPU cap `<= 24T` total across swarm.
- **Clean Workspace:** `TMPDIR=/home/callard/shannon/scratch` (leave empty), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, delete binaries before `[done]`.
- **Read-Only Protection:** NEVER modify `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or `research/stage1..39/`.
