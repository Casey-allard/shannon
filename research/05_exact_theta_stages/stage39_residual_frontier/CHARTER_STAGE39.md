# Stage 39 Charter — Residual-Frontier Attack on Exact $\Theta(C_7)$

**Date:** December 13, 2026  
**Repository:** `/home/callard/shannon` (`Casey-allard/shannon`, `main` at `0284d36` / Rev 92)  
**Workspace:** `/home/callard/shannon/research/05_exact_theta_stages/stage39_residual_frontier/`  

## 1. Sole North Star (Zero Inconsequential Sprawl)
Determine the **exact asymptotic Shannon capacity of the 7-cycle**:
$$\Theta(C_7) \;:=\; \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} \;=\; \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}.$$
Certified ground-truth corridor (`ShannonC7/Main.lean`, 74 files, 20,010 theorems, `0 sorry`, strictly read-only):
$$3.258840066218353 \;\text{(Lean 4)} \;<\; 3.2588407547461085 \;\text{(audited } d=700 \text{)} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.317667207394095.$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain open.

## 2. Explicit User Mandate for Stage 39
1. **Attack ALL 4 Residual Targets in Parallel** (plus any genuinely new zero-sprawl mechanisms invented in our Phase-0 all-7-chair blackboard think tank!):
   - **Target 1 (`Q1`):** Resolve the sole remaining $e^{-0.010231 n}$ low-weight (`wt <= 1`, `gen20 Thm S65(b)`) blocks of $\mathrm{Las}_2(C_7^{\boxtimes n})$ — deciding $\lim_n \mathrm{Las}_2(C_7^{\boxtimes n})^{1/n} < \vartheta_7$ vs. $= \vartheta_7$, and engineering `Las_3` / even-6-body / $C_5^{\boxtimes 2m}$-calibrated escalations if `Las_2` closes at $\vartheta_7$.
   - **Target 2 (Supermodular Non-PSD Spectral Points in $\Delta(\mathcal{G})$):** Test even-order $k = 4$ entangled Krein nuclear norms (building on Stage 38 `Thm D2-2` $\|W^{\otimes n}\|_{\pi,\mathbb{C}} = (3\sqrt{3}/2)^n$) and invent brand-new strictly supermodular, non-rank, non-tracial, non-PSD multiplicative functionals escaping `CS38-Submod-Wall` + `Lemma A38-1`.
   - **Target 3 (Irreducible High-Dimensional Primal Constructions):** Move beyond `H_6` (`H6-BALANCE`), single lattices (`3.2141`), and `B_343` (`RIGID-343`) via irreducible $d_0 \ge 8$ multi-port books, exponentially-many-letter / growing-codimension $k(n) \to \infty$ hierarchical packings, and settling open $\alpha(C_7^5[H_{(1,1,2,2,3)}]) \in [343, 378]$ as a potential port-rich seed.
   - **Target 4 (Unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ & Nonlinear `NL-1` Bridge):** Close the reducible / $\mathcal{E}_2(M) \ge 1$ hole-graph clique number $\omega(\mathrm{Cay}(\mathbb{F}_7^r, Z(M)))$ gap from Stage 38 Door 8 while connecting cleanly to prior `Stage 25–32` machinery (`Thm S26-B1/B2`, `Prop R32-6`, `LP_tile`) and nonlinear `NL-1`!
2. **Full 38-Stage Historical Review First:** Audit ALL local & GitHub history before writing compute code so ZERO already-closed math is repeated and EVERY already-proved historical theorem is cross-pollinated into Stage 39.
3. **Adversarial Direction Audit + Live All-7-Chair Blackboard Think Tank:** Expert theorists + `Claude Opus 5.5 High` adversarial advisor actively challenge sprawl, cross-pollinate across all 4 targets, and engineer concrete solutions.
4. **ZERO Arbitrary Research Limits, Gates, or Kill Tests:** Full open-ended mathematical depth; mandatory calibration on $C_5^{\boxtimes 2m}$ (`Gate G1`) and size-matched random-MIS null controls (Stage 38 methodological law).

## 3. Strict Hardware & Repository Hygiene
- **ZERO LOCAL GPU USAGE:** Prefix EVERY compute command with `CUDA_VISIBLE_DEVICES=""` (external job owns local RTX 4090). `Vast.ai = NO-GO`.
- **CPU Thread Cap:** Total swarm CPU strictly `<= 24T`.
- **Clean Workspace:** `TMPDIR=/home/callard/shannon/scratch` (leave empty!), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, delete compiled binaries before `[done]`.
- **Read-Only Protection:** NEVER modify `ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `/mnt/nvme2tb/`, `shannon/`, or `research/stage1..38/`.
