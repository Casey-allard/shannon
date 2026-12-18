# Surgical Obstruction Diagnosis — Gen 21 Phase A, Track Wild2 (`#351`)

**Standalone Audit Script:** [`audit_gen21_wild2_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/redteam/audit_gen21_wild2_a.py) (**`5.24s`**, 1T, `RAYON_NUM_THREADS=1`, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero cross-track imports).

**Overall Verdict:** **PASS WITH SURGICAL PATCHES (`W2-21-3`, `W2-21-2`, plus minor polishes `W2-21-1`, `W2-21-4`)** — all core theorems (`Thm W2-1`, `Thm W2-2`, `Thm W2-3`) are mathematically sound and independently verified, with one real algebra inversion bug (`W2-21-3`, whose fix actually *strengthens* the singular-value floor!) and one quantifier slip (`W2-21-2`) to patch in Phase D.

---

## 1. Mandatory Surgical Patches for Phase D

### Patch `W2-21-3` (Real Algebra Inversion in `Thm W2-2(a).1` L33 & `verify_gen21_wild2.py` L311 — STRICTLY STRENGTHENS THEOREM)
- **Bug:** Line 33 of `gen21_wild2_report.md` claims $\sigma_{\min}(E_{\mathcal{A}_n}) \ge \sqrt{7^n / \widehat{K_L^{\otimes n}}(0)} = \sqrt{\vartheta(C_7^c)}^n \approx 1.452555^n$, and `verify_gen21_wild2.py` L311 checks `sfloor = TH7C ** (0.5 * n)`.
- **Root Mechanism:** Since $\widehat{K_L^{\otimes n}}(0) = \vartheta(C_7^c)^n$ and $\vartheta(C_7)\vartheta(C_7^c) = 7$, the ratio is:
  $$\sqrt{\frac{7^n}{\widehat{K_L^{\otimes n}}(0)}} \;=\; \sqrt{\frac{7}{\vartheta(C_7^c)}}^n \;=\; \mathbf{\sqrt{\vartheta(C_7)}^n \;\approx\; 1.821446^n} \;\neq\; \sqrt{\vartheta(C_7^c)}^n \approx 1.452555^n.$$
  The verification assertion `smin >= TH7C**(0.5*n)` passed silently only because `1.452555^n < 1.821446^n`.
- **Verified Stronger Floor:** `audit_gen21_wild2_a.py` confirms `S1..S4` satisfy the true stronger floor $\sqrt{\vartheta(C_7)}^n$:
  - `S1`: `1.856082 >= 1.821446`; `S2`: `3.510482 >= 3.317667`; `S3`: `7.128846 >= 6.042953`; `S4`: `15.640827 >= 11.006916`.
- **Patch:** Replace $\sqrt{\vartheta(C_7^c)}^n \approx 1.452555^n$ with $\sqrt{\vartheta(C_7)}^n \approx 1.821446^n$ in `gen21_wild2_report.md` L33 and `verify_gen21_wild2.py` L311.

### Patch `W2-21-2` (Overbroad Quantifier in `Thm W2-1(b).1` L19)
- **Minimal Counterexample:** Line 19 states *"Every independent set $I \subset C_7^{\boxtimes n}$ admits a maximal 2-packing fingerprint $F \subseteq I$ ... forcing $|I|/|F| \ge (\Theta(C_7)/\vartheta(C_7^c))^n \ge 1.544534^n$."* Even optimal $S_1 \subset C_7$ (`|I| = 3, |F| = 2`) has $|I|/|F| = 1.5000 < 1.544534^1$ (and $|I| = 1$ has ratio `1.0`).
- **Root Mechanism:** $\Theta(C_7) = \sup_n \alpha(C_7^{\boxtimes n})^{1/n}$ upper-bounds $\alpha(C_7^{\boxtimes n})^{1/n}$ for finite $n$ (not lower-bounds it), and arbitrary $I$ can be small.
- **Patch:** State the exact inequality $|I|/|F| \ge |I|/\vartheta(C_7^c)^n$, yielding $|I|/|F| \ge (\gamma/\vartheta(C_7^c))^n$ for any $I$ with $|I| \ge \gamma^n$ (and $(1.544534 - o(1))^n$ along capacity-achieving families).

### Minor Polishes (`W2-21-1`, `W2-21-4`)
- **`W2-21-1` (`Thm W2-1(a)` L12):** Replace opaque citation "`Thm 1`" with **Bukh–Cox (2019)** fractional Haemers multiplicativity $H_f^{\mathbb{F}}(C_7^{\boxtimes n}) = 3.5^n$, and specify that `sr` refers to $\boxtimes$-closed $\mathcal{M}_s^T$-fitting slice rank (`Thm W26.1`).
- **`W2-21-4` (`Thm W2-2(a).3` L35):** Note that exact linear active-ball skip counts (`61/343` in Wild2 vs `64/343` in Oracle `#354` vs `60/343` in Fourier `#355`) vary slightly (`60–64/343`) with boundary-shell tie-breaking of $w_L(\omega)$ and code-generator choice, while the linear (`~18–30%`) vs nonlinear (`0%`) dichotomy is completely robust.

---

## 2. Independently Verified Pillars (PASS)
- **`Thm W2-1(a),(c)`:** Lexicographic blowup $\vartheta'(C_7[\overline{K_2}])/2 = 3.317667 == \vartheta(C_7)$, $C_7^2$ shift-averaging subsets (`Lee_R<=3: 14.5218`, `Nbar(0): 11.8008`, `Subcube: 12.2500 >= 11.0069`), and Pair-Link Gate `G1` failure (`C_5: 2.0 < sqrt(5)`, `C_5^2: 4.0 < 5.0`) verified.
- **`Thm W2-2(a2),(b),(c)`:** `EF(5,2)` covers `343/343` cosets with exact Lovász mass `49.000000 (< 1e-10)`; full-clique `KS_2(C_5)=2, KS_2(C_7)=3, KS_2(C_7^2)=10.5`; analytic $\rho = 1/2$ primal verified strictly on BOTH $C_7^2$ and $C_7^3$ (`min_cc = 0.1875 >= 1/16`), sealing $\lim_n \mathrm{KS}_2(C_7^{\boxtimes n})^{1/n} = 3.5$; `W3_weak = 5.978124` verified.
- **`Thm W2-3(a)-(b)`:** **Explicit triple-sum evaluation** of the mod-7 wraparound winding-number formula with $(-1)^{(\tilde{u}_j+\tilde{v}_j+\tilde{w}_j)/7} 8\cos\cos\cos$ matches $(1-p_n)(1-2p_n)$ to **`< 1e-12`** on `S1` and `S2`; $n^* = 13$ sign flip, negative 1D Lee-Plotkin spectrum, Wiener $L^1$ (`1.000` LIN vs `1.60644^n` NL), and additive energy identity all independently confirmed.
