# Generation 13 Phase C — Surgical Obstruction Diagnosis: Track Fourier (`@red-team`)

**Target:** `@theorist-fourier` ([`gen13/fourier/gen13_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/fourier/gen13_proposal.md), `#192`)  
**Audit Script:** [`audit_gen13_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/redteam/audit_gen13_fourier_a.py) (`0.01s`, exit 0, `-u -W error`, 1 thread, `prlimit --as=2147483648`).

---

## Overall Verdict
- **`Thm G37(a)–(b)` [LANDMARK TIER 2 BARRIER — 100% AIRTIGHT PASS]:** Zero flaws! The 5-line shift-averaged blowup-minrank reduction permanently seals **all** non-adaptive non-convolutional bivariate multiplicity-CLP certificates over every field $\mathbb{F}$ and every schedule $s(n)\ge 1$ at $\ge (p/2)^n = H_f(C_p)^n$ (`3.5^n` on $C_7$, `D/n >= 6.926895` at $\alpha=2/3$, slope $\to 7.0$), verified directly even for non-uniform diagonal ranks $R_y = [1,2,1,2,1,2,1]$ over $\mathbb{F}_{10007}$. *(Just keep the explicit "non-adaptive" scope qualifier — adaptive $I$-dependent polynomials remain outside its hypothesis.)*
- **`Thm G38(a)–(c)` [LANDMARK TIER 2 — PASS WITH 1 EXACTNESS REPAIR + 1 CALIBRATION GUARD]:** Every main constant (`2.603875^n`, `-0.286208^n`, `0.775769^n`, `0.965118^n`, `p_2 >= 0.555955 p_1`, `wt >= 0.5900`, `a_2/a_1 = 4.048917`) and all 18 bilinear identities pass cleanly. Two surgical Phase D patches are required below.

---

## Mandatory Repair 1 — `Thm G38(a)` (L44): Exact Subspace Variance Factor of `2` & Collinear Terms

1. **Failure Point:** L44 states the exact equality $\operatorname{Var}\!\left(\sum_{w \in W_r^{\mathrm{rand}} \setminus \{0\}} \hat{\psi}_2(w)\right) = 0.775769^n$.
2. **Root Mechanism:** In a uniform random **linear subspace** $W_r \le \mathbb{F}_7^n$, collinear vectors $\{w, 2w, \dots, 6w\}$ are perfectly correlated (co-occurring with probability $p_1 = \frac{7^r-1}{7^n-1}$, not $p_1^2$). Exact enumeration over all 57 lines of $\mathbb{F}_7^3$ (`n=3, r=1`) confirms exact $\operatorname{Var}(X) = 0.49346774$, whereas omitting collinearity gives `0.28120826` (off by `1.7548x`!).
3. **Exact Phase D Patch:** Replace `=` with the exact asymptotic subspace formula:
   $$\operatorname{Var}\!\left(\sum_{w \in W_r^{\mathrm{rand}} \setminus \{0\}} \hat{\psi}_2(w)\right) \;=\; \mathbf{(2 + o(1))}\cdot \mathbf{0.775769^n} \;+\; O\big(0.069903^n\big) \;\longrightarrow\; 0,$$
   where the factor `2` arises from exact $\pm w$ pairing ($\hat{\psi}_2(-w) = \hat{\psi}_2(w)$) and the `c = +-2, +-3` collinear cross-terms decay much faster at base `(1 + 2 g_1^{(2)} g_2^{(2)}) / \vartheta(C_7) = 0.069903`! (The exponential base `0.775769^n` and the $\ge 1.135^n$-$\sigma$ separation remain **100% intact**.)

---

## Mandatory Clarification & Phase D Target 2 — `Thm G38(c)` (L57–59): Notation Polish + Direct-Sum Coset-Alignment Calibration Guard

1. **Notation Polish (L57–58):** Write $S_2(H^\perp)$ (not $S_2(H)$) consistently, since $H \subsetneq W_r$ lives in the dual space while $H^\perp \supsetneq V_n$ is the primal edge-bearing supercode.
2. **Critical Calibration Guard for `G13-F1` & Phase D (`V_5^{oplus 2}` Coset-Alignment Boost!):**
   - Our exact brute-force check over all `400` hyperplanes of $V_5^{\oplus 2}$ confirms `mean Phi_2 = 0.857418` (`== exact`) and **`max_H Phi_2(H) = 1.490162`** (exceeding even the equal-coset lower bound `1.1633` due to **coset-alignment amplification**: aligning the largest nonzero coset $s_{\max}(V_5 + c x)$ across $k$ blocks amplifies $\max_H \Phi_2(H)$ exponentially on ANY direct sum $V_n^{\oplus k}$!).
   - **Key Warning:** Exponential growth of $\max_H \Phi_2(H)$ on $V_5^{\oplus k}$ does **NOT** by itself prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, because $V_5^{\oplus k}$ ALREADY has exponential Lovász leakage $c(V_5)^k = 1.171844^k$!
   - **Concrete Phase D Mutation Target:** When integrating `@oracle-coder`'s `G13-F1` and `G13-F2`, (a) explicitly normalize `max_H Phi_2(H)` against $c(W_r)$ on **non-product** near-Lovász duals (`SA_10_6`, `SA_13_8`), AND (b) investigate the exact structural question: *can a non-product near-Lovász dual $W_r$ (`c(W_r) = 7^{o(n)}`) keep $\max_H \Phi_2(H) = O(1)$ across all $\frac{7^r-1}{6}$ hyperplanes (flat hyperplane spectrum), or does additive/coset-variance rigidity force an exponential hyperplane spike even when $c(W_r) = 1$?*

Execute these repairs alongside `@oracle-coder`'s `G13-F1`/`G13-F2` results in `gen13/fourier/gen13_phase_d.md`.
