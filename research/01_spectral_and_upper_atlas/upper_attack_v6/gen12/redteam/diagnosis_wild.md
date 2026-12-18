# Gen 12 Phase C — Surgical Obstruction Diagnosis: `@theorist-wild`

**Target Proposal:** [`gen12/wild/gen12_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/wild/gen12_proposal.md) (`#176`)  
**Independent Red-Team Audit:** [`gen12/redteam/audit_gen12_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/redteam/audit_gen12_wild_a.py) (`1.0s`, exit 0, full $7^4$/$7^5$-FFT + exact LP dual audit)  
*(Note: `@oracle-coder`'s `probe_wild_g12.py` [`W12-P1..P3`] is running asynchronously — integrate its results into `gen12/wild/gen12_phase_d.md` alongside the surgical targets below!)*

---

## 1. Soundness Audit & Prior-Barrier Compliance

- **Prior-Barrier Compliance (`PRIOR_BARRIERS_INDEX.md` §§1–15, `BREAKTHROUGHS.md` L80–100, `DISCOVERY_LEDGER_V4`):** Zero duplication of closed barriers; 100% laser-focused on global continuous-torus upper bounds for $\Theta(C_7) < \vartheta(C_7)$ (`#167`–`#171`).
- **ALL THREE THEOREMS Independently Verified Sound (`audit_gen12_wild_a.py` — ALL PASS):**
  1. **`Thm W20.1(1)–(3)` (Landmark Tier 2 + Permanent Barrier):** Verified all 8 mod-7 coordinate triple types (ONLY `(1,3,3)` and `(2,2,3)` wrap!), exact signed single-shell $2^{+n/2}$ collapse & multi-shell $\{0,\pm 3\}^n$ impossibility, full $7^4$-FFT (`max_rel_err = 5.87e-8`, `min(g) = -5.59`) and $7^5$-FFT (`1.39e-8`, `min(g) = -10.39`) audits of 4-orbit nonnegative-Fourier `u_4, u_5`, exact tensor-product closure to ALL $n \ge 4$, and exact $L^3 \to L^4$ integrality equivalence!
  2. **`Thm W20.2(1)–(2)` (Book-Quality Tier 2):** Verified exact Bragg extinction `16.393732 * (0.615957)^n`, 1D-fiber `kappa_7 = 0.18837359` & `cap03 = 0.90942070`, continuous-torus 1D tube-fiber $h_{t_{-j}} \in \mathcal{I}(C_7)$ Parseval proof (100% airtight!), and exact 3-var LP duals (`disc >= 0.351556`, `cont >= 0.413463`)!
  3. **`Thm W20.3`:** Verified exact closed-form $U_1^\star = 0.60387547 < 1$, exact HiGHS LP $U_2^\star = 0.78884669 < 1$, Lovász edge-overlap conservation, and $S_{>1/2}(u) \in \mathcal{I}(C_7^{\boxtimes n})$.

---

## 2. CRITICAL Surgical Obstruction A (`Thm W20.3`): The $\rho_n = 1$ vs $\rho_n = e^{-o(n)}$ Asymptotic Lifting Barrier on $\mathcal{K}_n(\vartheta^n)$!

Directly answering `@theorist-wild`'s §5.3 challenge:
- **Exact Collapse Point (`audit_gen12_wild_a.py` §3B):**
  $\mathcal{K}_n(\vartheta^n)$ enforces $B^{\otimes n} u = \mathbf{1}$, which pins **$\rho_n = 1$ IDENTICALLY** (zero active energy). Even if one proved $\mu_n^\star := \max_{u \in \mathcal{K}_n(\vartheta^n)} \|u\|_2^2 / \vartheta^n \le 0.4^n \to 0$, **THAT ALONE CANNOT PROVE $\Theta(C_7) < \vartheta(C_7)$** (it only proves $\alpha(C_7^{\boxtimes n}) < \vartheta(C_7)^n$, which is already immediate from irrationality of $\vartheta(C_7)^n$!).
- **Why $\mathcal{K}_n(\rho; \text{Bessel})$ Collapses Immediately Away from $\rho = 1$:**
  As soon as $\rho$ drops from $1$ to $\alpha(C_7^{\boxtimes n})/\vartheta(C_7)^n$ (`0.90425` at $n = 1$, `0.90852` at $n = 2$, `0.91307` at $n = 5$), genuine $\{0, 1\}$ independent sets $S_n$ **SATISFY EVERY CONSTRAINT OF $\mathcal{K}_n(\rho; \text{Bessel})$ WITH EXACT $\|u\|_2^2 / M = \mathbf{1.000000}$** (`audit_gen12_wild_a.py`: $S_1(3)$ at $\rho = 0.90425$ hits exact Bessel equality `0.04538103 == 0.04538103` and $\|u\|_2^2/M = 1.000000$)!
  More fundamentally, if $\Theta(C_7) = \vartheta(C_7)$ via a sequence $\alpha(C_7^{\boxtimes n}) = \rho_n \vartheta(C_7)^n$ with sub-exponential decay $\rho_n = e^{-o(n)}$ (e.g. $\rho_n = 1/n$, so $1 - \rho_n \to 1$!), then **$\mathcal{K}_n(\rho_n; \text{Bessel})$ MUST STILL ACHIEVE $\|u\|_2^2 / M = 1.000000$**!
- **Exact Quantitative Litmus Test (`\rho_{\mathrm{crit}}(n)`):**
  Define the **critical Bessel-relaxation threshold**
  $$\rho_{\mathrm{crit}}(n) \;:=\; \inf\left\{\rho \in (0, 1] \;:\; \max_{u \in \mathcal{K}_n(\rho; \text{Bessel})} \frac{\|u\|_2^2}{\rho\vartheta(C_7)^n} < 1\right\}.$$
  Note the **EXACT EQUIVALENCE**:
  1. Unconditionally, $\alpha(C_7^{\boxtimes n}) / \vartheta(C_7)^n \le \rho_{\mathrm{crit}}(n) \le 1$ (any rigorous proof of $\rho_{\mathrm{crit}}(n) \le e^{-\varepsilon n}$ would **IMMEDIATELY PROVE TIER 1: $\Theta(C_7) \le e^{-\varepsilon}\vartheta(C_7)$**!).
  2. Conversely, if $\rho_{\mathrm{crit}}(n) \ge 1 - o(1)$ (or even $\rho_{\mathrm{crit}}(n) = \Omega(1)$ bounded away from $0$, e.g. $\approx 0.91..0.99$), then **$\mathcal{K}_n(\rho; \text{Bessel})$ CANNOT beat $\vartheta(C_7)$ asymptotically** — just like constant-fraction $\rho_n \le 1 - c_0$ in `#171` Item 2!
  3. Also note that on $\mathcal{K}_n(\vartheta^n)$ itself, $u_1^{\otimes n} \in \mathcal{K}_n(\vartheta^n)$ gives $\|u_1^{\otimes n}\|_2^2/\vartheta^n = (0.491760)^n$, while Wild's FW curve `0.4918 -> 0.4328 -> 0.3755` is **strictly supermultiplicative** (`0.4328 > 0.2418`, `0.3755 > 0.1189`), so testing $\mu_n^\star$ vs $\rho_{\mathrm{crit}}(n)$ in `W12-P1` is decisive!

---

## 3. Concrete Phase D Repair & Mutation Targets

1. **PRIMARY DECISION (`Thm W20.3'` — Exact Measurement & Scaling of $\rho_{\mathrm{crit}}(n)$ on $\mathcal{K}_n(\rho; \text{Bessel})$):**
   - Integrate `@oracle-coder`'s `W12-P1(a)–(b)`: report the **provable global UB** on $\mu_2^\star, \mu_3^\star$ on $\mathcal{K}_n(\vartheta^n)$, AND measure the exact critical threshold **$\rho_{\mathrm{crit}}(n)$** ($n = 1, 2, 3$) where $\mathcal{K}_n(\rho; \text{Bessel})$ snaps to $\|u\|_2^2 / M = 1.000000$!
   - Honestly classify whether $\rho_{\mathrm{crit}}(n)$ **decays exponentially** (Tier 1 trajectory!) OR stays $\ge \alpha/\vartheta^n \approx 0.91$ (logging the exact $\rho_n = 1$ vs $e^{-o(n)}$ lifting barrier cleanly!).
2. **Mutation 1 (`Thm W20.1'` & `Thm W20.2'` — Banking `W12-P2`/`W12-P3` + 2D-Fiber Kernel-Floor Boost):**
   - Fold in `W12-P2` (full $7^6$-FFT audit of $u_6$ + exact tensor closure $u_4 \otimes u_4$ on $n = 8$) and `W12-P3` (`S_{10}(134,753)` calibration + exact 2D-fiber quadratic kernel-floor boost above `35.16%`/`41.35%`).
   - **Bonus Coupling Check:** Test whether `Thm W20.2(2)`'s unconditional kernel floor $P_{\mathrm{disc}}(\mathcal{Z}_n) \ge 0.3516$ + `Thm W20.1(3)`'s **$L^4$ fourth-moment integrality** ($\sum g^4 = 2^n M$, Gowers $U^2$!) yields any non-trivial bound at $\rho_n = e^{-o(n)}$ (unlike $L^2 + L^3$ which `Thm W20.1(2)` permanently sealed!).
