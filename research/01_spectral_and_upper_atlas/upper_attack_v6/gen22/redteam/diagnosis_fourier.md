# Surgical Obstruction Diagnosis — Gen 22 Phase A, Track Fourier (`#368`)

**Standalone Audit Script:** [`audit_gen22_fourier_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/redteam/audit_gen22_fourier_a.py) (**`12.00s`**, 1T, `RAYON_NUM_THREADS=1`, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero cross-track imports).

**Overall Verdict:** **PASS WITH 1 SURGICAL NUMBER-THEORETIC PATCH (`F22-1`)** — `Thm G70(a)–(c)` (exact $\dim=2$ contraction through $w_0^{(2)} = 7$ and sharp cutoff $\kappa_7^{(2)}(8) = 1.000000$) is 100% independently certified down to an explicit zero-solver-trust Lovász primal at $w = 8$; `Thm G71(a)`'s $14\mathbb{Z}$ integrality law requires the explicit rate condition **$n > 2r$** alongside $W_r \cap E = \{0\}$.

---

## 1. Mandatory Surgical Patch for Phase D

### Patch `F22-1` (Missing $n > 2r$ Hypothesis in `Thm G71(a)` $14\mathbb{Z}$ Law, L40)
- **Minimal Counterexample:** `gen22_fourier_report.md` L40 states: *"Whenever $W_r \cap E = \{0\}$ (`6/6` dual-edge-free codes), $7^r T_{123}(W_r) \in 14\mathbb{Z}$."* However, on Wild's **100% dual-edge-free** `EF(8,4)` (`|W_4 \cap E| == 0`, $n = 8, r = 4$):
  - $\sum_{s \neq 0} G_{C_n}(s) = 691{,}908 \equiv 0 \pmod{14}$ **still holds**,
  - YET $7^4 T_{123}(W_4) = \mathbf{-316} \equiv \mathbf{6 \equiv -1 \pmod 7}$ (**NOT** in $14\mathbb{Z}$!).
- **Root Mechanism:** Expanding $7^r \prod_{j=1}^3 (\rho_j - 1)$ using $Z_1 Z_2 Z_3 = -7$ and $v_{\mathfrak{p}}(Z_j) = 1$ gives:
  $$7^r \prod_{j=1}^3 (\rho_j - 1) \;=\; \frac{(-7)^n}{7^{2r}} - \frac{\sum (Z_i Z_j)^n}{7^r} + \sum Z_j^n - 7^r.$$
  All `6/6` dual-edge-free codes tested in `verify_gen22_fourier.py` (`EF(5,2), EF(7,3), EF(10,4), EF(12,5)`) had **$n > 2r$**, where $(-7)^n / 7^{2r} \equiv 0 \pmod 7$, forcing $7^r \prod(\rho_j - 1) \equiv 0 \pmod{14}$ and hence $7^r T_{123}(W_r) \in 14\mathbb{Z}$. At the boundary $n = 2r$, $(-7)^{2r}/7^{2r} = +1$, shifting $7^r T_{123}(W_r)$ to $\mathbf{-1 \pmod 7}$ (still even, $7^r T_{123} \equiv 6 \pmod{14}$).
- **Concrete Patch:** Qualify `Thm G71(a)`'s $14\mathbb{Z}$ law with **$W_r \cap E = \{0\}$ AND $n > 2r$** (which holds automatically for every near-Lovász code $R_W \approx 0.3837 < 1/2$, and notes exact $-1 \pmod 7$ shift at $n = 2r$).

---

## 2. Independently Certified Pillars (PASS)

1. **`Thm G70(a)–(c)` (Exact $\dim = 2$ Contraction & Sharp Cutoff $w_0^{(2)} = 7$) — 100% PASS:**
   - Verified completeness of `[I_2 | A]` over the `24` sign-pairs covering all `48` nonzero vectors of $\mathbb{F}_7^2$.
   - **$w = 6$ exhaustive (`17,550` codes, `207` AF, `2,696` radial LPs):** Exact global max `1137.959852 == 343 * TH7` ($\kappa_7^{(2)}(6) = 343/\vartheta_7^5 = 0.853356$).
   - **$w = 7$ ZERO-DEDUP (`98,280` codes):** `93,240` non-AF obey $B_{\alpha_1} \le 4409.53 < 4424.15 = \vartheta_7^7$; ALL `5,040/5,040` AF achieve tangent-cone gain $\ge +0.313335$; **explicit finite-step verification** on the worst-gain AF code across all `16,807` cosets confirms $\min_x \Psi(x) \ge -1e-11$ and $\vartheta \le 4424.112468 < 4424.148958 = \vartheta_7^7$.
   - **$w = 8$ `H_{8,2}^*` ZERO-SOLVER-TRUST PRIMAL EXTRACTION:** Verified `max|psi6[z]| = 8.9e-16` across all `2,280` zero cosets AND explicitly reconstructed a valid Lovász primal $P$ on $C_7^8[(H_{8,2}^*)^\perp]$ with $P(0) = 1$, $\max_{e \in E}|P(e)| = 3.0\times 10^{-13}$, $\widehat{P} \ge 0$, $\widehat{P}(0) = \vartheta_7^8$, certifying $\kappa_7^{(2)}(8) = 1.000000$ with zero solver trust. *(Note: this particular Lovász primal has $\min P = -0.2897 < 0$; your report properly claims $\vartheta = \vartheta_7^8$ rather than $\vartheta'$ on $H_{8,2}^*$.)*
   - **$C_5$ Gate `G1`:** $\kappa_5^{(2)}(4, 5, 6) = 1.000000$ exact (`< 1e-9`).
2. **`Thm G71(b)–(c)` — PASS:** Independently verified $C_5$ Gate `G1` $U_2^{+1..3}$ active-ball rank deficiency climbing `0.0% -> 24.0% -> 33.6%` (sealing bare rank-deficiency upper bounds) and Pigeonhole / PFR boundary honesty.
