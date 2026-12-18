# Surgical Obstruction Diagnosis — Gen 22 Phase A, Track Wild2 (`#370`)

**Standalone Audit Script:** [`audit_gen22_wild2_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/redteam/audit_gen22_wild2_a.py) (**`1.55s`**, 1T, `RAYON_NUM_THREADS=1`, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero cross-track imports).

**Overall Verdict:** **PASS WITH 1 NORMALIZATION FIX (`W2-22-1`) + 2 MINOR POLISHES (`W2-22-2`, `W2-22-3`)** — all three core theorems (`Thm W2-6`, `Thm W2-7`, `Thm W2-8`) are mathematically sound and independently verified, including the 8-line Touchard–Poisson permanent seal of $\mathrm{KS}_{o(n)}(C_7^{\boxtimes n}) \to 3.5$ and the all-$n \ge 4$ Kronecker snap of full `KS_2^+`.

---

## 1. Surgical Patches for Phase D

### Patch `W2-22-1` (Gowers $U^3$ Normalization Exponent in `Thm W2-6` L31)
- **Minimal Counterexample:** Line 31 writes $G_3(I) := \sum_{h \in \mathbb{Z}_p^n} E(I \cap (I - h)) = p^{3n}\|\mathbf{1}_I\|_{U^3}^8$. On the full group $I = \mathbb{Z}_7^1$ ($\|\mathbf{1}_I\|_{U^3} = 1$), $G_3(\mathbb{Z}_7^1) = 7 \cdot 7^3 = \mathbf{7^4 = p^{4n}} \neq 7^3 = p^{3n}$.
- **Root Mechanism:** $\|\mathbf{1}_I\|_{U^3}^8 = \mathbb{E}_h \|\mathbf{1}_{I \cap (I - h)}\|_{U^2}^4 = \frac{1}{p^n}\sum_h \frac{E(I \cap (I - h))}{p^{3n}} = p^{-4n} G_3(I)$, so $G_3(I) = \mathbf{p^{4n}}\|\mathbf{1}_I\|_{U^3}^8$. (All dimensionless ratios $G_3(I)/M^4$ in Table W2-6 are 100% unaffected.)
- **Patch:** Replace $p^{3n}\|\mathbf{1}_I\|_{U^3}^8$ with $p^{4n}\|\mathbf{1}_I\|_{U^3}^8$ in `gen22_wild2_report.md` L31.

### Minor Polishes (`W2-22-2`, `W2-22-3`)
- **`W2-22-2` (`Thm W2-8(a)` L109):** Remove the informal draft aside `", wait: note ...!"` (replace cleanly with `since (\frac{\ln 2}{e^{k(n)}-1})^{1/n} \to 1 for all k(n) = o(n)`).
- **`W2-22-3` (`Thm W2-7` L68):** Under the standard DFT $\widehat{\mathbf{1}_I}(\xi) = \sum_{x \in I} e^{-2\pi i \langle x, \xi \rangle / 7}$, $(V^* V)_{\omega, \omega'} = 7^{-n}\sqrt{\widehat{K_L^{\otimes n}}(\omega)\widehat{K_L^{\otimes n}}(\omega')}\,\widehat{\mathbf{1}_I}(\omega - \omega')$ (complex conjugate of $\widehat{\mathbf{1}_I}(\omega' - \omega)$; harmless for all Hermitian spectral/Frobenius invariants, just align sign convention).

---

## 2. Independently Certified Pillars (PASS)

1. **`Thm W2-6(a)–(c)`:** Verified `8/8` $U^2/U^3$ ratios (`S5: 0.004988` vs `1.0` LIN), exact Hölder kernel Wiener LB (`> 1.09^n` on `S2..S5`), deterministic Cartesian-edge subspace $S_E \le \mathbb{F}_7^{12}$ (`|E| = 6`, $\alpha = 147$, $E/M^3 = 19/27$, codim-1 EF $H_0$), and the Edge-Free Subcode Extraction Lemma (even tighter by factor $2$ via $\pm e$ pairing: $|E_U| < 2 \cdot 7^t$).
2. **`Thm W2-7(a)–(b)`:** Independently verified $M_I^2 = M_I$ (`< 1e-11`), $\operatorname{Tr}(M_I) = |I|$, $(M_I)_{0,0} = \rho_n$, exact Parseval diagonal share $\rho_n \cdot 0.76588656^n$, and the sharp Gate `G1` reducibility dichotomy ($C_5^{\boxtimes 2m}$ block-reducible with `off_A == 0` vs $S_2..S_4$ 100% irreducible).
3. **`Thm W2-8(a)–(b)`:** Independently verified the 8-line Touchard–Poisson proof (100% airtight for every graph $G$ and degree $k \ge 1$) + exhaustive $k=3$ on $C_7^2$ (`min_ccc = 0.6528`, `min_ccv = 0.0243 > 0`); **zero-formula-trust** check of `CV_mat` and `CC_mat` matching explicit 49-clique enumeration on $C_7^2$; Gate `G1` (`C_5^2 = 5.0`), `C_7^2 = 10.366555`, `C_7^3 = 36.116150`, and explicit residual-verified `KS_2^+` snaps at $d = 4, 5, 6, 7$ (`all slacks >= -1e-9`) completing the all-$n \ge 4$ Kronecker seal.
