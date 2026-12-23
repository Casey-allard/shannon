# Exact Rational ($\mathbb{Q}$) Quantum Independence Number Certificates on $C_7^{\boxtimes 2}$ and $C_7^{\boxtimes 3}$

**Date:** 2026-12-21  
**Scope:** Synchronous tracial PVM / commuting-operator quantum independence numbers $\alpha_q(G) \le \alpha_{qc}(G)$ via $S_k \times \operatorname{Aut}(C_7^{\boxtimes d})$-symmetrized 3-color tracial NPA-2 SDPs (with completely free signed 3-color traces $T(u,v) = \tau(E_{1,0} E_{2,u} E_{3,v})$).

## Certified Exact $\mathbb{Q}$ Theorems (Zero Floating-Point Trust)

1. **$\alpha_q(C_7^{\boxtimes 2}) = \alpha_{qc}(C_7^{\boxtimes 2}) = 10$** (`cert_alphaq_c7sq_eq_10_exact_Q.json`, `exp206_rationalize_alphaq_c7sq_10.py`):
   - Exact rational refutation of $k = 11$ (strictly below $\vartheta(C_7^{\boxtimes 2}) \approx 11.006916$).
   - Base denominator $D = 10{,}000$; exact constant term $-\frac{61241}{61250} \approx -0.999853 < 0$.
   - All 35 free 3-color $t$-coefficients identically $0$ in $\mathbb{Q}$; all 7 non-negative $p$-coefficients $\le -1.315767 < 0$ in $\mathbb{Q}$.
   - All six dual matrices ($Z_a, Z_b \in \mathbb{Q}^{49 \times 49}$, $Y_1, Y_2, Y_3, Y_4 \in \mathbb{Q}^{40 \times 40}$) certified strictly positive definite by exact `fractions.Fraction` $LDL^T$ factorization ($\min d_i \ge +1.4454$).

2. **$\alpha_q(C_7^{\boxtimes 3}) \le \alpha_{qc}(C_7^{\boxtimes 3}) \le 35 < 36 < \vartheta(C_7^{\boxtimes 3})$** (`cert_alphaq_c7cube_le_35_exact_Q_summary.json`, `exp211_rationalize_alphaq_c7cube_35.py`):
   - Exact rational refutation of $k = 36$ (strictly below $\vartheta(C_7^{\boxtimes 3}) \approx 36.517347$; breaks past the $C_7^{\boxtimes 3}$ barrier where single-coordinate Powers–Størmer alternation fails).
   - Block-diagonalized via the 10 irreducible representations of $B_3 = \{\pm 1\}^3 \rtimes S_3$ (max block size $27$).
   - Exact constant term $-9.67356 \times 10^{-5} < 0$; all 406 free 3-color $t$-coefficients identically $0$ in $\mathbb{Q}$; all 16 non-negative $p$-coefficients $\le -2.170381 \times 10^{-3} < 0$ in $\mathbb{Q}$.
   - Exact $\mathbb{Q}$ PSD proof: all 40 $B_3$ dual blocks strictly PD via exact `fractions.Fraction` $LDL^T$ ($\min d_i = +1.933 \times 10^{-3}$), exact rational rank-2 SOS for $Z_a, Z_b$, and exact rational Gershgorin strictly PD $\Delta Y_4 + \delta I_{316}$ ($\delta = 3.543 \times 10^{-6}$).

## Red-Team Validation
- Tested the exact same 3-color tracial NPA-2 constraints on an explicit 6-PVM quantum independent set in $\mathbb{C}^4$ for the 24-cell orthogonality graph $G_{24}$ ($\alpha(G_{24}) = 5 < \alpha_q(G_{24}) = 6$): verified genuinely negative 3-color trace ($\min T_{24} = -2.60 \times 10^{-4}$) and machine-precision satisfaction of all constraints (confirming zero hidden classicality assumptions).
