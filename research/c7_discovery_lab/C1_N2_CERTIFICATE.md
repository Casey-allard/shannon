# C1 — EXACT n=2 POSITIVITY CERTIFICATE (conditional on G2)

**Date:** 2026-12-17 (continuation). **Status:** the pre-registered n=2 Sturm/SOS test for C1 is CLOSED, conditional on the recorded n=2 branch/G2. This is not an all-n proof and does not move the corridor.

**Target.** For $s\in[u_1,.60]$, $W_s=I+sA(C_7)$, $m_n(s)=\min_{p\in\Delta}p^TW_s^{\otimes n}p$; at a KKT minimiser let $q(x,y)=p_xp_yW_{xy}/m$, $h(x)=E_q[a|X=x]$, $E=E_q[a]$ and $r=a-h(X)-h(Y)+E$. Then
$C_1=2\operatorname{Var}_p(h)+E-\operatorname{Var}_q(r)=4A_2-E^2+E-B_2-2H_{xy}$
where $A_2=\sum p_xh_x^2$, $B_2=m^{-1}\sum p_xp_yW_{xy}a_{xy}^2$, $H_{xy}=m^{-1}\sum p_xp_yW_{xy}h_xh_y$.

## Result

On the recorded rational two-phase candidate branch of $m_2(s)$ (phase-2 entropy-mechanism; same supports as `c1_exact_attempt_status.json`):
- **S21**, 21 states, on the interval $[5549/10000, 5636/10000]$ (contains $u_1=1/(2\cos(\pi/7))\approx0.5549581321$ and $s^*\approx0.5635461760$): $C_1(s)=P(s)/Q(s)$ with $\deg P=\deg Q=54$; after sign normalisation $P,Q>0$ throughout the interval; $P$ has 0 roots and $Q$ has 0 roots there (exact Sturm).
- **S20**, 20 states, on $[5635/10000, 3/5]$ (contains $s^*$ and .60): $\deg P=\deg Q=38$; $P,Q>0$ and both have 0 roots there (exact Sturm).

Together the two rational intervals cover the recorded $s$-window $[u_1,.60]$. Hence $C_1(2,s)>0$ on the recorded branch (in fact exactly positive, not only nonnegative). This completes the next test in `BEST_BET.md`, conditional on G2; it is not an all-n proof.

## Exact certificate details

| branch | interval | deg(P),deg(Q) | roots of sqf(P),sqf(Q) | Sturm V(lo),V(hi) P / Q | sign normalization |
|---|---|---|---|---|---|
| S21 | [5549/10000,5636/10000] | 54,54 | 0,0 | 26,26 / 10,10 | flipped both (Q made >0) |
| S20 | [5635/10000,3/5] | 38,38 | 0,0 | 18,18 / 7,7 | already Q>0 |

`sturm_var_P=[V(lo),V(hi)]`; equal endpoint variations mean 0 distinct roots. Exact endpoint signs after normalization: S21 P(lo)>0,P(hi)>0,Q(lo)>0,Q(hi)>0; S20 same. `count_roots` of the squarefree parts also returns 0. Full coefficients (rational, high-to-low), factorizations and endpoint values are in `checks/c1_n2_certificate.json`.

**Factorization checks.** $P$ has the explicit square factor $s^2$ (harmless on our interval); its squarefree part has degree 53 (S21) / 37 (S20). $Q_{S21}\propto(s-1)^3(s+1)^7(4s^8-4s^5-5s^4-s^3-s^2+s+1)^3(56s^{10}+56s^9-109s^8-147s^7-27s^6+53s^5+66s^4+89s^3+39s^2-35s-21)^2$; $Q_{S20}$ likewise has factors $(s-1)^3(s+1)^7$, a quartic cubed and degree-8 squared. The exact polynomial gcds with $P$ are 1.

## How the rational function was obtained and verified

1. `c1_modular.py`: exact $C_1(s)\bmod p$ by a 20- or 21-state linear solve over $\mathbb F_p$; validated against an independent SymPy exact matrix inverse at $s=56/100$ (S21: $C_1=0.287418078837\dots$) and at $s=3/5$ (S20: $C_1=0.260627141366\dots$). (The first exact SymPy symbolic attempt via `c1_exact_sturm_attempt.py` became extremely large and was stopped; it was superseded by this modular route, and no result is claimed from it.)
2. `c1_interpolate.py`: rational interpolation nullspace over $\mathbb F_p$; minimal $T$ (max numerator/denominator degree) found as 54 for S21 and 38 for S20, nullity 1; verified on 50 extra points. 199 sampling points.
3. `c1_crt.py`, `c1_crt20_run.py`, `c1_crt60_run.py`: CRT over primes near $10^9$ plus rational reconstruction; 60 primes for S21, 20 for S20. (An early reconstruction after one prime was a spurious small-height representative, rejected by comparing independent evaluations; zero-coefficient handling was also fixed. Final reconstructed values match exact values at $s=56/100$ and $s=3/5$.)
4. `c1_sturm.py`, `c1_sturm_verify2.py`, `c1_sturm_verify3.py`: exact SymPy root counts and Sturm sign variations; the reconstructed P/Q matches the modular evaluation at 1,469 additional points and a degree bound (≤206 for the unsimplified formula) makes 1,469 points more than enough to force the finite-field identity (1,469>206+54). The reconstructed rationals are fixed by CRT and match the exact endpoint values.
5. `c1_certificate_build.py` writes `c1_n2_certificate.json` with coefficients and verification data.

## Logical status / caveats

- **Conditional on G2**: the rational branch is the recorded KKT candidate; global optimality of this n=2 branch is still open (K2 SOS gap $1.35\times10^{-4}$ at .60). Our exact statement is: on this candidate branch, C1>0.
- The interval rational bounds cover the recorded phase break: $u_1\approx.554958132\in[.5549,.5636]$, $s^*\approx.563546176\in[.5635,.5636]$. The two intervals overlap across $s^*$ so no endpoint equality is required. We did not reprove the phase split here; it is taken from the recorded phase-2 branch.
- **Not all-n.** The all-n C1 inequality, and the entropy floor SP, remain open. This closes only the first finite test.

## Files

`checks/c1_modular.py`, `c1_mod_samples_*.npy`, `c1_interpolate.py`, `c1_interp_*.npy`, `c1_crt.py`, `c1_crt20_run.py`, `c1_crt60_run.py`, `c1_crt20_S20.pkl`, `c1_crt60_S21.pkl`, `c1_sturm.py`, `c1_sturm_verify2.py`, `c1_sturm_verify3.py`, `c1_certificate_build.py`, `c1_n2_certificate.json`.


## Independent verification

`seats/c1-verifier.md` independently PASSED the conditional claim: formula, coverage, exact C1=P/Q at 12 rational points, 1469-point mod-p identity, degree bound 260<1469, exact Sturm values, endpoint signs. It flagged one support-helper bug: `c1_modular.solve_frac` called `Fraction(int(Fraction))`, truncating rational inputs. That helper has now been fixed to `Fraction(A[i][j])` and `c1_frac(S21,56/100)=0.2874180788371936`, `c1_frac(S20,3/5)=0.26062714136628023`, matching exact SymPy; it is not part of the certificate (which used the exact modular evaluator, not c1_frac). Verifier caveats: lower bracket edge 0.5549 is slightly below u1 (harmless), and G2/branch validity were taken from the record with numeric spot checks only (conditional scope).
