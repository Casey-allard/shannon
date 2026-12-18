# c1-verifier — independent audit of the C1 n=2 Sturm certificate (T-09)

**Seat:** c1-verifier (independent). **Date:** 2026-12-17.
**Read:** `C1_N2_CERTIFICATE.md`, `checks/c1_n2_certificate.json`, TEST_LOG T-09, the C1 scripts (`c1_modular.py`, `c1_interpolate.py`, `c1_crt*.py`, `c1_sturm*.py`, `c1_certificate_build.py`), `c1_exact_attempt_status.json`, `seats/c1-certifier.md`. No certificate file edited. Independent code: fresh SymPy 1.14 rational calculations, not the C1 scripts.

## Verdict: PASS on the stated conditional claim; one low-severity helper-script FAIL.

### (i) C1 formula — PASS
With q_xy = p_x p_y W_xy/m, h_x = E_q[a|X=x], E = E_q[a] = Σp_x h_x, A2 = Σp_x h_x², B2 = E_q[a²], Hxy = E_q[h(X)h(Y)], and r = a−h(X)−h(Y)+E:
  Var_p(h) = A2−E²;  Var_q(r) = B2−2A2+2Hxy−E²  (E_q[r]=0).
Hence 2Var_p(h)+E−Var_q(r) = 4A2−E²+E−B2−2Hxy. Checked symbolically and exactly at s=14/25 by a fresh rational solve (both expressions equal 0.2874180788371936). Also C1 = Θ+E_q[(h(X)−h(Y))²] with Θ = 2Vh−Var_q(a)+E = 2Vh+E−E_q[a]; this is the m=1 truncation of Φ. Formula confirmed.

### (ii) Coverage — PASS
From the JSON exactly: S21 interval [5549/10000, 1409/2500] = [0.5549,0.5636], S20 interval [1127/2000, 3/5] = [0.5635,0.6]; overlap [0.5635,0.5636]. u1 = 1/(2cos(π/7)) = 0.5549581320873712 lies in S21 interval; s* = 0.5635461759667169 lies in the overlap. Union = [0.5549,0.6] ⊇ [u1,0.6]. Caveat: 0.5549 < u1; at s=0.5549 the S21 support has min slack Wp−m ≈ −2.27e−5 (not KKT), at u1 slack ≈0. The surplus lower sliver is harmless; S21 is only the branch for [u1,s*).

### (iii) P/Q equals the true branch C1 — PASS
Rebuilt P,Q from the JSON (high-to-low) as Q-polynomials: deg P=deg Q=54 (S21), 38 (S20); gcd(P,Q)=1. Fresh SymPy rational evaluation of W_S^{-1}1 (not c1_modular) reproduces C1 = P/Q exactly at 12 rational points: S21 at 5549/10000, 111/200, 14/25, 9/16, 56355/100000, 5636/10000; S20 at 5635/10000, 56355/100000, 57/100, 29/50, 59/100, 3/5. Examples: C1(14/25)=0.2874180788371936, C1(3/5)=0.2606271413662802. Reran the p=1,000,000,007 check: 1469 non-singular x per branch (31≤x<1500), 0 mismatches with P/Q mod p.
Degree reasoning (derived): W entries have degree ≤2, det W ≤2n, adj ≤2n−2; with U=adj(W)1, V=ΣU, h=H/V (deg H ≤2n), C1 has denominator V⁴ and numerator degree ≤10n−4 = 206 (n=21), 196 (n=20). A difference from the degree-54 candidate then has numerator degree ≤206+54=260<1469, so the 1469-point modular identity forces equality mod p; CRT reconstruction plus the 12 exact rational point equalities agree. I did not redo the full CRT reconstruction.

### (iv) Sturm and signs — PASS
Independent SymPy from JSON coefficients: squarefree degrees P 53/37, Q 20/14; Sturm variations V(lo)=V(hi) are P 26/26 (S21), 18/18 (S20); Q 10/10 (S21), 7/7 (S20); count_roots(sqf)=0 for both P and Q in both intervals; gcd(P,Q)=1. Endpoint signs P(lo),P(hi),Q(lo),Q(hi) all >0, and exact endpoint strings match JSON. The S21 flip multiplies both P and Q by −1 (ratio unchanged; post-flip Q>0). Hence P,Q>0 and C1>0 on both intervals. Sturm values and endpoint values confirmed independently.

### (v) Exact logical dependence — G2 and branch validity
Proved: C1(branch)>0 for the recorded rational supports on the bracket cover. To speak about m_2(s) and its minimiser still requires the unproved **G2** (n=2 global optimality; K2 dual gap 1.35e−4 at .60) and **branch validity** (the recorded S21/S20 support is the KKT minimiser branch on [u1,s*]/[s*,.60], with p_S=W_S^{-1}1/D_S≥0, Wp≥m1, and s* the p48=0 crossing). Numeric spot-checks only: KKT slack ~1e−17 at u1,.56,.58,.60 and p48 changes sign near .5635462; not a proof. Also n=2 only: all-n C1/SP and the corridor are unchanged.

### Issues
- **FAIL (supporting helper only):** `c1_modular.py` `solve_frac` line 74 uses `Fraction(int(A[i][j]))`, truncating Fraction entries. Thus `c1_frac` returns −6.286330240113778 at 14/25 (and −7.854912 at 3/5), not the quoted values. My fresh SymPy rational solve gives the quoted 0.2874180788371936 / 0.2606271413662802 and exact P/Q. Certificate numbers survive; do not cite `c1_frac` as the exact validation.
- **Caveat:** lower bracket edge 5549/10000 is below u1; the branch/KKT claim only starts at u1 (this does not affect coverage of [u1,.60]).
- **Caveat:** s*, the phase split and branch validity were not reproved here — accepted from the recorded phase2 data, only numerically spot-checked.

### Return (≤120 words)

PASS, conditional. Fresh checks: (i) 2Var_p(h)+E−Var_q(r)=4A2−E²+E−B2−2Hxy; (ii) [5549/10000,5636/10000]∪[5635/10000,3/5]⊇[u1,.60], overlap contains s*=0.563546176; (iii) exact C1=P/Q at 12 rational s on both supports, plus 1469-point mod-p check (0 mismatches), degree bound 206<1469−54; (iv) independent Sturm 26/26,10/10,18/18,7/7, zero roots, all endpoint signs positive, gcd=1. FAIL (helper only): c1_modular.c1_frac truncates Fractions and returns −6.286 at .56; fresh SymPy gives .287418078837. Everything conditional on G2 and recorded branch validity (s*, KKT); n=2 only.
