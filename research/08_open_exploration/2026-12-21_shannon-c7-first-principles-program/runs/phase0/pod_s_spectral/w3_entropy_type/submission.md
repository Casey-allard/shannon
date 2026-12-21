# W3 submission to lead `c7-pod-s`

**Worker:** `c7-s-w3` — Pod S / entropy-type functionals for the weighted-pentagon fixed-type route.
**Directory (only write scope):** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w3_entropy_type/`.
**Status:** phase-0 complete; no corridor movement. Everything below is in `README.md` with full proofs, tables, and reproducible scripts.

## 1. Task 1 — Marton \(\lambda(C_5,P)\) high precision (two-sided certificates)

Definitions verified against Step 21 / Step 19 / W-01: orthonormal representation of \(C_5\) means unit \(u_i\) with \(u_i\perp u_j\) for **nonadjacent** \(i,j\) (\(j-i\equiv\pm2\pmod5\)); \(c\) unit;
\[
\lambda(C_5,P)=\min_{(u,c)}\sum_iP_i\log\frac1{\langle u_i,c\rangle^2}
=H(P)+\max_{x\in TH_{\mathrm{edges}}(C_5)}\sum_iP_i\log x_i
=-\max_{x\in TH_{\mathrm{edges}}(\overline{C_5})}\sum_iP_i\log x_i,
\]
with \(TH_{\mathrm{edges}}(G)\) having Gram zeros on \(E(G)\). This convention gives \(\vartheta(C_7)=3.3176672104\) (cycle edges) and \(\vartheta(\overline{C_7})=2.1099162676\) (nonedges).

**Certified values** (explicit feasible orthogonal representation gives upper bound; explicit feasible theta-body point gives lower bound; they agree to floating precision; independent CLARABEL SDP cross-check reported):

| \(P\) | \(H(P)\) | \(\lambda(C_5,P)\) | split res \(\lambda+\lambda_{\bar C_5}-H\) |
| :--- | ---: | ---: | ---: |
| \(U=(1^5)/5\) | 1.6094379124341005 | **0.8047189562170498** \(=\log\sqrt5\) | \(1.5\times10^{-12}\) |
| \(P_2=(2,1,1,1,2)/7\) | 1.5498260458782016 | **0.7599959552855219** | \(3.4\times10^{-11}\) |
| \(p^*\) (theta-optimal type) | 0.7460183252263926 | **0.1417522585563918** | \(1.5\times10^{-11}\) |
| \(q/742\) | 0.8979009875072067 | **0.1935231816188448** | \(1.5\times10^{-12}\) |

Here \(q=(359,19,8,8,348)\), \(|q|=742\), \(\vartheta_w(q)=367.5885577388696\), and the theta-optimal type is
\[
p^*=(0.7009033290580171,\ 0.013183725049150642,\ 0.010227554822535378,\ 0.008450376152177879,\ 0.267235014918119).
\]
It satisfies \(\log\vartheta_w-\lambda(C_5,p^*)-p^*\cdot\log q=8.9\times10^{-16}\).

**Clarifications / discrepancies.**
* The weights sum to **742, not 725**. The prompt's \(P^*=(359,19,8,8,348)/725\) is a typo.
* \(q/742=(0.48382749,0.02560647,0.01078167,0.01078167,0.46900270)\) is **not** \(p^*\). The lead note “p*=q/742=(0.7009033385,…)” is incorrect: \(p^*\) is the theta-optimal **type**, not the normalized weight vector. Both were computed.
* Recorded anchors: \(\vartheta_w\approx367.5885577389\) matches to \(3\times10^{-14}\). At our more accurate \(p^*\), \(H=0.7460183252\) and \(\lambda=0.14175225856\). The recorded \(\lambda=0.141752247105\), \(H=0.7460183049\) differ by \(1.1\times10^{-8}\), \(2.0\times10^{-8}\); using the rounded recorded \(p^*\) vector directly gives \(\lambda=0.141752246624\) and \(H=0.7460183045\), i.e. the record is consistent with a rounded \(p^*\).
* Full family grids \(P_t=(1-t)P_2+t p^*\) and \(P_t=(1-t)P_2+t(q/742)\), \(t=0,0.1,\dots,1\), are in `outputs/01_marton_lambda.json`; endpoint/midpoint values are in `README.md`.

`scripts/03_verify_certificates.py` replays all certificates: representation norm error \(\le1.1\times10^{-16}\), nonedge orthogonality error \(\le5.6\times10^{-17}\), theta-body edge leakage \(\le4.1\times10^{-17}\), min eigenvalue \(\ge-3.2\times10^{-16}\), weighted-theta identity residual \(8.9\times10^{-16}\).

## 2. Task 2/3 — new entropy/type functional and exact collapse

**Candidate A — arbitrary mixed/entangled test states (= Rényi-\(\infty\) two-replica bound).**
For an orthonormal representation \(U=(u_i)\) of \(C_5\), \(v_x=\bigotimes_tu_{x_t}\) (\(x\in T_P^n\)), define
\[
\tau_n(P,U)=\max_{\rho\succeq0,\ \mathrm{tr}\rho=1}\min_{x\in T_P^n}\langle v_x,\rho v_x\rangle,\qquad
B_n(P,U)=-\frac1n\log\tau_n(P,U).
\]
**Finite-level law:** for every independent \(A\subseteq T_P^n\), \(\{v_x:x\in A\}\) is orthonormal, so Bessel gives \(\sum_{x\in A}\langle v_x,\rho v_x\rangle\le1\), hence \(|A|\le\tau_n^{-1}\) and \(B_n\ge\frac1n\log\alpha(C_5^{\boxtimes n}[T_P^n])\).

**Theorem W3-1 (proved, exact collapse).** For rational \(P_n\to P\),
\[
\lim_{n\to\infty}B_n(P_n,U)=\lambda_U(P):=\min_{\|c\|=1}\sum_iP_i\log\frac1{\langle c,u_i\rangle^2}.
\]
Hence \(\min_U\lim_nB_n(P_n,U)=\lambda(C_5,P)\) (Marton); at uniform \(P\) the limit is \(\log\sqrt5\). The proof uses the exact variational identity
\[
\max_{\|c\|=1}\sum_iP_i\log\langle c,u_i\rangle^2
=\min_{p\in\Delta}\Big[\log\Big\|\sum_ip_i|u_i\rangle\langle u_i|\Big\|+D(P\|p)\Big]
\]
and the conditional product-Gibbs state \(\rho_{p,n}\propto\sum_{x\in T_{P_n}^n}p^{\otimes n}(x)|v_x\rangle\langle v_x|\), whose norm is \(\le\|\sum_ip_i|u_i\rangle\langle u_i|\|^n/\Pr_{p^{\otimes n}}(T_{P_n}^n)\). Full proof in README §2.1. Numerically the identity holds to \(1.4\times10^{-15}\) on random reps/priors.

**Conclusion:** optimization over *arbitrary entangled/mixed test states* against the type-\(P\) product family cannot beat Marton's \(\lambda\) asymptotically. It is a finite-level refinement only.

**Candidate B — Rényi-\(k\) / purity family.** \(B_{n,k}=-\frac1n\log\big(\min_{\mu\in\Delta(T_P)}\mathrm{tr}\rho_\mu^k\big)^{1/(k-1)}\) is a valid finite-level upper bound and \(B_{n,k}\ge B_{n,\infty}=B_n\); \(k=\infty\) is strongest and collapses. \(k=2\) is the two-replica purity functional; finite values are tabulated and can exceed \(\lambda_U\) (weaker).

**Other directions.**
* (i) Rényi/conditional min-entropy: covered by the above; prior Petz–Rényi continuum is \(\ge\vartheta\) on \(C_7\) and gives no window point.
* (ii) Type/covariance constraints: type constraint is already \(T_P^n\); any functional of the averaged state \(\rho_\mu\) monotone in operator norm/Schatten moments collapses by W3-1. The missing genuinely new constraint is the flat-spectrum/exact-independence constraint \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\), left open.
* (iii) two-replica \(f\)-divergences tied to the theta corner: \(k=2\) purity is dominated by \(k=\infty\); no improvement.
* (iv) coupling optimization with extra multiplicative constraint: leads to spectral-point/convex-corner objects; known ones are \(\ge\vartheta\) on \(C_7\)/fail \(G_{27}\), no concrete new object.
* (v) Körner/graph entropy: at uniform \(C_5\), \(H_{STAB}(U)=\log(5/2)=0.91629>\lambda=\log\sqrt5=0.80472\), and it is not a general capacity upper bound; screened out.

## 3. Task 4 — calibration numbers

**Uniform \(C_5\):** \(\lambda(C_5,U)=\log\sqrt5=0.804718956217050\) (error \(3\times10^{-16}\)); \(\alpha(C_5^2)=5=\vartheta(C_5)^2\) exactly.

**Finite powers (HiGHS MILP; \(C_7^3=33\) from record):**

| graph | \(\vartheta\) | \(\alpha(G^2)\) | root2 | \(\vartheta^2\) | \(\alpha(G^3)\) | root3 | \(\vartheta^3\) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(C_5\) | 2.2360679775 | 5 | 2.2360679775 | 5 | 10 | 2.1544346900 | 11.1803398875 |
| \(C_7\) | 3.3176672074 | 10 | 3.1622776602 | 11.0069156992 | 33 | 3.2075343300 | 36.5172832702 |

**Exact finite type-class checks** (all in `outputs/02_candidates_calibration.json`; \(U\) = uniform-optimal rep):

| type | \(n\) | \(|T|\) | \(\alpha_{\rm exact}\) | exact rate | \(\lambda_{\min}\) | \(B_{\rm ov}\) SDP | \(B_{n,2}\) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| adjacent pair | 2 | 2 | 1 | 0 | 0 | 0.1848200251 | 0.2784792713 |
| nonadjacent pair | 2 | 2 | 2 | 0.3465735903 | 0.6931471806 | 0.3465735903 | 0.3465735903 |
| nonadjacent pair | 4 | 6 | 6 | 0.4479398673 | 0.6931471806 | 0.4479398674 | 0.4479398673 |
| \((1,1,1,0,0)/3\) | 3 | 6 | 3 | 0.3662040962 | 0.4620981204 | 0.4080713506 | 0.5119086400 |
| \((1,1,1,1,0)/4\) | 4 | 24 | 6 | 0.4479398673 | 0.6931471806 | 0.5871795028 | 0.7000790093 |
| uniform \(U\) | 5 | 120 | 25 | 0.6437751650 | 0.8047189562 | \([0.6894660600,\,0.8047189562]\) | 0.8342254044 |

Finite-\(n\) \(B_{\rm ov}\) is below \(\lambda\) by finite-level/type-counting deficits only, and converges to \(\lambda\); the exact finite rates are at or below these bounds as required.

**\(G_{27}\) positive control:** exact \(\alpha(G_{27})=6\), Haemers minrank \(\operatorname{rank}(I-A)=7\) (gate \(\le7\)), \(\vartheta(G_{27})=9.0000000009\). Theta-corner/Marton-type candidates evaluate to \(9\) on \(G_{27}\), so the whole theta-corner family fails the \(G_{27}\le7\) gate; reaching 7 needs a non-theta (rank/Haemers-like) mechanism. W-01's type-refined fractional Haemers failed exact uniform-\(C_5\) calibration.

**W32.3 window:** rows for \(x=3.258840754746, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, \vartheta_7\) are in the JSON; e.g. at \(x=3.30\), \(y\in(2.121212,2.236068]\). Any true spectral point in the window must satisfy this automatically.

## 4. Files written

Under `runs/phase0/pod_s_spectral/w3_entropy_type/`:
* `README.md` — full report and proofs.
* `submission.md` — this summary.
* `scripts/01_marton_lambda.py`, `scripts/02_candidates_calibration.py`, `scripts/03_verify_certificates.py` (+ two small exploratory probes `probe_lambda.py`, `probe_overlap_sdp.py`).
* `outputs/01_marton_lambda.json`, `outputs/02_candidates_calibration.json`, `outputs/03_verification.json`.

Reproduce with the three commands in README §6, all under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No writes outside this directory; no pycache; no git.

## 5. The single most important missing lemma / falsifier

**Missing lemma (W3-ML).** There exists full-support \(P\in\Delta(V(C_5))\) (sharpest target \(P=p^*\)) and an upper-bound functional \(\Psi\) with
\[
C(C_5,P)\le\Psi(C_5,P)<\lambda(C_5,P),
\]
and, if upgraded to a monotone multiplicative spectral point \(f_\Psi\), calibration \(f_\Psi(C_5)=\sqrt5\) and \(f_\Psi(G_{27})\le7\). For \(P=p^*\), one needs a constant strict gap below \(\lambda(C_5,p^*)=0.141752258556392\).

**What is now killed:** the entire mixed/entangled test-state and Schatten/Rényi-\(k\) class via Theorem W3-1 (exact collapse); theta-corner candidates fail \(G_{27}\le7\); graph entropy is weaker and not valid as a general capacity upper bound.

**Falsifiers:**
* Prove \(C(C_5,P)=\lambda(C_5,P)\) for every full-support \(P\) (equivalently \(C(C_5,P)+C(C_5,\sigma_*P)\ge H(P)\)), or construct a \(p^*\)-type weighted code sequence reaching \(\vartheta_w(q)\) (record threshold: 99.9893% of \(\vartheta_w\) to beat C23).
* Or within the two-replica class, prove/refute that adding the flat-spectrum constraint \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\) to the minimization lowers the asymptotic rate below \(\lambda_U\).

No corridor movement: \(3.2588407547461085<\Theta(C_7)\le3.3176672073940954\) remains unchanged.
