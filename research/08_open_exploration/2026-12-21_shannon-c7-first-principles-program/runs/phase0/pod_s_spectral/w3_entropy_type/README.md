# Pod S / W3 — entropy and type functionals for the weighted-pentagon route

| field | value |
| :--- | :--- |
| worker | `c7-s-w3` (Pod S / `c7-pod-s`, first-principles program phase 0) |
| write scope | `runs/phase0/pod_s_spectral/w3_entropy_type/` only |
| status | **closed phase-0 note**: high-precision Marton values computed and certified; one new two-replica/mixed-test-state entropy family defined and proved to collapse exactly to Marton's \(\lambda\); Rényi-\(k\) family dominated by it; calibrations recorded. No corridor movement. |

All scripts were run exactly as
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`.
No files outside this directory were written. No `__pycache__`, no compiled binaries, no git commands.

---

## 0. One-screen answer

1. **Marton's \(\lambda(C_5,P)\) is computed to floating-point precision with two-sided feasible certificates** (a feasible orthonormal representation gives an upper bound; a feasible theta-body point gives a lower bound; they agree to \(\le 3\times10^{-16}\) on the four main types, and to \(\le 4\times10^{-11}\) in the independent cvxpy SDP cross-check).
   The four main values are
   \[
   \lambda(C_5,U)=\log\sqrt5=0.80471895621705\ldots,
   \quad
   \lambda(C_5,(2,1,1,1,2)/7)=0.759995955285522\ldots,
   \]
   \[
   \lambda(C_5,p^*)=0.141752258556392\ldots,
   \quad
   \lambda(C_5,q/742)=0.193523181618845\ldots.
   \]
   Here \(q=(359,19,8,8,348)\), \(|q|=742\), the **theta-optimal type** is
   \(p^*=(0.7009033291,0.0131837250,0.0102275548,0.0084503762,0.2672350149)\),
   and \(q/742=(0.48382749,0.02560647,0.01078167,0.01078167,0.46900270)\) is **not** \(p^*\).
   \(\vartheta_w(q)=367.5885577388696\) and \(\log\vartheta_w(q)-\lambda(C_5,p^*)-p^*\cdot\log q=8.9\times10^{-16}\).
   (The recorded decimal \(\lambda=0.141752247105\) / \(H(p^*)=0.7460183049\) differ from ours by \(1.1\times10^{-8}\) / \(2.0\times10^{-8}\), consistent with the recorded \(p^*\) being rounded; see §1.4.)

2. **A genuinely new entropy/type candidate was found, and it collapses exactly.**
   Let \(U=(u_i)\) be an orthonormal representation of \(C_5\) (\(u_i\perp u_j\) for nonadjacent \(i,j\)), \(v_x=\bigotimes_{t=1}^n u_{x_t}\) for \(x\in T_P^n\), and
   \[
   \tau_n(P,U):=\max_{\rho\succeq0,\ \operatorname{tr}\rho=1}\min_{x\in T_P^n}\langle v_x,\rho v_x\rangle,
   \qquad
   B_n(P,U):=-\frac1n\log\tau_n(P,U).
   \]
   \(B_n\) is a valid finite-level upper bound on the exact type-class rate (it includes arbitrary **entangled / mixed test states** \(\rho\)). We prove
   \[
   \lim_{n\to\infty} B_n(P_n,U)=\lambda_U(P):=\min_{\|c\|=1}\sum_i P_i\log\frac1{\langle c,u_i\rangle^2},
   \qquad P_n\to P,
   \]
   and hence \(\min_U\lim_n B_n(P_n,U)=\lambda(C_5,P)\). The proof rests on the exact identity
   \[
   \max_{\|c\|=1}\sum_i P_i\log\langle c,u_i\rangle^2
   =\min_{p\in\Delta(V)}\Big[\log\Big\|\sum_i p_i|u_i\rangle\langle u_i|\Big\|+D(P\|p)\Big].
   \]
   Thus the whole “optimize a possibly entangled test state / two-replica overlap” refinement of Marton's theorem collapses, asymptotically, to Marton's \(\lambda\).

3. **The Rényi-\(k\) / purity family** \(B_{n,k}(P,U)=-\frac1n\log\big(\min_{\mu\in\Delta(T_P)}\operatorname{tr}\rho_\mu^k\big)^{1/(k-1)}\) (\(\rho_\mu=\sum_x\mu_x|v_x\rangle\langle v_x|\)) is a valid finite-level upper bound and satisfies \(B_{n,k}\ge B_{n,\infty}=B_n\); \(k=\infty\) is the strongest member, so the entire Schatten/Rényi family cannot beat \(\lambda\) asymptotically either. The \(k=2\) purity numbers are recorded (§2.2).

4. **Calibrations.**
   Uniform \(C_5\): \(\lambda(C_5,U)=\log\sqrt5\) to \(3\times10^{-16}\), \(\vartheta(C_5)=\sqrt5\); \(\alpha(C_5^2)=5=\vartheta(C_5)^2\) exact.
   \(C_7\): \(\alpha(C_7^2)=10<\vartheta(C_7)^2=11.0069\), \(\alpha(C_7^3)=33<\vartheta(C_7)^3=36.5173\).
   \(G_{27}\): \(\alpha=6\), Haemers minrank \(=7\) (the gate is \(\le7\)), \(\vartheta=9\); every theta-corner/Marton-type functional gives \(9\) on \(G_{27}\), so this whole family fails the \(G_{27}\) gate and a non-theta mechanism is required to reach 7.
   The W32.3 window \(\Phi(\overline{C_7})\in(7/x,\sqrt5]\) is recorded for \(x\in[\Theta_{\rm lo},\vartheta_7)\).

5. **Most important missing lemma / falsifier** (see §5): a fixed-type upper bound at one full-support \(P\) — e.g. at \(p^*\) — that is **strictly below \(\lambda(C_5,P)\)** and is not a theta-corner-derived entropy; equivalently a type-adaptive spectral point in the W32.3 window passing \(C_5\) uniform calibration (\(\sqrt5\)) and \(G_{27}\le7\). Theorem W3-1 rules out the natural two-replica/test-state class; the remaining falsifier of the weighted-pentagon route is a proof that \(C(C_5,P)=\lambda(C_5,P)\) for every full-support \(P\) (equivalently \(C(C_5,P)+C(C_5,\sigma_*P)\ge H(P)\)).

---

## 1. Definitions, conventions, and Task 1 (high-precision Marton \(\lambda\))

### 1.1 Exact conventions verified against Step 19 / Step 21 / W-01

\(V(C_5)=\mathbb Z/5\mathbb Z\), adjacency \(i\sim j\iff i-j=\pm1\pmod 5\). For \(P\in\Delta(V(C_5))\),
\[
C(C_5,P)=\lim_{\varepsilon\downarrow0}\lim_{n\to\infty}\frac1n\log\alpha\big(C_5^{\boxtimes n}[T_\varepsilon^n(P)]\big),
\]
\[
\lambda(C_5,P)=\min_{(u_i,c)}\sum_i P_i\log\frac1{\langle u_i,c\rangle^2},
\]
where \(u_i\) are unit vectors with \(u_i\perp u_j\) whenever \(i,j\) are **nonadjacent** in \(C_5\) (i.e. \(j-i=\pm2\pmod5\)), and \(c\) is a unit handle. Then
\[
C(C_5,P)\le\lambda(C_5,P),\qquad
\lambda(C_5,U)=\log\sqrt5,\qquad
\max_P\lambda(C_5,P)=\log\vartheta(C_5),
\]
\[
\lambda(C_5,P)+\lambda(C_5,\sigma_*P)=H(P),\qquad \sigma:i\mapsto2i\pmod5 .
\]
These are the conventions of W-01 §1.1 and the Step-21 S1 sheet. The theta body used below is
\[
TH_{\mathrm{edges}}(G)=\Big\{x\in\mathbb R_+^{V}:\ \exists Y=\begin{pmatrix}1&x^T\\x&M\end{pmatrix}\succeq0,\
M_{ii}=x_i,\ M_{ij}=0\ \text{for }ij\in E(G)\Big\}.
\]
For this convention \(\vartheta(G)=\max_{x\in TH_{\mathrm{edges}}(G)}\sum_ix_i\): on \(C_7\) this gives \(3.3176672074\), and on \(\overline{C_7}\) (edges of distance 2 and 3) it gives \(2.1099162649\). With it one has the equivalent formulas
\[
\lambda(C_5,P)=H(P)+\max_{x\in TH_{\mathrm{edges}}(C_5)}\sum_iP_i\log x_i
=-\max_{x\in TH_{\mathrm{edges}}(\overline{C_5})}\sum_iP_i\log x_i.
\]
(The second equality is the \(\lambda(C_5,P)+\lambda(\overline{C_5},P)=H(P)\) identity; the two theta-body inputs are independent SDPs and their split residuals are reported below.)

### 1.2 Method and dual certificates

Two independent computations are used for every point.

* **cvxpy / CLARABEL conic SDP** on \(TH_{\mathrm{edges}}(C_5)\) and \(TH_{\mathrm{edges}}(\overline{C_5})\) (tight tolerances \(10^{-11}\)), cross-checked on \(U\) by SCS in the exploratory script.
* **Two-sided explicit feasible certificates** in the rank-3 orthonormal-representation family of \(C_5\) in \(\mathbb R^3\). All non-degenerate rank-3 orthonormal representations (nonedges orthogonal) are, up to \(O(3)\) and signs,
  \[
  \begin{aligned}
  u_0&=(1,0,0),\quad u_1=(\cos\theta,\sin\theta,0),\quad u_2=(0,\cos\phi,\sin\phi),\\
  u_3&=(0,0,1),\quad u_4=\frac{(\sin\theta\sin\phi,\,-\cos\theta\sin\phi,\,\cos\theta\cos\phi)}
  {\sqrt{\sin^2\phi+\cos^2\theta\cos^2\phi}} .
  \end{aligned}
  \]
  For any \((\theta,\phi,c)\) this gives a feasible orthonormal representation and hence an **upper bound**
  \(\lambda\le -2\sum_iP_i\log|\langle c,u_i\rangle|\). Conversely, setting \(v_i=u_{2i\bmod5}\) gives five unit vectors with \(v_i\perp v_{i+1}\) on the **edges** of \(C_5\); then \(x_i=(c\cdot v_i)^2\) is a feasible point of \(TH_{\mathrm{edges}}(C_5)\) by construction (\(Y\) is the Gram matrix of \(c\) and \(\sqrt{x_i}\,\mathrm{sgn}(c\cdot v_i)v_i\)), and
  \(\lambda\ge H(P)+\sum_iP_i\log x_i\). We optimize both sides with analytic-gradient BFGS from random starts.
  The saved parameters are replayed by `scripts/03_verify_certificates.py`: norm error \(\le1.1\times10^{-16}\), nonedge-orthogonality error \(\le5.6\times10^{-17}\), theta-body edge leakage \(\le4.1\times10^{-17}\), minimum eigenvalue \(\ge-3.2\times10^{-16}\).

### 1.3 Main values

`λ` below is the explicit-certificate bracket value (upper/lower agree to floating precision). The SDP columns are the two independent theta-body values; `split res` is \(\lambda(C_5,P)+\lambda(\overline{C_5},P)-H(P)\).

| \(P\) | \(H(P)\) | \(\lambda(C_5,P)\) (certificate) | \(\lambda\) via \(TH(C_5)\) | \(\lambda\) via \(TH(\overline{C_5})\) | split res |
| :--- | ---: | ---: | ---: | ---: | ---: |
| \(U=(1^5)/5\) | 1.6094379124341005 | **0.8047189562170498** | 0.8047189562174015 | 0.8047189562158783 | \(1.5\times10^{-12}\) |
| \(P_2=(2,1,1,1,2)/7\) | 1.5498260458782016 | **0.7599959552855219** | 0.7599959553015112 | 0.7599959552676709 | \(3.4\times10^{-11}\) |
| \(p^*\) (theta-optimal) | 0.7460183252263926 | **0.1417522585563918** | 0.1417522585736712 | 0.1417522585584572 | \(1.5\times10^{-11}\) |
| \(q/742\) | 0.8979009875072067 | **0.1935231816188448** | 0.1935231816211231 | 0.1935231816226129 | \(1.5\times10^{-12}\) |

The explicit bracket widths (upper minus lower) are \(\le 1.0\times10^{-15}\) in magnitude for all four points (roundoff). At the recorded rounded vector \(p^*_{\rm rec}\), direct evaluation gives \(\lambda=0.141752246624\ldots\) and \(H=0.7460183045\ldots\), within \(5\times10^{-10}\) of the recorded \(\lambda=0.141752247105\).

### 1.4 Weighted theta blow-up and the \(p^*\)/\(q\) clarification

For \(q=(359,19,8,8,348)\) (\(|q|=742\)),
\[
\vartheta_w(q)=\max\{\sqrt q^{\,T}X\sqrt q:\ X\succeq0,\operatorname{tr}X=1,X_{ij}=0\ (ij\in E(C_5))\}.
\]
Tightened CLARABEL gives
\[
\vartheta_w(q)=367.5885577388696,\qquad
p^*_i=\frac{\sqrt{q_i}(X\sqrt q)_i}{\vartheta_w}
=(0.7009033290580171,0.013183725049150642,0.010227554822535378,0.008450376152177879,0.267235014918119).
\]
Checks: \(\alpha_w(C_5[q])=367\); the diagonal code gives \(\alpha_w^2\ge\sum_iq_iq_{2i}=134753\); the record \(\vartheta_w\approx367.5885577389\) matches to \(3\times10^{-14}\); \(\log\vartheta_w-\lambda(C_5,p^*)-p^*\cdot\log q=8.9\times10^{-16}\).

**Correction to the prompt/lead note.** \(q/742=(0.48382749,0.02560647,0.01078167,0.01078167,0.46900270)\), not \(p^*\); \(p^*\) is the theta-optimal **type**, a different vector. Also the sum of the weights is \(742\), not \(725\). We computed both \(P=q/742\) and \(p^*\); the reduction relevant to the weighted pentagon uses \(p^*\) in \(\max_P[\lambda(C_5,P)+P\cdot\log q]\), while \(q/742\) is the uniform weight-type of the blow-up.

### 1.5 Interpolation family

We computed the full grids \(P_t=(1-t)P_2+t\,p^*\) and \(P_t=(1-t)P_2+t\,(q/742)\), \(t=0,0.1,\dots,1\) (`outputs/01_marton_lambda.json`; each row has both certificates, SDP values, and split residual). Selected values:

| \(t\) | \(\lambda(C_5,(1-t)P_2+t\,p^*)\) | \(\lambda(C_5,(1-t)P_2+t\,(q/742))\) |
| ---: | ---: | ---: |
| 0.0 | 0.759995955285522 | 0.759995955285522 |
| 0.1 | 0.735405073506720 | 0.736788378120063 |
| 0.2 | 0.704379776140262 | 0.708156121060453 |
| 0.3 | 0.666785707277372 | 0.673713828640976 |
| 0.4 | 0.622308891930658 | 0.632980816614457 |
| 0.5 | 0.570418962367059 | 0.585337840638005 |
| 0.6 | 0.510289286961051 | 0.529955158325365 |
| 0.7 | 0.440635640051286 | 0.465663623521063 |
| 0.8 | 0.359366413898547 | 0.390695974878641 |
| 0.9 | 0.262681610468297 | 0.302067941753908 |
| 1.0 | 0.141752258556392 | 0.193523181618845 |

All intermediate points have certificate width \(\le 9\times10^{-16}\).

---

## 2. Task 2/3 — new entropy/type candidates

### 2.1 Candidate A: arbitrary mixed / entangled test states (Rényi-\(\infty\) two-replica functional)

**Definition.** Let \(U=(u_i)\) be an orthonormal representation of \(C_5\) with nonedges orthogonal. For an exact rational type \(P\) (\(nP_i\in\mathbb Z\)) let \(T_P^n\) be its type class and \(v_x=\bigotimes_{t=1}^n u_{x_t}\). For every independent \(A\subseteq T_P^n\) the family \(\{v_x:x\in A\}\) is orthonormal, because two distinct codewords differ nonadjacently in some coordinate. Define
\[
\tau_n(P,U):=\max_{\rho\succeq0,\ \operatorname{tr}\rho=1}\ \min_{x\in T_P^n}\langle v_x,\rho v_x\rangle,
\qquad B_n(P,U):=-\frac1n\log\tau_n(P,U).
\]
**Finite-level law.** Bessel's inequality for an orthonormal family gives, for every feasible \(\rho\),
\[
\sum_{x\in A}\langle v_x,\rho v_x\rangle\le\operatorname{tr}\rho=1
\ \Longrightarrow\
|A|\le\tau_n(P,U)^{-1},
\]
so \(B_n(P,U)\ge\frac1n\log\alpha(C_5^{\boxtimes n}[T_P^n])\). No monotonicity/submultiplicativity in the graph is claimed at finite \(n\); what matters for the weighted-pentagon route is the validity at the exact type class.

**Theorem W3-1 (exact collapse).**
For \(P_n\to P\) with \(nP_n\) integral,
\[
\lim_{n\to\infty}B_n(P_n,U)=\lambda_U(P):=\min_{\|c\|=1}\sum_iP_i\log\frac1{\langle u_i,c\rangle^2}.
\]
Consequently \(\min_U\lim_nB_n(P_n,U)=\lambda(C_5,P)\), and at uniform \(P\) the limit is \(\log\sqrt5\).

**Proof.**
The key lemma is the variational identity, valid for any finite family of unit vectors \(u_i\) and any \(P\in\Delta\):
\[
\max_{\|c\|=1}\sum_iP_i\log\langle c,u_i\rangle^2
=\min_{p\in\Delta(V)}\Big[\log\big\|\sigma_p\big\|+D(P\|p)\Big],
\qquad \sigma_p:=\sum_ip_i|u_i\rangle\langle u_i|.
\tag{1}
\]
*Proof of (1).* The “\(\le\)” direction is the log-sum inequality: for every unit \(c\) and \(p\in\Delta\),
\[
\sum_iP_i\log\langle c,u_i\rangle^2
=\sum_iP_i\log\frac{p_i\langle c,u_i\rangle^2}{P_i}+D(P\|p)
\le\log\sum_ip_i\langle c,u_i\rangle^2+D(P\|p)
\le\log\|\sigma_p\|+D(P\|p).
\]
For the reverse, minimize the convex function \(s\mapsto\|\sum_is_i|u_i\rangle\langle u_i|\|-\sum_iP_i\log s_i\) over \(s_i>0\); let \(w\) be a top unit eigenvector of \(Z=\sum_is_i|u_i\rangle\langle u_i|\). First-order optimality gives \(s_i=P_i/\langle w,u_i\rangle^2\), hence \(\|Z\|=w^*Zw=\sum_iP_i=1\) and \(Zw=\sum_iP_i u_i/\langle w,u_i\rangle=w\), i.e. \(w\) is a critical point and
\[
\sum_iP_i\log\langle w,u_i\rangle^2
=\log\|Z\|+\sum_iP_i\log P_i-\sum_iP_i\log s_i
\ge \min_p[\log\|\sigma_p\|+D(P\|p)].
\]
This proves (1).

Now for the upper bound on \(B_n\): choosing the product pure state \(\rho=|c^{\otimes n}\rangle\langle c^{\otimes n}|\) in the definition of \(\tau_n\) gives, for every exact type \(P_n\),
\[
\tau_n(P_n,U)\ge\prod_i\langle c,u_i\rangle^{2n(P_n)_i}
=\exp\Big(-n\sum_i(P_n)_i\log\frac1{\langle c,u_i\rangle^2}\Big),
\]
hence \(B_n(P_n,U)\le\lambda_U(P_n)\to\lambda_U(P)\).

For the reverse, fix \(p\in\Delta\) and let \(\mu_{p,n}\) be the product measure \(p^{\otimes n}\) conditioned on the type class \(T_{P_n}^n\), with normalizer \(Z_{p,n}=\Pr_{p^{\otimes n}}(T_{P_n}^n)\). Then
\[
\rho_{p,n}:=\sum_{x\in T_{P_n}^n}\mu_{p,n}(x)|v_x\rangle\langle v_x|
=\frac1{Z_{p,n}}\sum_{x\in T_{P_n}^n}p^{\otimes n}(x)|v_x\rangle\langle v_x|,
\qquad 0\preceq\sum_{x\in T_{P_n}^n}p^{\otimes n}(x)|v_x\rangle\langle v_x|\preceq\sigma_p^{\otimes n},
\]
so \(\tau_n(P_n,U)\le\|\rho_{p,n}\|\le\|\sigma_p\|^n/Z_{p,n}\). The method of types (Sanov) gives \(\frac1n\log Z_{p,n}\to-D(P\|p)\) as \(P_n\to P\). Therefore
\[
\limsup_{n\to\infty}\frac1n\log\tau_n(P_n,U)
\le\log\|\sigma_p\|+D(P\|p)
\quad\text{for every }p,
\]
hence by (1) it is \(\le-\lambda_U(P)\). Combined with the product-state lower bound this yields \(\frac1n\log\tau_n\to-\lambda_U(P)\), i.e. \(B_n\to\lambda_U(P)\). \(\square\)

**Numerical checks.** Equation (1) was verified on 6 random representations/priors with residuals \(\le1.4\times10^{-15}\); on the four main types the identity agrees with the two-sided \(\lambda\) computation to \(<10^{-15}\). The SDP for \(\tau_n\) (CLARABEL) and the product-state lower bound agree exactly on small types where they are tight (see §2.3).

**Remark (what more would be needed).** To beat \(\lambda\) one must use a constraint not captured by the mixture state \(\rho_\mu=\sum\mu_x|v_x\rangle\langle v_x|\). For a uniform independent code \(\rho_\mu\) is a scaled orthogonal projection: \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\). The relaxed optimization defining \(\tau_n\) drops this flat-spectrum (exact-independence) constraint; the optimal \(\mu\) from the proof is a product-Gibbs mixture, generally not flat. Adding \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\) gives a valid but non-convex/rank-constrained refinement; we did not evaluate it and state it as an open next object.

### 2.2 Candidate B: Rényi-\(k\) / purity family

For \(k>1\) set \(\rho_\mu=\sum_{x\in T_P^n}\mu_x|v_x\rangle\langle v_x|\),
\[
m_{n,k}(P,U):=\min_{\mu\in\Delta(T_P^n)}\operatorname{tr}(\rho_\mu^k),\qquad
B_{n,k}(P,U):=-\frac1n\log m_{n,k}(P,U)^{1/(k-1)}.
\]
For an independent set \(A\) with uniform \(\mu\), \(\rho_\mu=|A|^{-1}\Pi_A\), so \(\operatorname{tr}\rho_\mu^k=|A|^{1-k}\) and hence \(m_{n,k}^{1/(k-1)}\le|A|^{-1}\); therefore \(B_{n,k}\ge\frac1n\log|A|\) and \(B_{n,k}\) is a valid finite-level upper bound. Since for a density matrix \(\rho\),
\[
\operatorname{tr}(\rho^k)^{1/(k-1)}\le\|\rho\|\quad(k>1),
\]
we have \(m_{n,k}^{1/(k-1)}\le\tau_n\), i.e.
\[
B_{n,k}(P,U)\ge B_{n,\infty}(P,U)=B_n(P,U).
\]
Hence every fixed-\(k\) Rényi/purity member is weaker than the \(k=\infty\) test-state bound, which by Theorem W3-1 converges to \(\lambda_U(P)\). (\(k=2\) is the purity/two-replica functional \(\min_\mu\mu^T K^{\otimes n}\mu\) with \(K_{ab}=|\langle u_a,u_b\rangle|^2\); its finite values are below.)

### 2.3 Finite-level numerical data

\(U\) here is the uniform-optimal representation \(U=\mathrm{rep}(0.9045568953,2.4753532186)\); \(\lambda_{\min}\) optimizes over representations, \(\lambda_U\) is fixed to this \(U\). \(B_{\rm ov}\) is the exact SDP value of \(B_n(P,U)\); \(k=2\) is \(B_{n,2}(P,U)\). \(B_{\rm ov}\) for uniform \(n=5\) was not solved exactly (dimension \(3^5=243\)); the table reports its bracket: lower bound from the uniform-\(p\) state \(\lambda_{\max}(\rho_p)\), upper bound \(\lambda_U\).

| type | \(n\) | \(|T_P^n|\) | \(\alpha_{\rm exact}\) | exact rate | \(\lambda_{\min}\) | \(\lambda_U\) | \(B_{\rm ov}\) | \(B_{n,2}\) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| adjacent pair \((1,1,0,0,0)/2\) | 2 | 2 | 1 | 0 | 0 | 0.2119353560 | 0.1848200251 | 0.2784792713 |
| nonadjacent pair \((1,0,1,0,0)/2\) | 2 | 2 | 2 | 0.3465735903 | 0.6931471806 | 0.6931471806 | 0.3465735903 | 0.3465735903 |
| nonadjacent pair, level \(n=4\) | 4 | 6 | 6 | 0.4479398673 | 0.6931471806 | 0.6931471806 | 0.4479398674 | 0.4479398673 |
| \((1,1,1,0,0)/3\) | 3 | 6 | 3 | 0.3662040962 | 0.4620981204 | 0.5201311270 | 0.4080713506 | 0.5119086400 |
| \((1,1,1,1,0)/4\) | 4 | 24 | 6 | 0.4479398673 | 0.6931471806 | 0.7496891523 | 0.5871795028 | 0.7000790093 |
| uniform \(U\), \(n=5\) | 5 | 120 | 25 | 0.6437751650 | 0.8047189562 | 0.8047189562 | in \([0.6894660600,\ 0.8047189562]\) | 0.8342254044 |

`α_exact` values are HiGHS MILP maxima on the induced type-class graphs. Observations: (i) finite-\(n\) \(B_{\rm ov}\) is strictly below \(\lambda\) and above the exact finite rate, as expected; (ii) at the nonadjacent-pair types all type-class words are pairwise orthogonal, \(B_{\rm ov}=\frac1n\log|T|=\) exact rate, and it tends to \(\log2=\lambda\) from below; (iii) \(B_{n,2}\ge B_{\rm ov}\) in every row and can exceed \(\lambda_U\) (weaker); (iv) at uniform \(n=5\) the exact type class has \(\alpha=25\), rate \(0.6438<\log\sqrt5=0.8047\); the asymptotic theorem gives \(B_n\to\log\sqrt5\).

### 2.4 Other candidate directions in the brief

* **(i) Rényi/conditional-min-entropy refinements.** Covered by Candidate B (purity/Rényi-\(k\) of the two-replica state). Uniform calibration holds in the limit (\(B_n(U)\to\log\sqrt5\)); prior Petz–Rényi quantum \(\vartheta_\alpha\) is \(\ge\vartheta\) on \(C_7\) and gives no window point. No new strict sub-\(\lambda\) functional.
* **(ii) Entropy of independent-set distributions with a type or covariance constraint.** The type constraint is exactly the restriction \(x\in T_P^n\); every functional of the averaged state \(\rho_\mu\) that is monotone under its operator norm (or any Schatten/Rényi moment) is controlled by W3-1 and collapses to \(\lambda_U\). The natural genuinely new constraint is exact independence/flat spectrum \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\), left open in §2.1.
* **(iii) Two-replica / nonlinear \(f\)-divergence tied to the theta corner.** The \(k=2\) purity \(\operatorname{tr}\rho_\mu^2=\mu^T K^{\otimes n}\mu\) with \(K_{ab}=|\langle u_a,u_b\rangle|^2\) is the two-replica functional; it is finite-\(n\) valid, dominated by \(k=\infty\) and collapses. Higher \(f\)-divergences depending only on the spectrum of \(\rho_\mu\) are bounded by the same operator-norm argument; no strict improvement.
* **(iv) Optimization over random-variable couplings (Marton's original proof structure) with an extra multiplicative constraint.** Marton's Bessel step is the sharp inequality for orthonormal product tensors at fixed type. Adding a multiplicative constraint produces a spectral-point/convex-corner object; known spectral points are \(\ge\vartheta\) on \(C_7\) (or, for theta-corner refinements, give \(9\) on \(G_{27}\)), so no concrete new object was obtained.
* **(v) Graph-entropy/Körner-type bounds on the type class.** The Körner/CKLMS entropy of \(C_5\) at uniform is \(H_{STAB(C_5)}(U)=\log(5/2)=0.9162907\ldots>\lambda(C_5,U)=\log\sqrt5=0.8047190\), so it is a weaker upper bound; it also fails as a general capacity upper bound (e.g. edgeless graphs). No competitive candidate.

### 2.5 Exact collapse/obstruction statements (summary)

* **Exact collapse:** Theorem W3-1: \(B_n(P_n,U)\to\lambda_U(P)\) for every orthonormal representation \(U\), and hence \(\min_U\lim_nB_n(P_n,U)=\lambda(C_5,P)\). This kills the mixed/entangled test-state and Schatten/Rényi class as a source of a strict sub-\(\lambda\) bound.
* **Exact domination:** \(B_{n,k}\ge B_{n,\infty}\); no \(k>1\) can improve on the collapse.
* **Exact obstruction for theta-corner candidates:** on \(G_{27}\), \(TH_{\mathrm{edges}}\)/Marton entropy evaluates to \(\vartheta(G_{27})=9\), not \(\le7\); passing the \(G_{27}\) gate requires a non-theta (rank/Haemers-like) mechanism, and the one tested in W-01 (type-refined fractional Haemers) failed the exact uniform-\(C_5\) calibration (\(\sqrt5\)).
* **No finite-level claim:** all finite \(B_n\) values in §2.3 are below \(\lambda\) only by finite-\(n\)/type-counting deficits; their limits are \(\lambda\), so they are not Θ bounds.

---

## 3. Task 4 — calibrations and finite exact tests

### 3.1 Uniform \(C_5\), \(G_{27}\), finite powers

* **Uniform \(C_5\):** \(\lambda(C_5,U)=\log\sqrt5=0.804718956217050\ldots\) (certificate error \(3\times10^{-16}\)); \(\vartheta(C_5)=\sqrt5\). Exact \(\alpha(C_5^2)=5=\vartheta(C_5)^2\): uniform calibration is tight.
* **Finite \(C_5/C_7\) levels** (exact HiGHS MILP; \(C_7^3=33\) taken from the record):

| graph | \(\vartheta(G)\) | \(\alpha(G^2)\) | root \(2\) | \(\vartheta^2\) | \(\alpha(G^3)\) | root \(3\) | \(\vartheta^3\) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| \(C_5\) | 2.2360679775 | 5 | 2.2360679775 | 5 | 10 | 2.1544346900 | 11.1803398875 |
| \(C_7\) | 3.3176672074 | 10 | 3.1622776602 | 11.0069157 | 33 | 3.20753433 | 36.51728327 |

* **\(G_{27}\) positive control.** \(G_{27}=SRG(27,10,1,5)\): exact \(\alpha(G_{27})=6\), \(\operatorname{rank}(I-A)=7\) (Haemers bound \(7\)), \(\vartheta(G_{27})=9.0000000009\). A candidate type-adaptive/theta-corner entropy gives \(9\) on \(G_{27}\), so it fails the \(G_{27}\le7\) gate; the gate's “7 vs 9” is the Haemers-vs-theta separation, not \(\alpha\).
* **W32.3 window.** For every spectral point with \(x=\Phi(C_7)\in[\Theta_{\rm lo},\vartheta_7)\), one must have \(y=\Phi(\overline{C_7})\in(7/x,\sqrt5]\); rows in `outputs/02_candidates_calibration.json` (`x=3.258840754746, 3.26, 3.265544, 3.27, 3.28, 3.30, 3.31, 3.3176672`). At \(x=3.30\), \(y\in(2.121212,2.236068]\); at \(x=3.258840754746\), \(y\in(2.148003,2.236068]\).

### 3.2 Weighted blow-up exact anchors (rechecked)

\(q=(359,19,8,8,348)\), \(|q|=742\), \(\alpha_w=367\), diagonal code weight \(\sum_i q_iq_{2i}=134753\), \(\vartheta_w=367.5885577388696\). The weighted-\(C_5\) reduction uses \(p^*=(0.7009033291,\ldots)\), not \(q/742\); see §1.4.

---

## 4. Sharpest proved theorem and laws

**Theorem W3-1 (restated as the deliverable theorem).**
*Domain:* finite graph \(G\), a finite-dimensional orthonormal representation \(U=(u_i)\) of \(G\) (\(u_i\perp u_j\) for nonedges), \(P\in\Delta(V(G))\), and rational types \(P_n\to P\) with \(nP_n\in\mathbb Z^V\).
*Object:* \(\tau_n(P_n,U)=\max_{\rho\succeq0,\operatorname{tr}\rho=1}\min_{x\in T_{P_n}^n}\langle v_x,\rho v_x\rangle\), \(B_n(P_n,U)=-\frac1n\log\tau_n(P_n,U)\).
*Laws proved:*
1. **Finite-level upper bound:** for every independent \(A\subseteq T_{P_n}^n\), \(|A|\le\tau_n^{-1}\); hence \(B_n\ge\frac1n\log\alpha(G^n[T_{P_n}^n])\).
2. **Exact asymptotic collapse:** \(B_n(P_n,U)\to\lambda_U(P)\).
3. **Variational identity:** for all \(P,U\), \(\max_c\sum_iP_i\log\langle c,u_i\rangle^2=\min_p[\log\|\sum_ip_i|u_i\rangle\langle u_i|\|+D(P\|p)]\).
4. **Rényi domination:** for all \(k>1\), \(B_{n,k}\ge B_{n,\infty}=B_n\).
*Evaluation target:* \(G=C_5\), any full-support \(P\), particularly \(P=P_2\), \(p^*\), \(q/742\), uniform \(U\).
*Exact obstruction/missing object:* the theorem proves that the entire mixed-test-state/Rényi-\(k\) class is asymptotically \(\lambda_U\), hence cannot supply the strict weighted-pentagon gap. To get a strict gap, one needs a genuinely non-theta-corner functional — e.g. a type-adaptive convex corner strictly smaller than \(TH\) in entropy (satisfying Vrana's (C1)-(C4)), or a rank/Haemers-like type functional satisfying uniform calibration and \(G_{27}\le7\) — or a non-convex flat-spectrum constraint \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\).

---

## 5. The single most important missing lemma / falsifier

**Missing lemma (W3-ML).** There exists a full-support \(P\in\Delta(V(C_5))\) and a type-adaptive upper-bound functional \(\Psi\) such that
\[
\Psi(C_5,P)\ge C(C_5,P),\qquad
\Psi(C_5,P)<\lambda(C_5,P),
\]
and, if \(\Psi\) is upgraded to a spectral point \(f_\Psi\) (monotone, multiplicative, \(f(K_1)=1\)), it satisfies the calibration gates \(f(C_5)=\sqrt5\) and \(f(G_{27})\le7\). The sharpest concrete target is \(P=p^*\), where \(\lambda(C_5,p^*)=0.141752258556392\): one needs a bound below this by a constant, not a finite-\(n\) error.

**Falsifier.**
* *To falsify the whole weighted-pentagon route:* prove \(C(C_5,P)=\lambda(C_5,P)\) for every full-support \(P\) (for \(C_5\) it is enough to prove the derived inequality \(C(C_5,P)+C(C_5,\sigma_*P)\ge H(P)\) for all such \(P\)); or construct an all-\(m\) weighted \(p^*\)-type code family with rate reaching \(\vartheta_w(q)\) (the record's C23 threshold needs 99.9893% of \(\vartheta_w\)).
* *To falsify a candidate inside the theta-corner family:* exhibit its value on \(G_{27}\) (>7) or show it is dominated by \(TH_{\mathrm{edges}}\)/Marton \(\lambda\) as in Theorem W3-1.
* *Within the two-replica class,* the single missing non-convex lemma is: prove or refute that imposing the flat-spectrum constraint \(\rho_\mu^2=\|\rho_\mu\|\rho_\mu\) on the minimizer in \(B_n\) lowers the asymptotic rate below \(\lambda_U(P)\). The relaxed (non-flat) version is rigorously collapsed by W3-1.

---

## 6. Files and reproducibility

All paths are relative to this directory (`research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w3_entropy_type/`).

* `README.md` — this report.
* `submission.md` — short evidence-linked summary for the lead.
* `scripts/01_marton_lambda.py` — theta-body SDPs + explicit feasible-representation / theta-body two-sided certificates; outputs `outputs/01_marton_lambda.json`.
* `scripts/02_candidates_calibration.py` — variational identity checks, overlap-SDP and purity/Rényi calculations, exact finite-level MILPs, \(G_{27}\), W32.3 window; outputs `outputs/02_candidates_calibration.json`.
* `scripts/03_verify_certificates.py` — independent replay of the feasible certificates and weighted-theta identity; outputs `outputs/03_verification.json`.
* `scripts/probe_lambda.py`, `scripts/probe_overlap_sdp.py` — exploratory probes retained for provenance (not needed for the final numbers).
* `outputs/01_marton_lambda.json`, `outputs/02_candidates_calibration.json`, `outputs/03_verification.json` — machine-readable results.

Exact commands:

```bash
cd research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase0/pod_s_spectral/w3_entropy_type
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_marton_lambda.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_candidates_calibration.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_verify_certificates.py
```

No result in this note moves the certified corridor \(3.2588407547461085<\Theta(C_7)\le 3.3176672073940954\).
