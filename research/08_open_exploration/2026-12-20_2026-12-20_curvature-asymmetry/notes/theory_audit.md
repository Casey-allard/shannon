# Theory audit — Vrana affine cone, the P6 anchor, and the curvature-asymmetry signature

**Author:** `theory-auditor` (team task `task-4`, tree `tree-45e64d36cfa7deb6`)
**Date:** 2026-12-20
**Write scope:** this file only. Everything below is reproducible by the inline `python3 -B` snippets quoted in §7; no repository file other than this note was written. `CUDA_VISIBLE_DEVICES=""` throughout.
**Sources read independently:** [`RESULTS.md`](../../../../RESULTS.md), [`MASTER_OBSTRUCTION_MAP_2026-12-20.md`](../../../01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md), the Vrana 1903.01857v1 full text/HTML fetched from the arXiv URLs in `notes/literature.md` (especially Theorem 1.1/1.2, Prop. 3.3, Prop. 3.12, Prop. 4.2, §4.7, Prop. 5.4, Theorem 5.10, Prop. 5.11), the campaign's [`literature.md`](literature.md) and [`rank_homotopy_lead.md`](rank_homotopy_lead.md), and prior local asymmetric-corner probes in `research/01_spectral_and_upper_atlas/c7_new_math/cycle{8,9,11}/`.

> **No `exp90` script/data exists in the workspace.** A repo-wide search finds `exp90` only in the master obstruction map. I therefore audited the §4 numbers directly from the definitions and from the exact convex-corner/entropy formulas. The scalar consequences in §3 are independently re-derived; any additional LP inequalities that `exp90` may have used are not verifiable here.

---

## 0. Verdict at a glance

1. **All numerical claims in `MASTER_OBSTRUCTION_MAP` §4 reproduce** at the precision quoted there. In particular
   \(\vartheta(C_7)=3.3176672073940954\ldots\), \(\vartheta(\overline{C_7})=2.1099162641747424\ldots\), \(\vartheta(C_7)\vartheta(\overline{C_7})=7\), \(\log_2 3=1.5849625007211562\), \(\log_2 2=1\), \(\log_2(7/6)=0.22239242133644793\), and the two \(\vartheta\) bit jumps are \(0.14520667721773123\) and \(0.07718574411871669\).
2. **"Every spectral point agrees on P6" is TRUE, but the one-line reason in the map is not a proof.** Perfection gives the graph values \(f(P_6)=3\), \(f(\overline{P_6})=2\) for every spectral point; to pin the *probabilistic* values \(F(P_6,u_6)=\log_2 3\), \(F(\overline{P_6},u_6)=\log_2 2\) one additionally needs (a) Vrana Prop. 5.11 / strong splitting of perfect graphs for every spectral point, or the elementary balanced constant-composition code constructed in §2.3, and (b) support localisation \(F(G,P)=F(G[\operatorname{supp}P],P)\). With those, the P6 anchors and the map's jumps are rigorous. The statement is *not* "all spectral points have the same \(F(P_6,P)\) for every \(P\)"; for fixed \(P\) the value is independent of \(f\), but it varies with \(P\) (e.g. \(0\) at a point mass, \(\log_2 3\) at the uniform six-point distribution).
3. **The curvature-asymmetry statement is a correct necessary condition, but it is not an independent obstruction.** It is exactly the complement-duality inequality \(f(C_7)f(\overline{C_7})\ge 7\) (Vrana Prop. 4.2) translated by the universal P6 anchor:
   \[
   j(f)+\bar j(f)=\log_2\frac{f(C_7)f(\overline{C_7})}{7}+\log_2\frac76
   =\log_2\frac76+D_f(u_7)\ge\log_2\frac76,
   \]
   where \(D_f(P):=F(C_7,P)+F(\overline{C_7},P)-H(P)\ge0\) is the complement-splitting defect. It gives no new constraint beyond "\(f(C_7)<\vartheta(C_7)\) forces \(f(\overline{C_7})>7/f(C_7)>\vartheta(\overline{C_7})\)". In particular it neither proves nor refutes existence of a beating spectral point; that existence is *equivalent* to the open inequality \(\Theta(C_7)<\vartheta(C_7)\).
4. **One directional error in the map.** "on \(\overline{C_7}\) (jump \(>+0.07719\), **up to** \(+0.10300\) at \(3.25884\))" mislabels the number \(+0.10300\). At \(f(C_7)=x\), the lower envelope is \(\log_2(7/(2x))\); at \(x=3.25884\) it is \(0.1029964\ldots\). So \(0.10300\) is a **minimum** forced jump at that \(x\), not an upper bound. The actual range is
   \[
   \bar j(f)\in[\log_2(7/6)-j(f),\ \log_2(7/6)]
   \]
   (and \(\le\log_2(\sqrt5/2)=0.160964\ldots\) if \(f(C_5)=\sqrt5\)), so at \(x=3.25884\), \(\bar j\in[0.1029964\ldots,\,0.2223924\ldots]\). The lower bound \(>+0.07719\) at all beating points is correct.
5. **No contradiction or loophole was found in the finite scalar Vrana cone at \((C_7,\overline{C_7},P_6,C_5)\)**: §3 gives an explicit tuple in the beating region that satisfies every scalar constraint. A contradiction would require additional non-scalar P1/P2 information; none is known. I did not reproduce `exp90`'s full LP.
6. **No asymmetric mechanism tested here breaks self-duality while satisfying P1–P4.** Non-self-duality itself is allowed and realized (\(\overline{\chi}_f\)); "oriented", "topological" and "non-backtracking" raw invariants fail S1–S4 already on \(C_5,C_5^{\boxtimes2},C_7,P_6\); one-sided convex-corner deformations are already blocked at finite products by complement-duality locks (prior Cycle 9/11, re-checked here). The only open route is exactly a new tensor-compatible, crossed corner family \(C_f(C_7)\supsetneq\mathrm{TH}(\overline{C_7})\), \(C_f(\overline{C_7})\subsetneq\mathrm{TH}(C_7)\) (Vrana Thm 5.10), i.e. a new point below \(\vartheta\).
7. **Correction to `literature.md` §2.1 (minor gap, conclusion unaffected).** The 9-word product code in \(P_6^{\boxtimes2}\) is not itself a constant-composition code: each word \((a,b)\) has type \(\tfrac12\delta_a+\tfrac12\delta_b\ne u_S\). The argument becomes valid after taking \(k\)-fold products and retaining the balanced words (§2.3), or by using strong splitting. The stated values \(\log_2 3,\log_2 2\) are correct.

---

## 1. Exact definitions and the correct direction of the axioms

Let \(\mathcal G\) be finite simple graphs up to isomorphism. A **spectral point** is \(f:\mathcal G\to\mathbb R_{\ge0}\) with

- (S1) \(f(G\sqcup H)=f(G)+f(H)\);
- (S2) \(f(G\boxtimes H)=f(G)f(H)\);
- (S3) if \(\varphi:\overline H\to\overline G\) is a graph homomorphism then \(f(H)\le f(G)\);
- (S4) \(f(K_1)=1\).

(S3) is **co-homomorphism** monotonicity, not ordinary homomorphism monotonicity. This matters: there is an ordinary homomorphism \(C_7\to C_5\) (map \(0,1,\ldots,6\) to the closed walk \(0,1,0,1,2,3,4\)), while every spectral point has \(f(C_7)\ge\Theta(C_7)>2.5\ge f(C_5)\). Using ordinary homomorphisms in (S3) would contradict the known values. The direction above is the one in Vrana's Prop. 3.12 and the HTML source (the plain-text extraction drops the overlines). The master map's order \(\overline{C_7}\le C_5\le C_7\) is the corresponding co-order:
\[
\overline{C_7}\le C_5 \iff C_7\to\overline{C_5}\cong C_5,\qquad
C_5\le C_7 \iff C_5\to\overline{C_7},
\]
both true, giving \(f(\overline{C_7})\le f(C_5)\le f(C_7)\).

For \(P\in\mathcal P(V(G))\), \(F(G,P):=\log_2 f(G,P)\) is Vrana's logarithmic probabilistic refinement. Its defining properties (Vrana Thm 1.1) are

- (P1) \(P\mapsto F(G,P)\) is concave;
- (P2) \(F(G\boxtimes H,P)\le F(G,P_G)+F(H,P_H)\le F(G\boxtimes H,P)+I(G:H)_P\);
- (P3) \(F(G\sqcup H,pP_G\oplus(1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)\);
- (P4) if \(\varphi:\overline H\to\overline G\) is a homomorphism and \(P\in\mathcal P(V(H))\), then \(F(H,P)\le F(G,\varphi_*P)\);
- and \(f(G)=\max_{P\in\mathcal P(V(G))}2^{F(G,P)}\).

All these are **affine** inequalities in \(F\), so the set of admissible \(F\)'s is convex (Vrana §4.5). Conversely, every \(F\) satisfying P1–P4 gives a spectral point by Thm 1.2. Equivalently (Vrana Thm 5.10, Prop. 5.4), every spectral point is \(F(G,P)=H_{C_f(G)}(P)\) for a convex-corner family \(C_f(G)\) with

- (C1) \(C_f(K_1)=[0,1]\);
- (C2) \(C_f(G)\otimes C_f(H)\subseteq C_f(G\boxtimes H)\subseteq(C_f(G)^*\otimes C_f(H)^*)^*\);
- (C3) \(C_f(G\sqcup H)=C_f(G)\oplus C_f(H)\);
- (C4) \(\varphi:\overline H\to\overline G\) homomorphism \(\Rightarrow \varphi^*(C_f(G))\subseteq C_f(H)\).

Elementary consequences used repeatedly (all for every spectral point):

- \(f(G)\ge\alpha(G)\): if \(I\) is an independent set of size \(m\), then \(K_m\) is a subgraph of \(\overline G\); in co-order \(\overline{K_m}\le G\) (the homomorphism \(\overline{\overline{K_m}}=K_m\to\overline G\) is the inclusion), so \(f(G)\ge f(\overline{K_m})=m\) by (S3).
- \(f(K_n)=1\) (a single clique covers \(K_n\), or directly from (S3) with \(\overline{K_n}\to\overline{K_1}\)), and \(f(\overline{K_n})=n\) by (S1).
- \(f(G)\le\overline{\chi}_f(G)\), because fractional clique cover is the maximum spectral point. In particular
  \[
  f(C_5)\le 5/2,\qquad f(\overline{C_7})\le 7/3,\qquad f(C_7)\le 7/2.
  \]
- On a vertex-transitive graph \(G\), \(u_G\) maximises \(F(G,\cdot)\): \(F(G,u_G)=\log_2 f(G)\) for **every** spectral point. Proof: \(F(G,\cdot)\) is concave and \(\operatorname{Aut}(G)\)-invariant; averaging any \(P\) over the automorphism group gives \(u_G\) and cannot decrease \(F\). Hence \(f(G)=\max_P2^F=2^{F(G,u_G)}\).
- Support localisation: \(F(G,P)=F(G[\operatorname{supp}P],P)\) (Vrana, immediately after Prop. 3.3; used in §2.3).
- For a **perfect** graph \(H\), all spectral points give the same \(F(H,P)\) for every \(P\), and it equals the value for \(\overline{\chi}_f\) (Vrana Prop. 5.11: \(H\) perfect \(\Leftrightarrow\) \(\operatorname{ev}_{H,P}\) is constant in \(f\) for all \(P\)). Also \(f(H)=\alpha(H)\) for every spectral point: \(\alpha(H)\le f(H)\le\overline{\chi}_f(H)=\alpha(H)\). The equality \(\overline{\chi}_f(H)=\alpha(H)\) for perfect \(H\) is standard (for \(H=P_6,\overline{P_6}\) it is also checked directly below).
- Complement splitting defect: by Vrana Prop. 4.2,
  \[
  D_f(P):=F(C_7,P)+F(\overline{C_7},P)-H(P)\ge0.
  \]
  At \(P=u_7\) this is \(\log_2\bigl(f(C_7)f(\overline{C_7})/7\bigr)\). Equality \(D_f\equiv0\) on \(C_7\) is exactly strong splitting of \(F\) on \(C_7\) (the case for \(f=\vartheta\), and for every \(f\) on the perfect graph \(P_6\)).

---

## 2. Independent recomputation from definitions

### 2.1 \(\vartheta\) values, the product identity, and logs

With \(c=\cos(\pi/7)\),
\[
\vartheta(C_7)=\frac{7c}{1+c}=3.317667207394095392733\ldots,\qquad
\vartheta(\overline{C_7})=1+\frac1c=2.109916264174742382844\ldots .
\]
Both are roots of the relevant cubic (the C7 value satisfies \(t^3+7t^2-49t+49=0\), residual \(10^{-57}\) at 60-digit precision), and
\[
\vartheta(C_7)\vartheta(\overline{C_7})=7
\]
identically (multiply the two displayed formulas). This is the \(n=7\) Marton/Vrana identity quoted in the map and RESULTS. Numerical check: product \(=7+10^{-59}\).

Bit values (60-digit decimal arithmetic, then rounded):
\[
\begin{aligned}
\log_2 3 &=1.5849625007211561814537389439478165\ldots &&=1.5849625007,\\
\log_2 2 &=1, &&=1,\\
\log_2(7/6)&=0.2223924213364479259882303732840143\ldots &&=0.2223924213,\\
\log_2\vartheta(C_7)&=1.7301691779388874149782281966183135\ldots &&=1.7301691779,\\
\log_2\vartheta(\overline{C_7})&=1.0771857441187166924637411206135173\ldots &&=1.0771857441.
\end{aligned}
\]
Hence the two \(\vartheta\)-jumps are
\[
\begin{aligned}
j(\vartheta)&=\log_2\vartheta(C_7)-\log_2 3=0.14520667721773123352448925267\ldots,\\
\bar j(\vartheta)&=\log_2\vartheta(\overline{C_7})-\log_2 2=0.07718574411871669246374112061\ldots,
\end{aligned}
\]
and their sum is \(0.22239242133644792598823037328\ldots=\log_2(7/6)\), exact. This reproduces the map's `+0.14521`, `+0.07719`, `0.22239`.

### 2.2 Fractional clique cover and fractional Haemers (independent LP/SDP)

I computed the fractional clique-cover LP
\[
\overline{\chi}_f(G)=\min\Big\{\sum_C y_C:\ y_C\ge0,\ \sum_{C\ni v}y_C\ge1\ \forall v\Big\}
\]
over all cliques (singletons and edges of \(C_5,C_7\); all independent sets of \(C_7\) for \(\overline{C_7}\); edges/singletons for \(P_6,\overline{P_6}\)) with `scipy.optimize.linprog(method='highs')`. Results to \(10^{-12}\):

| graph | \(\alpha\) | \(\omega\) | \(\overline{\chi}_f\) (exact) | \(\vartheta\) (SDP) |
|---|---:|---:|---:|---:|
| \(C_5\) | 2 | 2 | \(5/2=2.5\) | \(2.23606798=\sqrt5\) |
| \(C_7\) | 3 | 2 | \(7/2=3.5\) | \(3.31766721\) |
| \(\overline{C_7}\) | 2 | 3 | \(7/3=2.33333333\) | \(2.10991627\) |
| \(P_6\) | 3 | 2 | \(3\) | \(3\) |
| \(\overline{P_6}\) | 2 | 3 | \(2\) | \(2\) |

The SDP values were obtained from the standard theta SDP \(\vartheta(G)=\max\{\operatorname{tr}(JX):X\succeq0,\operatorname{tr}X=1,X_{ij}=0\ \forall ij\in E(G)\}\) with CLARABEL (residual \(\lesssim3\cdot10^{-9}\); the exact trig formulas above are the reference). For \(C_7\): \(7/2=3.5\), for \(\overline{C_7}\): \(7/3\), for \(C_5\): \(5/2\). The fractional Haemers values used in the map, \(\mathcal H_f^{\mathbb F}(C_7)=7/2\) and \(\mathcal H_f^{\mathbb F}(\overline{C_7})=7/3\), are the local Stage-34/cycle21 exact results (see `literature.md` §2.4 for the local-status caveat); they give the same two jumps as \(\overline{\chi}_f\).

### 2.3 The P6 anchor: proof and the exact role of perfection

Let \(S\subset V(C_7)\) be any six vertices, \(u_S\) the uniform distribution on \(S\). Then \(C_7[S]\cong P_6\), \(\overline{C_7}[S]\cong\overline{P_6}\).

**Graph values.** \(\alpha(P_6)=3\), \(\alpha(\overline{P_6})=\omega(P_6)=2\). A clique cover of \(P_6\) by the three edges \((1,2),(3,4),(5,6)\) gives \(f(P_6)\le f(\overline{K_3})=3\) via the co-homomorphism \(\overline{P_6}\to K_3=\overline{\overline{K_3}}\); a clique cover of \(\overline{P_6}\) by the two independent sets \(\{1,3,5\},\{2,4,6\}\) of \(P_6\) gives \(f(\overline{P_6})\le f(\overline{K_2})=2\). Together with \(f\ge\alpha\):
\[
f(P_6)=3,\qquad f(\overline{P_6})=2\qquad\text{for every spectral point }f.
\]

**Probabilistic values at \(u_S\).** Let \(p:=F(C_7,u_S)=\log_2 3\) and \(q:=F(\overline{C_7},u_S)=\log_2 2\). Support localisation gives \(F(C_7,u_S)=F(P_6,u_6)\) and \(F(\overline{C_7},u_S)=F(\overline{P_6},u_6)\). Two independent proofs:

**(a) Strong splitting / Prop. 5.11.** \(P_6\) and \(\overline{P_6}\) are perfect (paths are bipartite; perfect graphs are closed under complement). By Vrana Prop. 5.11, \(F(P_6,\cdot)\) and \(F(\overline{P_6},\cdot)\) are independent of \(f\), and perfect graphs strongly split \(F\) (Vrana §4.7, citing Csiszár–Körner–Lovász–Marton–Simonyi): for every \(P\),
\[
F(P_6,P)+F(\overline{P_6},P)=H(P).
\]
At \(P=u_6\), \(H(u_6)=\log_2 6\). Since \(F(P_6,u_6)\le\log_2 f(P_6)=\log_2 3\) and \(F(\overline{P_6},u_6)\le\log_2 f(\overline{P_6})=\log_2 2\), and the two upper bounds sum to \(\log_2 6=H(u_6)\), both are equalities:
\[
F(P_6,u_6)=\log_2 3,\qquad F(\overline{P_6},u_6)=\log_2 2.
\]
(Already for \(f=\overline{\chi}_f\) this is the convex-corner calculation: \(F_{\overline{\chi}_f}(P_6,u_6)=H_{\mathrm{VP}(\overline{P_6})}(u_6)=\log_2 3\), because the uniform vector \(a_v=1/3\) is the average of the three matching-edge independent sets of \(\overline{P_6}\), and Jensen's inequality \(\sum a_v\le\alpha(\overline{P_6})=2\) gives the matching lower bound; similarly \(F_{\overline{\chi}_f}(\overline{P_6},u_6)=H_{\mathrm{VP}(P_6)}(u_6)=\log_2 2\), with \(a_v=1/2\) the average of the two independent sets above.)

**(b) Elementary balanced-code proof (also fixes the `literature.md` gap).** Let \(I_1=\{1,3,5\}\), \(I_2=\{2,4,6\}\). Then \(I_1,I_2\) are independent sets of \(P_6\), so \(\Omega:=I_1\times I_2\subset V(P_6)^{\times2}\) is an independent set of \(P_6^{\boxtimes2}\) of size \(9\). For \(k\) divisible by \(3\), take the \(k\)-fold strong product \(\Omega^k\subset P_6^{\boxtimes2k}\); it is independent of size \(9^k=3^{2k}\). A word in \(\Omega^k\) has the uniform type \(u_6\) precisely when each of \(1,3,5\) occurs \(k/3\) times among the \(k\) odd coordinates and each of \(2,4,6\) occurs \(k/3\) times among the \(k\) even coordinates. The number of such balanced words is
\[
\left(\frac{k!}{((k/3)!)^3}\right)^2=9^k\,e^{-O(\log k)},
\]
and every one of them lies in the constant-composition type class \(T^{2k}_{u_6}\). Hence
\[
\Theta(P_6,u_6)=\lim_{k\to\infty}\alpha\bigl(P_6^{\boxtimes2k}[T^{2k}_{u_6}]\bigr)^{1/(2k)}
\ge\lim_{k\to\infty}\bigl(9^k e^{-O(\log k)}\bigr)^{1/(2k)}=3 .
\]
The upper bound \(\Theta(P_6,u_6)\le f(P_6,u_6)\le f(P_6)=3\) (Prop. 4.1) squeezes to \(3\). (The \(9\)-word code itself does *not* lie in the type class; its words have type \(\tfrac12\delta_a+\tfrac12\delta_b\). The \(k\)-th power plus balance is the missing step.)

For \(\overline{P_6}\) the analogous construction uses the perfect matching \(E_1=\{1,2\},E_2=\{3,4\},E_3=\{5,6\}\): each \(E_i\) is an independent set of \(\overline{P_6}\), so \(\Omega':=E_1\times E_2\times E_3\subset\overline{P_6}^{\boxtimes3}\) is independent of size \(8=2^3\). In \((\Omega')^k\), the balanced words (each of the six symbols \(k/2\) times, \(k\) even) number \(\binom{k}{k/2}^3=8^k e^{-O(\log k)}\) and have uniform type \(u_6\); hence \(\Theta(\overline{P_6},u_6)\ge2\), and the upper bound \(\Theta\le f(\overline{P_6})=2\) gives equality.

**Conclusion.** \(p=\log_2 3\), \(q=\log_2 2\) are universal boundary values for every spectral point at the uniform distribution on a six-vertex support. The map's parenthetical is correct with this reading of "P6". The claim "every spectral point agrees identically on \(P_6\)" is also true in the stronger sense of Vrana Prop. 5.11: for each fixed \(P\), all \(f\) give the same \(F(P_6,P)\); the value depends on \(P\) (0 at a point mass, \(\log_2 3\) at the uniform distribution), it is only the uniform P6 value that enters the bit jumps.

### 2.4 P6-to-uniform bit jumps: \(\vartheta\) vs fractional clique cover

Because \(C_7,\overline{C_7}\) are vertex-transitive, \(F(C_7,u_7)=\log_2 f(C_7)\), \(F(\overline{C_7},u_7)=\log_2 f(\overline{C_7})\). The jumps are therefore
\[
j(f)=\log_2\frac{f(C_7)}{3},\qquad \bar j(f)=\log_2\frac{f(\overline{C_7})}{2}.
\]

| point \(f\) | \(f(C_7)\) | \(f(\overline{C_7})\) | \(F(C_7,u_S)\) | \(F(C_7,u_7)\) | \(j(f)\) | \(F(\overline{C_7},u_S)\) | \(F(\overline{C_7},u_7)\) | \(\bar j(f)\) | \(j+\bar j\) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(\vartheta\) | \(3.3176672074\) | \(2.1099162642\) | \(\log_2 3\) | \(1.7301691779\) | \(0.1452066772\) | \(\log_2 2\) | \(1.0771857441\) | \(0.0771857441\) | \(\log_2(7/6)=0.2223924213\) |
| \(\overline{\chi}_f\) | \(7/2=3.5\) | \(7/3=2.3333333333\) | \(\log_2 3\) | \(\log_2(7/2)=1.8073549221\) | \(\log_2(7/6)=0.2223924213\) | \(\log_2 2\) | \(\log_2(7/3)=1.2223924213\) | \(\log_2(7/6)=0.2223924213\) | \(2\log_2(7/6)=0.4447848427\) |
| \(\mathcal H_f^{\mathbb F}\) | \(7/2\) (local exact) | \(7/3\) (local exact) | \(\log_2 3\) | \(\log_2(7/2)\) | \(\log_2(7/6)\) | \(\log_2 2\) | \(\log_2(7/3)\) | \(\log_2(7/6)\) | \(2\log_2(7/6)\) |

Thus:
- \(\vartheta\)'s jumps are **not equal**: \(0.1452066772\) on \(C_7\) vs \(0.0771857441\) on \(\overline{C_7}\); they sum to \(\log_2(7/6)\) exactly because \(\vartheta(C_7)\vartheta(\overline{C_7})=7\).
- Both non-\(\vartheta\) families known here have **equal** jumps, each equal to \(\log_2(7/6)=0.2223924213\), and a strictly larger total sum \(2\log_2(7/6)\), because \(\overline{\chi}_f(C_7)\overline{\chi}_f(\overline{C_7})=49/6>7\).
- These are the exact "P6-to-uniform bit jumps for \(\vartheta\) vs fractional clique cover" requested.

I additionally checked the convex-corner entropies directly with the standard SDP
\[
H_{\mathrm{TH}(G)}(P)=\min_{a\in\mathrm{TH}(G)}-\sum_vP_v\log_2 a_v,\qquad
\mathrm{TH}(G)=\{a:\exists X\succeq0,\ X_{00}=1,\ X_{0i}=X_{ii}=a_i,\ X_{ij}=0\ \text{for }ij\notin E(G)\}
\]
(CLARABEL, `cvxpy`, natural-log objective converted to bits): \(H_{\mathrm{TH}(P_6)}(u_6)=1.58496250\), \(H_{\mathrm{TH}(\overline{P_6})}(u_6)=1.00000000\), \(H_{\mathrm{TH}(C_7)}(u_6\text{ on six consecutive vertices})=1.58496250\), \(H_{\mathrm{TH}(\overline{C_7})}(u_6\text{ on six consecutive vertices})=1.00000001\), \(H_{\mathrm{TH}(C_7)}(u_7)=1.73016918\), \(H_{\mathrm{TH}(\overline{C_7})}(u_7)=1.07718575\). This independently confirms support localisation and the anchor/jump values for \(f=\vartheta\). The analogous LP checks \(H_{\mathrm{VP}(\overline{P_6})}(u_6)=\log_2 3\), \(H_{\mathrm{VP}(P_6)}(u_6)=\log_2 2\), \(H_{\mathrm{VP}(\overline{C_7})}(u_7)=\log_2(7/2)\), \(H_{\mathrm{VP}(C_7)}(u_7)=\log_2(7/3)\) confirm the \(\overline{\chi}_f\) row (CKL entropy convention: \(F_{\overline{\chi}_f}(G,P)=H_{\mathrm{VP}(\overline G)}(P)\)).

---

## 3. Curvature asymmetry: exact identity, corrections, and finite-cone feasibility

### 3.1 The identity behind the signature

To avoid overloaded notation, put \(X:=\log_2 f(C_7)\), \(Y:=\log_2 f(\overline{C_7})\) (so \(f(C_7)=2^X\), \(f(\overline{C_7})=2^Y\)). Then
\[
j=X-\log_2 3,\qquad \bar j=Y-1 .
\]
Vrana Prop. 4.2 at \(P=u_7\) gives \(H(u_7)=\log_2 7\le F(C_7,u_7)+F(\overline{C_7},u_7)=X+Y\), i.e. \(f(C_7)f(\overline{C_7})\ge7\). At the P6 anchor equality holds for every \(f\) (\(\log_2 3+\log_2 2=\log_2 6=H(u_6)\)). Hence the **exact jump-sum identity**
\[
j(f)+\bar j(f)=X+Y-\log_2 6
=\log_2\frac{f(C_7)f(\overline{C_7})}{6}
=\log_2\frac76+\log_2\frac{f(C_7)f(\overline{C_7})}{7}
=\log_2\frac76+D_f(u_7)\ \ge\ \log_2\frac76,
\]
with \(D_f(u_7)=F(C_7,u_7)+F(\overline{C_7},u_7)-H(u_7)=\log_2\bigl(f(C_7)f(\overline{C_7})/7\bigr)\ge0\). The map's "sum = \(\log_2(7/6)\), exact" is the \(\vartheta\) case \(D_\vartheta(u_7)=0\).

Consequences for any \(f\) with \(X<\log_2\vartheta(C_7)\):
\[
0<X-\log_2 3<0.1452066772,\qquad
Y\ge\log_2 7-X>\log_2 7-\log_2\vartheta(C_7)=\log_2\vartheta(\overline{C_7}),
\]
so \(j(f)<j(\vartheta)\) and \(\bar j(f)>\bar j(\vartheta)=0.0771857441\). These are the map's first two inequalities; both are forced by \(f(C_7)<\vartheta(C_7)\) and complement duality. They are not additional hypotheses.

### 3.2 The numeric windows in the map

From \(f(\overline{C_7})\ge 7/f(C_7)\), \(f(\overline{C_7})\le\overline{\chi}_f(\overline{C_7})=7/3\), and \(\overline{C_7}\le C_5\): \(f(\overline{C_7})\le f(C_5)\le5/2\) (and \(\le\sqrt5\) if \(f(C_5)=\sqrt5\)):

| \(f(C_7)=x\) | \(7/x\) | \(7/3\) | \(\sqrt5\) | \(j=\log_2(x/3)\) | \(\bar j_{\min}=\log_2(7/(2x))\) |
|---:|---:|---:|---:|---:|---:|
| \(3.29000\) | \(2.1276595745\) | \(2.3333333333\) | \(2.2360679775\) | \(0.1331250832\) | \(0.0892673381\) |
| \(3.25884\) | \(2.1480035841\) | \(2.3333333333\) | \(2.2360679775\) | \(0.1193960208\) | \(0.1029964006\) |
| \(3.2588407547461085\) (certified lower endpoint) | \(2.1480030866\) | \(2.3333333333\) | \(2.2360679775\) | \(0.1193963549\) | \(0.1029960664\) |

The map's \(x=3.29\) interval \([2.12766,2.33333]\) and excess \(\ge0.0177433\) over \(\vartheta(\overline{C_7})=2.1099162642\) are correct; so is \(x=3.25884\): \([2.14800,2.33333]\), excess \(\ge0.0380873\). At \(x=3.29000\): \(2.1276595745-2.1099162642=0.0177433103\). At \(x=3.25884\): \(2.1480035841-2.1099162642=0.0380873199\). If \(f(C_5)=\sqrt5\), the upper endpoints become \(\sqrt5=2.2360679775\) in both rows.

With \(f(C_5)=\sqrt5\), \(\bar j\le\log_2(\sqrt5/2)=0.1609640474\) (vs the unconditional \(\bar j\le\log_2(7/6)=0.2223924213\)). In all cases the lower envelope is
\[
\bar j\ge\log_2\frac{7}{2x}=\log_2\frac76-j.
\]
At \(x=3.25884\) this minimum is \(0.1029964006\), which is the map's \(+0.10300\). **Correction:** this is a *lower bound*, not an "up to" upper bound. E.g. at \(x=3.29\) a point with \(f(\overline{C_7})=7/3\) has \(\bar j=0.2223924>0.103\). The map's allowed interval for \(\bar j\) at \(x=3.25884\) is \([0.10300,0.22239]\), and if \(f(C_5)=\sqrt5\), \([0.10300,0.16096]\).

### 3.3 Known points and convex mixtures

The three tabulated points in §2.4 show:
- \(\overline{\chi}_f\) and \(\mathcal H_f^{\mathbb F}\) are **above** \(\vartheta\) on both \(C_7\) and \(\overline{C_7}\), with jumps \(0.2223924\) on both graphs — they are the "symmetric, both larger" side, not the target region.
- The set of admissible \(F\)'s is convex (Vrana §4.5), so \(F_t=(1-t)F_{\vartheta}+tF_{\overline{\chi}_f}\), \(t\in[0,1]\), is a valid spectral point (a geometric-mean point on unnormalised values). At \(u_7\), \(F_t(C_7,u_7)=(1-t)\log_2\vartheta(C_7)+t\log_2(7/2)\ge\log_2\vartheta(C_7)\) because \(7/2>\vartheta(C_7)\); hence **no convex mixture of \(\vartheta\) and the known above-\(\vartheta\) points can enter the beating region**. A putative beating point must be a new extreme point (or a point outside the convex hull of the known points).

### 3.4 The finite scalar Vrana cone at \((C_7,\overline{C_7},P_6,C_5)\)

The quantities constrained by P1–P4 at these data are \(X,Y,Z:=\log_2 f(C_5)\) and the pinned anchors \(p=\log_2 3\), \(q=1\). The finite scalar constraints I can derive are:

1. \(X+Y\ge\log_2 7\) (P2 at the uniform diagonal distribution on \(C_7\boxtimes\overline{C_7}\), which has marginals \(u_7\) and \(F=\log_2 7\) by the seven-vertex diagonal independent set; equivalently Prop. 4.2 at \(u_7\));
2. \(Y\le Z\le X\) (P4/co-homomorphisms \(\overline{C_7}\le C_5\le C_7\));
3. \(Z\in[\log_2\sqrt5=1.1609640474,\ \log_2(5/2)=1.3219280949]\) (\(f(C_5)\ge\Theta(C_5)=\sqrt5\); \(f(C_5)\le\overline{\chi}_f(C_5)=5/2\));
4. \(X\in[\log_2 3.2588407547=1.7043588556,\ \log_2(7/2)=1.8073549221]\) and \(Y\in[\log_2\Theta(\overline{C_7}),\ \log_2(7/3)=1.2223924213]\); here the only universal lower bound is \(f\ge\Theta\), with the certified lower bounds in RESULTS (\(\Theta(\overline{C_7})\ge2.036699\ldots\));
5. P1 concavity at \(u_7=\frac67u_S+\frac17\delta\): \(X\ge\frac67\log_2 3=1.3585392863\), \(Y\ge\frac67\log_2 2=0.8571428571\) (weak).
6. \(p=\log_2 3\), \(q=1\) universal (Prop. 5.11 + support localisation, §2.3).

These constraints **do not exclude the beating region**. For example the tuple
\[
X=\log_2 3.29=1.7180875840,\qquad
Y=\log_2(7/3.29)=1.0892673381,\qquad
Z=\log_2 2.3=1.2016338612
\]
satisfies \(X+Y=\log_2 7\), \(Y\le Z\le X\), \(Z\in[1.160964,1.321928]\), \(X\in[1.704359,1.730169)\), \(Y>1.0771857\) and the concavity lower bounds. Thus the scalar affine cone at these four graphs admits a point strictly below \(\vartheta(C_7)\). Any proof that no beating point exists must use extra constraints beyond these scalar data (other distributions, other graphs, or higher products); no such contradiction is known.

This also explains why the "curvature asymmetry signature" cannot by itself be a no-go theorem: it is the boundary of the same inequality that the tuple saturates.

---

## 4. Asymmetric mechanisms outside the eight closed engines

### 4.1 What self-duality is, what the axioms force, and what they do not

Call \(f\) **product-self-dual at \(C_7\)** if \(f(C_7)f(\overline{C_7})=7\), equivalently \(D_f(u_7)=0\), equivalently the jump sum is exactly \(\log_2(7/6)\). Call \(f\) **strongly splitting on \(C_7\)** if \(D_f(P)=0\) for all \(P\). \(\vartheta\) is strongly splitting on every graph (Marton identity \(F_\vartheta(G,P)+F_\vartheta(\overline G,P)=H(P)\)), with corners \(C_\vartheta(G)=\mathrm{TH}(\overline G)\) satisfying \(C_\vartheta(\overline G)=C_\vartheta(G)^*\); it is the self-dual boundary point.

The axioms do **not** force self-duality. \(\overline{\chi}_f\) is a spectral point with \(D_{\overline{\chi}_f}(u_7)=\log_2(49/42)=\log_2(7/6)>0\), and \(C_{\overline{\chi}_f}(G)=\mathrm{VP}(\overline G)\) is not the antiblocker of \(C_{\overline{\chi}_f}(\overline G)\). So non-self-dual spectral points exist; asymmetry per se is allowed. What is forced is only the inequality \(D_f(P)\ge0\) (Prop. 4.2), i.e. at \(u_7\) the product \(f(C_7)f(\overline{C_7})\ge7\).

In convex-corner language (Vrana Thm 5.10), a beating point would need the crossed configuration
\[
C_f(C_7)\supsetneq\mathrm{TH}(\overline{C_7}),\qquad
C_f(\overline{C_7})\subsetneq\mathrm{TH}(C_7),
\]
with the same slice on the six-vertex support (because \(H_{\mathrm{TH}(\cdot)}\) agree with all points on perfect graphs). The hard constraints are (C2) for all strong products and (C4) for all co-homomorphisms; the n=1 shadow of (C2) on \(C_7\boxtimes\overline{C_7}\) is precisely \(X+Y\ge\log_2 7\). No axiom forbids the crossed corners, but any concrete attempt must satisfy (C2) at all powers, not just at n=1 or n=2.

### 4.2 One-sided entropy and asymmetric convex corners: concrete tests

1. **The "wrong side" vertex-packing entropy is not a spectral point.** The entropy with respect to the primal corner \(\mathrm{VP}(G)\) is
   \[
   G\ \mapsto\ 2^{\max_P H_{\mathrm{VP}(G)}(P)}=\chi_f(G)
   \]
   (fractional chromatic number). For \(C_7\), \(\chi_f(C_7)=7/3=2.3333<3=\alpha(C_7)\), so it violates \(f\ge\alpha\); on \(C_5^{\boxtimes2}\) it gives \(5<(5/2)^2=6.25\), so it also violates (S2). It is the raw entropy of the *uncomplemented* packing corner; the valid maximum spectral point uses \(C_{\overline{\chi}_f}(G)=\mathrm{VP}(\overline G)\) instead. This is a concrete warning about asymmetric/one-sided entropies: the side of the complement is part of the definition; without it the resulting functional fails the lower bound and multiplicativity.

2. **Complementary entropy \(F^*(G,P)=H(P)-F(G,P)\).** It is concave whenever \(F\) is a refinement (Vrana Prop. 3.3(iii)), and satisfies P2/P3-type identities (Prop. 4.7), but it fails the co-homomorphism monotonicity P4 in general (Theorem 4.8 only gives monotonicity under the extra property (L)); its maximum \(f^*(G)=\max_P2^{F^*}\) is the "complementary function" (for \(\overline{\chi}_f\) it is related to the independence number), not a spectral point. E.g. for \(f=\overline{\chi}_f\) on \(C_5^{\boxtimes2}\), \(f^*(C_5^{\boxtimes2})=25/(25/4)=4<5=\alpha(C_5^{\boxtimes2})\), so it violates the spectral lower bound. A one-sided dual entropy cannot simply be substituted for the primal one.

3. **One-sided 2-copy corners already fail at the first complement-product lock (prior Cycle 9/11, re-checked).** Cycle 9's `Thm B9.1`/`verify_cycle9_banach.py` tested a corner family \(B(G)\subseteq\mathrm{VP}(G)^\circ\) that interpolates from \(\mathrm{TH}\) toward \(\mathrm{VP}\) on \(C_7^{\boxtimes2}\) at parameter \(\lambda\), while leaving \(B(\overline{C_7}^{\boxtimes2})=\mathrm{TH}(\overline{C_7}^{\boxtimes2})\) (`4.451747`). At \(\lambda=0.35\) it gives \(f(C_7^{\boxtimes2})=10.632215\ldots\), but then
   \[
   f(C_7^{\boxtimes2})\,\vartheta(\overline{C_7})^2
   =10.6322146639\times4.4517466418
   =47.3319259252<49=\alpha(C_7^{\boxtimes2}\boxtimes\overline{C_7}^{\boxtimes2}),
   \]
   directly violating the complement lock. This is exactly the n=2 analogue of the curvature asymmetry: the missing jump on the complement must be paid. The "balanced" 2-copy specimen `(f(C7^2), f(C7bar^2))=(10.65,4.65)` passes finite gates but is only a finite-level specification; Cycle 11 `Thm B11.1` shows standalone 2-copy corners cannot be proved tensor-compatible as \(n\to\infty\) without proving \(\Theta(C_7)\le f_1^{1/2}\) independently. Cycle 11's "mixed-product \(\alpha>\omega\) reversal" rule also fails Gate 2 explicitly: \(f(C_7\boxtimes\overline{C_7})=6.963134<7\) while \(\alpha=7>\omega=6=2\cdot3\), `G3=False`.
   The master map's \(n=1\) asymmetry is the same phenomenon one power down; it is a necessary condition, not an extra obstruction.

4. **Lead's rank-homotopy candidate** ([`rank_homotopy_lead.md`](rank_homotopy_lead.md)) is another asymmetric convex-corner attempt; I independently re-derive its Gate-1 obstruction: for \(a>0\),
   \[
   f_a(C_5)=\frac{10}{4+a},\quad f_a(C_5^{\boxtimes2})\ge\frac{25}{4+a},\quad
   \frac{25}{4+a}-\left(\frac{10}{4+a}\right)^2=\frac{25a}{(4+a)^2}>0,
   \]
   so submultiplicativity fails at \(C_5^{\boxtimes2}\) for every nontrivial member. This is an exact rational counterexample, not numerical.

5. **Log-convex combinations of known points cannot beat \(\vartheta\).** Because \(F_t=(1-t)F_{\vartheta}+tF_g\) is admissible for every known above-\(\vartheta\) point \(g\) and every \(t\in[0,1]\), and \(F_t(C_7,u_7)\ge\log_2\vartheta(C_7)\), any beating point must lie outside the convex hull of the known points. This rules out "asymmetric interpolation between \(\vartheta\) and \(\overline{\chi}_f\)" as a route.

### 4.3 Oriented, topological, non-backtracking: direct counterexamples to S1–S4

Any proposed graph functional must be a function of the **isomorphism class of the unlabelled graph**. An orientation-dependent rule on \(C_7\) is not well-defined unless it is invariant under the reflection in \(\operatorname{Aut}(C_7)\cong D_7\), which reverses cyclic orientation; if it is invariant, the orientation has washed out. So "oriented entropy" cannot be a spectral point on undirected graphs unless it reduces to an orientation-independent function, and (P4)/(S3) with all co-homomorphisms (many not preserving any chosen orientation) removes the remaining freedom.

**Non-backtracking / Ihara / topological pressure.** Let \(B_G\) be the Hashimoto non-backtracking matrix. For a \(d\)-regular graph, its Perron eigenvalue is \(\rho(B_G)=d-1\). Hence:
\[
\rho(B_{C_5})=1,\quad \rho(B_{C_5^{\boxtimes2}})=7\ \ (C_5^{\boxtimes2}\text{ is }8\text{-regular}),\quad
\rho(B_{C_7})=1,\quad \rho(B_{P_6})=0\ \ (P_6\text{ is a tree}).
\]
The candidate \(f(G)=\exp(h_{\mathrm{NB}}(G))=\rho(B_G)\) (the exponential non-backtracking/topological growth rate) fails (S2) already on \(C_5\):
\[
f(C_5)=1,\qquad f(C_5^{\boxtimes2})=7\ne1^2=1.
\]
The shifted candidate \(f(G)=1+\rho(B_G)\) has \(f(C_5)=2<\sqrt5=\Theta(C_5)\) (fails \(f\ge\Theta\)), \(f(P_6)=1<3=\alpha(P_6)\) (fails \(f\ge\alpha\)), \(f(C_7)=2<\Theta(C_7)\), and also fails (S2) on \(C_5^{\boxtimes2}\) (\(8\ne2^2=4\)). The Ihara zeta is multiplicative versus disjoint union but has no product formula for \(\boxtimes\); these numbers are the simplest explicit refutation. Any "topological pressure" refinement would need to satisfy the same convex-corner axioms (C1)–(C4); no such construction is known.

**Topological invariants.** E.g. the reduced Euler characteristic of the independence complex: for \(K_n\) it is \(n-1\) (n isolated vertices), but every spectral point has \(f(K_n)=1\); for \(\overline{K_n}\) the independence complex is an \((n-1)\)-simplex, reduced Euler characteristic \(0\), while \(f(\overline{K_n})=n\). So the raw homotopy invariants fail normalization already; they cannot be spectral points without a substantial (and currently unknown) multiplicative entropy-like transform. (This does not rule out a future topological construction via Vrana corners, only the naive invariants.)

**Polynomial / convex geometry.** After Theorem 5.10 every spectral point is a family of convex corners satisfying (C1)–(C4); fixed-degree PSD/SOS/copositive tensor relaxations are the closed engines of the master map (engine 3 and 6) and their fixed-order collapses are recorded there. The remaining freedom is precisely a **non-self-dual, tensor-compatible** corner family; fixed-\(n\) SDP/P3 tests such as Cycle 9's are insufficient because (C2) must hold for all strong products. No polynomial/convex geometry construction outside that class was found in this audit.

### 4.4 Verdict on "could asymmetric mechanisms break self-duality?"

- They can in principle: the axioms allow non-self-dual points, and \(\overline{\chi}_f\) is a concrete example. Breaking \(D_f(u_7)=0\) is necessary to beat \(\vartheta(C_7)\).
- Every concrete asymmetric candidate tested here (primal-side entropy, complementary entropy, one-sided 2-copy corner, rank homotopy) fails an exact axiom or product/calibration lock before reaching a spectral point below \(\vartheta(C_7)\).
- The remaining target is a genuinely new tensor-compatible corner family with \(C_f(C_7)\supsetneq\mathrm{TH}(\overline{C_7})\) and \(C_f(\overline{C_7})\subsetneq\mathrm{TH}(C_7)\). Its existence would immediately prove \(\Theta(C_7)<\vartheta(C_7)\) (Vrana's theorem: \(\Theta(G)=\min_{f\in\Delta}f(G)\)), and conversely \(\Theta(C_7)<\vartheta(C_7)\) implies such a point exists. **Whether asymmetric mechanisms can realize it is therefore exactly the open problem, not a separate question.**

---

## 5. Adversarial checklist: when does a formula define a spectral point?

Do not call a formula a spectral point until all of the following are verified (each is a place a plausible-looking candidate can die):

1. **Domain/isomorphism invariance:** well-defined for isomorphism classes of finite simple graphs. No orientation/chirality/labelling dependence. (Kills raw oriented constructions on \(C_7\) unless reflection-invariant.)
2. **Normalisation:** \(f(K_1)=1\). For every \(n\): \(f(K_n)=1\) (single cliques) and \(f(\overline{K_n})=n\) (disjoint unions of \(K_1\)). Also \(f(G)\ge\alpha(G)\) and \(f(\overline G)\le\overline{\chi}_f(\overline G)\) must be sanity-checked; violations kill immediately. E.g. \(\chi_f(C_7)=7/3<\alpha(C_7)=3\) kills the uncomplemented VP entropy; the red herring "f(C7)<θ" is *below θ but above α*, so \(\Theta(C_7)\le f(C_7)\) is the real lower guard.
3. **S1:** additivity for disjoint union, including the linear term; for the probabilistic version, P3 includes \(+h(p)\) on disjoint union and no entropy term on join.
4. **S2:** exact multiplicativity for strong product, not just submultiplicativity; check a non-product pair like \(C_5^{\boxtimes2}\) (e.g. non-backtracking fails: \(1\to7\)).
5. **S3/P4:** monotonicity for **co-homomorphisms** \(\overline H\to\overline G\), not ordinary homomorphisms. Check the known co-order \(\overline{C_7}\le C_5\le C_7\) and the constraint \(f(\overline{C_7})\le f(C_5)\le f(C_7)\). Remember ordinary \(C_7\to C_5\) exists and cannot be used in the wrong direction.
6. **P1:** concavity of \(P\mapsto F(G,P)\) **and** concavity of \(H-F\) on every graph (equivalently a single convex-corner entropy \(H_A\)). Check on \(u_7=\frac67u_S+\frac17\delta\) and on mixtures of \(u_S\) with other distributions; check \(F(G,\delta_v)=0\).
7. **P2:** both inequalities with the mutual-information upper correction on every pair \((G,H)\) and every correlation \(P\), not only product marginals. The n=1 shadow for \(C_7\boxtimes\overline{C_7}\) is \(f(C_7)f(\overline{C_7})\ge7\).
8. **C1–C4 if using a corner formula:** \(C_f(K_1)=[0,1]\); tensor inclusion \(C_f(G)\otimes C_f(H)\subseteq C_f(G\boxtimes H)\subseteq(C_f(G)^*\otimes C_f(H)^*)^*\); direct sum on disjoint union; pullback under co-homomorphisms. Finite-\(n\) compatibility does not imply the all-\(n\) tensor inclusion (Cycle 9/11's warning).
9. **Perfect-graph and support pins:** for every spectral point, \(f(P_6)=3\), \(f(\overline{P_6})=2\), and at the uniform six-point distribution \(F(C_7,u_S)=\log_2 3\), \(F(\overline{C_7},u_S)=\log_2 2\); on vertex-transitive graphs \(F(G,u_G)=\log_2 f(G)\); \(F(G,P)\) depends only on \(G[\operatorname{supp}P]\). Use these as mandatory calibration tests.
10. **Complement/asymmetry sanity:** \(f(C_7)f(\overline{C_7})\ge7\); \(f(C_5)\in[\sqrt5,5/2]\); \(f(\overline{C_7})\le\min(f(C_5),7/3)\). A candidate that respects all of these but has \(f(C_7)<\vartheta(C_7)\) would be a genuine break of self-duality and a major result; a candidate that claims only the \(n=1\) asymmetry without a spectral point is not a construction.
11. **Convex corner caveat:** the map from a formula \(F\) to a spectral point is via \(f(G)=\max_P2^{F(G,P)}\) (Thm 1.2); verifying P1–P4 for a *given* F is sufficient. Conversely, any claimed spectral point must pass through this theorem, so an "entropy" that is merely concave or only satisfies P2 one-sided is not enough.

---

## 6. Bottom line for the campaign

- **Confirmed:** all exp90 numbers; the universal P6 boundary values \(\log_2 3,\log_2 2\) and the two \(\vartheta\) jumps \(0.1452066772\), \(0.0771857441\); the complement squeeze numbers at \(3.29\) and \(3.25884\); the qualitative forces \(j(f)<j(\vartheta)\), \(\bar j(f)>\bar j(\vartheta)\), \(j+\bar j\ge\log_2(7/6)\).
- **Corrected:** "up to \(+0.10300\)" is a lower-envelope value, not an upper bound; the true allowed range at \(x=3.25884\) is \([0.10300,0.22239]\) (or \([0.10300,0.16096]\) if \(f(C_5)=\sqrt5\)). The map's proof sketch "proper induced subgraphs are perfect \(\Rightarrow F(C_7,P_6)=\log_2 3\)" needs an extra step (Prop. 5.11/strong splitting, or the balanced constant-composition code); the conclusion is true. `literature.md`'s 9-word raw product code needs the \(k\)-fold balanced restriction to be a constant-composition code.
- **No contradiction found.** The finite scalar cone at \((C_7,\overline{C_7},P_6,C_5)\) admits beating tuples (explicit in §3.4). The curvature-asymmetry signature is equivalent to the known complement-duality bottleneck \(f(C_7)f(\overline{C_7})\ge7\) plus the P6 anchor; it is not an independent obstruction and cannot by itself rule out a spectral point below \(\vartheta(C_7)\).
- **Asymmetric mechanisms:** non-self-duality is allowed (and \(\overline{\chi}_f\) realizes it), but every tested one-sided/oriented/topological/non-backtracking/rank-homotopy construction fails an exact axiom or product lock. A viable asymmetric construction must be a new tensor-compatible convex-corner family with the crossed behaviour on \(C_7\) vs \(\overline{C_7}\); its existence is equivalent to the open inequality \(\Theta(C_7)<\vartheta(C_7)\).
- **Next tests that would be decisive:** (a) any explicit \(F\) satisfying P1–P4 with \(X<\log_2\vartheta(C_7)\); equivalently a spectral point below \(\vartheta\) (not just a finite-copy corner or an entropy formula); (b) an exact finite LP including all P1–P4 distributions (not just the scalar projection) to see whether any stronger affine inequality kills the beating region — I found none in the scalar projection and no such LP script exists in the workspace; (c) for asymmetric corner proposals, test (C2) at the next power (e.g. \(C_7^{\boxtimes2}\boxtimes\overline{C_7}^{\boxtimes2}\)) before investing in numerics at n=1.

---

## 7. Reproduction log (no shared code; `python3 -B`, `CUDA_VISIBLE_DEVICES=""`)

All scripts were run inline via `python3 -B` heredocs and wrote no files. Key checks:

1. **60-digit arithmetic** (`decimal`, 60 digits, Taylor cosine at \(\pi/7\)): produced
   \(\vartheta(C_7)=3.3176672073940953927332082980723813714619\ldots\),
   \(\vartheta(\overline{C_7})=2.1099162641747423828443897420128209621346\ldots\),
   product \(7.000\ldots\) (to \(10^{-57}\)),
   cubic residual \(10^{-57}\),
   \(\log_2 3=1.58496250072115618145373894394781650876\ldots\),
   \(\log_2(7/6)=0.22239242133644792598823037328401429988\ldots\),
   \(j(\vartheta)=0.14520667721773123352448925267049702265\ldots\),
   \(\bar j(\vartheta)=0.07718574411871669246374112061351727724\ldots\).
2. **Fractional clique cover** (`scipy.optimize.linprog`, HiGHS; cliques enumerated exhaustively): \(5/2,7/2,7/3,3,2\) on \(C_5,C_7,\overline{C_7},P_6,\overline{P_6}\) to \(10^{-12}\), as tabulated in §2.2. Theta via `cvxpy` + CLARABEL on the standard SDP gave \(3.317667210,2.109916268,3.000000013,2.0000000009\) (float solver; exact formulas used for the table).
3. **Theta-body entropy SDP** (`cvxpy`/CLARABEL, standard TH with orthogonality on non-edges; natural log converted by \(1/\ln2\)):
   \(P_6,u_6:1.5849624995\); \(\overline{P_6},u_6:1.0000000049\); \(C_7,u_7:1.7301691756\); \(\overline{C_7},u_7:1.0771857459\); \(C_7,u_6\text{-support}:1.5849624997\); \(\overline{C_7},u_6\text{-support}:1.0000000092\).
4. **VP entropy LP** (`cvxpy`/CLARABEL, convex hull of all independent sets):
   \(P_6:1.00000000\) bits; \(\overline{P_6}:1.58496251\); \(C_7:1.22239242=\log_2(7/3)\); \(\overline{C_7}:1.80735492=\log_2(7/2)\); six-point supports in C7 gave \(1.00000001\) (C7) and \(1.58496251\) (\(\overline{C_7}\)), confirming support localisation.
5. **Window numbers**: computed in decimal and double: \(7/3.29=2.1276595745\), \(7/3.25884=2.1480035841\), \(7/3=2.3333333333\), \(\sqrt5=2.2360679775\); excesses \(0.0177433103\) and \(0.0380873199\); \(\log_2(7/(2\cdot3.29))=0.0892673381\), \(\log_2(7/(2\cdot3.25884))=0.1029964006\).
6. **Prior asymmetric-corner numbers re-checked**: \(c_{0.35}=0.65/\vartheta(C_7)^2+0.35/10=0.09405378198\ldots\), \(f=1/c=10.632214664\), \(f\vartheta(\overline{C_7})^2=47.33192593<49\), \(367c^{2.5}=0.995650<1\). Rank-homotopy differences \(25/(4+a)-100/(4+a)^2=25a/(4+a)^2>0\) for \(a=0.1,0.33,0.4,0.472\).
7. **Non-backtracking**: \(d\)-regular Perron root \(d-1\): \(C_5:1\), \(C_5^{\boxtimes2}:7\) (degree \(8\)), \(C_7:1\), \(P_6:0\); \(1+\rho\): \(2< \sqrt5\); \(8\ne4\); \(2<\Theta(C_7)\).

**Files written by this task:** only this audit note. No changes to `RESULTS.md`, the master obstruction map, `literature.md`, prior campaign files, or any code.
