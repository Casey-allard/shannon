# Convex-corner / probabilistic graph-entropy candidates: two new constructions, both killed by exact finite witnesses

**Date:** 2026-12-20 (America/New_York)
**Author:** `convex-inventor` (team task `task-2`; tree `tree-45e64d36cfa7deb6`)
**Write scope:** this file only. No corridor movement, no new spectral point, no new upper bound below `vartheta(C_7)`.

---

## 0. Bottom line (no inflated claim)

I invented and tested **two genuinely new convex-corner-valued / probabilistic-entropy mechanisms** that are not convex combinations of known spectral refinements and are not rank/PSD/chain-rule retreads:

1. **Complement-reflection (Marton-symmetrised) theta refinement**
   $$F_t(G,P)=(1-t)F_\vartheta(G,P)+tF_\vartheta(\overline G,P),\qquad 0<t<1.$$
   It is concave with $H-F_t$ concave (so it is the entropy of a genuine convex corner by Vrana Prop. 5.4), it passes the scalar calibration window at $C_5$, $C_7$, $\overline{C_7}$, and it realises the required 7th-vertex jump asymmetry exactly, with $f_t(C_7)$ below $\vartheta(C_7)$ and $f_t(\overline{C_7})=7/f_t(C_7)$ for every $t\in(0,0.03952676]$. However it **fails P3 on $\overline K_2=K_1\sqcup K_1$** (giving $f_t(\overline K_2)=2^{1-t}\ne2$) and destroys the universal perfect-$P_6$ values: $f_t(P_6)=2^t3^{1-t}<3=\alpha(P_6)$ for every $t>0$, so (P1)–(P4) cannot all hold. Verdict: **refuted; not a spectral point for any $t>0$.**

2. **Induced-perfect-subgraph saturation corner**
   $$C_{\rm loc}(G):=\bigcap_{\varnothing\ne S\subseteq V(G),\ G[S]\text{ perfect}}\{x\in\mathbb R_{\ge0}^{V(G)}:\ x|_S\in \mathrm{VP}(\overline{G[S]})\},$$
   a new convex corner built only from the C4 values forced on perfect induced subgraphs (not a mixture of known points, not rank-based). Its exact symmetric radii are
   $$c_{\rm loc}(C_5)=\tfrac12,\qquad c_{\rm loc}(C_7)=\tfrac13,\qquad c_{\rm loc}(\overline{C_7})=\tfrac12,$$
   hence $f_{\rm loc}(C_5)=2<\sqrt5$, $f_{\rm loc}(C_7)=3<3.25884\le\Theta(C_7)$, $f_{\rm loc}(\overline{C_7})=2$. It already fails the scalar lower bound $f(C_5)\ge\sqrt5$, **and** it fails C2 (lower tensor inclusion) explicitly on $C_5\boxtimes C_5$: the point $(\tfrac12\mathbf 1_5)\otimes(\tfrac12\mathbf 1_5)=\tfrac14\mathbf 1_{25}\in C_{\rm loc}(C_5)\otimes C_{\rm loc}(C_5)$ is not in $C_{\rm loc}(C_5^{\boxtimes2})$ because an independent 5-set forces $\sum_{S}x\le1$ while its mass is $5/4$. Verdict: **refuted; C2/C3 are exactly what prevents local C4 saturation from being a spectral point.**

**No inflated claim:** these are candidate mechanisms and exact no-go results only. Neither produces a function satisfying P1–P4 with $f(C_7)<\vartheta(C_7)$; the certified corridor of `RESULTS.md` is untouched.

---

## 1. Framework, conventions, and the exact axioms

Vrana, *Probabilistic refinement of the asymptotic spectrum of graphs*, arXiv:1903.01857 / Combinatorica 41 (2021) 873–904. The local plain-text extraction `spectral_synth/refs/1903.01857.txt` drops overbars; the published PDF and the TeX source fetched by `lit-scout` (see `notes/literature.md` §1.1) have the correct statements. In particular **P4 and C4 use a homomorphism of complements**:
$$\varphi:\overline H\longrightarrow\overline G\ \text{a homomorphism}\quad\Longrightarrow\quad F(H,P)\le F(G,\varphi_*P).$$
We use base-2 logarithms and write $H(P)$ for Shannon entropy.

Let $f\in\Delta(\mathcal G)$ be a spectral point. Its refinement $F(G,P)=\log_2 f(G,P)$ satisfies:

- **(P1)** $P\mapsto F(G,P)$ is concave;
- **(P2)** $F(G\boxtimes H,P)\le F(G,P_G)+F(H,P_H)\le F(G\boxtimes H,P)+I(G:H)_P$;
- **(P3)** $F(G\sqcup H,pP_G\oplus(1-p)P_H)=pF(G,P_G)+(1-p)F(H,P_H)+h(p)$;
- **(P4)** $\varphi:\overline H\to\overline G$ a homomorphism $\Rightarrow$ $F(H,P)\le F(G,\varphi_*P)$.

Conversely every $F$ satisfying (P1)–(P4) gives $f(G)=\max_P 2^{F(G,P)}\in\Delta(\mathcal G)$ and $f(G)=\max_P 2^{F(G,P)}$ (Vrana Thm. 1.2). In particular the admissible $F$'s form a **convex** set.

**Convex-corner form (Vrana Thm. 5.10).** For a convex corner $A\subseteq\mathbb R_{\ge0}^{X}$ (compact, convex, down-closed, nonempty interior) put
$$H_A(P):=\min_{a\in A}\Bigl(-\sum_{x\in X}P(x)\log_2 a_x\Bigr).$$
Then $F(G,P)=H_{C_f(G)}(P)$ for a convex-corner-valued map $G\mapsto C_f(G)$ satisfying
- **(C1)** $C_f(K_1)=[0,1]$;
- **(C2)** $C_f(G)\otimes C_f(H)\subseteq C_f(G\boxtimes H)\subseteq (C_f(G)^*\otimes C_f(H)^*)^*$;
- **(C3)** $C_f(G\sqcup H)=C_f(G)\oplus C_f(H)$;
- **(C4)** $\varphi:\overline H\to\overline G$ a homomorphism $\Rightarrow$ $\varphi^*C_f(G)\subseteq C_f(H)$.

Here $A^*=\{b\ge0:\langle a,b\rangle\le1\ \forall a\in A\}$ is the antiblocker, $H_A(P)+H_{A^*}(P)=H(P)$, and $H_A(P)\ge H_B(P)$ for all $P$ iff $A\subseteq B$ (Csiszár–Körner–Lovász–Marton–Simonyi Lemma 5.3). Also $\varphi^*B=\{a\in\mathbb R_{\ge0}^{X}:\exists b\in B,\ a_x\le b_{\varphi(x)}\ \forall x\}$.

**Known corners (with the bars restored).**
- Lovász $\vartheta$: $C_\vartheta(G)=\mathrm{TH}(\overline G)$. Check: for vertex-transitive $C_7$, the symmetric point $c\mathbf1$ with $c=1/\vartheta(C_7)=0.301417\ldots$ gives $H=c$ entropy $-\log_2 c=\log_2\vartheta(C_7)=1.730169\ldots$ bits. (For $C_7$, $\mathrm{TH}(C_7)$ instead has symmetric radius $\vartheta(C_7)/7=1/\vartheta(\overline{C_7})=0.473958\ldots$; it is the corner for the complementary function, not for $\vartheta$.)
- Fractional clique cover $\overline{\chi}_f$: $C_{\overline{\chi}_f}(G)=\mathrm{VP}(\overline G)$ (Vrana published PDF, §5; local text line 1256 has the bar lost). On $C_7$ its uniform entropy is $\log_2(7/2)$, i.e. $f=7/2$.
- On a perfect graph $H$, all spectral points agree and $C_f(H)=\mathrm{VP}(\overline H)$. In particular for a 6-vertex induced subgraph $G[S]\cong P_6$ of $C_7$,
  $$F(C_7,u_S)=\log_2 3,\qquad F(\overline{C_7},u_S)=\log_2 2,$$
  for every spectral point.

**Minimax fact for vertex-transitive graphs.** If $C_f(G)$ is $\operatorname{Aut}(G)$-invariant, then $H_{C_f(G)}(\cdot)$ is concave and invariant, hence maximised at the uniform $u$; so $f(G)=2^{H_{C_f(G)}(u)}$. For a symmetric radius $c(G):=\max\{c:c\mathbf1\in C_f(G)\}$,
$$f(G)=\frac{1}{c(G)}\quad\text{(by AM--GM plus convexity/invariance)}.$$
Both $C_7$ and $\overline{C_7}$ are vertex-transitive. Also $F_\vartheta(G,P)+F_\vartheta(\overline G,P)=H(P)$ for every $G,P$ (Marton; Vrana §4.6), which at uniform on vertex-transitive $G$ is $\vartheta(G)\vartheta(\overline G)=|V(G)|$; for $C_7$, $\vartheta(C_7)\vartheta(\overline{C_7})=7$.

**Why a convex combination of known spectral refinements cannot work.** If $F=\sum_i\lambda_iF_i$ with $\lambda_i\ge0,\sum\lambda_i=1$, and every $F_i$ comes from a known spectral point, then at $u_7$
$$F(C_7,u_7)=\sum_i\lambda_iF_i(C_7,u_7)=\sum_i\lambda_i\log_2 f_i(C_7)\ge\log_2\vartheta(C_7),$$
because every known spectral point has $f_i(C_7)\ge\vartheta(C_7)$ (local screen; $\vartheta$ is the minimum of the known list). Hence $f(C_7)\ge\vartheta(C_7)$. In particular $f_{1/2}(C_7)=\sqrt{\vartheta(C_7)\cdot(7/2)}=3.4076\ldots>\vartheta(C_7)$. Both candidates below are outside the convex hull of known spectral refinements.

---

## 2. Candidate I — complement-reflection (Marton-symmetrised) theta refinement

### 2.1 Definition

For $0<t\le1$ define
$$F_t(G,P):=(1-t)F_\vartheta(G,P)+tF_\vartheta(\overline G,P)
=(1-2t)F_\vartheta(G,P)+tH(P),$$
where the second equality uses Marton's strong splitting $F_\vartheta(\overline G,P)=H(P)-F_\vartheta(G,P)$. Put $f_t(G):=\max_P 2^{F_t(G,P)}$.

At the extremes: $t=0$ is the Lovász point; $t=1$ is the complementary function $F_\vartheta^* (G,P)=H(P)-F_\vartheta(G,P)$, equivalently (as a corner on $V(G)$) the theta corner of the complement graph, $C_{\rm refl}(G)=\mathrm{TH}(G)$.

### 2.2 What does hold exactly

1. **P1 and the convex-corner property.** Both $P\mapsto F_\vartheta(G,P)$ and $P\mapsto F_\vartheta(\overline G,P)=H(P)-F_\vartheta(G,P)$ are concave (the second is the entropy of the antiblocker $C_\vartheta(G)^*=\mathrm{TH}(G)$). Hence $F_t(G,\cdot)$ is concave. Moreover
   $$H(P)-F_t(G,P)=(1-t)F_\vartheta(\overline G,P)+tF_\vartheta(G,P)$$
   is also concave. By Vrana Proposition 5.4, $F_t(G,\cdot)=H_{C_t(G)}(\cdot)$ for some convex corner $C_t(G)$ (which contains $\mathrm{TH}(\overline G)$-type constraints in the mixed sense; no simple radical formula is needed). Thus **P1 holds for every $G$ and $t$**, and $\{F_t\}$ is a new one-parameter concave family outside the convex hull of spectral refinements (the second term is not a spectral refinement of $G$).

2. **$C_5$: exact calibration is preserved.** Since $C_5\cong\overline{C_5}$ and $F_\vartheta(C_5,u_5)=\log_2\sqrt5=F_\vartheta(\overline{C_5},u_5)$, one has
   $$F_t(C_5,u_5)=\log_2\sqrt5,\qquad f_t(C_5)=\sqrt5\quad\text{for every }t.$$
   (The uniform is the maximiser for each term; their average is concave and $\operatorname{Aut}(C_5)$-invariant, so it is maximised at uniform.) Thus the $C_5$ gate **passes exactly** for all $t$.

3. **$C_7$ and $\overline{C_7}$: an exact one-parameter family through the whole W32.3 window.** Both graphs are vertex-transitive, so uniform maximises $F_t$. Using $\log_2\vartheta(C_7)=1.7301691779$, $\log_2\vartheta(\overline{C_7})=1.0771857441$, $\Delta:=\log_2(\vartheta(C_7)/\vartheta(\overline{C_7}))=0.6529834338$:
   $$f_t(C_7)=2^{(1-t)\log_2\vartheta(C_7)+t\log_2\vartheta(\overline{C_7})},\qquad
   f_t(\overline{C_7})=\frac7{f_t(C_7)}=2^{(1-t)\log_2\vartheta(\overline{C_7})+t\log_2\vartheta(C_7)}.$$
   Hence for every $t>0$:
   $$f_t(C_7)<\vartheta(C_7),\qquad f_t(\overline{C_7})>\vartheta(\overline{C_7}),\qquad f_t(C_7)f_t(\overline{C_7})=7.$$
   The lower certified bound $f_t(C_7)\ge 3.2588407547$ holds iff
   $$t\le t_{\max}:=\frac{\log_2\vartheta(C_7)-\log_2(3.2588407547461085)}{\Delta}=0.0395267644\ldots.$$
   Thus for **every $t\in(0,t_{\max}]$ all three scalar gates pass**: $f_t(C_5)=\sqrt5$, $x:=f_t(C_7)\in[3.2588407547,\vartheta(C_7))$, $y:=f_t(\overline{C_7})=7/x\in(\vartheta(\overline{C_7}),7/3)$.

   Representative values:
   | $t$ | $f_t(C_7)$ | $f_t(\overline{C_7})$ | $C_7$ jump (bits) | $\overline{C_7}$ jump (bits) |
   |---:|---:|---:|---:|---:|
   | $0.005$ | 3.31016759 | 2.11469656 | 0.14194176 | 0.08045066 |
   | $0.01$ | 3.30268493 | 2.11948768 | 0.13867684 | 0.08371558 |
   | $0.02$ | 3.28777030 | 2.12910251 | 0.13214701 | 0.09024541 |
   | $0.03$ | 3.27292303 | 2.13876096 | 0.12561717 | 0.09677525 |

4. **The required 7th-vertex jump asymmetry is realised exactly.** Because $P_6$ is perfect, $F_\vartheta(C_7,u_S)=\log_2 3$ and $F_\vartheta(\overline{C_7},u_S)=\log_2 2$ for $S$ of size 6. Therefore
   $$F_t(C_7,u_S)=(1-t)\log_2 3+t\log_2 2,\qquad
   F_t(\overline{C_7},u_S)=(1-t)\log_2 2+t\log_2 3,$$
   and, with $j_t:=\log_2(f_t(C_7)/3)$, $\bar j_t:=\log_2(f_t(\overline{C_7})/2)$,
   $$j_t=\log_2\frac{\vartheta(C_7)}3-t\underbrace{\bigl(\log_2(\vartheta(C_7)/\vartheta(\overline{C_7}))-\log_2(3/2)\bigr)}_{0.0680209331\ldots}
   =0.1452066772-0.0680209331\,t,$$
   $$\bar j_t=0.0771857441+0.0680209331\,t,\qquad j_t+\bar j_t=\log_2(7/6)=0.2223924213.$$
   So for every $t>0$, $j_t<0.14521$ while $\bar j_t>0.07719$: the exact "flatter than $\vartheta$ on $C_7$, steeper than $\vartheta$ on $\overline{C_7}$" curvature asymmetry. This is the main structural attraction of the construction.

### 2.3 Exact fatal obstructions

Despite all of the above, $F_t$ is **not** a spectral refinement for any $t>0$.

1. **P3 fails on the edgeless two-vertex graph (normalisation/$\alpha$ obstruction).** Let $G=\overline K_2=K_1\sqcup K_1$. Then $F_\vartheta(\overline K_2,P)=H(P)$ (corner $\mathrm{VP}(\overline{\overline K_2})=\mathrm{VP}(K_2)$ is the simplex) and $F_\vartheta(K_2,P)=0$ (corner $\mathrm{VP}(\overline{K_2})$ is the box $[0,1]^2$). Hence for every $P$,
   $$F_t(\overline K_2,P)=(1-t)H(P)+t\cdot0=(1-t)H(P).$$
   P3 with $G=H=K_1$, $p=1/2$ requires $F(\overline K_2,u_2)=h(1/2)=1$ bit; the formula gives $1-t$ bits. Equivalently $f_t(\overline K_2)=2^{1-t}\ne2$. So **P3 fails for every $t>0$**, and with it the spectral normalisation $f(\overline K_m)=m$.

2. **The universal $P_6$ value is destroyed; equivalently $f_t(P_6)<\alpha(P_6)=3$.** For $P_6$ itself (perfect), for every $P\in\mathcal P(V(P_6))$ one has $F_\vartheta(P_6,P)\le\log_2 f_\vartheta(P_6)=\log_2 3$ and $F_\vartheta(\overline{P_6},P)\le\log_2 f_\vartheta(\overline{P_6})=\log_2 2$. Therefore
   $$F_t(P_6,P)\le (1-t)\log_2 3+t\log_2 2\quad\forall P,\qquad
   f_t(P_6)\le 3^{1-t}2^t<3\quad(t>0).$$
   In particular $F_t(P_6,u_6)=(1-t)\log_2 3+t\log_2 2\ne\log_2 3$, although every spectral point must take the common perfect value $\log_2 3$ on $P_6$ (and $f(P_6)=\alpha(P_6)=3$). Thus $f_t$ violates the necessary spectral inequality $f(G)\ge\alpha(G)$ on a perfect graph.

3. **What is and is not checked for P4.** A natural P4 test pair is $H=\overline K_2$, $G=C_5$ with $\varphi$ sending the two vertices to an independent pair $\{0,2\}$ of $C_5$: the complement map $\overline H=K_2\to\overline{C_5}=C_5$ sends the edge to the edge $0\!-\!2$ of $\overline{C_5}$, so $\varphi:\overline H\to\overline G$ is a homomorphism. But for $P=u_2$ one computes
   $$F_t(\overline K_2,u_2)=(1-t)\log_2 2,\qquad F_t(C_5,\varphi_*u_2)=(1-t)\log_2 2,$$
   because the hole term on the support $\{0,2\}$ sees the perfect induced $\overline K_2$ and the complement term sees the perfect induced $K_2$ (whose box corner has entropy $0$). So this pair gives **equality**, not a violation: it is *not* a P4 witness. I did not locate a direct inequality-violation instance of P4, so P4 is marked **not independently refuted here**. It is not needed for the kill: if (P1)–(P4) held, Vrana's Theorem 1.2 would give a spectral point and hence $f(G)\ge\alpha(G)$ (derived from P4 and normalisation in Vrana), contradicting $f_t(P_6)=3^{1-t}2^t<3=\alpha(P_6)$ from item 2. Thus (P1)–(P4) cannot all hold for $F_t$; P3 is the explicitly witnessed failure, and either P2 or P4 must also fail along the way to $P_6$. We do not claim more than that.

   **Adversarial note:** the reflection mixture is a useful example of a candidate that passes all three *scalar* gates and the curvature-asymmetry test, including the exact W32.3 window and the jump sum, yet fails the structural axioms on tiny graphs. Scalar fitting is therefore not evidence of spectrality.

4. **The $t=1$ limit is the complementary function.** $F_1(G,P)=H(P)-F_\vartheta(G,P)=H_{\mathrm{TH}(G)}(P)$. On $C_7$ this gives $f_1(C_7)=2^{H_{\mathrm{TH}(C_7)}(u)}=\vartheta(\overline{C_7})=2.109916<3\le\alpha(C_7)$; equivalently the corner map $G\mapsto\mathrm{TH}(G)$ violates C3 on $\overline K_2=K_1\sqcup K_1$: $\mathrm{TH}(\overline K_2)=[0,1]^2$ while $[0,1]\oplus[0,1]$ is the simplex $\{x\ge0:x_1+x_2\le1\}$. So the whole reflection line is excluded, not just small $t$.

### 2.4 A P3-repair attempt and its residual obstruction

One can try to repair P3 by defining $F_t$ only on connected graphs (with $F_t=0$ on complete graphs) and extending to disjoint unions by the P3 formula; then P3 holds by construction and P1 follows from joint concavity of $p\mapsto pA+(1-p)B+h(p)$. However:

- On a connected complete graph $K_m$, $F_t(K_m,P)=tH(P)\ne0$ for $t>0$ unless one sets $t=0$ on complete graphs; the formula itself fails $f(K_m)=1$ and C4 from $K_m$ to $K_1$ (the constant cohomomorphism? a homomorphism $\overline{K_m}=\overline{K_m}\to\overline{K_1}=K_1$ exists since edgeless graphs map to a point; P4 forces $F(K_m,P)\le0$).
- Even if $t$ is set to $0$ on complete graphs, the connected perfect graph $P_6$ still has $f_t(P_6)=3^{1-t}2^t<3$ unless $t(P_6)=0$; and the exact P3 obstruction at $\overline K_2$ remains for every graph on which $t>0$.
- Thus the reflection mechanism cannot be repaired by a connected-component extension: the obstruction is not just the value of $h(p)$ on a disconnected union, it is the incompatibility of $F_\vartheta(\overline G,P)$ with the perfect-graph and $\alpha$-lower-bound structure.

**Candidate I verdict:** **new, natural, passes scalar gates and curvature asymmetry, refuted by P3 and the perfect-graph/$\alpha$ lower bound for all $t>0$; no spectral point.**

---

## 3. Candidate II — induced-perfect-subgraph saturation corner $C_{\rm loc}$

### 3.1 Definition (new corner-valued map, no mixture, no rank)

For a graph $G$, define
$$C_{\rm loc}(G):=\Bigl\{x\in\mathbb R_{\ge0}^{V(G)}:\ \forall\,\varnothing\ne S\subseteq V(G)\text{ with }G[S]\text{ perfect},\quad x|_S\in \mathrm{VP}(\overline{G[S]})\Bigr\}.$$
Equivalently, for every proper induced perfect subgraph $H=G[S]$, restrict $x$ to $H$ and demand that it lies in the known common corner $\mathrm{VP}(\overline H)$ (which equals $\mathrm{TH}(\overline H)$ for perfect $H$; on perfect $G$ it is the fixed spectral corner). This is an intersection of inverse images of convex corners under coordinate restrictions, hence a convex corner. It is not a convex combination of known spectral refinements; it is a *saturation* of the C4 constraints from induced embeddings.

Let $H_{\rm loc}(P):=H_{C_{\rm loc}(G)}(P)$ and $f_{\rm loc}(G):=\max_P2^{H_{\rm loc}(P)}$.

### 3.2 Exact finite computation of its vertex-transitive value

For a graph $G$ with automorphism group transitive, $C_{\rm loc}(G)$ is $\operatorname{Aut}(G)$-invariant, hence
$$f_{\rm loc}(G)=\frac1{c_{\rm loc}(G)},\qquad
c_{\rm loc}(G):=\max\{c\ge0:c\mathbf1\in C_{\rm loc}(G)\}.$$
For each nonempty subset $S$,
$$c_{\rm loc}(G)=\min_{\varnothing\ne S\subseteq V(G)}\ \max_{\substack{a\in\mathrm{VP}(\overline{G[S]})\\ a_v\ge c\ \forall v\in S}} c,$$
a finite linear program because $\mathrm{VP}(\overline{G[S]})$ is the convex hull of characteristic vectors of cliques of $G[S]$.

**Exact result obtained by exhaustive enumeration of all $2^n-1$ subsets ($n=5,7$) and solving the rational LP (HiGHS, no numerical issue at the vertices; the values are exact rationals):**

| $G$ | $n$ | minimizing $S$ | $c_{\rm loc}(G)$ | $f_{\rm loc}(G)=1/c_{\rm loc}$ | gate |
|---|---:|---|---:|---:|---|
| $C_5$ | 5 | any independent pair, e.g. $\{0,2\}$ | $1/2$ | $2$ | **fails** $f(C_5)\ge\sqrt5=2.236068$ |
| $C_7$ | 7 | any independent triple, e.g. $\{0,2,4\}$ | $1/3$ | $3$ | **fails** $f(C_7)\ge\Theta_{\rm lo}=3.25884075$ |
| $\overline{C_7}$ | 7 | any independent pair, e.g. $\{0,1\}$ | $1/2$ | $2$ | (also below $\alpha$ threshold; fails usefulness) |

The mechanism is transparent: an independent set $S$ of size $r$ induces $\overline K_r$ and forces $\sum_{v\in S}x_v\le1$; the constant vector $c\mathbf1$ then needs $rc\le1$, i.e. $c\le1/r$. For these graphs the independent set of size $\alpha(G)$ is the minimizing subset. Thus **the local saturation corner collapses to the independence-number point**,
$$f_{\rm loc}(C_5)=2,\quad f_{\rm loc}(C_7)=3,\quad f_{\rm loc}(\overline{C_7})=2,$$
which is far below the known capacity lower bounds. For $C_7$ it even has $f_{\rm loc}(C_7)=3=\alpha(C_7)<3.2588407547\le\Theta(C_7)$; for $C_5$ it already violates the exact calibration.

### 3.3 Exact C2 failure on $C_5\boxtimes C_5$

The local corner satisfies the **induced-embedding part of C4 by construction** and has the correct perfect-graph values, so the first axiom that can fail is the tensor-product condition (C2). It fails explicitly and exactly:

- By §3.2, $x=\frac12\mathbf1_5\in C_{\rm loc}(C_5)$. The tensor product corner contains $x\otimes x=\frac14\mathbf1_{25}$.
- But $\alpha(C_5^{\boxtimes2})=5$, and any independent 5-set $S$ in $C_5^{\boxtimes2}$ induces $\overline K_5$, so membership in $C_{\rm loc}(C_5^{\boxtimes2})$ forces
  $$\sum_{v\in S}\Bigl(\frac14\Bigr)=\frac54\le1,$$
  impossible. Hence
  $$C_{\rm loc}(C_5)\otimes C_{\rm loc}(C_5)\not\subseteq C_{\rm loc}(C_5^{\boxtimes2}),$$
  violating the lower half of C2. (This is the same kind of product failure that the rank homotopy and the earlier TH–VP radial/geometric interpolations meet, but for a purely local perfect-subgraph construction.)

The scalar failure on $C_5$ is even more immediate: if $C_{\rm loc}$ arose from an $F$ satisfying P1–P4, then Vrana's Theorem 1.2 would give a spectral point with $f(C_5)=2<\alpha(C_5)\le\Theta(C_5)=\sqrt5$, impossible. Thus at least one of C2/C3/P3/P4 fails; the tensor calculation above identifies the **lower C2 inclusion on $C_5^{\boxtimes2}$** as a concrete failure.

**Candidate II verdict:** **new corner-valued construction; refuted by exact values at $C_5$, $C_7$, $\overline{C_7}$ and by an explicit C2 counterexample on $C_5^{\boxtimes2}$.** It shows precisely why C4/local perfect-subgraph data alone cannot produce a spectral point: local saturation is far too large, and C2/C3 must cut it back at least from $\alpha$ up to $\Theta$.

---

## 4. Why these are not retreads / prior-art check

Searches were run with the required wrapper (`scripts/archive_index.py` + `scripts/archive_search.py`, patched `REPO_ROOT`, `DB_PATH`, `LOCK_PATH`, `skip_sync=True`, `kind='all'`, `limit=5–8`). Candidate wording and primitive queries:

- `"convex corner probabilistic graph entropy"` → S4 framework only (`spectral_synth/README.md` L162–177: "no concrete new corner is proposed; low priority").
- `"Vrana probabilistic refinement affine axioms"` → the framework and Vrana Theorem 5.10 citations.
- `"theta body convex corner entropy"` / `"Schrijver theta body convex corner"` → Cycle 8/23 corner audits (TH–VP radial/geometric/gap interpolations, Schrijver collapse), no reflection mixture or local saturation.
- `"complement reflection theta mixture refinement"`, `"theta of complement complementary refinement average convex combination"`, `"complementary function theta complement average refinement"`, `"Marton theta strong splitting symmetrized spectral point"` → only Vrana's general complementary-function section (§4.6) and Marton splitting identity; no $F_t=(1-t)F_\vartheta+tF_\vartheta^*$ candidate or its P3/P4 kill.
- `"perfect induced subgraph corner saturation intersection"`, `"local saturation convex corner theta body"`, `"convex corner valued graph parameter strong product"` → no prior $C_{\rm loc}$; closest are the Cycle 8 radial/geometric TH–VP° interpolations and `spectral_synth` S4 (which says no concrete corner exists).
- `"fractional stable set polytope entropy invalid C2 C4"` → prior FRAC/QSTAB sanity trap (uniform f=2 on C7 for those corners), confirming the general method of exact scalar falsification.
- `"P4 violation theta refinement nonuniform distribution K2 C5"` → no prior exact cohomomorphism counterexample; only general tests of type refinements.
- Primitive queries `"edge cover polytope graph entropy strong product"`, `"complementary theta refinement P3 disjoint union"`, `"tensor-stable convex corner spectral point"` → no overlapping candidate.

Also checked against the team's live notes: `notes/rank_homotopy_lead.md` (rank-inequality homotopy, C5² gate-1 failure) and `notes/literature.md` (verified Vrana and the state of the 2026 literature). The two candidates here are independent of that homotopy; Candidate I uses only the complement-reflection symmetry of $\vartheta$, Candidate II only induced perfect-subgraph saturation.

---

## 5. Concrete finite tests / formulas (reproducible next steps)

1. **Candidate I exact arithmetic test (no SDP, no solver, fractions/logs only).** With the definitions above, check for any $t\in(0,t_{\max}]$:
   $$f_t(C_5)=\sqrt5,\quad f_t(C_7)=2^{(1-t)\log_2\vartheta_7+t\log_2\vartheta_{\overline7}},\quad f_t(\overline{C_7})=7/f_t(C_7),$$
   $$j_t=0.1452066772-0.0680209331\,t,\quad \bar j_t=0.0771857441+0.0680209331\,t,$$
   and the failures
   $$F_t(\overline K_2,u_2)=(1-t)\ \text{bits}\ne1=h(1/2),\qquad f_t(P_6)=3^{1-t}2^t<3.$$
   A minimal Python check (standard library only) is:
   ```python
   from math import log2
   th7=7*__import__('math').cos(__import__('math').pi/7)/(1+__import__('math').cos(__import__('math').pi/7))
   th7b=1+1/__import__('math').cos(__import__('math').pi/7)
   for t in (0.005,0.01,0.02,0.03):
       x=2**((1-t)*log2(th7)+t*log2(th7b)); y=2**((1-t)*log2(th7b)+t*log2(th7))
       assert abs(x*y-7)<1e-12
       assert log2(x/3) < 0.14521 and log2(y/2) > 0.07719
       assert abs(((1-t)*log2(3)+t*log2(2)) - log2(3**(1-t)*2**t))<1e-12
       assert 3**(1-t)*2**t < 3          # perfect-graph value destroyed
   ```
   This is the finite test that refutes the candidate: a true spectral point cannot have $f(P_6)<3$ while $P_6$ is perfect and $\alpha(P_6)=3$.

2. **Candidate II exact finite LP.** Enumerate all nonempty $S\subseteq V(C_7)$; for each, form the clique indicators of the induced graph $G[S]$ (equivalently the extreme points of $\mathrm{VP}(\overline{G[S]})$) and solve
   $$\max c\quad\text{s.t.}\quad \sum_{q\ni v}w_q\ge c\ (\forall v\in S),\quad \sum_qw_q=1,\quad w_q\ge0.$$
   The minimum over $S$ is exactly $1/3$ (attained at the independent triple $\{0,2,4\}$); the same computation on $C_5$ gives $1/2$ (at $\{0,2\}$) and on $\overline{C_7}$ gives $1/2$ (at $\{0,1\}$). The C2 falsifier is just the rational inequality $5\cdot\frac14=\frac54>1$ for any independent 5-set in $C_5^{\boxtimes2}$. A self-contained verifier can use `fractions.Fraction`/`itertools` (no third-party solver needed for the rational witness values; only for the generic LP convenience).

3. **What would actually be needed for a valid point (next test for a future candidate).** Any genuinely new corner functor $C_f$ must simultaneously:
   - satisfy C1–C4, not only the scalar gates;
   - give $f(C_5)\ge\sqrt5$, $f(C_7)\in[3.2588407547,\vartheta_7)$, $f(C_7)f(\overline{C_7})\ge7$;
   - reproduce the perfect 6-vertex values $F(C_7,u_S)=\log_2 3$, $F(\overline{C_7},u_S)=\log_2 2$ and $f(P_6)=3$;
   - fail none of the elementary tensor tests $C(G)\otimes C(H)\subseteq C(G\boxtimes H)$ such as $C_5\otimes C_5\subseteq C(C_5^2)$ (the test that kills Candidate II).
   The natural next finite testbed is: enumerate/parametrize candidate corners on $C_5,C_7,\overline{C_7},C_5^2,C_7^2$ satisfying the exact perfect values, and impose the C2/C3 inclusion constraints as an LP/SDP over support functions; our local saturation calculation says that without the product constraints the largest C4-consistent corner gives only $\alpha(G)$ on the odd cycles, so the entire burden is on the product/disjoint-union axioms.

---

## 6. Status table

| Item | Status | Evidence |
|---|---|---|
| Candidate I definition/concavity ($F_t,\ H-F_t$) | proved from Vrana + Marton | §2.1–2.2; Vrana Prop. 5.4 |
| Candidate I scalar gates + jump asymmetry for $t\in(0,t_{\max}]$ | exact closed-form | §2.2; $t_{\max}=0.0395267644\ldots$ |
| Candidate I P3 failure on $K_1\sqcup K_1=\overline K_2$ | exact | $F_t=(1-t)H\ne H$; $f_t(\overline K_2)=2^{1-t}$ |
| Candidate I perfect-graph/$\alpha$ failure; P4 consequence | exact | $f_t(P_6)=3^{1-t}2^t<3=\alpha(P_6)$; $F_t(P_6,u_6)\ne\log_2 3$ |
| Candidate I $t=1$ C3 failure | exact | $\mathrm{TH}(\overline K_2)=[0,1]^2\ne[0,1]\oplus[0,1]$; $f_1(C_7)=2.1099<\alpha$ |
| Candidate I verdict | **refuted / not a spectral point for every $t>0$** | §§2.3–2.4 |
| Candidate II definition (local perfect-subgraph saturation corner) | exact | §3.1 |
| Candidate II exact values on $C_5,C_7,\overline{C_7}$ | computer-assisted exact LP on all subsets | §3.2: $2,3,2$; radii $1/2,1/3,1/2$ |
| Candidate II C2 lower-inclusion failure on $C_5^2$ | exact rational | $\frac14\mathbf1_{25}\notin C_{\rm loc}(C_5^2)$ since mass on an independent 5-set is $\frac54>1$ |
| Candidate II verdict | **refuted / fails C2 and scalar calibration** | §3.3 |
| New spectral point below $\vartheta(C_7)$ | **none** | no inflated claim; corridor unchanged |

**Final answer to the team:** two candidates invented, both structurally excluded; the reflection family shows scalar gates and the P6→uniform curvature asymmetry are insufficient (they can be met by a non-spectral $F_t$), while the local-saturation corner shows C4/perfect-subgraph data alone are insufficient and identify C2/C3 as the binding constraints. No new upper bound, no corridor movement.
