# Lead U — Umbrella / Bessel defect and nonuniform gain (Round 2)

**Scope.** This note develops A8 + B10 + C1. It gives the exact local object, small exact evaluations, a convexity/geometry result, a theorem schema, and the internal obstructions found. It does not use prior-art or web search.

## 1. Exact local object: umbrella weights, not the usual theta body

Let
\[
\mathcal W_7=\Bigl\{a=(a_0,\ldots,a_6)\in[0,1]^7:\ \exists\text{ unit vectors }u_0,\ldots,u_6,h
\text{ in some real Hilbert space}
\]
\[
\hspace{35mm}\text{such that }a_i=|\langle u_i,h\rangle|^2
\text{ and }u_i\perp u_j\text{ whenever }i-j\in\{\pm2,\pm3\}\Bigr\}.
\]
This is the set called \(\mathcal U(C_7)\) in A8. For a code \(C\subseteq G_n\), put
\[
L_C(a)=\sum_{x\in C}\prod_{j=1}^n a_{x_j},\qquad
U(C)=\sup_{a\in\mathcal W_7}L_C(a).
\]
Bessel's inequality for the orthonormal tensors \(\bigotimes_j u_{x_j}\) gives \(U(C)\le1\).

Two useful clarifications:

1. **It is convex, but not a finite polytope as defined.** Given representations \((u,h)\) and \((v,k)\) yielding \(a,b\in\mathcal W_7\), and \(0<\lambda<1\), set \(z=\lambda a+(1-\lambda)b\) and
   \[
   \alpha_i=\sqrt{\frac{\lambda a_i}{z_i}},\qquad
   \beta_i=\sqrt{\frac{(1-\lambda)b_i}{z_i}}
   \]
   (with the obvious zero convention). In the direct sum Hilbert space take
   \[
   w_i=\alpha_i u_i\oplus\beta_i v_i,\qquad
   g=\sqrt{\lambda}\,h\oplus\sqrt{1-\lambda}\,k .
   \]
   Then \(\|w_i\|^2=\alpha_i^2+\beta_i^2=1\), \(\|g\|^2=1\), and for nonadjacent \(i,j\),
   \(\langle w_i,w_j\rangle=0\). Moreover
   \[
   |\langle w_i,g\rangle|^2
   =\frac{(\lambda a_i+(1-\lambda)b_i)^2}{z_i}=z_i.
   \]
   Thus \(z\in\mathcal W_7\). Hence \(\mathcal W_7\) is a compact convex body, a theta-body-type object but not a polytope.
2. **It is not the stable-set theta body.** In particular,
   \[
   \max_{a\in\mathcal W_7}\sum_{i\in\mathbb Z_7}a_i=\frac7\theta\approx2.109916<3=\alpha(C_7).
   \]
   The proof is given in §2.2 below. Therefore \(\mathcal W_7\) cannot contain the characteristic vector of an independent triple. Calling it a stable-set theta body would be a type error; I will call it the **umbrella weight body**.

**Membership criterion.** For a fixed \(a\in[0,1]^7\), write \(b_i=\sqrt{a_i}\). Then \(a\in\mathcal W_7\) if and only if there is a real symmetric \(7\times7\) matrix \(W\succeq0\) such that
\[
W_{ii}=1-a_i,\qquad
W_{ij}=-b_ib_j\quad(i-j\in\{\pm2,\pm3\}),
\]
with the adjacent entries \(W_{i,i\pm1}\) free. Indeed, after multiplying the \(u_i\) by phases, write \(u_i=b_i h+w_i\) with \(w_i\perp h\); the matrix \(W=(\langle w_i,w_j\rangle)\) is real symmetric PSD with the displayed entries. Conversely, such a \(W\) gives vectors \(w_i\) in a real Hilbert space and \(u_i=b_i h+w_i\). This is an SDP feasibility test for each fixed \(a\) (though the dependence on \(a\) is nonlinear).

## 2. Local geometry and small exact calculations

### 2.1 Clique-supported unit umbrellas and extreme points

Let \(K\subseteq\mathbb Z_7\) be a clique of \(C_7\), so \(|K|\le2\) and if \(|K|=2\), its two elements are adjacent. Define \(q_K=\mathbf1_K\in\mathbb R^7\). Then
\[
q_K\in\mathcal W_7.
\]
Proof: take \(h=e_0\) and set \(u_i=h\) for \(i\in K\). Choose \(\{u_i:i\notin K\}\) to be an orthonormal set in \(h^\perp\). Nonadjacent pairs are never both in \(K\); every cross pair is orthogonal to \(h\); pairs outside \(K\) are orthonormal. Hence all required orthogonality holds, and \(a_i=1\) exactly on \(K\).

Moreover, every \(q_K\) is an **extreme point** of \(\mathcal W_7\). Since \(\mathcal W_7\subseteq[0,1]^7\), if \(q_K=\lambda b+(1-\lambda)c\) with \(b,c\in\mathcal W_7\), then for \(j\notin K\), nonnegativity and zero average force \(b_j=c_j=0\); for \(j\in K\), coordinate average \(1\) and upper bound \(1\) force \(b_j=c_j=1\). Thus \(b=c=q_K\).

These are candidates, and provable vertices, of \(\mathcal W_7\): the seven \(e_i\) and the seven \(e_i+e_{i+1}\). Further feasible boundary points are obtained from independent sets; for example \(\frac12(e_0+e_2)\) and \(\frac13(e_0+e_2+e_4)\) are in \(\mathcal W_7\) (SDP completion). Their extreme status and a full vertex classification are not settled here.

### 2.2 The uniform vector maximizes total weight

Let \(a^*=(1/\theta,\ldots,1/\theta)\). B10's explicit representation proves \(a^*\in\mathcal W_7\). We now show it maximizes the total weight.

First characterize uniform vectors \(c\mathbf1\in\mathcal W_7\). The prescribed completion matrix is
\[
W_{ii}=1-c,\qquad W_{ij}=-c\quad(i-j=\pm2,\pm3),\qquad
W_{i,i\pm1}\text{ free}.
\]
Averaging any feasible completion over cyclic rotations makes it circulant: all adjacent entries become one real number \(x\). Its seven eigenvalues are
\[
\mu_k(c,x)=(1-c)+2x\cos\frac{2\pi k}{7}
-2c\left(\cos\frac{4\pi k}{7}+\cos\frac{6\pi k}{7}\right),
\qquad k=0,\ldots,6.
\]
Feasibility is \(\mu_k(c,x)\ge0\) for all \(k\). This is a two-variable linear feasibility problem. Eliminating \(x\) gives
\[
c\le\frac1\theta\approx0.3014166092;
\]
at the boundary, \(x\approx0.2535415229\), and the active inequalities are \(k=0,3,4\). (The numerical boundary agrees with \(1/\theta\) to machine precision and with the adjacent Gram entry of B10's representation.)

Now let \(a\in\mathcal W_7\) be arbitrary. Averaging its seven cyclic rotations gives \((c,\ldots,c)\in\mathcal W_7\), where \(c=\frac17\sum_i a_i\). By the preceding paragraph \(c\le1/\theta\), hence
\[
\sum_i a_i\le\frac7\theta.
\]
Equality is attained at \(a^*\). Thus \(a^*\) is an exposed maximizer of \(\sum_i a_i\) on \(\mathcal W_7\). Numerically, constrained searches with \(\sum a_i=7/\theta\) returned only \(a^*\) (to about \(3\cdot10^{-7}\)); I have not proved uniqueness, so I do not claim here that \(a^*\) is extreme. If it is the unique total-weight maximizer, it is automatically an extreme point.

### 2.3 The uniform point is not a maximizer of \(L_C\)

Let \(C_{10}\) be the explicit ten-point code from my Round-0 note:
\[
C_{10}=\{(0,0),(0,2),(1,4),(2,0),(2,2),(3,4),(4,1),(4,6),(5,3),(6,5)\}.
\]
Consider
\[
a^{\mathrm{edge}}=(1,0,0,0,0,0,1)\in\mathcal W_7.
\]
The vector \(a^{\mathrm{edge}}\) is the explicit A8 point obtained from
\(h=u_0=u_6=e_0,\ u_1=u_2=e_1,\ u_3=e_2,\ u_4=e_3,\ u_5=e_4\).
It is also a clique-supported vector \(q_{\{0,6\}}\). Therefore
\[
L_C(a^{\mathrm{edge}})\le U(C)\le1
\]
by definition and Bessel. Direct evaluation gives the following table.

| code | \(n\) | \(L_C(a^*)\) | \(U(C)\) | \(\delta(C)=1-|C|/\theta^n\) | \(R=1-U\) | \(\Delta=U-|C|/\theta^n\) |
|---|---:|---:|---:|---:|---:|---:|
| \(A_0=\{0,2,4\}\) | 1 | \(3/\theta\approx0.904250\) | \(1\) | \(1-3/\theta\approx0.095750\) | 0 | \(0.095750\) |
| \(C_{10}\) | 2 | \(10/\theta^2\approx0.908520\) | \(1\) | \(1-10/\theta^2\approx0.091480\) | 0 | \(0.091480\) |

Here \(R,\Delta\) are the two pieces from A's Round-1 collision:
\[
\delta(C)=R(C)+\Delta(C),\qquad R(C)=1-U(C),\qquad
\Delta(C)=U(C)-\frac{|C|}{\theta^n}.
\]
The evaluations follow in one line:

- For \(A_0\), \(L_{A_0}(a^{\mathrm{edge}})=a_0=1\).
- For \(C_{10}\), the only word whose two coordinates both lie in \(\{0,6\}\) is \((0,0)\), so \(L_{C_{10}}(a^{\mathrm{edge}})=a_0a_0=1\).
- Bessel gives the reverse inequalities \(U(C)\le1\).

Consequently, for both requested codes:
\[
\boxed{\ U(C)=1,\qquad a^*\text{ is not a maximizer of }L_C,\qquad
\Delta(C)=\delta(C)>0,\qquad R(C)=0.\ }
\]
The nonuniform premium is genuinely positive, but it equals the entire Bessel defect. The same argument gives \(U(A_0^n)=1\) for every \(n\), since \(0^n\in A_0^n\) and \(a^{\mathrm{edge}}\) gives product \(1\) on \(0^n\). The other displayed ten-point code on the board contains \((6,6)\), so it too has \(U=1\).

The uniform value is therefore strictly below the profile: \(L_{C_{10}}(a^*)\approx0.90852\) versus \(U(C_{10})=1\). The uniform vector is not on the maximizing face of \(L_{C_{10}}\); it remains a maximizer of the *linear total-weight functional* \(\sum_i a_i\), which is a different optimization.

### 2.4 A non-degenerate small value: \(U(\{(0,2)\})=1/4\)

To see that \(U(C)<1\) is possible, let \(C=\{(0,2)\}\subset G_2\). Coordinates \(0\) and \(2\) are nonadjacent in \(C_7\), so \(u_0\perp u_2\). Bessel for the two orthonormal vectors gives \(a_0+a_2\le1\), hence
\[
L_C(a)=a_0a_2\le\frac14.
\]
Equality is attained by the explicit umbrella
\[
u_0=\frac{e_0+e_1}{\sqrt2},\quad
u_2=\frac{e_0-e_1}{\sqrt2},\quad
h=e_0,\quad
u_1=e_5,\ u_3=e_2,\ u_4=e_3,\ u_5=e_4,\ u_6=e_6,
\]
which gives \(a_0=a_2=\frac12\), all other \(a_i=0\), and satisfies the required orthogonality on all nonadjacent pairs. Thus \(U(\{(0,2)\})=1/4\). So \(U(C)=1\) is not automatic for every code; it is a feature of the clique-supported words of the requested examples.

## 3. Consequences for \(\delta(C)\) and the question \(\Theta=\theta\)

The useful exact inequality is
\[
\frac{|C|}{\theta^n}\le U(C)\le1,
\quad\text{hence}\quad
|C|\le \theta^n U(C).
\]
Two theorem schemas follow.

### 3.1 A strict-gap certificate schema

If there exist \(\varepsilon>0,\eta>0,N\), with \(\theta e^{-\eta}<\theta-\varepsilon\), such that for every \(n\ge N\) and every code \(C\subseteq G_n\) with \(|C|\ge(\theta-\varepsilon)^n\),
\[
U(C)\le e^{-\eta n},
\]
then \(|C|\le\theta^nU(C)\le(\theta e^{-\eta})^n\), while smaller codes satisfy \(|C|<(\theta-\varepsilon)^n\); hence \(\alpha_n^{1/n}\le\theta-\varepsilon\) for all \(n\ge N\), and \(\Theta\le\theta-\varepsilon<\theta\). More simply, any proof that all sufficiently large codes satisfy \(U(C)\le e^{-\eta n}\) would give \(\Theta\le\theta e^{-\eta}<\theta\), but that uniform hypothesis is impossible for all codes because the product code \(A_0^n\) has \(U=1\). Conversely, if \(\Theta=\theta\) with the strong finite-size saturation \(|C_n|/\theta^n\to1\), then necessarily \(U(C_n)\to1\), but the implication in the other direction is false because of §3.2.

### 3.2 The localization obstruction

For any clique \(K\) of \(C_7\) and any nonempty code \(C\) containing a word \(w\in K^n\), we have \(L_C(q_K)\ge\prod_{j=1}^n q_{K,w_j}=1\). Since \(U(C)\le1\),
\[
U(C)=1.
\]
Because \(K^n\) is a clique of \(G_n\) (every two distinct words in it differ by \(0,\pm1\) in every coordinate), a code can contain at most one word of \(K^n\). Thus this saturation is carried by one codeword: all other codewords have product weight zero under \(q_K\).

This is the main internal obstruction to reading \(U(C)=1\) as “the whole code saturates Bessel.” For \(C_{10}\), the maximizer \(a^{\mathrm{edge}}\) gives nonzero weight only to \((0,0)\); the other nine codewords are invisible. For \(A_0\), only \(0\) contributes. Hence:

- \(U(C)=1\) gives no lower bound on \(|C|\); a singleton word \((0,0)\) and the ten-word code both have \(U=1\).
- It gives no direct evidence that \(\Theta=\theta\). It says only that the umbrella relaxation is tight at a single localized word.
- In particular, the sequence \(A_0^n\) has \(U(A_0^n)=1\) for every \(n\) while its rate is only \(3<\theta\); so \(U=1\) cannot be used to infer capacity near \(\theta\).

A sharper profile would need to exclude or penalize boundary/localized umbrellas. Natural possibilities are the number
\[
\ell(C)=\min\Bigl\{\#\{c\in C:\prod_i a_{c_i}>0\}:a\in\arg\max_{\mathcal W_7}L_C(a)\Bigr\},
\]
or a full-support-penalized profile. Neither is developed here; they are natural next objects if one wants an umbrella invariant that sees the whole code rather than one word.

## 4. Derivations that remain missing / honest limits

1. **Uniqueness and extremality of \(a^*\).** We proved that \(a^*\) maximizes \(\sum_i a_i\). Uniqueness of this maximizer, and hence extremality, is numerically supported but not proved.
2. **Vertex classification of \(\mathcal W_7\).** We proved that all \(q_K\) are extreme. There are further boundary points (e.g. \(\frac12(e_0+e_2)\) feasible), and the body is not a polytope; we do not have its full face lattice or a finite generation theorem.
3. **Global optimization of \(L_C\).** \(L_C\) is quadratic for \(n=2\), but maximization over \(\mathcal W_7\) is nonconvex in the weights because membership uses square roots/Gram completions. The evaluations above avoid this difficulty only because an explicit clique-supported umbrella hits the universal upper bound \(1\).
4. **No all-\(n\) consequence.** The equality \(U(C)=1\) is localized and compatible with rates as small as \(1\) for singleton codes and \(3\) for product codes. A strict-gap theorem needs a size-restricted or localization-resistant profile; neither is supplied by the present computations.

## 5. Proposed next calculations

1. **Classify the clique-word-free maximum codes.** For \(n=2\), check whether every maximum \(10\)-code contains a word whose two symbols are equal or adjacent; the two displayed codes do. If not, compute the first example with \(U(C)<1\) by a global search over \(\mathcal W_7\). For \(n=3\), test the same question on a \(33\)-code.
2. **Compute a nonlocalized profile.** For a code with a clique-supported word, restrict the maximization to umbrellas whose positive-weight product covers at least \(r\) codewords, or penalize boundary supports, and see whether the resulting value drops below \(1\). This directly addresses the localization obstruction.
3. **Test candidate vertices and the face of \(a^*\).** Use the PSD completion criterion to decide numerically which independent-set-supported vectors are extreme, and whether the total-weight face at \(a^*\) is a singleton. The small LP for uniform \(c\mathbf1\) is the first exact piece.
4. **Look for a stronger \(n=2\) nonuniform maximizer.** \(U(C_{10})=1\) is achieved at a clique-supported vector; any other code whose only maximizers have full or larger support would be a more informative test of the theta ceiling.

The clean conclusion of this round is that both requested codes are umbrella-tight (\(U=1\)) but only through localized clique umbrellas; the uniform vector is not a maximizer of \(L_C\), the nonuniform premium equals the full Bessel defect, and this fact does not by itself decide or support \(\Theta=\theta\).
