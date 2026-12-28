# Conditional mask entropy and the cost of actual conflicts

B7 lost the joint law of physical words. [Stage 21](../../02_discovery_stages/stage21/cycle2/wedge_d_c2.md) tested an entropic transport functional maximized over all inputs as a graph invariant. That product assumption fails. Here we fix the input on the actual options and couple entire outputs. We use no assertion about the maximum over different inputs. [B62](COVERS.md) also rules out paying a negligible cost to cover all assignments by valid products. The following test allows conflicts even inside one product.

## A finite inequality

Take a nonempty code $U$ of $\ell$ words on $n$ axes and a set $J$ of $r$ axes. Draw a uniform label $X$ in $U$, then a binary mask $A$ on $J$ with a law depending arbitrarily on $X$. The physical output $Z=X+A$ determines both, since the boxes are disjoint. Write $\mu$ for its law, $h=H(A\mid X)$ in nats and $N(z)$ for the closed confusability neighborhood. Define
$$
D=\max_{Z,W\sim\mu,\ W\in N(Z)} H(W\mid Z)-h
=\log\ell-\min I(Z;W).
$$
Both optimizations use all couplings with the two specified marginals and the physical support constraint. Two independent masks at the **same** label give $D\ge0$. Conditional relative entropy against $\mu$ restricted and normalized on $N(z)$ gives
$$
0\le D\le \mathbb E_\mu\log(\ell\mu(N(Z)))\le
\log C,\qquad C=\ell\Pr(Z\sim Z')
$$
where $Z'$ is an independent output and $\sim$ here denotes closed confusability.

Put $u=1/(2\cos(\pi/7))$, $T=\vartheta(C_7)$. For every $p\ge\log2/(-\log u)$ one has
$$
\boxed{h\le p\log(B/\ell)+r\log(1+2u^p)+(p-1)D.}
$$
One can take $B=T^n$, or for $p\ge2$ take $B=T^r\vartheta(Y)$ with $Y$ induced by the projections of $U$ outside $J$.

**Proof.** First take rational $\mu$. In $k$ copies for multiples of its denominator take $S$ to be its exact type class on the output options. Then $\log |S|=kH(\mu)+O(\log k)$ with the alphabet fixed. For a fixed member of $S$, the joint type with a confusable member has both marginals $\mu$ and the required support. There are at most $(k+1)^{|\mathrm{supp}\,\mu|^2}$ joint types. Each contributes at most $\exp(kH(W\mid Z))$ neighbors by multiplying multinomial bounds over the first letters. The uniform closed edge density $E_1$ on $S$ is therefore at most $\exp(k(D-\log\ell)+O(\log k))$.

Apply the [row inequality](LOCAL.md#statement-and-proof) on the $kr$ moved axes of $U^k$, using the tensor power of the same outside representation when needed. It gives
$$
 B^{-kp}\le E_1^{p-1}(1+2u^p)^{kr}/|S|.
$$
Substitution and division of logarithms by $k$ give the result. Approximate each mask law by rational laws on its support. Along a subsequence realizing the limsup of $D$, optimal couplings have a convergent subsequence with feasible limit. Continuity of entropy implies that limsup is at most the target $D$. This proves the inequality without a residual term. The same proof gives additivity of the *fixed-law* $D$ on independent products directly by the chain rule, since conditioning on all first outputs only reduces each second output's conditional entropy and product couplings attain the sum.

## A control on independent fair bits

When $r=n$ and the mask is uniform at every label, $h=n\log 2$. For Lee distance $j=0,1,2,3$ two independently shifted letters are confusable with probabilities $b_j=1,3/4,1/4,0$ respectively. Thus
$$
 C=\frac1\ell\sum_{x,y\in U}\prod_i b_{\mathrm{Lee}(x_i,y_i)}.
$$
For $\ell\ge3.25884^n$, taking $p=2$ yields
$$
 C\ge e^D\ge\left(\frac{2}{1+2u^2}\left(\frac{3.25884}{T}\right)^2\right)^n>1.19^n.
$$
The [rational check](checks/lines.py) uses the cubic for $u$. A common random translation keeps each joint assignment legal but its individual marginal laws have the same large $D$. This test measures what can happen when the outputs are coupled differently.

## A precise geometric target

Let $A_n$ denote the independence number. Along some sequence of exact optimizers, seek the following on a block $J$ with $r\to\infty$ and exterior support $Y_J$ of the whole optimizer satisfying $\log(\vartheta(Y_J)/A_{n-r})\le o(r)$. A linear block automatically suffices for this exterior condition under Lovász equality.

* Retain $\ell\ge A_n e^{-o(r)}$ labels. Give them mask laws with $h\ge cr$ for some fixed $c>0$ and $D=o(r)$.
* Equivalently for existence, after possibly changing $c$ and the labels, give every retained label the same **number** $L\ge e^{cr}$ of distinct masks. Every option should have at most $L e^{o(r)}$ closed neighbors among the retained options, including its entire own label.

Either witness contradicts equality. Indeed $A_n\ge A_r A_{n-r}$, so under equality $\log(B/\ell)=o(r)$ with the exterior choice of $B$. Take fixed $p$ large enough that $\log(1+2u^p)<c$. The finite inequality is then impossible. The simpler row condition suffices by using uniform lists. The same inequality on parts of a partition costs an additional $pH(\text{parts})$ on averaging with a common block and the same $B$.

**Why the first witness implies the second.** On the positive support a maximum-entropy self-coupling has entries $Q_{zw}=\ell m_zm_w$ on every allowed ordered pair and zero elsewhere. To justify this form, the diagonal coupling can send small equal amounts in both directions along every allowed edge while keeping both marginals. Thus a strictly positive feasible point exists on the allowed support. Mixing toward it excludes zeros at an entropy maximum by the infinite one-sided entropy derivative. The entropy gradient there is a sum of row and column potentials by orthogonality to the zero-marginal directions. Exponentiate and use symmetry of the unique maximizer, taking geometric means of the two factors and absorbing $\ell$ into the normalization. In particular
$$
 \mu_z=\ell m_z m(N(z)),\qquad
 D=2\sum_z\mu_z\log(\mu_z/m_z).
$$
The second identity follows by computing $I$ on $Q$. Within a label $x$ every pair is allowed, so $\ell m(V_x)^2\le1/\ell$ and $\sum_z m_z\le1$. Hence the negative part of $\log(\mu_z/m_z)$ has expectation at most $1/e$ by $t\log(1/t)\le1/e$. If $D=o(r)$, discard a set of $\mu$-mass $o(1)$ so that the remaining ratios lie between $e^{-o(r)}$ and $e^{o(r)}$ uniformly, by Markov's inequality. On this remaining set $S$ every retained option satisfies
$$
 \ell\mu(N(z)\cap S)\le e^{o(r)}\ell m(N(z))\le e^{o(r)} .
$$

For $h\ge cr$, the variable $-\log(\ell\mu_Z)$ has mean at least $cr$. Its tail above $2r$ contributes $o(1)$ by the bound $2^r$ on masks per label and $t\log(1/t)\le 2r e^{-2r}$ for $0<t\le e^{-2r}$. Consequently the range $[cr/2,2r]$ retains constant positive mass even after the deletion. Some interval $[j,j+1)$ meeting this range retains mass $\rho=\Omega(1/r)$ within it. At least a $\rho/2$ fraction of labels contribute conditional mass at least $\rho/2$ there. Keep those labels and exactly $L=\lfloor e^j\rho/2\rfloor$ options per label from the interval. Each retained option has conditional probability at least $e^{-j-1}$, so its closed degree is at most $e^{j+1+o(r)}=Le^{o(r)}$. This proves the equivalence, with $L\ge e^{cr/3}$ eventually.

The remaining issue is to **force** these sparse lists using heptagon geometry and exact optimality, or prove a new obstruction. B53 deleted whole labels to avoid all potential contacts. Here only the degree of realized choices matters. For the pentagon the analogous finite inequality holds with its own parameters, so optimal diagonal and keyed codes cannot supply this witness. There is no complement or Haemers spectral claim.
