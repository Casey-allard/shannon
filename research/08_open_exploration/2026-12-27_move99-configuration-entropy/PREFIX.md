# Distinct prefixes and the energy of a whole neighborhood

[PARTNERS](PARTNERS.md) counts original labels. Many can project to the same prefix. The [B71 counterexample](SHADOW.md) omits originally confusable pairs from a projected graph. Here those pairs disappear **by the code property**. That gives an exact trace identity even when we sum over all ways the two projected partners can conflict. We allow both twos and threes, changing the support compared with [LOCALIZED](LOCALIZED.md).

Fix any $k$ axes, called the prefix. Let $C$ have $M=T^n e^{-\Delta}$ labels with $k\to\infty$ and $\Delta=o(k)$. The block may be the whole word. Use the [cycle constants](JOINTTYPE.md), $T=7/w$, $A$ distance-one adjacency, $P=I+uA$, $q=\cos(\pi/7)$, $\omega=e^{6\pi\mathrm i/7}$. Write $b_x$ for the prefix, $t_x$ for the remaining tail and
$$
 K_{xy}=P^{\otimes(n-k)}(t_x,t_y).
$$
This weight requires the tails to be confusable, including possible equality. A good pair has empirical ordered prefix letter table within a fixed tolerance of a probability table
$$
 \nu_{ij}=\frac1{49}\big(1+\Re(\alpha\omega^{j-i}+\beta\omega^{j+i})\big),
 \qquad |\alpha|+|\beta|\le1/q . \tag{1}
$$
Use any fixed norm. For small enough tolerance this forces at least $0.08k$ twos and $0.21k$ threes inside the prefix. Indeed summing over one letter kills the $\beta$ term and each unsigned gap $s=2,3$ has frequency at least $2(1-|\cos(6\pi s/7)|/q)/7$ in (1).

**Theorem.** For each start $x$ set
$$
 r_x(b)=\sum_{y:\ b_y=b,\ (x,y)\ {\rm good}} K_{xy},\qquad
 \rho_x=r_x/\|r_x\|_1
$$
whenever the normalization exists. Fix $\epsilon>0$. For all but an exponentially small fraction in $k$ of starts,
$$
 \|r_x\|_1\ge T^k e^{-\epsilon k},\qquad
 \rho_x^\top P^{\otimes k}\rho_x\le T^{-k}e^{3\epsilon k}. \tag{2}
$$
Consequently there are at least $T^k e^{-3\epsilon k}$ **distinct good prefixes** of actual partners. The same lower bound holds for the reciprocal collision probability by nonnegativity and unit diagonal. A subfamily of at least $(T Q_{00})^k e^{-3\epsilon k-o(k)}$ of the prefixes can be chosen pairwise independent, where $Q=P^2/w$ and $T Q_{00}>2.54$.

All statements hold within any subcode with log size loss $o(k)$, relative to its own starts. One may intersect the conclusions for $e^{o(k)}$ prescribed blocks of size $k$. These quantifiers do not assert one set of typical starts for every subcode.

## The table under full erasure

Let $D=J_7/T$, with $J_7$ all ones. The kernel with $D$ on the prefix and $P$ elsewhere restricts to $T^{-k}K$. For any nonnegative unit input on $C$ its absolute mass outside the good tables is exponentially small in $k$.

For the marginals use Step 1 of [JOINTTYPE](JOINTTYPE.md) with $D$ replacing $Q$ on the prefix. The same comparison works because $P-D$ vanishes exactly on the constants and the range of the projection $E$ to modes $\pm3$, with a fixed positive gap elsewhere. The exterior factors remain $P$.

Take any real matrix $U$ with zero row and column sums and $EUE=0$. For sufficiently small nonzero real $z$, $D+zU$ has positive entries. Compare with $R=P-|z|^{3/2} A$. This is positive definite and
$$
 \|R^{-1/2}(D+zU)R^{-1/2}\|_{\rm op}\le w/(w-2|z|^{3/2}).
$$
Indeed constants give equality. On the orthogonal complement the $E,E$ block vanishes, both cross blocks have norm $O(|z|^{1/4})$, and the remaining block is $O(|z|)$. The tensor of $R$ on the prefix with $P$ elsewhere restricts to the identity on the code. Thus the perturbed mass is at most $e^{O(k|z|^{3/2})}$ by the operator norm inequality applied between square roots of the comparison tensor. Its entrywise log multiplier on a pair of type $\nu$ is $k(zT\langle\nu,U\rangle+O_U(z^2))$. Both signs force $\langle\nu,U\rangle=0$ in the limiting tests, with exponentially small absolute mass for fixed deviations.

The uniform marginals and these tests leave only the constant table and its $E,E$ perturbations, exactly the indicated two complex terms. As $(i,j)\mapsto(j-i,j+i)$ is invertible modulo seven, we can minimize each real part independently. Each minimum is at most $-q$ times its amplitude, giving (1) by nonnegativity. As in JOINTTYPE, compactness reduces any fixed tolerance to finitely many strict violations.

## The second moment

On the code let $H_{xy}=P^{\otimes k}(b_x,b_y)$. We have $H\circ K=I$ and $0\preceq K\preceq T^k I$ by $D\preceq P$. Dropping the good-pair restriction only increases the energies. Hence
$$
 \sum_x r_x^\top P^{\otimes k}r_x
 \le\operatorname{tr}(H K^2)
 \le T^k\operatorname{tr}(H K)=T^k M . \tag{3}
$$
The middle inequality uses $H\succeq0$ and the last equality uses the original contact zeros. This controls mutual **prefix** conflicts although the partners' tails need not be confusable with one another. Markov gives the upper bound $T^k e^{\epsilon k}$ on the unnormalized energy except on a fraction $e^{-\epsilon k}$.

For the lower bound take the fraction $\tau$ of starts with too little remaining mass. Their mutual mass in $K/(M T^k)$ is at least $\tau^2 e^{-\Delta}$ by the constant Fourier mode. By the table estimate and row definition it is at most $e^{-\Omega(k)}+\tau e^{-\epsilon k}$. Thus $\tau=e^{-\Omega(k)}$, completing (2).

## Selecting independent prefixes

Here is the strengthening from independent review. For any probability law $\rho$ on a set $S$ of prefixes let $A_j=\alpha(C_7^{\boxtimes j})$, $A_0=1$. Select each axis for $L$ independently with probability $1-u$. Then
$$
 \alpha(S)\,\rho^\top P^{\otimes k}\rho\ \ge\
 \mathbb E_L[A_{|L|}/7^{|L|}]. \tag{4}
$$
For fixed $L$ retain prefixes projecting into a uniform translate of a maximum code there. Each survives with probability $a_L=A_{|L|}/7^{|L|}$. Two confusable prefixes both survive with probability $a_L$ if equal on $L$ and zero otherwise. For any surviving mass $h$, its unnormalized probability of confusability including equality is at least $h^2/\alpha(S)$. Indeed transfer mass between occupied adjacent vertices until one is empty, without increasing the form. It is affine at fixed sum because the corresponding two-by-two block is constant. Then use Cauchy–Schwarz on the independent support. Averaging over translations and applying Jensen gives
$$
 a_L\Pr_\rho(\text{confusable and equal on }L)\ge a_L^2/\alpha(S).
$$
Cancel and average over $L$. A confusable pair at distance $d$ agrees on $L$ with probability $u^d$, proving (4).

Under the hypothesis of (2), $\Theta(C_7)=T$, so $A_j=T^j e^{-o(j)}$. The error can be bounded by $e^{o(k)}$ uniformly for $j\le k$. Hence the right hand side is
$(u+(1-u)T/7)^k e^{-o(k)}=Q_{00}^k e^{-o(k)}$. This proves the claimed conditional selection bound. It uses the hypothesized rate and cannot establish it independently.

## Limitation

For the whole block the good prefix family already belongs to a code. For shorter blocks one cannot infer independence from small energy alone. Even a uniform sample of about $T^k$ points typically has energy $T^{-k}e^{o(k)}$ by the first moment and the constant mode, whereas [SAMPLING](SAMPLING.md) bounds the root of its largest independent subset below 2.783. The question is what the rows of a **single** physical tail Gram must satisfy simultaneously, beyond (2).

## What a failure of stronger selection costs

Unlike the menu bound of [COVERS](COVERS.md), we can specialize the exterior box to a given starting word. Put $S_x=\operatorname{supp}\rho_x$ and $d(x,y)=d_H(t_x,t_y)$. Choose an independent fair sign on each exterior axis and use the box consisting of the starting letter and the neighbor with that sign. All good partners whose tails lie in this box have distinct pairwise independent prefixes since their tails are pairwise confusable. Taking expectations gives
$$
 \alpha(S_x)\ge\sum_{y:\ (x,y)\ {\rm good}} K_{xy}(2u)^{-d(x,y)}.
$$
Thus if $\alpha(S_x)\le B^k$ and $\|r_x\|_1\ge T^k e^{-\epsilon k}$, the normalized good mass on $d(x,y)\le c k$ is at most
$$
 \exp(k(\log(B/T)+\epsilon+c\log(2u))).
$$
For example $B=2.8$ and $c=1.5$ give exponential decay at sufficiently small $\epsilon$. This is a necessary cost in the common exterior, even though every individual tail in the row is confusable with the center. In particular the only unresolved regime for this threshold has more than $1.5 k$ available exterior sites. The bound concerns each center separately. Different centers may select incompatible boxes.
