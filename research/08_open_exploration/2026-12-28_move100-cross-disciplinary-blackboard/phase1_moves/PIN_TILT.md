# Testing sharpness of the square-root comparison

Let $E_t(P)=P^\top K_t^{\otimes n}P$ and $F(t)=\lim_n(\min_P E_t(P))^{-1/n}$, existing by products. Write $s=\sqrt u$ and $h(t)=\sqrt{1+(t-u)^2/(u(1-u))}$. [G176](../G176.md) gives $F(s)\le U_2$. [Permutation averaging](MASK_TILTS.md) gives $U_2\le V\le T$, where V uses the best normalized scalar test across t on one input. We remove the assumption that domination of the second moment by $E_s$ makes that scalar bound sharp for the averaged problem.

**Theorem.** If $F(s)<T$ then $V>F(s)$. If $F(s)=T$ all three rates equal T. We do not infer $V=U_2$.

Take P minimizing $E_s$. Fix $l=\lfloor fn\rfloor$ coordinates sampled uniformly without replacement to letters drawn from their joint marginal. Condition P on the event of matching those letters. Its mass H is at least $7^{-l}/2$ with probability at least half by counting patterns. Let $a_d$ be the portion of $E_s(P)$ from distance d. The expected unnormalized surviving portion of that shell **divided by H** is at most $(1-d/n)^l a_d$, since summing over patterns cancels H and pins must miss all differences. By Markov and union bound some realization with the stated H has that ratio at most $4(n+1)(1-d/n)^l a_d$ in every shell. Zero expectations give automatic zeros. The normalized restricted law R therefore satisfies
$$
 E_t(R)\le 8(n+1)7^l E_s(P)\max_{0\le d\le n}(t/s)^d(1-d/n)^l.
$$
Keep all n positions, including the pins. The bound holds simultaneously in t.

For $t\le s$ the maximum is at most one. For $t\ge s$, $t/(s h(t))\le1$ with equality only at 1. This last endpoint matters because all changes could be concentrated near full distance. For $t\ge t_0=(1+s)/2$ the maximum after division by $h(t)^n$ is at most
$$
 \max_{0\le y\le1}e^{-any}y^l\le (l/(ean))^l,\qquad a=\log(t_0/s)>0,
$$
by putting $y=1-d/n$. Here e is the natural base. This gives a gain of order $f\log(1/f)$ in log rate while the pin cost is only order f.

Put $F=F(s)$. Append $j=\lfloor Bfn\rfloor$ uniform sites independently, so the normalized scalar test, multiplied by $F^{n+j}$, acquires a factor $[F(1+2t)/(7h(t))]^j$ in addition to $F^n E_t(R)/h(t)^n$. In a fixed neighborhood of u contained below s the bracket is at most $e^{-b}$ for some $b>0$, since $F<T$. Choose B with $Bb>\log7+1$. Then this neighborhood has strictly negative upper exponential rate in n. On the compact remainder through $t_0$, $\max(1,t/s)/h(t)$ is bounded strictly below one, so sufficiently small fixed f preserves a negative rate. Above $t_0$ the pin gain dominates every fixed multiple of f for small f, including the pin and appended costs. In each estimate $F^n E_s(P)=e^{o(n)}$. Hence the supremum over t is exponentially small. The polynomial layer loss in [Mask tilts](MASK_TILTS.md) does not affect this gain, proving the theorem.

The estimate does not control arbitrary site-dependent likelihoods. Different sites may individually choose t near u or 1. The pentagon satisfies $F(s)=T$ by the even diagonal powers. The argument makes no new graph-universal multiplicativity assumption.

## What independent tilts omit

Here is an exact common-law formulation to test that remaining question. Use the notation of [shared masks](SHARED_MASK.md), write $\mu$ for the Bernoulli mask law and take $1\le q<\infty$. For a word law p define
$$
 J_q(p)=\min\left\{I(X;Y)+I((X,Y);S)+q^{-1}D_{\rm KL}(P_S\Vert\mu)\right\}
$$
over joint laws with both word marginals p, confusable pairs and all changed coordinates in S. In this formula $P_S$ is the mask marginal. Then **at each finite length**
$$
 -\log b_{q,n}=\max_p J_q(p).
$$
In particular forcing a cost on every law now means constructing one allowed coupling per input law with small enough objective. This differs from the earlier [fixed-marginal interpolation](FIXED_MARGINAL.md) because the mask can adapt to both words, with an explicit information cost.

To prove it, for any input probability f use the variational formula for a finite log sum, first over masks, then over word pairs given each mask. Explicitly the maximizing mask law is proportional to $\mu(S)Z_S(f)^q$, followed by $f(x)f(y)(B_S)_{xy}/Z_S(f)$. Both maximizations follow by nonnegative relative entropy. Reversal symmetry gives equal word marginals. Expanding the resulting entropies gives
$$
 -\log\|Z(f)\|_q=\min_p\left[J_q(p)+2D_{\rm KL}(p\Vert f)\right].
$$
The left side maximized over f is at most $\max_p J_q(p)$ by taking $p=f$. For the reverse, fix any p and restrict to its positive support. Take unnormalized $f_x=e^{z_x}$ and minimize
$$
 \log\|Z(e^z)\|_q-2p\cdot z .
$$
It is invariant under constant shifts. With $\max z=0$ the first term is nonnegative by the diagonal, so a minimum exists by coercivity. Differentiation gives twice the maximizing law's word marginal minus twice p as gradient. Thus normalizing f yields exactly p in the preceding variational identity, proving the reverse inequality. A maximizer of $J_q$ exists since the optimizing normalized f for b itself attains equality when taking $p=f$.

For symmetric joint laws the first two terms also equal $2I(X;S)+I(X;Y\mid S)$. The explicit coupling above is symmetric for every prescribed p by scaling. Conditional on S, the two messages must coincide outside S, so the last conditional information includes the entropy of that common exterior. A strictness proof via this formula would require a fixed q and $\eta>0$ with a coupling of cost at most $n(\log T-\eta)$ for every p at all sufficiently large lengths. The formula alone does not give such a coupling.
