# Exact spectral costs on translated trees

[Merge](MERGE_ENTROPY.md) asks whether squared mass can constrain the base code independently. [All seven](ALL_SEVEN.md) uses absolute row sums, [frequency types](FREQUENCY_TYPES.md) varies the amplitudes, and [one spike](ONE_SPIKE.md) prescribes a stopping law for a signed imitation. Here fix **uniform amplitudes on actual codes**, retain the last active block, and allow arbitrary nonnegative frequency prices including those with signed inverse. The distinction from B135 is that we sum the actual interfering phases before taking the square. The random fractal analogy is independence across different parents as in [Shmerkin and Suomala](https://arxiv.org/abs/1409.6707). The following discrete argument is self-contained.

## What a fixed collection of harmonic tests can see

Fix any attainable positive log rate R. Use separated base codes of length d and size b with $\log b/d\to R$. We may take d through factorials by using maximum codes and thinning, or by repeating a given sequence and padding negligibly. Delete one word if necessary so $7\nmid b$. At each parent independently translate the entire base code uniformly. After d levels the leaves C separate at first disagreement, $n=d^2$, $M=b^d$. Write
$$
 A(k)=M^{-1}\left|\sum_{x\in C}\chi_k(x)\right|^2,\qquad
 j(k)=\max\{i:k_i\ne0\}
$$
where subscripts denote whole blocks and $j(0)=0$.

For **any prescribed menu of $\exp(o(n))$ nonnegative functions** w on frequency words, one realization simultaneously satisfies
$$
 \boxed{\sum_k w(k) A(k)=e^{o(n)}\sum_k w(k)b^{d-j(k)}.} \tag{1}
$$
Here and below the multiplicative error is two-sided and uniform, with zeros exact. The pointwise upper bound works even for tests selected after the realization. The lower bound needs the menu fixed before sampling translations.

**Proof.** For fixed k with $j>0$, let $S$ be the base character sum at $k_j$. With $N=b^{j-1}$ parents at that level, each with prefix x and translation $t_x$, the exact identity is
$$
 A(k)=b^{d-j}\frac{|S|^2}{b}\frac{|Z|^2}{N},
 \qquad Z=\sum_x \chi_{k_{<j}}(x)\chi_{k_j}(t_x).
$$
At zero $A=M$. Every sum of m seventh roots with $7\nmid m$ has modulus at least $m^{-5}$. Indeed vanishing requires equal multiplicities by the seventh cyclotomic polynomial, and the other five conjugates in the nonzero integer norm are bounded by m. Thus the S factor costs only $e^{O(d)}$ in either direction.

For each fixed k conditional on the earlier levels, Z is a sum of N independent uniform seventh roots. No conditioning on a sampled frequency is made. Hoeffding on real and imaginary parts gives probability at most $4e^{-10n}$ for $|Z|^2>40nN$. Take the union over $7^n$ words.

For the other direction let $L=\log(2+\#\text{menu})$ and $a=\sqrt{n(L+d)}=o(n)$. When $\log N\le a$, the norm bound gives $|Z|^2/N\ge e^{-11a}$. Otherwise
$$
 \Pr(|Z|\le e^{-a}\sqrt N)=O(e^{-a}+N^{-1/2}).
$$
Expose which summands lie in a fixed pair of roots and all remaining values. Except with exponentially small probability in N there are at least $N/7$ fair binary choices. On their line the disk contains $O(1+e^{-a}\sqrt N)$ counts, each of probability $O(N^{-1/2})$ by the central binomial bound. Now average the bad indicator with weights proportional to $w(k)b^{d-j(k)}$ for each nonzero test. Markov bounds the chance of losing half the weight by $O(e^{-a/2})$. Since $a/L\to\infty$, a union bound proves (1). No independence between frequencies is needed.

## Exact pressure, even with signed physical entries

Let D be any fixed nonzero translation invariant Hermitian PSD matrix on m letters (the group of order $7^m$). Let h be its common diagonal, l its eigenvalue on constants. For $v=1_C/\sqrt M$ a single sequence works for every fixed m and every such D:
$$
 \boxed{\lim (v^*D^{\otimes n/m}v)^{1/n}
 =\max\{h^{1/m},e^R(l/7^m)^{1/m}\}.} \tag{2}
$$
Apply (1) to indicators of empirical frequency types of aligned m-letter groups for all $m\mid d$ with $7^m\le\sqrt d$. There are at most $d(n+1)^{\sqrt d}$ tests. Nonnegative mixtures cover all products of the eigenvalues divided by $7^m$ per group. Their unrestricted one-group sum is h, and the zero frequency has weight $l/7^m$. On the right of (1), summing over $j\le i$ with factor $b^{d-i}$ yields
$$
 h^{id/m}\big[b(l/7^m)^{d/m}\big]^{d-i}.
$$
The maximum over i bounds the right side below and $d+1$ times that maximum bounds it above. Take endpoints. This proof includes $l=0$.

For entrywise nonnegative D both prices are unavoidable for **any** code of that rate, by diagonal and constant mode separately. Thus all those lower bounds on the energy are simultaneously sharp in exponent, even at the unknown capacity. For signed entries only the constant lower bound is automatic.

## The full support-count tail

Take $\pi(k)=(1+2u\cos(2\pi k/7))/7$, $u=1/(2\cos(\pi/7))$, $T=1/\pi(0)$, $p=1-1/T$, $\delta=\log T-R$. The law $\pi^{\otimes n}(k)A(k)$ sums to one by separation. For H the number of nonzero **letters**, at each $0\le x\le1$,
$$
 \lim -n^{-1}\log\Pr(H\le nx)
 =\min_{0\le t\le1}\big[(1-t)\delta+t D_-(x/t\|p)\big]. \tag{3}
$$
Here $D_-$ is binary divergence below p and zero above or at p, and the t term vanishes at zero. Indeed (1) applies by one-letter types. The same maximum comparison now uses
$$
 (b/T^d)^{d-i}\Pr(\operatorname{Bin}(id,p)\le nx).
$$
The elementary binomial type bounds give (3) with $t=i/d$, including $x=0$. More precisely the probability that all blocks after i vanish is **exactly** $(b/T^d)^{d-i}$ for every translation choice, by applying separation to the prefix code. Subtract consecutive values to obtain the last-active distribution, retaining the all-zero atom. At $R<\log T$, H/n tends to p by (3) and the analogous upper-tail estimate (a binomial with fewer trials is stochastically smaller). At equality the lower tail has exponent zero everywhere. This does not assert convergence of H/n there.

## A false positive at the proposed rate

The proof of (1) never used separation. At **any** $\log(7/3)<R\le\log T$, take b of rate R coprime to seven and a base of b distinct words containing $\lfloor b/2\rfloor$ disjoint adjacent pairs. Use first letters 0 and 1 on distinct tails. With probability tending to one this tree passes (1) for the same menu but has
$$
 v^*(I+A_{C_7})^{\otimes n}v
 =\exp[n(R+\log(3/7))+o(n)]. \tag{4}
$$
In particular at every such attainable R the two trees can use the same b and have **identical exponents even in the individual positive and negative parts** of any prescribed subexponential family of signed Fourier tests. At theta this constructs the false positive unconditionally. A separated counterpart at theta is precisely what is unknown.

For the lower bound start with those oriented pairs at the root. Given $N_i$ surviving pairs of prefixes at depth i, count all child pairs still confusable. The contribution per parent pair is at most $b^2$ with conditional mean $\mu=b^2(3/7)^d$. These contributions are pairwise independent given the history, even for pairs sharing a parent, because the two translation differences are independent uniform. Reversed pairs never occur. Thus the conditional probability of falling below $N_i\mu/2$ is at most $4(7/3)^d/N_i$. Starting at $\lfloor b/2\rfloor$ and using $\mu/2>1$, the sum over d levels tends to zero. Divide the final count by M. For the upper bound, at first split i there are at most $b^{i-1}b^2$ choices before descendants, with expected multiplier $\mu^{d-i}$ afterwards. Sum, divide by M and apply Markov with factor $e^d$. This proves (4), simultaneously with (1).

**Where the two laws differ.** For a separated set the left of (4) equals one. With $\lambda(k)=1+2\cos(2\pi k/7)$, define $E_\pm$ by summing $7^{-n}A(k)\prod_a|\lambda(k_a)|$ over even and odd counts of letters $\pm3$ respectively. The difference is the hard energy. By (2) their sum has root
$$
 \max\{1+4(2\cos(\pi/7)-1)/7,3e^R/7\}.
$$
Throughout the stated range this first term exceeds the second (approximately 1.458 versus at most 1.422). So both individual energies have that larger root on both families. Their **relative imbalance** has root the reciprocal of the first term on the separated tree and $(3e^R/7)$ times that reciprocal on the impostor. The gap survives even at rate log 3 where a separated control is unconditional.

For [CLUES](CLUES.md), $D=K^2/s$ has $h=(1+2u^2)/s<3/T$ and $l=s=7/T$. Thus its root is exactly $e^R/T$ at every rate under consideration with $R\ge\log3$, including the false positive. Ordinary squared energies cannot supply the independent inequality by just their exponents. This conclusion does **not** cover exponentially precise differences, code-dependent lower tests, or nonlinear relations between amplitudes.

**Next test.** A signed comparison must survive changing the Fourier origin. For every shift z, replacing $A(k)$ by $A(k+z)$ in the hard energy gives one on a separated set by modulation. On the false positive the shift average is one but the zero shift is exponential. More quantitatively, by Parseval the variance over shifts equals $\sum_{a\ne0,\ a\text{ confusable with }0} (|C\cap(C+a)|/M)^2$. Small variance alone need not bound the peak. A useful repair would turn simultaneous signed estimates into a subexponential **unshifted** hard energy at rate theta. Greedy independent extraction (average of reciprocal closed degrees under a random ordering) would then achieve equality. Proving exponential hard energy on *all* sets at that rate would instead give strictness if uniform with a fixed exponent. This is a target, not an inference from (1).

**Controls.** The phase argument works also for the pentagon with fifth roots and $5\nmid b$, including after thinning a keyed optimal code by one word. In (4) use $3/5$ in place of $3/7$. For the pentagon the absolute spectral diagonal is $1+4(2\cos(\pi/5)-1)/5>3/\sqrt5$, so the same masking occurs at its proved equality rate. No strictness follows from this phenomenon. The character argument assumes a cyclic alphabet of prime order with the indicated confusability. It asserts no bound on W32.3 or Haemers graphs.

## Even exponentially small shift variance can miss the peak

At every **attainable** $R\ge\log3$, use the false base at the root only, and separated bases of the same size at every later level. This preserves (1) and (4). For these trees one can additionally require
$$
 \mathbb E_z|\text{hard energy at shift }z-1|^2
 \le \exp[(2R+\log(3/49))n+o(n)],
$$
an exponentially decaying bound even at log T. Thus any prescribed subexponential menu of independent uniform shift samples can miss an exponential peak with probability tending to one.

To check this, every distinct confusable pair splits at the root. Expand the Parseval variance as a count of two ordered pairs with equal nonzero confusable displacement, divided by $M^2$. Orient each pair by a fixed ordering of the two distinct first branches. By $(a+b)^2\le2(a^2+b^2)$ and reflection this costs at most a factor four. Index leaves by their sequence of base labels before translation. Let l be the number of initial levels for which the two oriented label pairs agree, from 0 through d. The number of quadruples at l is at most $b^{4d-2l}$.

At levels 2 through l there is one uniform difference, costing $(3/7)^d$ per level. After level $l+1$ there are two independent uniform differences, costing $(3/49)^d$ per level to have equality and confusability. Indeed the ordered parent pairs are distinct and never reversed, and even a shared parent leaves independent differences. Condition on the entire past each time. Ignore the root and the divergence level, a factor at most $e^{O(d)}$. The expected variance is bounded by
$$
 e^{O(d)} b^{2d}(3/49)^n
 \sum_{l=0}^d (7^d/b^2)^l .
$$
Since $e^{2R}>7$, Markov with multiplier $e^d$ suffices. The variance event and the events for (1) and (4) all have probability tending to one, so choose a single realization in their intersection. This exponent is **sharp even for the elementary Cauchy bound**. Write H for the unshifted hard energy. Its excess over one is the sum of the same nonnegative displacement coefficients whose squares give the variance V. Thus
$$
 V\ge (H-1)^2/(3^n-1).
$$
By (4) the right side has log rate $2R+\log(3/49)$, matching the upper bound. Consequently the normalized nonzero confusable displacement distribution on these false positives has collision entropy $n\log3-o(n)$. An exponentially small variance and essentially full displacement entropy can coexist with an exponential peak. A universal exponential improvement to the Cauchy factor on sets at an attainable rate in this range is impossible. It leaves open a test using deliberately correlated shifts or the actual code.

[Finite checks](../checks/last_block.py) verify normalizations and the two-shift comparison on explicit instances. They do not prove the limiting estimates.
