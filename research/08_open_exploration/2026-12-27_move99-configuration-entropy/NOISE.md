# Independent shifts and the cost of changing the noisy axes

[M99.21](TRANSPORT.md) excluded independent fair bits on all axes. This note studies actual mean conflict counts even at arbitrarily small positive bias. The [Stage 19 mixture](../../02_discovery_stages/stage19/cycle1/wedge_b_c1.md) left a mixed product of a PSD kernel and the physical graph that need not factor. Here one term is a sum of nonnegative outer products. That permits direct use of the exterior independence number. The result for biased bits concerns the arithmetic mean $C$, which can be larger than $e^D$.

## A schedule common to all words

Let $A_d$ be the independence number and $U$ any $\ell$ labels with physical centers $x\in\mathbb Z_7^n$. On each coordinate $i$ independently shift each center forward by a Bernoulli bit of probability $p_i$, the same parameter for every label. Let $C$ be the sum of closed confusability probabilities over ordered pairs of labels, divided by $\ell$, using independent shifts even at the same label. The centers need not themselves be independent. Define $t_i=p_i(1-p_i)$ and let $J$ be a random set including each $i$ independently with probability $4t_i$. Then
$$
 C\ge\ell\,\mathbb E_J\frac{(\lambda/7)^{|J|}}{A_{n-|J|}}
 \ge\frac{\ell}{A_n}\prod_i\left[1+4t_i(3\lambda/7-1)\right],
 \qquad \lambda=(1+1/\sqrt2)^2.
$$
Indeed at Lee distances $0,1,2,3$ the physical probabilities are $(1,1-t_i,t_i,0)$. This is the exact mixture of unshifted confusability and the fair kernel $(1,3/4,1/4,0)$. The latter dominates the autocorrelation of the nonnegative vector $v=(1/2,1/\sqrt2,1/2,0,0,0,0)$ entrywise, since the autocorrelation has entries $(1,1/\sqrt2,1/4,0)$. It is a sum over seven translates of $vv^\top$.

Condition on $J$ and expand these outer products there. For each tuple of translates project the resulting nonnegative label weights to the exterior. Closed confusability energy there is at least squared total weight divided by $A_{n-|J|}$ by [mass transfer](PROFILE.md#proof). Summing the weights over translates gives $\ell(\sum v)^{|J|}$. Apply Cauchy–Schwarz to the $7^{|J|}$ squared totals and divide by $\ell$. The last bound uses $A_n\ge A_{n-j}3^j$.

In particular if $\sum t_i$ grows and $\log(A_n/\ell)=o(\sum t_i)$, $C$ grows exponentially in $\sum t_i$, independently of Lovász sharpness. This includes dropping arbitrary labels at this cost. Outside the scheduled block one can allow **arbitrary label-dependent** masks independent of the scheduled bits. Condition on a preliminary draw of each exterior. For the diagonal pair of labels, two independently drawn exterior shifts always remain confusable within the original box, so sharing their exterior draw does not change the result.

## Same block, different lists

If the laws inside a common $k$-block are uniform on binary subcubes, conditional on each label and exterior mask, the free positions may vary. Write $f$ for the **mean** number of free positions there. Then
$$
 C\ge \frac{\ell}{A_{n-k}}(2/7)^k(\lambda/2)^f.
$$
For a fixed output letter $x$ use the vector $w_x$ on edge indices with weights $1/\sqrt2$ on the two edges containing it. For a free letter in $\{x,x+1\}$ use $v$ on the three consecutive edges meeting this pair, middle weight $1/\sqrt2$. Fixed-fixed and free-free inner products obey the required domination. For fixed-free pairs the inner products at an inner or outer incident letter are $1/2+1/(2\sqrt2)$ and $1/(2\sqrt2)$, bounded by the actual probabilities $1$ and $1/2$. Other pairs contribute zero. Use the same nonnegative expansion inside, with label and exterior as the new weighted index. A label with $j$ free bits has vector sum $2^{(k-j)/2}\lambda^{j/2}$. Jensen gives the display.

For $k\to\infty$ and $\ell\ge A_n e^{-o(k)}$, this excludes $C=e^{o(k)}$ if $f/k$ stays above $\log(3.5/\Theta)/\log(\lambda/2)$ by a fixed amount. Already the project lower bound makes that threshold less than $0.19$. With a **common** set of free positions the first result works at every positive density. Neither calculation settles the variable sets at arbitrarily low density. The [face argument](FACES.md) addresses the separate issue of trimming exceptional masks and bounding transport.

The single-coordinate comparisons also hold on the pentagon, whose actual rate $\sqrt5$ gives positive growth for a common linear block of fair shifts using $A_k^{1/k}\to\sqrt5$ in the first estimate. There is no spectrum, complement or Haemers assertion. [Finite checks](checks/faces.py) verify the kernels directly.
