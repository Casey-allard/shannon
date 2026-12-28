# What can one calendar of corrections prove?

[Linear codes and distinct subset sums](../../../05_exact_theta_stages/stage38_full_frontier_attack/phase1_doors/D8_THETA_LIN_SUBSET_SUM.md) · [Path corrections](WALKS.md) · [Exact replay](../checks/frontier.py)

The Gregorian rule adds $100-3=97$ days over 400 years. The weekday returns because $400\cdot365+97=146097=20871\cdot7$. That is one prescribed sum. A linear heptagon code has to prevent a return for **every nonzero ternary choice**. We can still enumerate all schedules of unbounded length at fixed memory by retaining the set of reachable remainders.

The [non-Perron obstruction](../../../../ShannonC7/NonPerronBarrier.lean) constrains fixed growth matrices. Here the schedule may change at every coordinate and depend on the final length. The additional assumption is bounded linear boundary dimension. The exact width-two computation below uses no search cutoff in length.

## State and moves

Let the linear code be the kernel of a parity-check matrix with ordered columns $v_1,\ldots,v_n$ over $\mathbb F_7$, of rank $n-k$. It has $7^k$ words. Separation is equivalent to no nonzero ternary combination of columns giving zero, or to all binary subset sums being different. At the cut after $i$ let $K_i$ be the intersection of prefix and suffix spans. The width of this order is $\max_i\dim K_i$. We count no extra unit in this definition of matroid pathwidth.

For width at most $w$ use a symmetric set $S\subseteq\mathbb F_7^w$ containing zero, initially the full space. In some linear embedding of $K_i$ into these coordinates, the restriction of $S$ to $K_i$ is exactly the prefix ternary sums there. Values outside that subspace need not be correct. Initially $K_0=0$. Write $D=\{0,\pm1\}$.

* **Dependent column.** Choose $v\notin S$ in the current space, replace $S$ by $S+Dv$ and gain one dimension of code. A real dependent column lies in $K_i$ and is outside the ternary sums. The new boundary is contained in $K_i$, so the update is exact on it.
* **Fresh column.** Form $S\times D$, restrict to any $w$-dimensional linear hyperplane of $\mathbb F_7^{w+1}$ and identify it with the state space. The code dimension stays fixed. Indeed $K_{i+1}\subset K_i+\langle v_{i+1}\rangle$ where the inclusion allows equality, since subtracting the fresh term from a new boundary vector leaves a prefix vector in the old suffix span. In these coordinates the column is a new axis. Some hyperplane contains the new boundary, so restriction preserves the invariant.

Conversely every path can be realized. Start with $w$ dummy coordinates and no columns. Keep a virtual space of dimension $w$ containing the current possible interface with the future, with $S$ an **overestimate** of real ternary sums in it. A fresh column uses an independent new ambient axis. Keep only the chosen hyperplane for later use. Dependent choices outside $S$ cannot create a ternary relation. Inductively the overestimate holds. At every cut all future columns lie in the then current virtual space plus axes introduced later, so intersection with the prefix span has dimension at most $w$. A nominal dependent column may increase actual rank because of dummy coordinates, but at most $w$ such increases occur in total, as the only ambient dimensions besides fresh axes are the initial $w$.

Thus the maximum mean number of dependent steps on a reachable cycle is exactly the asymptotic base-seven dimension rate for width at most $w$. Remove cycles from any long path for the upper bound and repeat a maximizing cycle after a path to it for the lower bound. This rational value is strictly below $\log_7 T$ by Lovász and [irrationality of all positive powers of $T$](../../../../ShannonC7/CubicBounds.lean). The supremum over widths recovers the unrestricted linear rate since disjoint repetitions of a finite parity matrix have bounded width. No fixed width can deliver theta.

## Exact width two for every length

At $w=2$, [the checker](../checks/frontier.py) represents $S$ by zero and the 24 pairs of opposite nonzero vectors. It canonicalizes under the 1008 invertible coordinate changes modulo global sign. A fresh plane projecting bijectively to the old plane intersects $S$ with a strip $\{\ell\in D\}$, including the entire plane for the zero functional. Otherwise it is an old line times the fresh axis. All strips, lines with parametrizations, and dependent choices are enumerated. Reachability closes at 296502 labeled masks in 388 orbits, with 7362 distinct transitions including cost.

Give dependent steps weight $2$ and fresh ones $-3$. The computed integer potential $p$ has $p(\text{full})=0$, $-10\le p\le0$ and
$$
 p(S')\ \ge\ p(S)+\text{weight}
$$
on every move, checked again after construction. Telescoping from full gives $2k-3(n-k)\le0$. Hence
$$
 \boxed{k\le 3n/5}.
$$
The columns $(1,0),(0,1),(1,2),(1,4),(3,1)$ have 32 distinct binary sums. Their disjoint repetitions attain this bound and have width two. The rate is exactly $7^{3/5}\approx3.214096$, already below the known nonlinear lower bound. This neither bounds larger widths by the same value nor constrains general nonlinear codes.

**Robust version.** In any order let $b$ count internal cuts of dimension greater than two. Use the potential at low cuts, restarting the representation at a low cut after a high one using the singleton zero as an **underestimate** and preserve inclusion on each following low cut. Real dependent choices are still legal and the moves preserve inclusion. This singleton is reachable in the state enumeration and has potential $-10$. Each high excursion consists of $l$ consecutive high cuts surrounded by low cuts and consumes $l+1$ steps of total weight at most $-3+2l$ since a dependent step cannot increase boundary dimension and the entry step must be fresh. The next low run costs at most 10 extra, including when it has no steps. The initial low run costs at most zero. Thus each excursion plus restart costs at most $2l+7\le9l$ and $5k-3n\le9b$ in every order. A putative linear theta sequence needs a positive density of such cuts in every order.

**Next construction test.** Can one exhibit a growing family of reachable transitions with mean dependent fraction tending to $\log_7 T$? Each finite candidate must supply a legal path and account for reaching its initial state. When width grows with length, charge all dummy dimensions unless using a realization without them. A positive excess over $3/5$ would leave the exact endpoint open.
