# Collective measurements of exterior vectors

[OUTSIDE](OUTSIDE.md) prices a classical shared-window coupling for typical cuts. Could a measurement on the whole exterior Lovász state produce the required windows on every prescribed cut? The [systematic control](RECORD.md) under theta attainment contains all $7^m$ exterior labels once if one calls its free labels the exterior here. The remaining block encodes the covering class. One may pad the exterior by a separate near-optimal factor. Condition on its word, which simply supplies a fixed ancillary state.

For uniform full labels of length $m$, **any** collective measurement reports a three-letter window containing the true letter at every position with probability at most
$$
 (6.876/7)^m .
$$
Even allowing $\epsilon m$ misses for fixed $\epsilon<1-6.876/7$ still costs an exponential factor.

Indeed take the usual one-letter unit vectors $v_x(j)=a_j e^{2\pi ijx/7}$ for $j=-2,\ldots,2$, with $a_j^2=(1+2u\cos(2\pi j/7))/7$. The sum $A_0$ of the three projectors for the window centered at zero has entries $a_i a_j(1+2\cos(2\pi(i-j)/7))$. It is dominated by the diagonal matrix $D$ with entries $2.244,1.686,0.630$ at absolute frequencies $0,1,2$ respectively. The [rational replay](../checks/cuts.py) divides by $a_i a_j$, bounds the diagonal below and pays the row sum of off-diagonal rounding errors before testing all leading minors. Translation is diagonal unitary conjugation, so the same $D$ works at every center.

For measurement effects $M_z\succeq0$ summing to identity, success is
$$
 7^{-m}\sum_z\operatorname{tr}\left[M_z
  \bigotimes_i A_{z_i}\right]\le(\operatorname{tr}D/7)^m .
$$
Any prescribed subset of $h$ successes similarly costs at most $(6.876/7)^h$ by averaging out the remaining inputs. Expand the exponential moment of the success count as a product of one plus a positive multiple of each success indicator. The usual binomial upper tail follows without independence. Conditioning the full labels on an event of probability $e^{-o(m)}$ preserves exponential suppression. This also covers such subcodes of the padded product by bounding the original success before restricting.

This rules out simulating even the support condition of the role observer by an exterior measurement on the stipulated physical vectors with subexponential success on all cuts. It does not apply to signed kernel comparisons or to observers given the actual classical label.
