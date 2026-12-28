# Balance inside every connected component of an assignment

[ALLOCATION](ALLOCATION.md) uses partners that are absent. An independent reviewer suggested replacing its residuals by signed vectors dual to the four possible partners. Then the two mixed terms need only cancel. This controls connected components even when every letter is present. Unlike [ANCHORS](ANCHORS.md) the graphs use all pairs assigned to one axis and one unordered letter pair, and the result applies to every code separately.

Choose one separating coordinate per unordered pair as in ALLOCATION. For each axis $i$ and each unordered separated letter pair $\{a,b\}$, form the bipartite graph on the two full slices $x_i=a,b$ whose edges are exactly the pairs assigned to $i$ between those slices. Keep isolated vertices. Write $\mathcal D$ for the collection of connected components, indexed also by their axis and letters.

For any probability law $\mu$ on the code, let $l_D,r_D$ be the masses of the two sides of $D$, $s_D=l_D+r_D$ and $e_D=l_D-r_D$ in either fixed orientation. Ignore components of mass zero. With $\lambda_0$ as in ALLOCATION put
$$
 r_*=\min(R_{02},R_{03})/\sqrt T,\qquad
 C_0=2+1/\lambda_0,\qquad
 c_* = r_*^2/C_0.
$$
Then
$$
 \boxed{\displaystyle c_* \sum_{D\in\mathcal D}\frac{e_D^2}{s_D}
 \le n\log T-H(\mu).} \tag{1}
$$
In particular for uniform inputs the sum of squared differences of side **sizes** divided by component size is bounded by $M\Delta/c_*$. There are $4M$ vertex incidences. At the theta rate almost every incidence belongs to a component of vanishing relative imbalance. This need not give a matching inside that component.

## Proof

For $a$ let $d_{ab}$ be the vector in the span of the four nonneighbor vectors with inner products $\langle d_{ab},v_j\rangle=\mathbf1_{b=j}$ against them. These exist by positive definiteness, are orthogonal to $v_a$ and have $\langle h,d_{ab}\rangle=R_{ab}/\sqrt T$ by the handle expansion. For any real coefficients,
$$
 \left\|\sum_b t_b d_{ab}\right\|^2\le\lambda_0^{-1}\sum_b t_b^2.
$$

On each component independently assign a number $\gamma_D$ to every left endpoint and $-\gamma_D$ to every right endpoint. At $(x,i)$ with letter $a$ this gives four numbers $t_b$, one per possible partner. Set $d=\sum_b t_b d_{ab}$. Use the unit vectors
$$
 (v_a\otimes h+d\otimes v_a)/\sqrt{1+\|d\|^2}.
$$
For an assigned pair, the numerator of the inner product is $(t_b(x,i)+t_a(y,i))/\sqrt T=0$. Thus the word tensors are orthonormal. The squared handle overlap at an occurrence equals $T^{-1}$ times
$$
 g_{xi}=\frac{(1+\langle h,d\rangle)^2}{1+\|d\|^2}.
$$

When $|\langle h,d\rangle|\le1/2$, $\log(1+s)\ge s-s^2$ in that range. Also $\sum_b R_{ab}^2/T\le1$ because the coefficients are in $[0,1]$ and their full row sums to $T$. Hence
$$
 \log g_{xi}\ge 2\sum_b t_b R_{ab}/\sqrt T-C_0\sum_b t_b^2 .
$$
Take $\gamma_D=(r_*/C_0)e_D/s_D$ or zero for zero mass. The absolute handle perturbation is at most $2r_*/C_0<1/2$ by Cauchy–Schwarz. Summing the displayed lower bound over axes and averaging with $\mu$ gives at least $c_*\sum_D e_D^2/s_D$. Bessel gives $\sum_x\prod_i g_{xi}\le T^n$. Applying Jensen to the log after dividing each positive-mass term by $\mu(x)$ gives (1).

## A cut formulation independent of the assignment

Give each word and axis four real numbers $t_{xib}$ for the possible opposite letters, with $|\langle h,d\rangle|\le1/2$ as above. Join two words when **none** of their separating sites satisfies $t_{x i y_i}+t_{y i x_i}=0$. Write $D_t$ for this graph and
$$
 L_x=\sum_i\left(2\sum_b t_{xib}R_{x_i b}/\sqrt T-C_0\sum_b t_{xib}^2\right).
$$
Every independent subset has an assignment with cancellation on all its pairs. The same vector argument and a random priority order therefore give
$$
 \sum_x e^{L_x}/(1+\deg_{D_t}(x))\le T^n .
$$
One can propose a split of each letter-pair graph, set opposite coefficients on each proposed component, and look for cheap deletion of the remaining conflicts. A productive split must have total gain exceeding the deletion loss plus the deficit. Assigning a single common coefficient on each whole slice only tests letter frequencies. The open issue is whether **within-slice** choices can be made sufficiently unbalanced on every putative near-optimal code.

## Calibration

For exact equality (1) demands equal counts in every component for every assignment. The optimal pentagon controls permit this. Their singleton-separation graphs alone have perfect matchings between the corresponding slices, as checked in [allocation.py](checks/allocation.py). Every assignment contains those edges. The argument introduces no new multiplicative graph functional.
