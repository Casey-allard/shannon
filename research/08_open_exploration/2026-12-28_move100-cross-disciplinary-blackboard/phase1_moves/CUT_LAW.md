# A single probability law across all cuts

[Cut table](CUT_TABLE.md) shows why merely supplying lots of weighted partners fails. [Waves](WAVES.md) studied damping with one parameter. Keep a separate switch at each site, and apply the test **only to pairs with a real separator**, plus the diagonal. This yields both a ceiling and simultaneous consistency tests on the same table.

## Two positive pieces

Use the address physical kernel P from [full schedules](FULL_SCHEDULES.md), with equal-address values $(1,u,0,0)$ by cyclic distance and different-address value $1/T$. Let Q be the phase kernel with forbidden gap three, equal-address values
$$
 Q(d)=\frac{c+\cos(2\pi d/7)}{1+c},\qquad c=\cos(\pi/7),
$$
and different-address value $1/B$, $B=1+1/c$. Set $\rho=B/T$, $H=\rho Q$, $D=P-H$.

H contains the common handle of squared length $1/T$. D vanishes across different addresses. On one address the constant Fourier coefficients cancel, the modes $\pm3$ vanish, and $\pm2$ are positive in D since H has none. On $\pm1$ the coefficients relative to the constant are $u=1/(2c)$ for H and $(1+2u\cos(2\pi/7))/(1+2u)$ for P. The latter is larger. Hence $D\succeq0$. Also $H-D=2H-P$ is entrywise nonnegative by direct substitution. [Rational checks](../checks/cut_table.py).

## The law

On a proposed tag keep entries for equal messages or pairs separating somewhere at a common address. Zero all other entries. Denote this masking by brackets. Write
$$
 L_J=\left[\bigotimes_{i\in J}H_i\bigotimes_{i\notin J}P_i\right],\qquad
 E_S=\left[\bigotimes_{i\in S}D_i\bigotimes_{i\notin S}H_i\right]
$$
with factors in site order evaluated on the table. Always $L_\emptyset=I$, $L_J=\sum_{S\cap J=\emptyset}E_S$ by expansion. Thus $\sum E_S=I$. For a **valid** tag masking changes nothing, so every $E_S$ is positive semidefinite and $E_\emptyset\succeq\mathbf1\mathbf1^t/T^n$. In particular for every unit vector z,
$$
 \Pr_z(S)=z^*E_Sz,\qquad z^*L_J z=\Pr_z(S\cap J=\emptyset).
$$
This is one law for all cuts, even for signed or complex weights. At a basis vector it is the independent inclusion law with probability $1-\rho$. For any S, different addresses on S cannot contribute to its atom. Every signed sum $\sum_S t_S E_S$ for real $|t_S|\le1$ has norm at most one. For instance $t_S=(-1)^{|S\cap J|}$ gives a nonnegative contraction using $2H-P$ on J and P elsewhere.

For the normalized constant vector and W as in [cut table](CUT_TABLE.md), this proves
$$
 \boxed{M/T^n\le \rho^{|J|}(1+W_J)\le1.}
$$
Inclusion-exclusion differences measuring any specified pattern of hits and misses must also be nonnegative. The upper bound rejects the planted example on tenth-length cuts and rejects the shifted tilt exponentially there. The lower bound rejects the uniform injection. Thus a large weighted surplus cannot by itself be promoted to evidence of a good code.

## A scalar converse to test before investing in the matrices

For a fixed proposed tag let $h(J)=\rho^{|J|}(1+W_J)$. Its unique candidate masses are
$$
 m(S)=\sum_{R\subseteq S}(-1)^{|S|-|R|}h([n]\setminus R).
$$
They sum to one. Nonnegativity alone implies $h(J)\ge h([n])$, so one endpoint lower bound suffices. There is no proof that these scalar conditions or the matrix conditions force an efficient partition into genuine tags. The empty atom can be artificially small if the table has very few separators. The condition $m(\emptyset)\ge M/T^n$ is essential. A counterexample must pass both sides on the **same** assignment. The underlying positive decomposition uses the heptagon Fourier spectrum. It gives no universal improvement on W32.3, the pentagon, its keyed powers or Haemers.
