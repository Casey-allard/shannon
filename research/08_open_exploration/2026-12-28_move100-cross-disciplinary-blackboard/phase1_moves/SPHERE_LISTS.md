# Which lower harmonics come for free?

[Earlier harmonic decomposition](../../../07_mechanism_campaigns/c7_discovery_lab/SPHERICAL_HARMONICS_PLAN_2026-12-17.md) · [four coordinates](POLAR_CONTACT.md) · [binary clues](DIAMOND.md) · [checks](../checks/sphere_lists.py)

The old restriction calculation counted characters in an entire representation. Here we evaluate them on **one orbit** and then count the price of assigning the same label to a message in all its received boxes. This is one interpretation of the proposed Lie rotation and degree seven. No particular Lie group is required by the channel.

## One spherical packing, seven readings

Take $\omega=e^{2\pi i/7}$ and $v_x=(\omega^x,\omega^{2x})/\sqrt2$ on the unit three-sphere in four real dimensions. The generator rotates two perpendicular planes. It belongs to $SO(4)$ and extends to $SO(7)$ by fixing three axes. For distinct notes at gap d the real inner product is
$$
 [\cos(2\pi d/7)+\cos(4\pi d/7)]/2.
$$
It is positive at distance one and negative at distances two and three. Indeed the sign is that of $\cos(3\pi d/7)\cos(\pi d/7)$ for $d=1,2,3$. Closed spherical caps of angular radius $\pi/4$ intersect exactly at confusable pairs. Across time use **products** of caps. Replacing them by one round ball would change the channel.

The complex polynomials $H_j(z)=2^{7/2}z_1^{7-j}z_2^j$, $0\le j\le6$, are homogeneous harmonic polynomials of degree seven. The real Laplacian is $4\sum\partial_{z_i}\partial_{\bar z_i}$ and these polynomials are holomorphic. Yet
$$
 H_j(v_x)=\omega^{(7+j)x}=\omega^{jx}.
$$
Thus the seven evaluations form the ordinary Fourier matrix. From the seven sums $s_j=\sum_x h_x H_j(v_x)$ recover $h_x=\sum_j s_j\omega^{-jx}/7$ for arbitrary weights, including a selected set and hence its complement. In fact the constant and j from one through three suffice for real weights by conjugation. The single seventh power $H_0$ alone is constant. Degree seven is convenient, not minimal. For instance $2z_1^2,2z_1z_2,2\bar z_1z_2$ give modes two, three and one at degree two.

These statements concern exact data. At a shared point of two caps, applying all the harmonics to that point gives identical readings regardless of the transmitter. A single message among seven cannot be decoded there. The same distinction holds for the [overlap field](DIAMOND.md).

## An exact price for consistency between lists

Write $D=7/2$, $A_n=\alpha(C_7^{\boxtimes n})$, and $c=\Theta(C_7)$. Use the equivalent edge channel with possible outputs $x+\{0,1\}^n$. A family of messages may initially have repeated input words. Each received y gives a list of all compatible messages. Require **every** list size to lie in
$$
 [(1-1/n)n^4,(1+1/n)n^4].
$$
Give each message a single color that must distinguish it from every other message in every one of its lists. Let $K_n$ be the least number of colors, minimizing over such families. Only sufficiently large n matter. Then
$$
 (1-1/n)n^4 D^n/A_n\le K_n\le \lceil n^4 D^n/A_n\rceil,
 \qquad \boxed{\lim K_n^{1/n}=D/c.}
$$

Count incidences to get the lower bound on message count, since each message lies in $2^n$ lists. Each color class is an actual code of size at most $A_n$. For the upper bound independently translate a maximum code once per color, retaining the color as part of the message identity. Its boxes are disjoint. At fixed y each color contributes a Bernoulli variable of mean $A_n/D^n$. The total mean lies between $n^4$ and $n^4+1$. The multiplicative Chernoff tail at relative tolerance $1/(2n)$ is at most $2e^{-n^2/12}$, so a union bound over $7^n$ outputs works. The sharper lower count can use $n^4-n^3$ in place of $n^4$; the displayed upper bound already suffices.

This remains true if repeated inputs are forbidden, with the same bounds eventually. At a fixed y, different covering colors give independent uniform inputs among the $2^n$ possibilities conditional on which colors cover. Conditional on list size at most $2n^4$, the probability of at least four repeated entries beyond the first occurrences is at most $(2n^4)^8/2^{4n}$ by sequential exposure. Union over y works since $7<16$. Use tolerance $1/(2n)$ above and delete duplicates globally. Each list loses at most three entries. The remaining color assignments still work.

Even knowing the entire list, its position index is insufficient unless encoder and receiver agree on a usable label across all possible outputs. If the sender also knew y, numbering each list separately would take $O(\log n)$ bits. With no feedback one common assignment takes at least $n\log_2(D/T)-o(n)$ bits, a positive linear cost. This counts noiseless side information. It does not give the receiver a free second channel.

## Direct zero-error formulation without a separate color channel

Let $r_n$ be the minimum suffix length using C7 itself to separate those almost uniform lists. Two messages on a common list must have distinguishable suffixes. Then
$$
 \boxed{\lim r_n/n=\log D/\log c-1.}
$$
Indeed $A_{n+r_n}\ge(n^4-n^3)D^n$ and $A_j\le c^j$. Conversely assign distinct separated suffixes to the $K_n$ colors. For any $1<b<c$, $A_j\ge b^j$ eventually, so take $j=\lceil\log K_n/\log b\rceil$ and let b increase to c. The prefix construction can be used with distinct inputs throughout.

This strengthens [the systematic cover](RECORD.md). It requires a prescribed list size at **every received box** and uses only about $D^n$ inputs up to polynomial factors. It does not calculate c. The construction uses optimal codes. A route to equality is a direct jointly consistent assignment at suffix ratio $\log D/\log T-1$. Strictness requires an excess cost for **all** such families. The local list sizes alone cannot force that excess.

Exact flatness would be misleading. The incidence map is a tensor power of identity plus a cyclic shift, with eigenvalues $1+\omega^j\ne0$ in one coordinate. Equal list counts everywhere force constant input multiplicities and thus a positive list size at least $2^n$ for nonempty integer families. The almost-flat condition above escapes this obstruction. Given all exact harmonic sums of the list field one can invert, but an individual receiver observes only one output.
