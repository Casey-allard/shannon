# Pair-dependent Boolean lookups on the heptagon

A five-bit message can be sent in three heptagon uses with each output reading **four** binary linear parities. Four is the smallest possible input rank at every one of the three coordinates. The separating coordinate can depend on both messages. Across arbitrary block lengths, using only rank-three lookups gives rate **strictly below 3.2514**, even with pair-dependent separation. The current unrestricted construction exceeds 3.25884. [Five-bit circuit](rank4_32.json) · [Exact checks](check_pair_dependent.py) · [Three-bit, two-use example](README.md)

## Five bits in three uses

Write the five input bits as a three-bit bank index $t\in\{0,\ldots,7\}$ and two bits $a,b$. Read table addresses $2t+b$, $2t+a$, and $2t+(a\mathbin\oplus b)$ for the three respective physical coordinates. Each address is a rank-four linear projection. The three sixteen-letter tables are in the circuit file. The image consists of 32 distinct words, and all 496 unordered pairs are physically separated. Pairs $(0,12)$ and $(4,8)$ have the same XOR difference 12. Only physical site two separates the first pair and only site three separates the second.

The physical words come from the repository’s preexisting classification of maximum cube codes. We deleted $(2,0,3)$ from orbit representative 467. The archive stores seven 49-bit slice masks per orbit. Its popcounts and XORs encode support operations in the enumeration. To obtain an encoder, we supplied a binary labeling in eight four-word groups. Within each group the coordinates depend respectively on $b$, $a$, and $a\oplus b$; this is the factorization recorded by the tables. We selected orbit 467 by screening each of the 1,016 archived 33-word representatives for a deletion with even letter multiplicities in every coordinate. Exactly seven representatives pass that screen, and 467 admits the displayed factorization. This screen concerns deletions of archived maxima. The output circuit has two separate replays, by physical distances and by the existing XOR-bitset implementation. [Physical orbit data](../../../../../search/upper/c7_cube_33_orbits.txt) · [Existing cube enumeration code](../../../../../search/upper/gen_alpha_cube_lean.py) · [XOR verifier](check_xor_encoder.py)

For a $k$-bit encoder, an output of rank at most $r\le k$ uses each physical letter a multiple of $d=2^{k-r}$ times among the $2^k$ equally likely messages. In a length-$n$ independent code, the words assigned to any two consecutive letters in this slot project injectively to an independent set of $n-1$ coordinates. Therefore
$$2^{k+1}\le 7d\,\Big\lfloor\frac{\alpha(C_7^{\boxtimes(n-1)})}{d}\Big\rfloor.$$
This test applies separately to every output slot. For five bits in three uses and rank at most three, $d=4$ and $\alpha(C_7^{\boxtimes2})=10$. Each adjacent pair of letter counts then totals at most eight. Summing the seven adjacent pairs would give $64\le56$, a contradiction. Similarly for 12 bits in seven coordinates, $d=512$ and the ordinary Lovász bound gives $\alpha(C_7^{\boxtimes6})<1536$. Each adjacent pair of counts is at most 1024, incompatible with $8192\le7168$. A 12-bit construction in seven uses must read at least four linearly independent parities in **every** coordinate.

## A capacity bound for the entire rank-three model

Let $C$ be the image of all $2^k$ binary messages under a zero-error encoder, with its uniform message distribution. At each coordinate consider unit vectors $u_x$ for the physical letters on its support, orthogonal for distinct nonconfusable letters, and any unit handle $h$. Write $b_x=|\langle h,u_x\rangle|^2$ and let $p_x$ denote that coordinate's message marginal. The tensor vectors for distinct codewords are orthogonal. Bessel’s inequality applied to the tensor of the chosen handles, followed by the arithmetic–geometric mean inequality over *whole messages*, gives
$$|C|\le\prod_{i=1}^n\prod_{x:\,p_{i,x}>0}b_{i,x}^{-p_{i,x}}.$$
The coordinates may have arbitrary dependencies. Different coordinates may choose different representations and handles.

When a coordinate omits any heptagon letter, its support lies in a six-vertex path. Partition that path into three adjacent pairs, assign one orthonormal vector to each pair, and take their normalized sum as handle. That coordinate contributes at most 3. If a rank-at-most-three address sees all seven letters, its eight equally likely input values must map with multiplicities $(2,1,1,1,1,1,1)$, after a rotation. A lower-rank linear projection cannot see all seven.

Let $F=I+cA(C_7)$ with $c=5549581/10^7$. It is a positive definite Gram matrix with the requisite zero entries on nonconfusable pairs. For odd cycles the path on six vertices and the seven-cycle have the same smallest adjacency eigenvalue $-2\cos(\pi/7)$. The checker verifies positivity of $I+cA(P_6)$ by exact leading principal minors. Rotate the doubled letter to zero and use the normalized vector $\sum_i q_i u_i$ as handle, where
$$q=(394,218,248,243,243,248,218),\qquad w=Fq,\qquad s=q^TFq.$$
The squared overlaps are $w_i^2/s$. For this marginal the fourth power of its contribution to the bound is
$$\frac{s^4}{w_0\prod_{i=0}^6 w_i}<\left(\frac{32514}{10000}\right)^4.$$
This last comparison is calculated with rational integers. The corresponding fourth root is approximately 3.25139719. It follows that every code in the all-rank-three model has $|C|^{1/n}<3.2514$.

The calculation also imposes a density requirement on larger circuits. At an arbitrary higher-rank slot the uniform handle for the same $F$ gives the ordinary upper estimate $T=7/(1+2c)$. If at most 11% of the coordinates have rank above three then the rate is below 3.25884, by the exact check $3.2514^{89}T^{11}<3.25884^{100}$. This applies to encoders of *all* $2^k$ payloads with linear local projections. An encoder retaining a specially selected subset of inputs can change the one-coordinate marginals.

From the repository root:
```sh
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_bits/check_pair_dependent.py
python3 -IB research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_bits/check_xor_encoder.py research/05_exact_theta_stages/stage26_theta_c7/primal/cycle3_bits/rank4_32.json
```
