# G11 review · What the pure norm distinguishes

Gemini via agy completed the [blind assignment](G11.md) based at 03f22f885. It did not establish a general gap. Its restricted cases are superseded by [PATH](PATH.md). The two following diagnostics survive independent verification. We restrict the SDP conclusion to the specified constraints and use rational lower weights for the type calculation.

## A doubly nonnegative relaxation misses the exact norm

For $q=\cos(\pi/7)$ set $W_{xy}=(q+\cos(6\pi(x-y)/7))/(1+q)$. This is PSD by its Fourier support and coefficients, entrywise nonnegative, one on the diagonal and zero at distance one. Thus $Z=7^{-n}W^{\otimes n}$ is PSD, nonnegative, trace one and zero on edges of the strong power. For $L=L_u$ from PATH,
$$
 \operatorname{tr}(L^{\otimes n}Z)
 =\left((1+u)/2+(u/2)(2q-1)\right)^n=1 .
$$
The comparison in [PURE](PURE.md) gives the matching upper bound for every such feasible matrix. Thus the relaxation has optimum one at every length while actual code vectors have optimum below $0.974^n$. This witness also vanishes on **every** mixed pair, so it cannot be reused unchanged for [BRIDGE](BRIDGE.md). No general impossibility for strengthened SDPs follows.

## Support size misses independence

Reindex letters by $x=2i\bmod7$ to make $B$ the ordinary cycle adjacency. Set $s=0.554958<u$, $K=L_s$, $v=(1000,595,180,22,22,180,595)$ and form the rational symmetric law
$$
 D_{ij}=v_i K_{ij}v_j/(v^\top K v),\qquad r_i=\sum_j D_{ij}.
$$
For multiples $n$ of a common denominator take all words of type $r$. Their count is at most $e^{nH(r)}<3.233^n$. For each such word, the partners giving joint counts $nD$ have the same marginal type. Their number is $\prod_i(nr_i)!/\prod_{ij}(nD_{ij})!$. By Stirling, the row contribution using $K$ has limiting log rate
$$
 H(D)-H(r)+\sum_{D_{ij}>0}D_{ij}\log K_{ij}
 =\sum_i r_i\log((Kv)_i/v_i)>\log(1.0012).
$$
The endpoint matrix only increases this contribution. The [rational check](checks/heat.py) bounds both logs by the atanh series with a geometric tail. This family need not be independent. It rules out a proof relying only on the size bound for arbitrary supports, even using the uniform vector. The support-sensitive step in PATH uses independence after the replacements.
