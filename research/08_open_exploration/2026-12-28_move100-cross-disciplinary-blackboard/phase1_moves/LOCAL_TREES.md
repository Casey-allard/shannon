# How much can neighbors enforce?

[Five-window laws](FIVE_WINDOWS.md) · [Physical trees](CAUSAL.md) · [Mask tests](LOCAL_CHANNELS.md)

The B94 channel obstruction assumes a fixed decoder experiment. Here we change the input law at exactly the same mass root, keeping every local overlap, and control many decoders simultaneously. The physical tree argument previously used one stored code. Independent draws indexed by concrete prefixes remove that assumption.

## Rate-preserving regularization

Start with any nonzero five-window law of length $d$, mass $M$, and $\lambda=M/T^d<1$ by FIVE_WINDOWS. Uniformly average translates so that each word has inclusion probability $a=M/7^d$. In a requested box of length $n=md$, at each possible prefix of whole blocks independently sample the law on the next block box. Keep all leaves passing every test along their path.

First differing blocks guarantee separation. On any intersection the retained leaves depend only on restrictions to the corresponding block intersections at identical prefixes. These independent inputs have the same joint law from either side, even for disconnected intersections. Each leaf has probability $a^m$, giving mass $M^m$ and relative density $\mu=\lambda^m$. If the input comes from one physical code, independent full translates at the nodes realize this globally with exactly $M^m$ leaves.

For a fixed box take any fixed causal weight $L(x)=\prod_i l_i(x_i\mid x_{<i})$ with rows in $[0,b]$, $b\le1$, of sum at most $s=7/T$. Let $Z$ be its sum over retained leaves. Put
$$
 H_b=b^n+s^d\sum_{h=0}^{m-1} b^{dh}\lambda^{m-h-1}.
$$
For integers $p\ge1$,
$$
 E Z^p\le\mu(p-1)! H_b^{p-1}.
$$
The first path costs at most $a^m s^n=\mu$. Given inclusion of $j-1$ specified paths, group the next by longest shared prefix of whole blocks. Duplicates cost at most $(j-1)b^n$. For length $h<m$ there are at most $j-1$ prefixes, each of weight at most $b^{dh}$. Ignore membership in the splitting block and sum its weights for cost at most $s^d$. Every subsequent node is fresh, costing at most $as^d=\lambda$ per block by backward summation. Eliminate paths last first. Starting with a prescribed included leaf instead gives $E[Z^p\mid\text{leaf}]\le p! H_b^p$.

For $F_z$ take the triple box with rows $K(z_i-\cdot)$, $b=1$. Since $H_1\le1+s^d/(1-\lambda)$, **every fixed input eventually meets $E F_z^p\le1$ for any finite list of fixed positive powers**, by integer domination in norm. Thus imposing those ceilings at the output leaves the supremum of mass roots exactly $\Lambda_5=\sup_d L_5(d)^{1/d}$. This bypasses the universal moment question in G106. No claim about every unmodified input follows. One can take $d$ along any sequence and $m$ sufficiently large at each step to cover all integers through an increasing order.

For the five-box centered on an included $x$ use rows $B(x_i-\cdot)$ with maximum $\beta=B(0)$. The expected sum lies between $\max(\beta^n,\mu)$ and $H_\beta$ by the diagonal, translation invariance and FIVE_WINDOWS ($E F^2/\mu\ge\mu$). At fixed input its limiting nth root is exactly $\max(\beta,M^{1/d}/T)$.

## Resolving a sign pattern from the occupied positions

Take a sequence with $M^{1/d}\to T$ if available and $m\to\infty$. Then $\mu=e^{-o(n)}$, $H_1\le1+ms^d=e^{o(n)}$. In any requested box **every** product of sets of at most two pitches has at most $D_n=n^4(1+ms^d)$ retained words except with superexponentially small probability. Apply the moment estimate at $p=n^2$ to the indicator rows ($2<s$), then union over at most $29^n$ tests. This part needs no near-target assumption. For physical inputs the same proof works on the full torus. A good physical tree can be selected simultaneously for all centers and all such tests, including the tests for $F_z$ with the same threshold.

Use a uniform center $z$ and the local family in its triple box. Tilt by $F/\mu$ or $F^2/E F^2$ and draw a word $X$ with weights $K^{\otimes n}(z-X)/F$. The two tilts preserve superexponential exceptions since $F\le s^n$. For any fixed $\epsilon>0$, $F>e^{\epsilon n}$ is superexponentially unlikely by the same high moment estimate, and $F<e^{-\epsilon n}$ is exponentially unlikely under either tilt. On the lower complement of the upper tail the squared law costs at most $e^{\epsilon n}/\mu$ times the planted law. Thus exponential upper bounds under planting transfer with arbitrarily small loss in exponent.

Let $J_i=1_{X_i\ne z_i}$, $t=2u/s$ and $r=t\log(1/u)$. Under planting $|J|$ is binomial with parameter $t$ by uniform inclusion and the product channel (also for any fixed physical code with uniform center). Consequently both tilts concentrate exponentially at $|J|/n=t$. For any $\delta>0$ and either tilt,

* Lists of at most $e^{(r-\delta)n}$ masks chosen from the center and family succeed with exponentially small probability.
* Lists of at most $e^{(r+\delta)n}$ suffice except with exponentially small error.

Indeed each fixed mask cuts out a product with at most two pitches per site. For typical weights within $\epsilon n$ of $tn$ its posterior probability is at most $D_n u^{(t-\epsilon)n}e^{\epsilon n}$ on the good event. Conversely each represented typical mask contributes at least $u^{(t+\epsilon)n}$ to $F\le e^{\epsilon n}$. Choose $\epsilon$ small relative to $\delta$ and list those masks when they fit. Equivalently the conditional mask entropy given center and family is $rn+o(n)$ by posterior surprisal, since the residual word entropy given the mask is at most $\log D_n+o(1)$. These conclusions survive conditioning on events of probability $e^{-o(n)}$ by the list bounds and the entropy chain rule (a successful list gives the upper bound and the most probable list gives the lower bound). Every coordinatewise nonconstant binary partition of the three notes leaves at most the same residual ambiguity, though its label weights can differ.

## Neighbor handoffs

Compare [Vorob'ev's extension problem](https://www.mathnet.ru/eng/tvp4710). Here the windows are themselves selected by the sampled words. Write $S_x=x+[-2,2]^n$. Plant a word $x$ proportionally to inclusion probability and draw its local family $C$ on $S_x$ conditioned to contain it. Draw $z$ by $K^{\otimes n}(z-x)/s^n$ and $y$ from the triple-box posterior in $C$. Draw the new family on $S_y$ from its law conditioned to agree on the full intersection $I=S_x\cap S_y$.

This is reversible. Both words and the entire triple box belong to $I$. For given $x,z,y$ and overlap family $A$ the joint weight before extending the two sides is
$$
 \Pr_I(A)1_{x,y\in A}\frac{K^{\otimes n}(z-x)K^{\otimes n}(z-y)}{M_{\rm total}s^n F_z(A)}.
$$
Use zero when the numerator vanishes. Both extensions are conditionally independent given these data. The displayed symmetry proves stationarity, and allows arbitrary branching from the planted root. All immediate neighbors of a node belong to its local family. Any two at tree distance at most two are equal or separated.

Distance three already fails. In one coordinate take a fair mixture of the physical codes $024$ and $246$ (digits denote separate words). From 0 the walk can go to 2 via 1, to 4 via 3, and to 6 via 5. Across the middle handoff the intersection is exactly $\{2,3,4\}$ and both restrictions are $\{2,4\}$. Switch to the second code there. All specified draws have positive probability, yet 0 and 6 conflict. The example works with seven children by ignoring the other branches. Retaining the original hidden code would prevent this. Failure of this particular redraw is therefore insufficient even to diagnose nonextendibility.

For calibration the moment proof only needs a row budget and uniform inclusion. It applies unchanged to thinned inputs and at budget $\sqrt5>2$ to physical pentagon codes including keyed ones (use the finite $m$ bound if $\lambda=1$). Neither the ternary posterior nor the seven-cycle five-window identity is assumed for W32.3 or Haemers. Nothing here converts finite strictness, thinning or a small number of padded coordinates into an exponential loss.
