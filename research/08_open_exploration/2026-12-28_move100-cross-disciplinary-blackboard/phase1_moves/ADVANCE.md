# How much length change does a one-letter optimization use?

The [first binomial step](BINOMIAL.md#the-first-step-genuinely-mixes-lengths) separates mixed and componentwise strategies. To distinguish asymptotic mechanisms, control the **net advance** $d=j-i$ from input length $i$ to output length $j$, keeping the absolute lengths arbitrary. Unlike an ordinary prefix construction the objects being composed are lists on a common confusability graph.

For the heptagon use the mixed-length sets in [Binomial](BINOMIAL.md#mixed-lengths-with-one-common-price), called rules here. For output length $j$ put
$$
 h_d=M_{j-d}/7^{j-d},\qquad F(x)=\sum_d h_d x^{-d},
$$
where $M_i$ counts occurrences of input length $i$. For any integer $D\ge1$ let $C_D$ be the supremum of the positive roots $F(x)=1$ over nonempty rules using only $1\le d\le D$. Then $3\le C_D\le c$ by the three-word code and the mixed-length inequality.

### First passage removes nonpositive advances

Suppose a rule with $d\le D$ has $F(r)>1$ at $0<r<7/2$. Then $r<c$ by Binomial. We construct another rule of the same output length $j$ with only positive advances at most $D$ and price above one at $r$.

Start with the identity on all length-$j$ words. A branch of total advance $t$ consists of occurrences on output length $j$ with input length $j-t$. Maintain separation of outputs across different branches even if the input lengths agree. For $t\le0$ lift the original rule to output length $j-t$ by appending $-t$ identical letters to input and output, over all choices. Counts multiply by $7^{-t}$ so normalized masses are unchanged. Confusable appended outputs give confusable appended inputs, and distinct copies of one occurrence are distinguished by the appended letters.

Join branch inputs to lifted outputs after uniform translation. The final outputs are the branch outputs and the new inputs are the lifted inputs. If two branch outputs are confusable, their matched intermediate words are equal or confusable. If equal, the old occurrences must coincide. For distinct final occurrences the lifted occurrences must therefore be distinct with confusable outputs. Their inputs have equal length and are distinct and confusable, as required. In particular different child classes have separated outputs.

Expected normalized child mass is the parent mass times $h_d$ by counting matches and dividing by $7^{j-t-d}$. Keep a branch as soon as $t>0$ and discard unfinished branches at depth $N$. Independent review supplied this explicit estimate. Before discarding, the expected total price at $r$ is at least $F(r)$ since each replacement multiplies the active contribution in expectation by $F(r)>1$. Choose $s=(T+7/2)/2$ with $T=\vartheta(G)$. Then $F(s)<1$ by strict convexity in log argument between $T$ and $7/2$ (at least one step is nonzero). Unfinished branches have $t\le0$, so their price at $r$ is bounded by their price at $s$, in expectation at most $F(s)^N$ by unrestricted path expansion. Choose $N$ with $F(s)^N<F(r)-1$. Some realization of the surviving branches has price above one. All surviving total advances lie in $[1,D]$.

In particular no rule with advances at most one can beat the best [fixed-length increment](DIAGONAL.md#guaranteed-increments), even with arbitrarily negative advances. At fixed $j$ a mixed test for a strict violation at $r$ therefore needs only the finitely many input lengths $j-d$ for $1\le d\le\min(D,j)$.

### The binomial limit at prescribed advance

Restrict the finite maximization in Binomial by $d\le D$ on each pair. For $D\ge2$ its limit is $C_D$.

**Upper bound.** In each output component of length $j$, forget which input component of length $i$ supplied an occurrence, retaining its active letters. This gives a valid rule. Indeed different input components force separated outputs, so no pair is lost by identification. Price each input vertex of length $i$ at $(C_D/7)^i$. By first passage the value per output component is at most $C_D^j$. The total output price bound is $C_D(1+C_D)^n$ and total input weight is $(1+C_D)^n$.

**Lower bound.** Fix $0<r<C_D$, a positive rule of output length $J$ with $F(r)>1$, and choose $r<u<v$ below its root. For each output component of length $j$ choose between the rule lifted to length $j$ and a length-preserving identity. Choose a uniformly random input component of the correct length for each class, translating its letters uniformly. Use the lifted rule with probability $p(j/n)$ where $p$ is continuous, equals one up to $u/(1+u)$, falls linearly to zero at $v/(1+v)$ and remains zero afterwards. Omit choices with unavailable lengths, using the empty set. The identity is available at $1\le j\le n$.

For $i\ge J$ each input vertex of length $i$ thus has expected multiplicity
$$
 (1-p(i/n))\frac{\binom n{i-1}}{\binom ni}
 +\sum_{d=1}^D h_d p((i+d)/n)\frac{\binom n{i+d-1}}{\binom ni}.
$$
For any sequence $i/n\to t\in(0,1)$ the limit is
$$
 (1-p(t))x+p(t)\sum_{d=1}^D h_d x^{1-d},\quad x=t/(1-t).
$$
This is at least $u$. The identity contributes where $x\ge u$, and the sum is nonincreasing and exceeds $v$ at $v$. For $t=0$ the ratios for positive steps tend to one for $d=1$ and infinity for $d>1$, giving the same lower bound. For $t=1$ the identity term diverges. By compactness the lower bound holds in limit inferior uniformly for $i\ge J$.

For $0\le i<J$, reserve probability $n^{-1/2}$ in each component of length $i+2$ for a ten-word square with $i$ letters copied. The additional expected multiplicity is $10 n^{-1/2}(n-i)/(i+1)$, tending to infinity. This reduces all other contributions by at most the same vanishing relative fraction. The reviewer identified this boundary requirement. At $D=1$ the empty input can receive only from the unique one-letter output component, giving at most three. Copying all active letters and appending an independent triple attains three.

### What remains of the finite advantage

If every output component must use a single input length per realization, the limit at $D\ge2$ is
$$
 \max_{1\le d\le D}\sup_m r_{m,d}^{1/d}.
$$
For the upper proof use this value in the pricing argument. Each rule has one term and nonpositive steps already satisfy the bound by the surplus-input formula. For the lower proof use one positive step approaching the displayed maximum and the same transition. As $D$ increases this value tends to $c$ already from $m=0$ by Fekete. Thus even the unrestricted componentwise strategy converges to $c$. The strict first-step improvement alone cannot imply a different asymptotic value.
