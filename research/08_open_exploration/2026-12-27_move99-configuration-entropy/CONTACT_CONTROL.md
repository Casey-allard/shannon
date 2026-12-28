# Which partner test distinguishes actual codes?

The verified capacity interval is unchanged. [PARTNERS](PARTNERS.md) counts partners in one block at a time. [TILT](TILT.md) also specifies a linear relation between their two kinds of differences. The first condition alone cannot give the proposed [entropy ceiling](EDGE_TRANSFER.md). The second excludes the control below, even tested on the whole word alone.

## A counterexample with every block available

Let $B$ be the [367-word witness](../../../external/c7_proof_bundle/certificates/witness_k5_367.json) and $C=B^m$. Its root rate is $367^{1/5}=3.257865\ldots$, below the verified lower bound. The following holds for **every** center and every prescribed set of $k$ coordinates once $k$ is sufficiently large. There are at least $2.2^k$ partners with no Lee difference three, at least $0.012k$ ones and between $0.080k$ and $0.365k$ twos, all twos inside the set.

In an intersected five-letter factor with $r$ marked positions, allow every partner having no three and all twos marked, including the unchanged word. Give a partner with $b$ twos probability proportional to $D^{-b}$. Use $D=6,4,2,2$ for $r=2,3,4,5$ respectively. For $r=1$ use twice the number of allowed changes. The [exact check](checks/contact_control.py) over $367\cdot31$ cases gives mean ones $>0.10r$, mean twos in $(0.22r,0.36r)$ and entropy $\log\sum D^{-b}+\mathbb E[b]\log D>0.793r$.

Keep untouched factors fixed and draw independently on the others. There are at most $k$ random factors and all three variables (ones, twos, negative log probability) are uniformly bounded per factor. By concentration at least half the probability eventually satisfies the stated counts and negative log probability at least $0.790k$. This gives at least $\exp(0.790k)/2>2.2^k$ distinct partners. The estimates are uniform even if the marked set is chosen after the center.

For uniform words with the random pivots of EDGE_TRANSFER, $H(A\mid R,Y)/n$ is constant under products by independence. On $B$ it exceeds **0.1**, already incompatible with the desired upper estimate of 0.012. To certify this, at an adjacent letter replace the two outcome weights $u,1-u$ by lower bounds 0.554 and 0.445. For fixed pivot and report the contribution $\sum_j m_j\log(\sum_l m_l/m_j)$ of the hit-mask masses increases in each mass by differentiation. Apply $\log z\ge2(z-1)/(z+1)$ for $z\ge1$ and round down in integer units. Omitted pivot contributions are nonnegative. The optional `--full` run gives about 0.19519 per site, versus 0.16256 and 0.18211 for the pentagon diagonal and keyed pentagon controls. The proof uses the exact lower check. These cycle-specific calculations imply nothing for the complement or Haemers graph.

## A count that separates this family

Use the constants $a,c,t,d,e$ of TILT. Set $h=t(d-ea/c)$. For a nonempty length-$n$ code let
$$
 Z(C)=|C|^{-1}\sum_{x,y\in C}0.723^{i}0.185^{j}
$$
over ordered pairs with no three, with $i,j$ the counts of ones and twos. Let $Z_*(C)$ retain only
$$
 i\le n/2,\qquad |j+h i-dt n|\le 10^{-4} n .
$$

* At theta rate, TILT with the entire word designated gives at least $1.949^n$ retained partners for almost every center. Since $h>0.192$ and $dt+10^{-4}<0.2343$, the negative log weight divided by $n$ is at most $1.688(0.2343)+(0.3244-1.688(0.192))<0.396$. Consequently $\liminf n^{-1}\log Z_*\ge 0.2713$.
* For the stored 10, 33, 108 and 367 word witnesses, $n^{-1}\log Z<0.262$ by direct rational summation. This holds for any products of them since $Z$ multiplies. They fail the required count exponentially even if the retained pairs are distributed unevenly across rows.
* For every code $Z_*\le\exp(0.289 n)$. Indeed $j/n>0.138$. Relative to $Q^{\otimes n}$ in TILT the log weight ratio per site is at most
$$
 -\log a+\tfrac12\log(0.723 a/c)+0.138\log(0.185 a/t)<0.289 .
$$
The two log coefficients have opposite signs. The normalized total $Q$ mass is at most one. [Directed interval checks](checks/contact_control.py) verify the margins.

These are benchmarks on a pair sum, **not capacity bounds**. The overlap from 0.2713 to 0.289 is the missing estimate. A uniform asymptotic upper below 0.2713 for the retained sum would prove strictness. The sample products already have a rate gap by cardinality. Excluding them demonstrates only which test sees it.

## Why the unrestricted sum cannot replace the retained one

The two independent triples $(0,2,4)$ and $(5,3,1)$ have cross matrix
$$
 R=\begin{pmatrix}0.185&0&0.723\\0&0.723&0.723\\0.723&0.723&0\end{pmatrix}.
$$
For $v=(3,6,5)$ the quotient $v^TRv/\|v\|^2$ exceeds $\exp(0.281)$. This gives **uniform** codes with exponent above 0.281 for $Z$.

Indeed the normalized tensor power of $v$ decomposes by symbol counts into at most $L=(m+1)^2$ unit indicators with coefficients of squared sum one. Some rectangle $U,V$ of two such classes has cross sum under $R^{\otimes m}$ at least $\sqrt{|U||V|}\exp(0.281m)/L$ by Cauchy–Schwarz on the coefficients. Take the union of $0\,U\,V$ and $2\,V\,U$ with each class in its respective triple. Within each half all words are separated, and the header separates halves. Cross pairs alone give $Z\ge0.185\exp(0.562m)/L^2$ in length $2m+1$. The strict margin in the quotient persists in the limit. This defeats a blanket bound on $Z$ at 0.2713. The restriction matters on this very example. On a product of independent triples the restricted $Q$ norm is $(a+\sqrt{2}t)^n$ by the three-letter path eigenvalue. For two such boxes Cauchy–Schwarz in the PSD kernel bounds the cross term by the same norm times the two vector norms. The union above thus has normalized $Q$ mass at most $2(a+\sqrt{2}t)^n$, and $Z_*\le 2\exp(0.261n)$. This also excludes any subexponential union of such boxes at the required exponent by partitioning among boxes and applying Cauchy–Schwarz to the norms.
